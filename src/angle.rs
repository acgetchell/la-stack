#![forbid(unsafe_code)]

//! Scale-safe unsigned angles from compensated exterior products and dot products.

use crate::rounding::two_sum_error;
use crate::{ArithmeticOperation, LaError, NonFiniteLocation, NonFiniteOrigin, Operand, Vector};

/// Unsigned angles for borrowed vector coordinates.
///
/// Implemented for `[f64]`. Import this trait directly or through
/// [`crate::prelude`] to call `left.angle(right)` on coordinate slices.
/// For finite fixed-size storage, use [`crate::Vector::angle`], which shares the
/// numerical implementation without repeating coordinate validation.
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// # fn main() -> Result<(), LaError> {
/// let x: &[f64] = &[1.0, 0.0];
/// let y: &[f64] = &[0.0, 2.0];
/// assert!((x.angle(y)? - core::f64::consts::FRAC_PI_2).abs() < 1e-14);
/// core::assert_matches!(x.angle(&y[..1]), Err(LaError::DimensionMismatch { .. }));
/// # Ok(())
/// # }
/// ```
pub trait VectorAngle {
    /// Unsigned angle to another finite, nonzero vector, in radians in `[0, π]`.
    ///
    /// Borrows equal-length coordinate slices without allocating. Every positive
    /// ambient length is supported, including runtime `D + 1` spherical coordinates;
    /// no matrix dispatch limit applies. Magnitudes may differ arbitrarily and the
    /// input norms need not be representable. Signed zeros are treated as zero.
    /// Identical inputs return positive zero, and opposite inputs return `π`.
    ///
    /// This is a rounded numerical operation, not an exact parallelism predicate or
    /// a correctly rounded result. No certified absolute error bound is provided.
    /// An `atan2` of the exterior-product norm and dot product avoids the endpoint
    /// sensitivity of `acos`. Power-of-two scaling and compensated products preserve
    /// small differences without first rounding normalized directions. Work is
    /// quadratic in the ambient length, with constant auxiliary storage; the intended
    /// performance scope is small dimensions. An angle below the binary64 output
    /// range can round to zero. See the
    /// [derivation and limitations](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#unsigned-vector-angles)
    /// and [angle references](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#unsigned-vector-angles) \[18–19\].
    ///
    /// # Errors
    /// Validation proceeds in this order:
    /// - [`LaError::DimensionMismatch`] for unequal lengths (including one empty).
    /// - [`LaError::NonFinite`] for the first non-finite coordinate, checking
    ///   `self` before `other`; its input location includes operand/index.
    /// - [`LaError::EmptyVector`] for two empty inputs.
    /// - [`LaError::ZeroVector`] for an all-zero operand, `self` before `other`.
    ///
    /// A non-finite computed result is reported as [`LaError::NonFinite`] with
    /// [`ArithmeticOperation::VectorAngle`] computation provenance.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let tiny = f64::from_bits(1);
    /// let left = [1.0, 0.0, 0.0];
    /// let right = [1.0, tiny, 0.0];
    /// assert_eq!(left.as_slice().angle(right.as_slice())?, tiny);
    /// # Ok(())
    /// # }
    /// ```
    fn angle(&self, other: &Self) -> Result<f64, LaError>;
}

impl VectorAngle for [f64] {
    #[inline]
    fn angle(&self, other: &Self) -> Result<f64, LaError> {
        if self.len() != other.len() {
            return Err(LaError::DimensionMismatch {
                left: self.len(),
                right: other.len(),
            });
        }
        let left = FiniteOperand::try_from_slice(self, Operand::Left)?;
        let right = FiniteOperand::try_from_slice(other, Operand::Right)?;
        angle_between(left, right)
    }
}

/// Keep a finite operand and its maximum together. Check both operands for
/// non-finite coordinates before deciding whether either has zero length.
#[derive(Clone, Copy)]
struct FiniteOperand<'a> {
    values: &'a [f64],
    maximum: f64,
}

impl<'a> FiniteOperand<'a> {
    #[inline]
    fn try_from_slice(values: &'a [f64], operand: Operand) -> Result<Self, LaError> {
        let mut maximum = 0.0_f64;
        for (index, &value) in values.iter().enumerate() {
            if !value.is_finite() {
                return Err(LaError::NonFinite {
                    location: NonFiniteLocation::VectorOperandEntry { operand, index },
                    origin: NonFiniteOrigin::Input,
                });
            }
            maximum = maximum.max(value.abs());
        }
        Ok(Self { values, maximum })
    }

    #[inline]
    fn from_vector<const D: usize>(vector: &'a Vector<D>) -> Self {
        let values = vector.as_array();
        let maximum = values.iter().fold(0.0_f64, |s, x| s.max(x.abs()));
        Self { values, maximum }
    }
}

/// Finite vectors carry coordinate and equal-length proofs across this boundary.
#[inline]
pub(crate) fn angle_finite<const D: usize>(
    left: &Vector<D>,
    right: &Vector<D>,
) -> Result<f64, LaError> {
    angle_between(
        FiniteOperand::from_vector(left),
        FiniteOperand::from_vector(right),
    )
}

/// Scale a direction so its largest magnitude is in `[2^500, 2^501)`.
///
/// Direct `value / maximum` can discard a half-subnormal component whose
/// difference from the other direction contributes a representable full angle.
/// Two power-of-two multiplications cover maxima down to `2^-1074`, preserving
/// significands unless a component far below the angular output range underflows.
/// Underflow here affects only components below roughly `2^-1574` relative to
/// the maximum, far below the output range even after a slice-length reduction.
struct Direction<'a> {
    values: &'a [f64],
    first: f64,
    second: f64,
}

impl<'a> Direction<'a> {
    #[inline]
    fn try_new(input: FiniteOperand<'a>, operand: Operand) -> Result<Self, LaError> {
        let FiniteOperand {
            values,
            mut maximum,
        } = input;
        if values.is_empty() {
            return Err(LaError::EmptyVector);
        }
        if maximum == 0.0 {
            return Err(LaError::ZeroVector { operand });
        }
        let adjustment = if maximum < f64::MIN_POSITIVE {
            maximum *= f64::from_bits((1023 + 52) << 52);
            52
        } else {
            0
        };
        let bits = maximum.to_bits();
        let exponent = (bits >> 52).cast_signed() - 1023 - adjustment;
        let shift = 500 - exponent;
        let first_shift = shift.min(1023);
        // first_shift is in [-523, 1023]; the remaining shift is in [0, 551].
        Ok(Self {
            values,
            first: f64::from_bits((first_shift + 1023).cast_unsigned() << 52),
            second: f64::from_bits((shift - first_shift + 1023).cast_unsigned() << 52),
        })
    }

    #[inline]
    fn apply(&self, value: f64) -> f64 {
        (value * self.first) * self.second
    }
}

/// Compensated `a*b - c*d`, symmetric under exchanging the two products.
///
/// Both products are bounded by `2^1002` after direction scaling. FMA captures
/// their residuals (reference \[18\]); `FastTwoSum` captures subtraction roundoff
/// (reference \[17\]). Relevant tiny minors remain normal at this enlarged scale.
/// This is an approximate minor, not an exact determinant predicate.
#[inline]
fn difference_of_products(a: f64, b: f64, c: f64, d: f64) -> f64 {
    let left = a * b;
    let right = c * d;
    let left_error = a.mul_add(b, -left);
    let right_error = c.mul_add(d, -right);
    let difference = left - right;
    let difference_error = two_sum_error(left, -right, difference);
    difference + ((left_error - right_error) + difference_error)
}

/// Finite equal-length inputs and their maximum magnitudes share one kernel.
#[inline]
fn angle_between(left: FiniteOperand<'_>, right: FiniteOperand<'_>) -> Result<f64, LaError> {
    const SMALL_RATIO: f64 = f64::from_bits((1023 - 27) << 52);

    let left = Direction::try_new(left, Operand::Left)?;
    let right = Direction::try_new(right, Operand::Right)?;
    // Select once, after validation, to keep the dense inner loop branch-free.
    let shared_zeros = left
        .values
        .iter()
        .zip(right.values)
        .any(|(&x, &y)| x == 0.0 && y == 0.0);
    let (dot, exterior_norm) = if shared_zeros {
        dot_and_exterior_norm::<true>(&left, &right)
    } else {
        dot_and_exterior_norm::<false>(&left, &right)
    };

    // Lagrange's identity: ||left ∧ right|| = ||left|| ||right|| sin(θ).
    // The dot product has the same norm factor times cos(θ). atan2 cancels it
    // without forming the norm product or halving a subnormal angle.
    // Some platform atan2 implementations lose subnormal outputs. For
    // 0 <= r <= 2^-27, 0 <= r - atan(r) <= r^3/3 <= r*2^-55;
    // direct division retains tiny outputs without a transcendental underflow.
    let angle = if dot > 0.0 && exterior_norm <= dot * SMALL_RATIO {
        exterior_norm / dot
    } else {
        exterior_norm.atan2(dot)
    };
    if angle.is_finite() {
        Ok(angle)
    } else {
        Err(LaError::non_finite_computation_scalar(
            ArithmeticOperation::VectorAngle,
        ))
    }
}

/// Preserve one arithmetic implementation while specializing shared-zero checks.
#[inline]
fn dot_and_exterior_norm<const SKIP_SHARED_ZEROS: bool>(
    left: &Direction<'_>,
    right: &Direction<'_>,
) -> (f64, f64) {
    const REDUCE: f64 = f64::from_bits((1023 - 500) << 52);

    let mut dot = 0.0_f64;
    let mut dot_error = 0.0_f64;
    let mut exterior_norm = 0.0_f64;
    for (i, (&left_i, &right_i)) in left.values.iter().zip(right.values).enumerate() {
        // Validation is complete. A shared-zero axis contributes neither a dot
        // term nor any minor; skip it without reordering the remaining terms.
        // Compare raw coordinates so scaling underflow cannot erase an axis.
        if SKIP_SHARED_ZEROS && left_i == 0.0 && right_i == 0.0 {
            continue;
        }
        let left_i = left.apply(left_i);
        let right_i = right.apply(right_i);
        // Reduce products before accumulating: even a usize-sized sum and
        // exterior norm retain ample overflow headroom on 64-bit targets.
        let product = (left_i * right_i) * REDUCE;
        let next_dot = dot + product;
        dot_error += two_sum_error(dot, product, next_dot);
        dot = next_dot;
        for (&left_j, &right_j) in left.values[i + 1..].iter().zip(&right.values[i + 1..]) {
            if SKIP_SHARED_ZEROS && left_j == 0.0 && right_j == 0.0 {
                continue;
            }
            let left_j = left.apply(left_j);
            let right_j = right.apply(right_j);
            let minor = difference_of_products(left_i, right_j, left_j, right_i);
            exterior_norm = exterior_norm.hypot(minor * REDUCE);
        }
    }

    (dot + dot_error, exterior_norm)
}
