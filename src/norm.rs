#![forbid(unsafe_code)]

//! Scaled Euclidean norms and exact range checks for norms and tolerances.

use core::cmp::Ordering;

use crate::rounding::{add_word, decompose_magnitude, round_binary_magnitude};
use crate::{ArithmeticOperation, LaError};

/// Positive, finite factors of a nonzero Euclidean norm from [`norm_factors`].
///
/// Keep the factors separate when computing a direction or relative length.
/// Their product can overflow or lose precision in the subnormal range.
#[must_use]
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NormFactors {
    scale: f64,
    scaled_norm: f64,
}

impl NormFactors {
    /// Largest absolute coordinate, including when that magnitude is subnormal.
    #[inline]
    #[must_use]
    pub const fn scale(self) -> f64 {
        self.scale
    }

    /// Euclidean norm of the coordinates divided by [`Self::scale`], at least one.
    #[inline]
    #[must_use]
    pub const fn scaled_norm(self) -> f64 {
        self.scaled_norm
    }
}

/// Factor the Euclidean norm of a borrowed coordinate slice without forming it.
///
/// Returns `Ok(None)` for an empty slice or a vector containing only `+0.0` or `-0.0`.
/// Its length is zero and it has no unit direction. For every other finite input,
/// [`NormFactors::scale`] is the maximum absolute coordinate and
/// [`NormFactors::scaled_norm`] is the norm after dividing by that maximum.
/// Divide by each factor in turn to recover a unit direction, even when the
/// length overflows. See the [spherical example](crate::guide::norms#migrating-spherical-coordinates).
///
/// Two linear passes use constant storage and no allocation or matrix dispatch.
/// The second sums scaled squares left to right with fused multiply-adds.
/// Divisions, accumulation and square root are rounded in binary64. Tiny terms
/// can round away and no certified absolute error bound is provided. Use
/// [`crate::Vector::norm`] for a fixed-size length with checked overflow.
///
/// # Errors
/// Returns [`LaError::NonFinite`] with [`crate::NonFiniteOrigin::Input`] and
/// [`crate::NonFiniteLocation::VectorEntry`] at the first NaN or infinite coordinate.
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// # fn main() -> Result<(), LaError> {
/// let coords: &[f64] = &[-3.0, 4.0];
/// let factors = norm_factors(coords)?;
/// assert_eq!(factors.map(|f| (f.scale(), f.scaled_norm())), Some((4.0, 1.25)));
/// assert_eq!(norm_factors(&[-0.0, 0.0])?, None);
/// # Ok(())
/// # }
/// ```
#[inline]
pub fn norm_factors(coordinates: &[f64]) -> Result<Option<NormFactors>, LaError> {
    let scale = checked_max_abs(coordinates, LaError::non_finite_input_vector)?;
    if scale == 0.0 {
        return Ok(None);
    }

    // Divide directly because the reciprocal of a subnormal may overflow.
    // Every magnitude is at most one and at least one is exactly one. Even
    // usize::MAX such squares cannot overflow a binary64 accumulator.
    let squares = coordinates.iter().fold(0.0, |sum, &value| {
        let scaled = value / scale;
        scaled.mul_add(scaled, sum)
    });
    Ok(Some(NormFactors {
        scale,
        scaled_norm: squares.sqrt(),
    }))
}

/// Validate in slice order, preserving the caller's coordinate location.
#[inline]
pub(crate) fn checked_max_abs(
    values: &[f64],
    non_finite: impl FnOnce(usize) -> LaError,
) -> Result<f64, LaError> {
    let mut maximum = 0.0_f64;
    for (index, &value) in values.iter().enumerate() {
        if !value.is_finite() {
            return Err(non_finite(index));
        }
        maximum = maximum.max(value.abs());
    }
    Ok(maximum)
}

/// Binary64 products are integer multiples of `2^-2148`.
const PRODUCT_BASE_EXPONENT: i64 = -2148;
/// Each product is below `2^2048`, requiring 4196 bits at the chosen scale.
/// Summing at most `usize::MAX` products needs at most `usize::BITS` extra bits.
const SUM_WORDS: usize = (4196 + usize::BITS as usize).div_ceil(u64::BITS as usize);

/// Exact sum of nonnegative products, in little-endian base-2^64 storage.
///
/// The fixed capacity covers every finite binary64 vector length representable
/// by `usize`. No term is discarded, including products of subnormals that can break
/// an otherwise exact rounding tie. Representation follows IEEE 754 \[9-10\].
struct ProductSum {
    words: [u64; SUM_WORDS],
}

impl ProductSum {
    const ZERO: Self = Self {
        words: [0; SUM_WORDS],
    };

    /// Add `(significand × 2^exponent)²` without rounding.
    ///
    /// Inputs are binary64 magnitudes or upper-range rounding midpoints, so
    /// the significand has at most 54 bits and its square fits `u128`.
    /// Their exponents are at least -1074, so all shifts are non-negative;
    /// all shifted squares and carries fit the fixed storage above.
    const fn add_square(&mut self, significand: u128, exponent: i64) {
        self.add_term(significand * significand, 2 * exponent);
    }

    /// Add an exact binary64 product or squared upper-range midpoint.
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "extracting low/high words intentionally truncates; product exponents give shifts in 0..=4090"
    )]
    const fn add_term(&mut self, product: u128, exponent: i64) {
        let shift = (exponent - PRODUCT_BASE_EXPONENT) as usize;
        let index = shift / u64::BITS as usize;
        let offset = (shift % u64::BITS as usize) as u32;
        let low = product as u64;
        let high = (product >> u64::BITS) as u64;

        add_word(&mut self.words, index, low << offset);
        add_word(&mut self.words, index + 1, high.funnel_shl(low, offset));
        // A word-aligned product has no spill into the third word.
        add_word(
            &mut self.words,
            index + 2,
            high.unbounded_shr(u64::BITS - offset),
        );
    }

    /// Compare with one squared positive normal binary64 value.
    fn compare_square(&self, value: f64) -> Ordering {
        let (significand, exponent) = decompose_magnitude(value);
        self.compare_scaled_square(significand, exponent)
    }

    /// Compare with the squared midpoint above an upper-range normal value.
    ///
    /// If `lower = m × 2^e`, its next rounding boundary is
    /// `(2m + 1) × 2^(e - 1)`, including the boundary above `f64::MAX`.
    fn compare_midpoint(&self, lower: f64) -> Ordering {
        let (significand, exponent) = decompose_magnitude(lower);
        self.compare_scaled_square(2 * significand + 1, exponent - 1)
    }

    fn compare_scaled_square(&self, significand: u128, exponent: i64) -> Ordering {
        let mut other = Self::ZERO;
        other.add_square(significand, exponent);
        self.words.iter().rev().cmp(other.words.iter().rev())
    }
}

/// Round the maximum exact scaled absolute row sum. Check nonzero prefixes to
/// retain the first overflowing column without feeding its rounded value
/// into later additions. All terms are nonnegative, so overflow is final.
#[cold]
pub(crate) const fn scaled_norm_inf<const D: usize>(
    rows: &[[f64; D]; D],
    scale: f64,
    operation: ArithmeticOperation,
) -> Result<f64, LaError> {
    let (factor, power) = decompose_magnitude(scale);
    let mut maximum = 0.0_f64;
    let mut row = 0;
    while row < D {
        let mut sum = ProductSum::ZERO;
        let mut col = 0;
        while col < D {
            if rows[row][col] != 0.0 {
                let (value, exponent) = decompose_magnitude(rows[row][col]);
                sum.add_term(value * factor, exponent + power);
                let Some(prefix) = round_binary_magnitude(&sum.words, PRODUCT_BASE_EXPONENT) else {
                    return Err(LaError::non_finite_computation_matrix(operation, row, col));
                };
                maximum = maximum.max(prefix);
            }
            col += 1;
        }
        row += 1;
    }
    Ok(maximum)
}

/// Round a potentially overflowing norm by comparing exact squared values.
///
/// `scale` is the largest input magnitude and is normal in this cold path.
/// The overflow midpoint is `f64::MAX + 2^970`. Its tie rounds to infinity;
/// smaller norms round to a finite value. Binary search and an exact squared
/// midpoint comparison then select the nearest finite value, ties to even.
/// This does not require a square-root approximation or optional dependencies.
#[cold]
pub(crate) fn norm_near_overflow<const D: usize>(
    values: &[f64; D],
    scale: f64,
) -> Result<f64, LaError> {
    let mut sum = ProductSum::ZERO;
    for &value in values {
        if value != 0.0 {
            let (significand, exponent) = decompose_magnitude(value);
            sum.add_square(significand, exponent);
        }
    }

    if sum.compare_midpoint(f64::MAX) != Ordering::Less {
        return Err(LaError::non_finite_computation_scalar(
            ArithmeticOperation::VectorNorm,
        ));
    }
    if sum.compare_square(f64::MAX) != Ordering::Less {
        return Ok(f64::MAX);
    }

    // The exact norm is at least its largest coordinate. Positive binary64 bit
    // patterns are monotonically ordered, and every candidate here is normal.
    let mut lower = scale.to_bits();
    let mut upper = f64::MAX.to_bits();
    while upper - lower > 1 {
        let middle = lower.midpoint(upper);
        match sum.compare_square(f64::from_bits(middle)) {
            Ordering::Less => upper = middle,
            Ordering::Greater => lower = middle,
            Ordering::Equal => return Ok(f64::from_bits(middle)),
        }
    }

    let rounded = match sum.compare_midpoint(f64::from_bits(lower)) {
        Ordering::Less => lower,
        Ordering::Greater => upper,
        Ordering::Equal => lower + (lower & 1),
    };
    Ok(f64::from_bits(rounded))
}

#[cfg(test)]
mod tests {
    use super::{PRODUCT_BASE_EXPONENT, ProductSum, SUM_WORDS};

    #[test]
    fn shifted_products_preserve_all_bits_and_carries() {
        // Adding twice shifts the three set bits one place, including
        // carries across word boundaries at offsets zero and 63.
        let product = (1_u128 << 105) | (1_u128 << 63) | 1;
        for offset in 0_u32..64 {
            let mut sum = ProductSum::ZERO;
            let exponent = PRODUCT_BASE_EXPONENT + i64::from(offset);
            sum.add_term(product, exponent);
            sum.add_term(product, exponent);
            let mut expected = [0_u64; SUM_WORDS];
            for bit in [1, 64, 106] {
                let position = bit + offset as usize;
                expected[position / 64] |= 1 << (position % 64);
            }
            assert_eq!(sum.words, expected);
        }
    }
}
