#![forbid(unsafe_code)]

//! Strict and rounded conversion of exact values to binary64.
//!
//! Strict conversion checks dyadic representability, significand width, and
//! exponent range. Integer-and-exponent rounding reads retained, guard, and
//! sticky bits directly for determinants and wide dyadics. Small integer
//! components convert exactly before division. Wide quotients use leading
//! words to bound the result and an exact midpoint comparison when needed.
//! `num-rational` supplies full division as a fallback. All paths round to
//! nearest with ties to even per `REFERENCES.md` \[9-10\]. See the
//! [conversion criteria](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#exact-to-binary64-conversion)
//! for subnormal, tie, and overflow cases.

use crate::rounding::{decompose_magnitude, round_binary_magnitude};
use crate::{LaError, RationalVector, UnrepresentableReason, Vector};
use core::cmp::Ordering;
use core::hint::cold_path;
use core::num::NonZeroU64;
use num_bigint::{BigInt, Sign};
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::ToPrimitive;

/// Convert an already-computed exact result to finite binary64 output.
///
/// Requires the `exact` Cargo feature.
///
/// This extension trait is implemented for [`BigRational`] determinants,
/// `[BigRational; D]` exact arrays, and [`crate::RationalVector`] solutions.
/// It lets callers retain the exact value, try the strict no-rounding contract,
/// and recover with explicit rounding without repeating determinant evaluation
/// or linear-system elimination.
/// [`BigRational::new_raw`] values are interpreted by their mathematical
/// quotient: denominator signs and common factors do not change the result. A
/// zero denominator is rejected as [`UnrepresentableReason::NotFinite`].
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// # fn main() -> Result<(), LaError> {
/// let matrix = Matrix::<2>::try_from_rows([
///     [1.0 + f64::EPSILON, 0.0],
///     [0.0, 1.0 - f64::EPSILON],
/// ])?;
/// let exact = matrix.det_exact()?;
/// let rounded = match exact.try_to_f64() {
///     Ok(value) => value,
///     Err(error) if error.requires_rounding() => exact.to_rounded_f64()?,
///     Err(error) => return Err(error),
/// };
/// assert_eq!(rounded.to_bits(), 1.0_f64.to_bits());
///
/// let system = Matrix::<1>::try_from_rows([[3.0]])?;
/// let rhs = Vector::<1>::try_new([3.0])?;
/// let solution = system.solve_exact(rhs)?.try_to_f64()?;
/// assert_eq!(solution.into_array(), [1.0]);
/// # Ok(())
/// # }
/// ```
pub trait ExactF64Conversion {
    /// Finite binary64 output produced by the conversion.
    type Output;

    /// Convert only when every exact value already has an exact finite
    /// binary64 representation.
    ///
    /// The candidate conversion follows IEEE 754 round-to-nearest,
    /// ties-to-even, but this strict method returns it only when no rounding is
    /// required.
    ///
    /// # Errors
    /// Returns [`LaError::Unrepresentable`] with
    /// [`UnrepresentableReason::RequiresRounding`] when finite binary64 output
    /// would require rounding, or [`UnrepresentableReason::NotFinite`] when
    /// rounding cannot produce finite output. Exact solution errors include the
    /// first failing component index.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let half = BigRational::new(1.into(), 2.into());
    /// assert_eq!(half.try_to_f64()?, 0.5);
    /// let third = BigRational::new(1.into(), 3.into());
    /// assert!(third.try_to_f64().is_err_and(|err| err.requires_rounding()));
    /// # Ok(())
    /// # }
    /// ```
    fn try_to_f64(&self) -> Result<Self::Output, LaError>;

    /// Round the exact value to finite binary64 output.
    ///
    /// Rounding follows IEEE 754 round-to-nearest, ties-to-even.
    ///
    /// # Errors
    /// Returns [`LaError::Unrepresentable`] with
    /// [`UnrepresentableReason::NotFinite`] when rounding cannot produce finite
    /// output. Exact solution errors include the first failing component index.
    ///
    /// # Examples
    /// The midpoint between `1.0` and its next larger neighbor rounds to even.
    ///
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let one = BigRational::from_integer(1.into());
    /// let halfway = &one + BigRational::new(1.into(), BigInt::from(1) << 53);
    /// assert_eq!(halfway.to_rounded_f64()?, 1.0);
    /// # Ok(())
    /// # }
    /// ```
    fn to_rounded_f64(&self) -> Result<Self::Output, LaError>;
}

// A signed i128 holds any u64 bit count combined with an i32 scale or
// a negated u64 denominator exponent, including during normalization.
const F64_SIGNIFICAND_BITS: i128 = 53;
const F64_FRACTION_BITS: i128 = 52;
const F64_MIN_BINARY_EXPONENT: i128 = -1074;
const F64_MIN_NORMAL_EXPONENT: i128 = -1022;
const F64_MAX_BINARY_EXPONENT: i128 = 1023;
const F64_EXPONENT_BIAS: i128 = 1023;
const F64_FRACTION_MASK: u64 = (1u64 << 52) - 1;

/// Convert a [`BigInt`] × `2^exp` pair to a reduced [`BigRational`].
///
/// When `exp < 0` (denominator is `2^(-exp)`), shared factors of 2 are
/// stripped from `value` to keep the fraction in lowest terms without a
/// full GCD computation.
pub(super) fn dyadic_to_rational(value: BigInt, exp: i32) -> BigRational {
    if value == BigInt::ZERO {
        return BigRational::ZERO;
    }
    if exp >= 0 {
        return BigRational::from_integer(value << exp.cast_unsigned());
    }

    // Keep the denominator shift unsigned even for i32::MIN.
    let shift = u64::from(exp.unsigned_abs());
    let shared = shift.min(value.trailing_zeros().unwrap_or(0));
    BigRational::new_raw(value >> shared, BigInt::ONE << (shift - shared))
}

/// Convert an exact rational result to `f64` only when the conversion is exact.
///
/// [`ExactF64Conversion::try_to_f64`] accepts only dyadic rational values that
/// fit in finite binary64. The optional `index` identifies a failing array entry.
///
/// # Errors
/// Returns [`LaError::Unrepresentable`] with
/// [`UnrepresentableReason::RequiresRounding`] when the value needs rounding
/// but the rounded result would be finite, including non-dyadic values and
/// dyadic values outside binary64's exact precision or exponent range.
/// Returns [`UnrepresentableReason::NotFinite`] for a raw zero denominator or
/// when rounding cannot produce a finite result.
fn rational_to_exact_f64(exact: &BigRational, index: Option<usize>) -> Result<f64, LaError> {
    let Some(shift) = exact.denom().trailing_zeros() else {
        cold_path();
        return Err(LaError::unrepresentable(
            index,
            UnrepresentableReason::NotFinite,
        ));
    };

    if exact.numer().sign() == Sign::NoSign {
        return Ok(0.0);
    }

    // For d = odd * 2^shift the raw quotient is dyadic exactly when
    // odd divides the numerator. Full fraction reduction is unnecessary.
    let odd_bits = exact.denom().bits() - shift;
    let exp = -i128::from(shift);
    if odd_bits == 1 && exact.denom().sign() == Sign::Plus {
        return dyadic_to_exact_f64(exact.numer(), exp, index);
    }
    // A nonzero numerator smaller than the odd divisor cannot cancel it.
    // For an odd denominator compare magnitudes directly, even at equal widths.
    let too_small = if shift == 0 {
        exact.numer().magnitude() < exact.denom().magnitude()
    } else {
        exact.numer().bits() < odd_bits
    };
    if too_small {
        return Err(LaError::unrepresentable(
            index,
            UnrepresentableReason::RequiresRounding,
        ));
    }
    let (quotient, remainder) = if shift == 0 {
        exact.numer().div_rem(exact.denom())
    } else {
        exact.numer().div_rem(&(exact.denom() >> shift))
    };
    if remainder.sign() == Sign::NoSign {
        dyadic_to_exact_f64(&quotient, exp, index)
    } else {
        Err(non_dyadic_error(exact, index))
    }
}

/// Return `k` exactly when `value` is the positive integer `2^k`.
fn positive_power_of_two_exponent(value: &BigInt) -> Option<i128> {
    if value.sign() != Sign::Plus {
        return None;
    }

    let exponent = value.trailing_zeros()?;
    (value.bits() - 1 == exponent).then_some(i128::from(exponent))
}

/// Every i32 is exactly representable in binary64. For nonzero components
/// the quotient has magnitude in [2^-31, 2^31], safely in the normal range.
#[inline]
fn small_components(exact: &BigRational) -> Option<(i32, i32)> {
    Some((exact.numer().to_i32()?, exact.denom().to_i32()?))
}

/// Convert a canonical rational to finite binary64 without rounding.
///
/// Callers must provide a reduced value with a positive denominator, as
/// guaranteed by [`RationalVector`] storage. Canonical vectors can skip
/// the divisibility test for raw inputs. The optional `index` identifies
/// the failing solution component.
///
/// # Errors
/// Returns [`LaError::Unrepresentable`] with
/// [`UnrepresentableReason::RequiresRounding`] if only a rounded finite result
/// is available, or [`UnrepresentableReason::NotFinite`] if rounding cannot
/// produce a finite result.
#[inline]
fn reduced_rational_to_exact_f64(
    exact: &BigRational,
    index: Option<usize>,
) -> Result<f64, LaError> {
    if let Some((n, d)) = small_components(exact) {
        // In lowest terms a power-of-two denominator is necessary. With
        // these widths it is also sufficient, so the division is exact.
        return if d.cast_unsigned().is_power_of_two() {
            Ok(f64::from(n) / f64::from(d))
        } else {
            Err(LaError::unrepresentable(
                index,
                UnrepresentableReason::RequiresRounding,
            ))
        };
    }
    let Some(denominator_exp) = positive_power_of_two_exponent(exact.denom()) else {
        cold_path();
        return Err(non_dyadic_error(exact, index));
    };

    dyadic_to_exact_f64(exact.numer(), -denominator_exp, index)
}

/// For bit widths a, b, |n/d| < 2^(a-b+1). Only the highest binade
/// or above can round to infinity, including for raw quotients.
fn non_dyadic_error(exact: &BigRational, index: Option<usize>) -> LaError {
    if i128::from(exact.numer().bits()) - i128::from(exact.denom().bits())
        >= F64_MAX_BINARY_EXPONENT
        && let Err(error) = round_general_rational(exact, index)
    {
        return error;
    }
    LaError::unrepresentable(index, UnrepresentableReason::RequiresRounding)
}

/// Convert an exact rational result to a rounded finite `f64` using IEEE 754
/// round-to-nearest, ties-to-even.
fn rational_to_rounded_f64(exact: &BigRational, index: Option<usize>) -> Result<f64, LaError> {
    if exact.denom().sign() == Sign::NoSign {
        cold_path();
        return Err(LaError::unrepresentable(
            index,
            UnrepresentableReason::NotFinite,
        ));
    }
    if exact.numer().sign() == Sign::NoSign {
        return Ok(0.0);
    }

    if let Some((n, d)) = small_components(exact) {
        // The division is the only rounding, with error at most half an ulp.
        return Ok(f64::from(n) / f64::from(d));
    }
    // Borrow the numerator instead of copying both components for division.
    // Common powers of two need no reduction.
    if let Some(power) = positive_power_of_two_exponent(exact.denom()) {
        return dyadic_to_rounded_f64(exact.numer(), -power, index);
    }
    round_remaining_rational(exact, index)
}

/// Keep the wider integer operations out of the small-component path.
#[inline(never)]
fn round_remaining_rational(exact: &BigRational, index: Option<usize>) -> Result<f64, LaError> {
    const EXACT_INTEGER_LIMIT: u64 = 1_u64 << f64::MANTISSA_DIGITS;

    if let (Some(n), Some(d)) = (exact.numer().to_i64(), exact.denom().to_i64()) {
        if n.unsigned_abs() <= EXACT_INTEGER_LIMIT && d.unsigned_abs() <= EXACT_INTEGER_LIMIT {
            // The division is the only rounding, with error at most half an ulp.
            #[expect(
                clippy::cast_precision_loss,
                reason = "both magnitudes are at most 2^53"
            )]
            return Ok(n as f64 / d as f64);
        }
        return round_general_rational(exact, index);
    }
    round_from_leading_words(exact).map_or_else(|| round_general_rational(exact, index), Ok)
}

/// Take the leading 64 magnitude bits, padding short inputs with low zeros.
fn leading_word(value: &BigInt) -> Option<u64> {
    let mut words = value.iter_u64_digits().rev();
    let high = NonZeroU64::new(words.next()?)?;
    Some(
        high.get()
            .funnel_shl(words.next().unwrap_or(0), high.leading_zeros()),
    )
}

/// Certify a finite rounded quotient from two leading words, resolving an
/// enclosed rounding boundary by comparing the full operands to its midpoint.
///
/// With N and D in `[2^63, 2^64)`, the normalized exact components are
/// N + a and D + b with 0 ≤ a,b < 1. At scale 2^62, restoring a increases
/// the quotient by at most 1/2 and restoring b alone decreases it by less
/// than 1. Including integer division's truncation, q ± 2 encloses the
/// exact scaled quotient. Nearest-even rounding is monotone \[9-10\].
fn round_from_leading_words(exact: &BigRational) -> Option<f64> {
    let width_difference = i128::from(exact.numer().bits()) - i128::from(exact.denom().bits());
    // Leave room for the rounding kernel to add the word width in i64.
    let exponent = i64::from(i32::try_from(width_difference).ok()?) - 62;
    let numerator = u128::from(leading_word(exact.numer())?);
    let denominator = u128::from(leading_word(exact.denom())?);
    // The ratio is in (1/2, 2), so 2^61 ≤ q < 2^63 and both endpoints fit.
    let q = u64::try_from((numerator << 62).checked_div(denominator)?).ok()?;
    let lower = round_binary_magnitude(&[q - 2], exponent)?;
    let upper = round_binary_magnitude(&[q + 2], exponent)?;
    let magnitude = if lower.to_bits() == upper.to_bits() {
        lower
    } else if upper.to_bits() == lower.to_bits() + 1 {
        round_at_midpoint(exact, lower, upper)
    } else {
        return None;
    };
    Some(if exact.numer().sign() == exact.denom().sign() {
        magnitude
    } else {
        -magnitude
    })
}

/// Choose between adjacent nonnegative values without dividing large integers.
/// For lower = m × 2^e, the midpoint is (2m + 1) × 2^(e-1), including when
/// lower is zero, subnormal or the last number before a binade boundary.
fn round_at_midpoint(exact: &BigRational, lower: f64, upper: f64) -> f64 {
    let (m, e) = decompose_magnitude(lower);
    let numerator = exact.numer().magnitude();
    let product = exact.denom().magnitude() * (2 * m + 1);
    let shift = e - 1;
    let ordering = if shift < 0 {
        (numerator << shift.unsigned_abs()).cmp(&product)
    } else {
        numerator.cmp(&(product << shift.cast_unsigned()))
    };
    match ordering {
        Ordering::Less => lower,
        Ordering::Equal if lower.to_bits().is_multiple_of(2) => lower,
        Ordering::Equal | Ordering::Greater => upper,
    }
}

/// Round a quotient with a validated nonzero denominator using num-rational.
fn round_general_rational(exact: &BigRational, index: Option<usize>) -> Result<f64, LaError> {
    exact
        .to_f64()
        .filter(|value| value.is_finite())
        .ok_or_else(|| {
            cold_path();
            LaError::unrepresentable(index, UnrepresentableReason::NotFinite)
        })
}

impl ExactF64Conversion for BigRational {
    type Output = f64;

    #[inline]
    fn try_to_f64(&self) -> Result<Self::Output, LaError> {
        rational_to_exact_f64(self, None)
    }

    #[inline]
    fn to_rounded_f64(&self) -> Result<Self::Output, LaError> {
        rational_to_rounded_f64(self, None)
    }
}

/// Convert in index order so the first failing component keeps its location.
#[inline]
fn convert_vector<const D: usize>(
    values: &[BigRational; D],
    convert: impl Fn(&BigRational, Option<usize>) -> Result<f64, LaError>,
) -> Result<Vector<D>, LaError> {
    let mut result = [0.0; D];
    for (index, value) in values.iter().enumerate() {
        result[index] = convert(value, Some(index))?;
    }
    Vector::try_new(result)
}

impl<const D: usize> ExactF64Conversion for [BigRational; D] {
    type Output = Vector<D>;

    #[inline]
    fn try_to_f64(&self) -> Result<Self::Output, LaError> {
        convert_vector(self, rational_to_exact_f64)
    }

    #[inline]
    fn to_rounded_f64(&self) -> Result<Self::Output, LaError> {
        convert_vector(self, rational_to_rounded_f64)
    }
}

impl<const D: usize> ExactF64Conversion for RationalVector<D> {
    type Output = Vector<D>;

    #[inline]
    fn try_to_f64(&self) -> Result<Self::Output, LaError> {
        // Canonical storage already proves reduction and a positive denominator.
        convert_vector(self.as_array(), reduced_rational_to_exact_f64)
    }

    #[inline]
    fn to_rounded_f64(&self) -> Result<Self::Output, LaError> {
        self.as_array().to_rounded_f64()
    }
}

/// Extract the low 64 bits of `|value| >> shift` without allocating.
///
/// Discards the sign and bits outside this window; callers must establish that
/// the shifted magnitude fits when they need the whole value. Returns `None`
/// when the starting word is absent or its index does not fit in `usize`.
pub(crate) fn shifted_magnitude_to_u64(value: &BigInt, shift: u64) -> Option<u64> {
    let word_bits = u64::from(u64::BITS);
    let word_index = usize::try_from(shift / word_bits).ok()?;
    let bit_shift = u32::try_from(shift % word_bits).ok()?;
    let mut digits = value.iter_u64_digits().skip(word_index);
    let low = digits.next()?;
    let high = digits.next().unwrap_or(0);
    Some(high.funnel_shr(low, bit_shift))
}

/// Right-shift a magnitude and round the retained significand to nearest-even.
///
/// Callers retain at most 53 bits, so even a carry fits in `u64`.
/// The guard bit rounds upward exactly when lower discarded bits are nonzero
/// or the retained integer is odd. This is the IEEE 754 tie rule from
/// `REFERENCES.md` \[9-10\], applied before binary64 exponent assembly.
fn rounded_significand(value: &BigInt, shift: u64) -> u64 {
    if shift > value.bits() {
        return 0;
    }
    let retained = shifted_magnitude_to_u64(value, shift).unwrap_or(0);
    if shift == 0 {
        return retained;
    }

    let guard_bit = shift - 1;
    // Inspect the magnitude for either sign. A set bit below the guard
    // distinguishes a value above halfway from an exact tie.
    let magnitude = value.magnitude();
    let increment = magnitude.bit(guard_bit)
        && (retained & 1 != 0
            || magnitude
                .trailing_zeros()
                .is_some_and(|bit| bit < guard_bit));
    retained + u64::from(increment)
}

/// Round a `BigInt × 2^exp` pair directly to finite binary64.
///
/// The implementation reads only the magnitude bits needed for the binary64
/// significand and rounding decision. It therefore avoids constructing a
/// potentially enormous [`BigRational`] denominator for very negative
/// exponents.
pub(super) fn dyadic_to_rounded_f64(
    value: &BigInt,
    exp: i128,
    index: Option<usize>,
) -> Result<f64, LaError> {
    let sign = match value.sign() {
        Sign::NoSign => return Ok(0.0),
        Sign::Minus => 1_u64 << 63,
        Sign::Plus => 0,
    };
    let bit_len = i128::from(value.bits());
    let mut top_bit_exp = exp + bit_len - 1;
    if top_bit_exp > F64_MAX_BINARY_EXPONENT {
        cold_path();
        return Err(LaError::unrepresentable(
            index,
            UnrepresentableReason::NotFinite,
        ));
    }

    // Round once at the target spacing, even when a carry changes the exponent.
    let subnormal = top_bit_exp < F64_MIN_NORMAL_EXPONENT;
    let shift = if subnormal {
        exp - F64_MIN_BINARY_EXPONENT
    } else {
        F64_SIGNIFICAND_BITS - bit_len
    };
    let mut significand = if shift >= 0 {
        let Some(magnitude) = shifted_magnitude_to_u64(value, 0) else {
            cold_path();
            unreachable!("nonzero integer must expose magnitude digits");
        };
        let shift =
            u32::try_from(shift).unwrap_or_else(|_| unreachable!("left shift is at most 52 bits"));
        magnitude
            .checked_shl(shift)
            .unwrap_or_else(|| unreachable!("binary64 significand must fit u64"))
    } else {
        let shift =
            u64::try_from(-shift).unwrap_or_else(|_| unreachable!("right shift must fit u64"));
        rounded_significand(value, shift)
    };

    if subnormal {
        // A carry into bit 52 encodes the smallest normal directly.
        return Ok(f64::from_bits(sign | significand));
    }
    if significand == 1_u64 << F64_SIGNIFICAND_BITS {
        significand >>= 1;
        top_bit_exp += 1;
        if top_bit_exp > F64_MAX_BINARY_EXPONENT {
            cold_path();
            return Err(LaError::unrepresentable(
                index,
                UnrepresentableReason::NotFinite,
            ));
        }
    }

    let biased_exp = u64::try_from(top_bit_exp + F64_EXPONENT_BIAS)
        .unwrap_or_else(|_| unreachable!("normal exponent must be positive"));
    Ok(f64::from_bits(
        sign | (biased_exp << F64_FRACTION_BITS) | (significand & F64_FRACTION_MASK),
    ))
}

/// Borrowed core for exact integer-and-exponent conversion.
///
/// The normalized significand is read directly from the [`BigInt`] digits, so
/// successful strict conversion does not clone an already-computed exact
/// result. Only an inexact value in the highest binade needs a carry check
/// to distinguish finite rounding from overflow.
/// After stripping trailing zeros, an odd magnitude with bit length `b` is
/// representable exactly when `b ≤ 53`, `exp ≥ -1074`, and
/// `exp + b - 1 ≤ 1023`; see `REFERENCES.md` \[9-10\].
#[inline]
pub(super) fn dyadic_to_exact_f64(
    value: &BigInt,
    exp: i128,
    index: Option<usize>,
) -> Result<f64, LaError> {
    let Some(trailing_zeros) = value.trailing_zeros() else {
        return Ok(0.0);
    };

    let is_negative = value.sign() == Sign::Minus;
    let exp = exp + i128::from(trailing_zeros);
    let magnitude_bits = value.bits();
    let bit_len = i128::from(magnitude_bits) - i128::from(trailing_zeros);
    let top_bit_exp = exp + bit_len - 1;
    if top_bit_exp > F64_MAX_BINARY_EXPONENT {
        cold_path();
        return Err(LaError::unrepresentable(
            index,
            UnrepresentableReason::NotFinite,
        ));
    }
    if exp < F64_MIN_BINARY_EXPONENT || bit_len > F64_SIGNIFICAND_BITS {
        cold_path();
        if top_bit_exp == F64_MAX_BINARY_EXPONENT {
            // In this binade an inexact value necessarily has more than
            // 53 significant bits. Round the original magnitude, including
            // any trailing zeros, and check for a carry into 2^1024.
            let shift = magnitude_bits - u64::from(f64::MANTISSA_DIGITS);
            if rounded_significand(value, shift) == 1_u64 << F64_SIGNIFICAND_BITS {
                return Err(LaError::unrepresentable(
                    index,
                    UnrepresentableReason::NotFinite,
                ));
            }
        }
        return Err(LaError::unrepresentable(
            index,
            UnrepresentableReason::RequiresRounding,
        ));
    }

    let Some(mantissa) = shifted_magnitude_to_u64(value, trailing_zeros) else {
        cold_path();
        return Err(LaError::unrepresentable(
            index,
            UnrepresentableReason::NotFinite,
        ));
    };
    let sign = if is_negative { 1u64 << 63 } else { 0 };

    if top_bit_exp < F64_MIN_NORMAL_EXPONENT {
        let Ok(shift) = u32::try_from(exp - F64_MIN_BINARY_EXPONENT) else {
            cold_path();
            return Err(LaError::unrepresentable(
                index,
                UnrepresentableReason::RequiresRounding,
            ));
        };
        Ok(f64::from_bits(sign | (mantissa << shift)))
    } else {
        let Ok(biased_exp) = u64::try_from(top_bit_exp + F64_EXPONENT_BIAS) else {
            cold_path();
            return Err(LaError::unrepresentable(
                index,
                UnrepresentableReason::NotFinite,
            ));
        };
        let Ok(shift) = u32::try_from(F64_FRACTION_BITS - (bit_len - 1)) else {
            cold_path();
            return Err(LaError::unrepresentable(
                index,
                UnrepresentableReason::RequiresRounding,
            ));
        };
        let significand = mantissa << shift;
        Ok(f64::from_bits(
            sign | (biased_exp << F64_FRACTION_BITS) | (significand & F64_FRACTION_MASK),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::test_support::assert_unrepresentable;
    use proptest::prelude::*;

    #[test]
    fn integer_scale_cancels_only_shared_powers_of_two() {
        for exp in [i32::MIN, -i32::MAX, -1, 0, i32::MAX] {
            assert_eq!(dyadic_to_rational(BigInt::ZERO, exp), BigRational::ZERO);
        }
        for (exp, numerator, denominator) in [(-132, -3, 4), (-130, -3, 1), (-129, -6, 1)] {
            let value = BigInt::from(-3) << 130_u32;
            let reduced = dyadic_to_rational(value, exp);
            assert_eq!(reduced.numer(), &BigInt::from(numerator));
            assert_eq!(reduced.denom(), &BigInt::from(denominator));
        }
    }

    #[test]
    fn magnitude_windows_include_the_high_word_and_ignore_sign() {
        let value = (BigInt::from(0xfedc_ba98_7654_3210_u64) << 64_u32)
            + BigInt::from(0x0123_4567_89ab_cdef_u64);
        let negative = -&value;
        for shift in [0_u64, 1, 32, 63, 64, 65, 127] {
            let expected = (&value >> shift) & BigInt::from(u64::MAX);
            for signed in [&value, &negative] {
                assert_eq!(shifted_magnitude_to_u64(signed, shift), expected.to_u64());
            }
        }
        assert_eq!(shifted_magnitude_to_u64(&value, 128), None);
    }

    #[test]
    fn magnitude_rounds_ties_to_even_across_word_boundaries() {
        for shift in [1_u64, 63, 64, 65, 127, 128, 129] {
            let half = BigInt::ONE << (shift - 1);
            let even_tie = (BigInt::from(2) << shift) + &half;
            let odd_tie = (BigInt::from(3) << shift) + half;
            for (value, expected) in [
                (&even_tie - 1_u8, 2),
                (&even_tie + 1_u8, 3),
                (even_tie, 2),
                (odd_tie, 4),
            ] {
                assert_eq!(rounded_significand(&value, shift), expected);
                assert_eq!(rounded_significand(&-value, shift), expected);
            }
        }
    }

    #[test]
    fn rounding_carries_across_the_normal_boundary_for_both_signs() {
        // In units of 2^-1076, the smallest normal is 2^54 and the largest
        // subnormal is four units below it. The midpoint ties to the normal.
        let normal = 1_u64 << 54;
        for (units, expected) in [
            (normal - 3, f64::MIN_POSITIVE.next_down()),
            (normal - 2, f64::MIN_POSITIVE),
            (normal - 1, f64::MIN_POSITIVE),
        ] {
            let value = BigInt::from(units);
            let negative = -&value;
            for (signed, result) in [(&value, expected), (&negative, -expected)] {
                assert_eq!(
                    dyadic_to_rounded_f64(signed, -1076, None).map(f64::to_bits),
                    Ok(result.to_bits())
                );
            }
        }
    }

    #[test]
    fn integer_conversion_classifies_extreme_exponents() {
        for value in [BigInt::ONE, -BigInt::ONE] {
            assert_unrepresentable(
                &dyadic_to_exact_f64(&value, i128::from(i32::MIN), None),
                None,
                UnrepresentableReason::RequiresRounding,
            );
            for result in [
                dyadic_to_exact_f64(&value, i128::from(i32::MAX), None),
                dyadic_to_rounded_f64(&value, i128::from(i32::MAX), None),
            ] {
                assert_unrepresentable(&result, None, UnrepresentableReason::NotFinite);
            }
        }
    }

    #[test]
    fn wide_low_exponent_value_reports_non_finite_rounded_result() {
        // (2^2099 - 1) × 2^-1075 lies just below 2^1024 and rounds to +∞.
        let value = (BigInt::from(1_u8) << 2099_u32) - BigInt::from(1_u8);
        let result = dyadic_to_exact_f64(&value, -1075, None);

        assert!(!result.as_ref().unwrap_err().requires_rounding());
        assert_unrepresentable(&result, None, UnrepresentableReason::NotFinite);
    }

    #[test]
    fn dyadic_rounding_preserves_signed_zero_at_min_exponent() {
        let positive =
            dyadic_to_rounded_f64(&BigInt::from(1_u8), i128::from(i32::MIN), None).unwrap();
        let negative =
            dyadic_to_rounded_f64(&BigInt::from(-1_i8), i128::from(i32::MIN), None).unwrap();

        assert_eq!(positive.to_bits(), 0.0_f64.to_bits());
        assert_eq!(negative.to_bits(), (-0.0_f64).to_bits());
    }

    proptest! {
        #[test]
        fn small_quotients_match_exact_and_rounded_oracles(
            numerator in any::<i32>(),
            denominator in any::<core::num::NonZeroI32>(),
        ) {
            let raw = BigRational::new_raw(numerator.into(), denominator.get().into());
            let reduced = raw.reduced();
            prop_assert_eq!(raw.try_to_f64(), reduced_rational_to_exact_f64(&reduced, None));
            let rounded = round_general_rational(&reduced, None).unwrap();
            prop_assert_eq!(raw.to_rounded_f64().unwrap().to_bits(), rounded.to_bits());
            let canonical = RationalVector::try_new([raw]).unwrap();
            let actual = canonical.to_rounded_f64().unwrap().as_array()[0];
            prop_assert_eq!(actual.to_bits(), rounded.to_bits());
            let strict = canonical.try_to_f64();
            if BigRational::from_float(rounded).unwrap() == reduced {
                prop_assert_eq!(strict.unwrap().as_array()[0].to_bits(), rounded.to_bits());
            } else {
                assert_unrepresentable(&strict, Some(0), UnrepresentableReason::RequiresRounding);
            }
        }

        #[test]
        fn wide_rounding_matches_full_division(
            n in any::<i128>(), d in any::<i128>(),
            n_shift in 0_u32..=1400, d_shift in 0_u32..=1400,
            n_tail in any::<u64>(), d_tail in any::<u64>(),
        ) {
            // The denominator is odd, including when the shifts differ greatly.
            let numerator = (BigInt::from(n | 1) << (n_shift + 1)) + (n_tail | 1);
            let denominator = (BigInt::from(d | 1) << (d_shift + 1)) + (d_tail | 1);
            let value = BigRational::new_raw(numerator, denominator);
            prop_assert_eq!(value.try_to_f64(), reduced_rational_to_exact_f64(&value.reduced(), None));
            let expected = round_general_rational(&value, None);
            prop_assert_eq!(value.to_rounded_f64().map(f64::to_bits), expected.map(f64::to_bits));
        }

        #[test]
        fn dyadic_rounding_matches_rational_oracle(
            value in any::<i128>(),
            exp in -1200_i32..=1200_i32,
        ) {
            let value = BigInt::from(value);
            let direct = dyadic_to_rounded_f64(&value, i128::from(exp), None);
            let exact = dyadic_to_rational(value, exp);
            // Always compare against num-rational, even when the public adapter
            // would select the same dyadic kernel as the implementation.
            let oracle = round_general_rational(&exact, None);

            prop_assert_eq!(direct.map(f64::to_bits), oracle.map(f64::to_bits));
        }
    }

    // -----------------------------------------------------------------------
    // dyadic_to_rational tests
    // -----------------------------------------------------------------------

    #[test]
    fn dyadic_to_rational_zero() {
        let r = dyadic_to_rational(BigInt::from(0), -50);
        assert_eq!(r, BigRational::from_integer(BigInt::from(0)));
    }

    #[test]
    fn dyadic_to_rational_positive_exp() {
        // 3 × 2^2 = 12
        let r = dyadic_to_rational(BigInt::from(3), 2);
        assert_eq!(r, BigRational::from_integer(BigInt::from(12)));
    }

    #[test]
    fn dyadic_to_rational_negative_exp_reduced() {
        // 6 × 2^(-2) = 6/4 → reduced to 3/2 (strip one shared factor of 2)
        let r = dyadic_to_rational(BigInt::from(6), -2);
        assert_eq!(*r.numer(), BigInt::from(3));
        assert_eq!(*r.denom(), BigInt::from(2));
    }

    #[test]
    fn dyadic_to_rational_negative_exp_reduces_to_integer() {
        // 8 × 2^(-3) = 1 after stripping every denominator factor.
        let r = dyadic_to_rational(BigInt::from(8), -3);
        assert_eq!(r, BigRational::from_integer(BigInt::from(1)));
    }

    #[test]
    fn dyadic_to_rational_negative_exp_already_odd() {
        // 3 × 2^(-2) = 3/4 (already in lowest terms since 3 is odd)
        let r = dyadic_to_rational(BigInt::from(3), -2);
        assert_eq!(*r.numer(), BigInt::from(3));
        assert_eq!(*r.denom(), BigInt::from(4));
    }

    #[test]
    fn dyadic_to_rational_negative_value() {
        // -5 × 2^1 = -10
        let r = dyadic_to_rational(BigInt::from(-5), 1);
        assert_eq!(r, BigRational::from_integer(BigInt::from(-10)));
    }

    #[test]
    fn dyadic_to_rational_negative_value_with_denominator() {
        // -3 × 2^(-2) = -3/4
        let r = dyadic_to_rational(BigInt::from(-3), -2);
        assert_eq!(*r.numer(), BigInt::from(-3));
        assert_eq!(*r.denom(), BigInt::from(4));
    }
}
