#![forbid(unsafe_code)]

//! Canonical fraction operations and verified word ratios shared by the exact kernels.

use super::gcd::integer_gcd;
use crate::exact::shifted_magnitude_to_u64;
use crate::{LaError, NonFiniteLocation, NonFiniteOrigin};
use num_bigint::{BigInt, Sign};
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, ToPrimitive, Zero};
use std::borrow::Cow;

/// Stream a magnitude times a word, including the final carry and any
/// required zero padding. Callers provide space for at least one extra word.
fn scaled_digits(value: &BigInt, by: u64, len: usize) -> impl Iterator<Item = u64> {
    let mut carry = 0;
    value
        .iter_u64_digits()
        .chain(std::iter::repeat(0))
        .take(len)
        .map(move |word| {
            let (digit, next) = word.carrying_mul(by, carry);
            carry = next;
            digit
        })
}

pub(super) fn scaled_width(value: &BigInt, by: u64) -> u64 {
    if by.is_power_of_two() {
        return value.bits() + u64::from(by.trailing_zeros());
    }
    let len = value.iter_u64_digits().len() + 1;
    let mut bits = 0;
    for (i, digit) in scaled_digits(value, by, len).enumerate() {
        if digit != 0 {
            bits = (i as u64 + 1) * 64 - u64::from(digit.leading_zeros());
        }
    }
    bits
}

/// Express |a/b| for nonzero integers of similar width as positive words.
/// A missed candidate leaves the caller on its arbitrary-precision path.
pub(super) fn word_ratio(a: &BigInt, b: &BigInt) -> Option<(u64, u64)> {
    ratio_with_windows(a, b, false)
}

pub(super) fn ratio_with_windows(a: &BigInt, b: &BigInt, try_short: bool) -> Option<(u64, u64)> {
    let shift = a.bits().max(b.bits()).saturating_sub(128);
    if shift == 0 {
        let lhs = a.magnitude().to_u128()?;
        let rhs = b.magnitude().to_u128()?;
        let common = lhs.gcd(&rhs);
        return Some((
            u64::try_from(lhs / common).ok()?,
            u64::try_from(rhs / common).ok()?,
        ));
    }

    // Use the same binary scale for both leading windows. Each Euclidean
    // remainder is the magnitude of a difference of two scaled windows.
    let leading = |n: &BigInt| shifted_magnitude_to_u64(n, shift + 64);
    let head = |n: &BigInt| {
        let high = leading(n).unwrap_or(0);
        let low = shifted_magnitude_to_u64(n, shift)?;
        Some((u128::from(high) << 64) | u128::from(low))
    };
    let len = a.iter_u64_digits().len().max(b.iter_u64_digits().len()) + 1;
    let verify = |&(p, q): &(u64, u64)| scaled_digits(a, q, len).eq(scaled_digits(b, p, len));
    // Small ratios usually need just the high word. Try both words
    // when the shorter windows cannot establish the exact equality.
    if try_short && let Some(pair) = window_ratio(leading(a)?, leading(b)?).filter(verify) {
        return Some(pair);
    }
    window_ratio(head(a)?, head(b)?).filter(verify)
}

fn window_ratio<T: num_traits::PrimInt + From<u64>>(mut x: T, mut y: T) -> Option<(u64, u64)> {
    let (mut previous, mut current) = ((1_u64, 0_u64), (0_u64, 1_u64));
    // Once the remainder is smaller than the possible discarded tails,
    // the two full products might be equal. Check all digits before use.
    while y >= <T as From<u64>>::from(current.0.max(current.1)) {
        let quotient = (x / y).to_u64()?;
        (x, y) = (y, x % y);
        let next = (
            previous.0.checked_add(quotient.checked_mul(current.0)?)?,
            previous.1.checked_add(quotient.checked_mul(current.1)?)?,
        );
        (previous, current) = (current, next);
    }
    Some((current.1, current.0))
}

/// Normalize a quotient with a nonzero, possibly negative denominator.
pub(crate) fn reduced_fraction(mut numerator: BigInt, mut denominator: BigInt) -> BigRational {
    if numerator.is_zero() {
        return BigRational::ZERO;
    }
    if denominator.sign() == Sign::Minus {
        numerator = -numerator;
        denominator = -denominator;
    }
    if numerator.magnitude() == denominator.magnitude() {
        return if numerator.sign() == Sign::Minus {
            -BigRational::ONE
        } else {
            BigRational::ONE
        };
    }
    // When both magnitudes fit in a word, keep the GCD and both exact
    // divisions in that word. The numerator can still have either sign.
    if let (Some(n), Some(d)) = (numerator.magnitude().to_u64(), denominator.to_u64()) {
        let common = n.gcd(&d);
        if common == 1 {
            return BigRational::new_raw(numerator, denominator);
        }
        return BigRational::new_raw(
            BigInt::from_biguint(numerator.sign(), (n / common).into()),
            (d / common).into(),
        );
    }
    let common = integer_gcd(&numerator, &denominator);
    if common.is_one() {
        BigRational::new_raw(numerator, denominator)
    } else {
        BigRational::new_raw(numerator / &common, denominator / common)
    }
}

/// Cancel a numerator against the opposite denominator before multiplication.
fn cancel_pair<'a>(n: &'a BigInt, d: &'a BigInt) -> (Cow<'a, BigInt>, Cow<'a, BigInt>) {
    let common = integer_gcd(n, d);
    if common.is_one() {
        (Cow::Borrowed(n), Cow::Borrowed(d))
    } else {
        (Cow::Owned(n / &common), Cow::Owned(d / common))
    }
}

/// Multiply canonical fractions. Only opposite pairs can share factors,
/// so their cancellation leaves the two products in lowest terms.
pub(crate) fn multiply_reduced(left: &BigRational, right: &BigRational) -> BigRational {
    if left.is_integer() && right.is_integer() {
        return BigRational::from_integer(left.numer() * right.numer());
    }
    let (a, d) = cancel_pair(left.numer(), right.denom());
    let (c, b) = cancel_pair(right.numer(), left.denom());
    BigRational::new_raw(a.as_ref() * c.as_ref(), b.as_ref() * d.as_ref())
}

/// Add two reduced fractions with positive denominators.
pub(crate) fn add_reduced(sum: BigRational, product: BigRational) -> BigRational {
    if sum.is_zero() {
        return product;
    }
    let (a, b) = sum.into_raw();
    let (c, d) = product.into_raw();
    if b == d {
        return reduced_fraction(a + c, b);
    }
    // With coprime denominators, a*d + c*b is coprime to both.
    let common = integer_gcd(&b, &d);
    if common.is_one() {
        return BigRational::new_raw(a * &d + c * &b, b * d);
    }
    // The same argument applies to b/common and d/common. Only divisors
    // of the shared factor can still cancel against the numerator.
    let b_reduced = b / &common;
    let d_reduced = &d / &common;
    let numerator = a * d_reduced + c * &b_reduced;
    let cancel = integer_gcd(&numerator, &common);
    if cancel.is_one() {
        BigRational::new_raw(numerator, b_reduced * d)
    } else {
        BigRational::new_raw(numerator / &cancel, b_reduced * (d / cancel))
    }
}

/// Parse a possibly raw quotient into a reduced value with positive denominator.
/// Establish a nonzero denominator before reduction.
#[inline]
pub(crate) fn try_canonicalize_rational(
    value: BigRational,
    location: NonFiniteLocation,
) -> Result<BigRational, LaError> {
    if value.denom().is_zero() {
        return Err(LaError::NonFinite {
            location,
            origin: NonFiniteOrigin::Input,
        });
    }
    // A unit numerator or denominator proves coprimality. A negative
    // denominator still needs sign normalization, including for ±1/n.
    if value.denom().is_one()
        || (value.denom().sign() == Sign::Plus && value.numer().magnitude().is_one())
    {
        return Ok(value);
    }
    let (numerator, denominator) = value.into_raw();
    Ok(reduced_fraction(numerator, denominator))
}

/// Accumulate positive factors in a word while their LCM fits.
pub(super) fn word_lcm(scale: u64, factor: u64) -> Option<u64> {
    if scale == 1 {
        return Some(factor);
    }
    if scale.is_multiple_of(factor) {
        return Some(scale);
    }
    scale.checked_mul(factor / scale.gcd(&factor))
}

#[cfg(test)]
pub(super) fn ratio(numerator: i64, denominator: i64) -> BigRational {
    BigRational::new(BigInt::from(numerator), BigInt::from(denominator))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reduction_preserves_sign_and_canonical_form_across_the_word_limit() {
        let limit = BigInt::from(u64::MAX);
        for (n, d) in [
            (limit.clone(), BigInt::from(15)),
            (&limit - 1_u8, limit.clone()),
            (&limit + 1_u8, BigInt::from(6)),
        ] {
            for (a, b) in [(n.clone(), -&d), (-&n, -&d), (d, n)] {
                let expected = BigRational::new(a.clone(), b.clone()).into_raw();
                assert_eq!(reduced_fraction(a, b).into_raw(), expected);
            }
        }
    }

    #[test]
    fn dot_scale_checks_the_entire_product_including_the_carry() {
        // Exact one-word denominators must run Euclid to completion.
        assert_eq!(word_ratio(&5.into(), &9.into()), Some((5, 9)));
        let common = (BigInt::ONE << 384_u32) - 1_u8;
        let lhs = &common * 5_u8;
        let rhs = &common * 9_u8;
        assert_eq!(word_ratio(&lhs, &(-&rhs)), Some((5, 9)));
        assert_eq!(word_ratio(&lhs, &(&rhs + 1_u8)), None);
        assert_eq!(scaled_width(&common, 9), rhs.bits());
    }

    #[test]
    fn short_windows_require_full_equality_and_retry_wider_ratios() {
        let common = (BigInt::ONE << 384_u32) + 1_u8;
        let a = &common * 5_u8;
        let b = &common * 9_u8;
        assert_eq!(ratio_with_windows(&a, &b, true), Some((5, 9)));
        assert_eq!(ratio_with_windows(&a, &(&b + 1_u8), true), None);

        // The high words agree too closely to recover these multipliers.
        let p = (1_u64 << 50) + 1;
        let q = p + 2;
        assert_ne!(window_ratio(p << 13, q << 13), Some((p, q)));
        assert_eq!(
            ratio_with_windows(&(&common * p), &(&common * q), true),
            Some((p, q))
        );
    }
}
