#![forbid(unsafe_code)]

//! Shared binary64 rounding primitives for certified arithmetic.
//!
//! The interval and reduction certificates share these primitives. They use
//! IEEE 754 binary64 \[[9](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#ref-9)\]
//! with round-to-nearest, ties-to-even, and gradual underflow.

use core::cmp::Ordering;

/// Compare an exact result to its rounded value given their finite residual.
/// Both signs of zero represent equality.
#[inline]
pub(crate) const fn residual_ordering(residual: f64) -> Ordering {
    if residual < 0.0 {
        Ordering::Less
    } else if residual > 0.0 {
        Ordering::Greater
    } else {
        Ordering::Equal
    }
}

/// Return the exact error in a rounded binary64 sum.
///
/// This uses [Dekker's](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#ref-21) magnitude-ordered `FastTwoSum`
/// \[[17](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#ref-17)\].
/// With binary64 round-to-nearest, ties-to-even, and gradual underflow,
/// `rounded + error` in exact arithmetic equals the real sum. Callers supply
/// finite operands and their finite rounded sum. Magnitude ordering prevents
/// intermediate overflow under this precondition (Theorem 5.1).
/// See the [scalar rounding argument](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#scalar-arithmetic-and-finite-bounds).
#[inline]
pub(crate) const fn two_sum_error(left: f64, right: f64, rounded: f64) -> f64 {
    let (large, small) = if left.abs() >= right.abs() {
        (left, right)
    } else {
        (right, left)
    };
    let virtual_small = rounded - large;
    small - virtual_small
}

/// Decompose a finite binary64 magnitude as `significand × 2^exponent`.
/// Zero uses the subnormal grid with a zero significand.
///
/// The implicit leading bit is set only for normal numbers. See the binary64
/// encoding in \[[9](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#ref-9)\], §3.4, and the parameters in §3.6, Table 3.5.
#[inline]
pub(crate) const fn decompose_magnitude(value: f64) -> (u128, i64) {
    let magnitude_bits = value.to_bits() & 0x7fff_ffff_ffff_ffff;
    let biased_exponent = ((magnitude_bits >> 52) & 0x7ff).cast_signed();
    let fraction = magnitude_bits & 0x000f_ffff_ffff_ffff;

    if biased_exponent == 0 {
        (fraction as u128, -1074)
    } else {
        (
            (fraction | (1_u64 << 52)) as u128,
            biased_exponent - 1023 - 52,
        )
    }
}

/// Add one word and propagate its carry within the caller's proven sum capacity.
pub(crate) const fn add_word(words: &mut [u64], mut index: usize, mut word: u64) {
    while word != 0 {
        let (sum, carry) = words[index].overflowing_add(word);
        words[index] = sum;
        word = carry as u64;
        index += 1;
    }
}

/// Round an exact nonnegative integer times `2^exponent` to binary64.
/// Words are little-endian, with optional high zero padding. Callers supply
/// a diagonal product, a fixed-size sum of products or a rational quotient bound.
/// Return `None` only when rounding would overflow.
#[expect(
    clippy::cast_possible_wrap,
    clippy::cast_possible_truncation,
    reason = "the bit positions fit usize and i64 and at most 53 bits are retained"
)]
pub(crate) const fn round_binary_magnitude(words: &[u64], exponent: i64) -> Option<f64> {
    const FRACTION_BITS: u32 = 52;
    const EXPONENT_BIAS: i64 = 1023;
    const MIN_NORMAL_EXPONENT: i64 = -1022;
    const MIN_SUBNORMAL_EXPONENT: i64 = -1074;
    let mut used = words.len();
    while used > 0 && words[used - 1] == 0 {
        used -= 1;
    }
    if used == 0 {
        return Some(0.0);
    }
    let width = (used - 1) * 64 + words[used - 1].bit_width() as usize;
    let top = exponent + width as i64 - 1;
    if top > EXPONENT_BIAS {
        return None;
    }
    if top < MIN_SUBNORMAL_EXPONENT - 1 {
        return Some(0.0);
    }

    let grid = if top < MIN_NORMAL_EXPONENT {
        MIN_SUBNORMAL_EXPONENT
    } else {
        top - FRACTION_BITS as i64
    };
    let shift = grid - exponent;
    let significand = if shift <= 0 {
        // The whole integer fits in the destination significand.
        words[0] << -shift
    } else {
        // Two adjacent words cover the guard bit and all retained bits.
        let guard = (shift - 1).cast_unsigned() as usize;
        let word = guard / 64;
        let bit = (guard % 64) as u32;
        let low = words[word];
        let high = if word + 1 < used { words[word + 1] } else { 0 };
        // Include the guard in the window so even bit 63 needs no shift by 64.
        let window = high.funnel_shr(low, bit);
        let kept = window >> 1;
        // A guard bit with a nonzero tail rounds up. At a midpoint,
        // round up only if the retained significand is odd.
        if window & 1 == 0 {
            kept
        } else {
            let mut up = kept & 1 != 0 || low & ((1_u64 << bit) - 1) != 0;
            let mut i = 0;
            while !up && i < word {
                up = words[i] != 0;
                i += 1;
            }
            if up { kept + 1 } else { kept }
        }
    };

    // Include the hidden bit by addition. A rounding carry then moves
    // naturally to the next binade, including at both range limits.
    let base = (grid - MIN_SUBNORMAL_EXPONENT).cast_unsigned() << FRACTION_BITS;
    let value = f64::from_bits(base + significand);
    if value.is_finite() { Some(value) } else { None }
}

/// Compare two positive values represented as `significand × 2^exponent`.
///
/// This integer comparison uses the binary64 decomposition above. Alignment
/// is needed only when both highest set bits have the same exponent, so the
/// aligned significands still fit in `u128`.
#[inline]
const fn compare_binary_magnitudes(
    left_significand: u128,
    left_exponent: i64,
    right_significand: u128,
    right_exponent: i64,
) -> Ordering {
    let left_top = left_exponent + (left_significand.bit_width() - 1) as i64;
    let right_top = right_exponent + (right_significand.bit_width() - 1) as i64;
    if left_top < right_top {
        return Ordering::Less;
    }
    if left_top > right_top {
        return Ordering::Greater;
    }

    // Equal top bits bound either shift by the difference in widths (at most 127).
    let common_exponent = if left_exponent < right_exponent {
        left_exponent
    } else {
        right_exponent
    };
    let aligned_left = left_significand << (left_exponent - common_exponent).cast_unsigned();
    let aligned_right = right_significand << (right_exponent - common_exponent).cast_unsigned();
    if aligned_left < aligned_right {
        Ordering::Less
    } else if aligned_left > aligned_right {
        Ordering::Greater
    } else {
        Ordering::Equal
    }
}

/// Compare the exact-real product `left × right` with its rounded result.
///
/// Nonzero finite operands contribute at most 53 significand bits each, so the
/// exact significand product fits in `u128`. For `|rounded| ≥ 2^-968`,
/// `TwoProductFMA` \[[18](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#ref-18)\]
/// gives the exact rounding error. The crate's
/// [residual threshold argument](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#scalar-arithmetic-and-finite-bounds)
/// explains the bound and the integer comparison for smaller products,
/// including rounding to zero.
/// Callers supply nonzero finite operands and their finite rounded product.
#[inline]
pub(crate) const fn compare_product_with_rounded(left: f64, right: f64, rounded: f64) -> Ordering {
    // If rounded has leading exponent E, the exact product has at most 106
    // bits and leading exponent at least E-1 (a binade-crossing round-up).
    // Its least significant bit is therefore at least 2^(E-106). E >= -968
    // puts that bit at or above 2^-1074, so the FMA residual cannot underflow.
    // A zero residual below this threshold would NOT establish exactness.
    const MIN_EXACT_RESIDUAL_PRODUCT: f64 = f64::from_bits((1023 - 968) << 52);
    if rounded.abs() >= MIN_EXACT_RESIDUAL_PRODUCT {
        // Scaling by a normal power of two only changes the exponent in this
        // range. This also avoids an FMA dependency for exact unit products.
        const FRACTION_MASK: u64 = 0x000f_ffff_ffff_ffff;
        if left.to_bits() & FRACTION_MASK == 0 || right.to_bits() & FRACTION_MASK == 0 {
            return Ordering::Equal;
        }
        return residual_ordering(left.mul_add(right, -rounded));
    }

    compare_product_with_rounded_integer(left, right, rounded)
}

/// Keep the underflow-sensitive integer path out of each inlined normal product.
#[cold]
#[inline(never)]
const fn compare_product_with_rounded_integer(left: f64, right: f64, rounded: f64) -> Ordering {
    let negative = left.is_sign_negative() != right.is_sign_negative();
    if rounded == 0.0 {
        return if negative {
            Ordering::Less
        } else {
            Ordering::Greater
        };
    }

    let (left_significand, left_exponent) = decompose_magnitude(left);
    let (right_significand, right_exponent) = decompose_magnitude(right);
    let exact_significand = left_significand * right_significand;
    let exact_exponent = left_exponent + right_exponent;
    let (rounded_significand, rounded_exponent) = decompose_magnitude(rounded);
    let magnitude_relation = compare_binary_magnitudes(
        exact_significand,
        exact_exponent,
        rounded_significand,
        rounded_exponent,
    );

    if negative {
        magnitude_relation.reverse()
    } else {
        magnitude_relation
    }
}

/// Compare the exact quotient with a finite rounded quotient using integers.
///
/// The denominator is nonzero and all three arguments are finite. A 106-bit
/// significand product suffices to compare `|rounded| * |denominator|` with
/// `|numerator|` exactly. The crate's
/// [quotient comparison argument](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#division-and-reciprocals)
/// uses binary64 decomposition and works even when a floating residual would
/// underflow.
#[inline]
pub(crate) const fn compare_quotient_with_rounded(
    numerator: f64,
    denominator: f64,
    rounded: f64,
) -> Ordering {
    if numerator == 0.0 {
        return Ordering::Equal;
    }
    let negative = numerator.is_sign_negative() != denominator.is_sign_negative();
    if rounded == 0.0 {
        return if negative {
            Ordering::Less
        } else {
            Ordering::Greater
        };
    }
    let (n, ne) = decompose_magnitude(numerator);
    let (d, de) = decompose_magnitude(denominator);
    let (q, qe) = decompose_magnitude(rounded);
    let relation = compare_binary_magnitudes(n, ne, q * d, qe + de);
    if negative {
        relation.reverse()
    } else {
        relation
    }
}

#[cfg(test)]
mod tests {
    use super::{
        Ordering, compare_binary_magnitudes, compare_product_with_rounded,
        compare_quotient_with_rounded, residual_ordering, round_binary_magnitude,
    };

    #[test]
    fn high_zero_padding_preserves_zero_and_the_smallest_subnormal() {
        for (words, bits) in [([0, 0, 0], 0), ([1, 0, 0], 1)] {
            for len in 1..=words.len() {
                assert_eq!(
                    round_binary_magnitude(&words[..len], -1074).map(f64::to_bits),
                    Some(bits)
                );
            }
        }
    }

    #[test]
    fn guard_and_sticky_bits_straddle_word_boundaries() {
        for shift in [63_u32, 64, 65] {
            // Spacing at 1.0 is 2^-52. Put the guard just below the retained unit.
            let half = 1_u128 << (shift - 1);
            let one = 1_u128 << (52 + shift);
            for (extra, ulps) in [(half - 1, 0), (half, 0), (half + 1, 1), (3 * half, 2)] {
                let value = one + extra;
                let words = [
                    u64::try_from(value & u128::from(u64::MAX)).unwrap(),
                    u64::try_from(value >> 64).unwrap(),
                ];
                let rounded = round_binary_magnitude(&words, -52 - i64::from(shift));
                assert_eq!(rounded.map(f64::to_bits), Some(1.0_f64.to_bits() + ulps));
            }
        }
    }

    #[test]
    fn product_comparison_preserves_tiny_residuals_and_const_evaluation() {
        const LEFT: f64 = 1.0_f64.next_up();
        const RELATION: Ordering = compare_product_with_rounded(LEFT, LEFT, LEFT * LEFT);
        assert_eq!(RELATION, Ordering::Greater);
        assert_eq!(
            compare_product_with_rounded(-LEFT, LEFT, -LEFT * LEFT),
            Ordering::Less
        );

        let tiny = f64::from_bits((1023 - 1000) << 52).next_up();
        let rounded = tiny * LEFT;
        assert!(rounded.is_normal());
        // The exact residual is positive but lies below the least subnormal.
        assert_eq!(tiny.mul_add(LEFT, -rounded).to_bits() << 1, 0);
        assert_eq!(
            compare_product_with_rounded(tiny, LEFT, rounded),
            Ordering::Greater
        );
        assert_eq!(
            compare_product_with_rounded(-tiny, LEFT, -rounded),
            Ordering::Less
        );
    }

    #[test]
    fn binary_magnitude_comparison_orders_distinct_top_exponents() {
        assert_eq!(compare_binary_magnitudes(1, 1, 1, 0), Ordering::Greater);
        assert_eq!(compare_binary_magnitudes(1, 0, 1, 1), Ordering::Less);
        assert_eq!(compare_binary_magnitudes(1, 1, 2, 0), Ordering::Equal);
    }

    #[test]
    fn comparison_distinguishes_exact_zero_from_signed_underflow() {
        let tiny = f64::from_bits(1);
        for zero in [0.0, -0.0] {
            assert_eq!(residual_ordering(zero), Ordering::Equal);
            assert_eq!(
                compare_quotient_with_rounded(zero, -2.0, -zero),
                Ordering::Equal
            );
        }
        for (sign, expected) in [(1.0, Ordering::Greater), (-1.0, Ordering::Less)] {
            let rounded = sign * 0.0;
            assert_eq!(
                compare_product_with_rounded(tiny, sign * 0.5, rounded),
                expected
            );
            assert_eq!(
                compare_quotient_with_rounded(tiny, sign * 2.0, rounded),
                expected
            );
        }
    }
}
