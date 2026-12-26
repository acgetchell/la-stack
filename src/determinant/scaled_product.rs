#![forbid(unsafe_code)]

//! Allocation-free products for determinant expansions and factor diagonals.
//!
//! Binary64 decomposition and rounding follow `REFERENCES.md` \[9-10\].
//! When the direct product approaches a range limit, multiply the stored
//! diagonal entries exactly and round once. See the
//! [scaled determinant product description](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#scaled-determinant-products).

use core::hint::cold_path;

use crate::{
    ArithmeticOperation, LaError,
    rounding::{decompose_magnitude, round_binary_magnitude},
};

/// Multiply validated LU or LDLT pivots, applying the factorization's permutation sign.
#[inline]
pub(crate) const fn diagonal_determinant<const D: usize>(
    rows: &[[f64; D]; D],
    negative: bool,
) -> Result<f64, LaError> {
    match diagonal_product(rows, negative) {
        Some(det) => Ok(det),
        None => Err(LaError::non_finite_computation_step(
            ArithmeticOperation::Determinant,
            D.saturating_sub(1),
        )),
    }
}

/// Multiply a finite diagonal with an optional sign flip. A zero entry
/// forces replay, so even a preceding overflow cannot obscure an exact zero.
/// Return `None` only if the final product rounds out of range.
#[inline]
pub(super) const fn diagonal_product<const D: usize>(
    rows: &[[f64; D]; D],
    negative: bool,
) -> Option<f64> {
    if D == 0 {
        return Some(if negative { -1.0 } else { 1.0 });
    }
    // Keep permutation parity off the multiplication dependency chain.
    // Negation is exact, including for signed zero.
    let mut det = rows[0][0];
    let mut i = 1;

    if D <= 4 {
        // The first entry is an exact input. Only the D-1 actual
        // multiplications can lose range. Exit at the first such step.
        while i < D {
            let step = range_checked_product(det, rows[i][i]);
            if !step.range_preserved {
                cold_path();
                return scaled_diagonal_product(rows, negative);
            }
            det = step.product;
            i += 1;
        }
        return Some(if negative { -det } else { det });
    }

    // For longer chains include the initial magnitude in the aggregate
    // check so extreme starting scales also benefit from exact replay.
    let mut range_preserved = has_range_margin(det);
    while i < D {
        let factor = rows[i][i];
        let step = range_checked_product(det, factor);
        det = step.product;
        range_preserved &= step.range_preserved;
        i += 1;
    }
    if range_preserved {
        Some(if negative { -det } else { det })
    } else {
        cold_path();
        scaled_diagonal_product(rows, negative)
    }
}

/// Round the exact signed product of the diagonal entries once.
#[cold]
const fn scaled_diagonal_product<const D: usize>(
    rows: &[[f64; D]; D],
    negative: bool,
) -> Option<f64> {
    let mut product = ScaledProduct::<D>::new(negative);
    let mut i = 0;
    while i < D {
        product.multiply(rows[i][i]);
        i += 1;
    }

    product.finish()
}

const SIGN_MASK: u64 = 1_u64 << 63;
const FRACTION_BITS: u32 = 52;
const EXPONENT_MASK: u64 = 0x7ff;

/// One direct product step with its range proof attached.
#[derive(Clone, Copy, Debug, PartialEq)]
struct RangeCheckedProduct {
    product: f64,
    range_preserved: bool,
}

/// Multiply one direct product step and attach its range proof.
#[inline]
const fn range_checked_product(accumulator: f64, factor: f64) -> RangeCheckedProduct {
    let product = accumulator * factor;
    RangeCheckedProduct {
        product,
        range_preserved: has_range_margin(product),
    }
}

/// Exclude the lowest and highest normal binades too. A rounded prefix
/// can hide an exact overflow behind a finite product, or move an exact
/// subnormal into the normal range. The remaining binades have at least
/// a factor of two of headroom at either end, far beyond the cumulative
/// rounding error for any addressable square matrix.
#[inline]
const fn has_range_margin(product: f64) -> bool {
    // The high ten exponent bits are all zero for fields 0 and 1, and
    // all one for fields 2046 and 2047. The low bit is immaterial.
    let high = (product.to_bits() >> (FRACTION_BITS + 1)) & (EXPONENT_MASK >> 1);
    high.wrapping_sub(1) < (EXPONENT_MASK >> 1) - 1
}

pub(super) enum ProductMagnitude {
    NonZero { used: usize, exponent: i64 },
    Zero,
    NonFinite,
}

/// Exact product of at most `D` binary64 factors, stored as a sign, an odd
/// integer in little-endian order, and a power of two. Each factor contributes
/// at most 53 bits, so one 64-bit word per factor suffices.
pub(super) struct ScaledProduct<const D: usize> {
    pub(super) negative: bool,
    pub(super) words: [u64; D],
    pub(super) magnitude: ProductMagnitude,
}

impl<const D: usize> ScaledProduct<D> {
    pub(super) const fn new(negative: bool) -> Self {
        let mut words = [0; D];
        // A zero-capacity product represents the unit implicitly. Keep the
        // initialized prefix within storage even before finalization.
        let used = if D == 0 {
            0
        } else {
            words[0] = 1;
            1
        };
        Self {
            negative,
            words,
            magnitude: ProductMagnitude::NonZero { used, exponent: 0 },
        }
    }

    /// Consume one factor. The exponent sum fits in i64 because
    /// each term is in -1074..=1023 and an addressable matrix has D < 2^31.
    #[expect(
        clippy::cast_possible_truncation,
        reason = "store the low word and propagate the remaining at most 53 bits"
    )]
    pub(super) const fn multiply(&mut self, factor: f64) {
        self.negative ^= factor.is_sign_negative();
        if !factor.is_finite() {
            self.magnitude = ProductMagnitude::NonFinite;
            return;
        }
        if factor == 0.0 {
            if !matches!(self.magnitude, ProductMagnitude::NonFinite) {
                self.magnitude = ProductMagnitude::Zero;
            }
            return;
        }
        let ProductMagnitude::NonZero { used, exponent } = &mut self.magnitude else {
            return;
        };

        let (significand, power) = decompose_magnitude(factor);
        let zeros = significand.trailing_zeros();
        *exponent += power + zeros as i64;
        let odd = significand >> zeros;
        if odd == 1 {
            return;
        }

        // carry < odd, so each multiply-add is strictly below 2^117.
        let mut carry = 0_u128;
        let mut i = 0;
        while i < *used {
            let value = self.words[i] as u128 * odd + carry;
            self.words[i] = value as u64;
            carry = value >> 64;
            i += 1;
        }
        if carry != 0 {
            self.words[*used] = carry as u64;
            *used += 1;
        }
    }

    /// Round to the normal or subnormal grid, ties to even. Return `None`
    /// on a non-finite input or if rounding overflows the finite range.
    const fn finish(&self) -> Option<f64> {
        let sign = if self.negative { SIGN_MASK } else { 0 };
        let (used, exponent) = match self.magnitude {
            ProductMagnitude::NonZero { used, exponent } => (used, exponent),
            ProductMagnitude::Zero => return Some(f64::from_bits(sign)),
            ProductMagnitude::NonFinite => return None,
        };
        // Pure binary scales have no significand to round in the normal
        // range. This includes the signed empty product.
        if (D == 0 || (used == 1 && self.words[0] == 1)) && exponent >= -1022 && exponent <= 1023 {
            let bits = (exponent + 1023).cast_unsigned() << FRACTION_BITS;
            return Some(f64::from_bits(sign | bits));
        }
        match round_binary_magnitude(self.words.split_at(used).0, exponent) {
            Some(value) => Some(f64::from_bits(sign | value.to_bits())),
            None => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{ProductMagnitude, SIGN_MASK, ScaledProduct, range_checked_product};

    const TWO_NEG_800: f64 = f64::from_bits(223_u64 << 52);
    const TWO_POS_800: f64 = f64::from_bits(1823_u64 << 52);
    const SUBNORMAL_ROUNDING_LEFT: f64 = f64::from_bits(0x3cb2_e219_27ac_435a);
    const SUBNORMAL_ROUNDING_RIGHT: f64 = f64::from_bits(0x0014_55e5_f80b_50eb);

    /// Return the exact bits produced by a two-factor scaled product.
    fn scaled_product_bits(left: f64, right: f64) -> Option<u64> {
        let mut product = ScaledProduct::<2>::new(false);
        product.multiply(left);
        product.multiply(right);
        product.finish().map(f64::to_bits)
    }

    #[test]
    fn product_carries_to_the_next_binade() {
        assert_eq!(scaled_product_bits(1.5, 1.5), Some(2.25_f64.to_bits()));
    }

    #[test]
    fn signed_zero_tracks_later_factor_signs() {
        let mut product = ScaledProduct::<2>::new(false);
        product.multiply(-0.0);
        product.multiply(-2.0);

        assert_eq!(product.finish().map(f64::to_bits), Some(0.0_f64.to_bits()));
    }

    #[test]
    fn empty_product_preserves_initial_sign() {
        let empty = ScaledProduct::<0>::new(false);
        assert!(matches!(
            empty.magnitude,
            ProductMagnitude::NonZero {
                used: 0,
                exponent: 0
            }
        ));
        assert_eq!(empty.finish().map(f64::to_bits), Some(1.0_f64.to_bits()));
        assert_eq!(
            ScaledProduct::<0>::new(true).finish().map(f64::to_bits),
            Some((-1.0_f64).to_bits())
        );
    }

    #[test]
    fn non_finite_factors_make_the_product_unrepresentable() {
        for factor in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            let mut product = ScaledProduct::<1>::new(false);
            product.multiply(factor);

            assert_eq!(product.finish(), None);
        }
    }

    #[test]
    fn non_finite_factors_remain_unrepresentable_before_or_after_zero() {
        for non_finite in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            for zero in [0.0, -0.0] {
                for middle_factors in [[non_finite, zero], [zero, non_finite]] {
                    let mut product = ScaledProduct::<4>::new(false);
                    product.multiply(1.5);
                    for factor in middle_factors {
                        product.multiply(factor);
                    }
                    product.multiply(-2.0);

                    assert_eq!(product.finish(), None);
                }
            }
        }
    }

    #[test]
    fn balanced_extreme_factors_do_not_depend_on_storage_order() {
        let mut forward = ScaledProduct::<4>::new(false);
        for factor in [TWO_NEG_800, TWO_NEG_800, TWO_POS_800, TWO_POS_800] {
            forward.multiply(factor);
        }

        let mut reverse = ScaledProduct::<4>::new(false);
        for factor in [TWO_POS_800, TWO_POS_800, TWO_NEG_800, TWO_NEG_800] {
            reverse.multiply(factor);
        }

        assert_eq!(forward.finish(), Some(1.0));
        assert_eq!(reverse.finish(), Some(1.0));
    }

    #[test]
    fn final_range_decision_distinguishes_underflow_and_overflow() {
        let mut underflow = ScaledProduct::<2>::new(true);
        underflow.multiply(TWO_NEG_800);
        underflow.multiply(TWO_NEG_800);
        assert_eq!(underflow.finish().map(f64::to_bits), Some(1_u64 << 63));

        let mut overflow = ScaledProduct::<2>::new(false);
        overflow.multiply(TWO_POS_800);
        overflow.multiply(TWO_POS_800);
        assert_eq!(overflow.finish(), None);
    }

    #[test]
    fn final_subnormal_product_is_rounded_once_in_const_evaluation() {
        const POSITIVE: Option<f64> = {
            let mut product = ScaledProduct::<2>::new(false);
            product.multiply(SUBNORMAL_ROUNDING_LEFT);
            product.multiply(SUBNORMAL_ROUNDING_RIGHT);
            product.finish()
        };
        const NEGATIVE: Option<f64> = {
            let mut product = ScaledProduct::<2>::new(true);
            product.multiply(SUBNORMAL_ROUNDING_LEFT);
            product.multiply(SUBNORMAL_ROUNDING_RIGHT);
            product.finish()
        };

        assert_eq!(
            (SUBNORMAL_ROUNDING_LEFT * SUBNORMAL_ROUNDING_RIGHT).to_bits(),
            1
        );
        assert_eq!(POSITIVE.map(f64::to_bits), Some(1));
        assert_eq!(NEGATIVE.map(f64::to_bits), Some(SIGN_MASK | 1));
    }

    #[test]
    fn final_subnormal_product_is_rounded_once_after_earlier_range_loss() {
        let factors = [
            TWO_NEG_800,
            TWO_NEG_800,
            TWO_POS_800,
            TWO_POS_800,
            SUBNORMAL_ROUNDING_LEFT,
            SUBNORMAL_ROUNDING_RIGHT,
        ];
        let mut product = ScaledProduct::<6>::new(false);
        for factor in factors {
            product.multiply(factor);
        }

        assert!(!range_checked_product(TWO_NEG_800, TWO_NEG_800).range_preserved);
        assert_eq!(product.finish().map(f64::to_bits), Some(1));
    }

    #[test]
    fn final_subnormal_product_preserves_ties_to_even_at_range_boundaries() {
        let least_subnormal = f64::from_bits(1);
        let three_subnormals = f64::from_bits(3);
        let largest_below_one = f64::from_bits(0x3fef_ffff_ffff_ffff);

        assert_eq!(scaled_product_bits(least_subnormal, 0.5), Some(0));
        assert_eq!(scaled_product_bits(three_subnormals, 0.5), Some(2));
        assert_eq!(
            scaled_product_bits(f64::MIN_POSITIVE, largest_below_one),
            Some(f64::MIN_POSITIVE.to_bits())
        );
    }

    #[test]
    fn direct_product_detects_range_loss() {
        let ordinary = range_checked_product(1.5, 2.0);
        assert_eq!(ordinary.product.to_bits(), 3.0_f64.to_bits());
        assert!(ordinary.range_preserved);

        for step in [
            range_checked_product(TWO_NEG_800, TWO_NEG_800),
            range_checked_product(f64::MIN_POSITIVE, 0.5),
            range_checked_product(f64::MIN_POSITIVE, 1.0),
            range_checked_product(f64::MAX, 1.0),
            range_checked_product(TWO_POS_800, TWO_POS_800),
        ] {
            assert!(!step.range_preserved);
        }
    }
}
