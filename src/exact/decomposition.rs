#![forbid(unsafe_code)]

//! Lossless decomposition and scaling of finite binary64 values.
//!
//! Both the determinant and solve paths share a single conversion
//! primitive, `decompose_proven_finite_f64`, which parses the IEEE 754 binary64 bit
//! representation into a proof-bearing component (\[9\]). The
//! determinant path combines those components into a `BigInt` matrix for
//! direct expansion or Bareiss elimination and a `2^Σ e_row` scale factor,
//! while the solve path builds a `BigInt` augmented system, solves for integer numerators
//! over a common denominator, and constructs canonical `BigRational` outputs.
//! See Goldberg \[10\] for background on floating-point representation
//! and conversion. Reference numbers refer to
//! `REFERENCES.md`.

use core::num::NonZeroU64;
use num_bigint::BigInt;
use num_integer::Integer;
use std::array::from_fn;

/// Decompose an `f64` whose finiteness has already been proven into its IEEE
/// 754 components.
///
/// This helper is total for every bit pattern so proof-bearing callers never
/// need to recover from a second finiteness check. Its result is meaningful as
/// an exact real value only when `x` is finite.
pub(super) const fn decompose_proven_finite_f64(x: f64) -> Component {
    let bits = x.to_bits();
    let biased_exp = ((bits >> 52) & 0x7FF) as i32;
    let fraction = bits & 0x000F_FFFF_FFFF_FFFF;

    // ±0.0
    if biased_exp == 0 && fraction == 0 {
        return Component::Zero;
    }

    let (mantissa, raw_exp) = if biased_exp == 0 {
        // Subnormal: (-1)^s × 0.fraction × 2^(-1022)
        //          = (-1)^s × fraction × 2^(-1074)
        (fraction, -1074_i32)
    } else {
        // Normal: (-1)^s × 1.fraction × 2^(biased_exp - 1023)
        //       = (-1)^s × (2^52 | fraction) × 2^(biased_exp - 1075)
        ((1u64 << 52) | fraction, biased_exp - 1075)
    };

    // Strip trailing zeros so the mantissa is odd. The zero bit patterns
    // returned above are the only finite values with a zero mantissa.
    let tz = mantissa.trailing_zeros();
    let Some(mantissa) = NonZeroU64::new(mantissa >> tz) else {
        return Component::Zero;
    };

    Component::NonZero {
        mantissa,
        exponent: raw_exp + tz.cast_signed(),
        is_negative: bits >> 63 != 0,
    }
}

// Determinants and solves share IEEE 754 decomposition and integer
// row scaling. Only solves can cancel an additional odd factor in an
// augmented row without tracking it in the result.

/// Decomposed finite f64 in the form `(-1)^is_negative · mantissa · 2^exponent`.
///
/// `Zero` represents ±0.0. Non-zero entries carry a [`NonZeroU64`] mantissa, so
/// the exact-arithmetic paths cannot accidentally combine an absent mantissa
/// with active exponent/sign fields after decomposition.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(super) enum Component {
    #[default]
    Zero,
    NonZero {
        mantissa: NonZeroU64,
        exponent: i32,
        is_negative: bool,
    },
}

impl Component {
    /// Return the exponent carried by a non-zero component.
    pub(super) const fn exponent(self) -> Option<i32> {
        match self {
            Self::Zero => None,
            Self::NonZero { exponent, .. } => Some(exponent),
        }
    }

    const fn odd_part(self) -> u64 {
        match self {
            Self::Zero => 0,
            Self::NonZero { mantissa, .. } => mantissa.get(),
        }
    }
}

/// Cancelling an odd divisor of every mantissa preserves every exponent.
pub(super) fn cancel_row_content<const D: usize>(row: &mut [Component; D], rhs: &mut Component) {
    let mut common = rhs.odd_part();
    for value in &*row {
        if common == 1 {
            return;
        }
        common = common.gcd(&value.odd_part());
    }
    if common > 1 {
        for entry in row.iter_mut().chain(core::iter::once(rhs)) {
            if let Component::NonZero { mantissa, .. } = entry {
                *mantissa = NonZeroU64::new(mantissa.get() / common).unwrap_or_else(|| {
                    unreachable!("a common divisor divides each nonzero mantissa")
                });
            }
        }
    }
}

/// A component collection paired with its proven minimum non-zero exponent.
///
/// `None` represents an all-zero collection; no sentinel exponent is stored.
/// Private fields prevent callers from supplying components and their proof
/// independently.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Decomposed<const D: usize> {
    components: [Component; D],
    min_exponent: Option<i32>,
}

impl<const D: usize> Decomposed<D> {
    /// Borrow the parsed components.
    pub(super) const fn components(&self) -> &[Component; D] {
        &self.components
    }

    /// Return the minimum exponent, or `None` when every component is zero.
    pub(super) const fn min_exponent(&self) -> Option<i32> {
        self.min_exponent
    }

    /// Derive a vector decomposition and its proof together.
    pub(super) fn from_vector_components(components: [Component; D]) -> Self {
        let min_exponent = components
            .iter()
            .filter_map(|component| component.exponent())
            .min();
        Self {
            components,
            min_exponent,
        }
    }
}

/// A scaling exponent derived from a component collection's minimum.
///
/// The private field prevents raw construction outside this proof-owning
/// module.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct ScaleExponent {
    value: i32,
}

impl ScaleExponent {
    /// Canonical scale for an empty or all-zero component collection.
    pub(super) const ZERO: Self = Self { value: 0 };

    /// Select a scale for one decomposed collection.
    pub(super) const fn for_decomposed<const D: usize>(decomposed: &Decomposed<D>) -> Self {
        let value = match decomposed.min_exponent() {
            Some(exponent) => exponent,
            None => 0,
        };
        Self { value }
    }

    /// The solution exponent is at most every nonzero RHS exponent
    /// minus its row exponent. Their sum is a valid RHS scale.
    pub(super) const fn for_rhs(self, solution_exponent: i32) -> Self {
        Self {
            value: self.value + solution_exponent,
        }
    }

    /// Return the proven collection exponent.
    pub(super) const fn get(self) -> i32 {
        self.value
    }

    /// Compute a non-negative shift from this proven collection exponent.
    ///
    /// # Panics
    /// Panics only if a private decomposition invariant is broken and an entry
    /// exponent is lower than the common minimum.
    fn shift_for(self, exponent: i32) -> u32 {
        let Some(shift) = exponent.checked_sub(self.value) else {
            unreachable!("finite f64 exponent difference cannot overflow");
        };
        let Ok(shift) = u32::try_from(shift) else {
            unreachable!("scale exponent cannot exceed a component exponent");
        };
        shift
    }
}

/// Decompose one row of a matrix whose finiteness has already been proven.
pub(super) fn decompose_proven_finite_row<const D: usize>(row: &[f64; D]) -> Decomposed<D> {
    Decomposed::from_vector_components(row.map(decompose_proven_finite_f64))
}

/// Convert a single decomposed component to its scaled `BigInt`
/// representation: `(±mantissa) << (exp − e_min)`.
#[inline]
pub(super) fn component_to_big_int(component: Component, scale: ScaleExponent) -> BigInt {
    match component {
        Component::Zero => BigInt::ZERO,
        Component::NonZero {
            mantissa,
            exponent,
            is_negative,
        } => {
            let shift = scale.shift_for(exponent);
            // Shift before promotion only when no mantissa bits can be lost.
            let value = if shift <= mantissa.leading_zeros() {
                BigInt::from(mantissa.get() << shift)
            } else {
                BigInt::from(mantissa.get()) << shift
            };
            if is_negative { -value } else { value }
        }
    }
}

/// Build a length-`D` integer vector from components, scaled to a shared base.
pub(super) fn build_big_int_vector<const D: usize>(
    components: &[Component; D],
    scale: ScaleExponent,
) -> [BigInt; D] {
    from_fn(|index| component_to_big_int(components[index], scale))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::test_support::f64_to_big_rational;
    use crate::{ExactF64Conversion, Matrix, Vector};
    use num_rational::BigRational;
    use proptest::prelude::*;

    // -----------------------------------------------------------------------
    // Finite binary64 decomposition tests. Matrix/Vector constructor tests own
    // rejection of non-finite inputs before they can reach this helper.
    // -----------------------------------------------------------------------

    #[test]
    fn decompose_f64_zero() {
        assert_eq!(decompose_proven_finite_f64(0.0), Component::Zero);
        assert_eq!(decompose_proven_finite_f64(-0.0), Component::Zero);
    }

    #[test]
    fn decompose_f64_one() {
        assert_eq!(
            decompose_proven_finite_f64(1.0),
            Component::NonZero {
                mantissa: NonZeroU64::new(1).unwrap(),
                exponent: 0,
                is_negative: false,
            }
        );
    }

    #[test]
    fn decompose_f64_negative() {
        assert_eq!(
            decompose_proven_finite_f64(-3.5),
            Component::NonZero {
                mantissa: NonZeroU64::new(7).unwrap(),
                exponent: -1,
                is_negative: true,
            }
        );
    }

    #[test]
    fn decompose_f64_subnormal() {
        let tiny = f64::from_bits(1);
        assert!(tiny.is_subnormal());
        assert_eq!(
            decompose_proven_finite_f64(tiny),
            Component::NonZero {
                mantissa: NonZeroU64::new(1).unwrap(),
                exponent: -1074,
                is_negative: false,
            }
        );
    }

    #[test]
    fn decompose_f64_normalizes_mixed_subnormal_mantissa() {
        let value = f64::from_bits(0x000C_0000_0000_0000);
        assert!(value.is_subnormal());
        assert_eq!(
            decompose_proven_finite_f64(value),
            Component::NonZero {
                mantissa: NonZeroU64::new(3).unwrap(),
                exponent: -1024,
                is_negative: false,
            }
        );
    }

    #[test]
    fn decompose_f64_power_of_two() {
        assert_eq!(
            decompose_proven_finite_f64(1024.0),
            Component::NonZero {
                mantissa: NonZeroU64::new(1).unwrap(),
                exponent: 10,
                is_negative: false,
            }
        );
    }

    proptest! {
        #[test]
        fn finite_f64_round_trips_through_exact_decomposition(bits in any::<u64>()) {
            let value = f64::from_bits(bits);
            prop_assume!(value.is_finite());

            let exact = f64_to_big_rational(value);
            let decomposed = match decompose_proven_finite_f64(value) {
                Component::Zero => BigRational::from_integer(BigInt::from(0)),
                Component::NonZero { mantissa, exponent, is_negative } => {
                    prop_assert_eq!(mantissa.get() & 1, 1);
                    prop_assert!((-1074..=1023).contains(&exponent));
                    let numerator = if is_negative {
                        -BigInt::from(mantissa.get())
                    } else {
                        BigInt::from(mantissa.get())
                    };
                    if exponent >= 0 {
                        BigRational::from_integer(numerator << exponent.cast_unsigned())
                    } else {
                        BigRational::new(numerator, BigInt::from(1) << exponent.unsigned_abs())
                    }
                }
            };
            prop_assert_eq!(&decomposed, &exact);
            let reconstructed = exact.try_to_f64();

            prop_assert_eq!(reconstructed, Ok(value));
        }
    }

    #[test]
    fn component_to_big_int_distinguishes_zero_from_nonzero_mantissa() {
        let baseline = Component::NonZero {
            mantissa: NonZeroU64::new(1).unwrap(),
            exponent: 1,
            is_negative: false,
        };
        let positive = Component::NonZero {
            mantissa: NonZeroU64::new(3).unwrap(),
            exponent: 4,
            is_negative: false,
        };
        let negative = Component::NonZero {
            mantissa: NonZeroU64::new(5).unwrap(),
            exponent: 3,
            is_negative: true,
        };

        let decomposed =
            Decomposed::from_vector_components([Component::Zero, baseline, positive, negative]);
        let scale = ScaleExponent::for_decomposed(&decomposed);

        assert_eq!(
            component_to_big_int(Component::Zero, scale),
            BigInt::from(0)
        );
        assert_eq!(component_to_big_int(positive, scale), BigInt::from(24));
        assert_eq!(component_to_big_int(negative, scale), BigInt::from(-20));
    }

    #[test]
    fn component_shift_keeps_the_top_bit_across_the_word_boundary() {
        for shift in [11, 12, 63, 64, 65] {
            let odd = (1_u64 << 53) - 1;
            let component = Component::NonZero {
                mantissa: NonZeroU64::new(odd).unwrap(),
                exponent: shift,
                is_negative: true,
            };
            assert_eq!(
                component_to_big_int(component, ScaleExponent::ZERO),
                -(BigInt::from(odd) << shift)
            );
        }
    }

    #[test]
    fn decomposed_all_zero_uses_no_sentinel_exponent() {
        let rows = Matrix::<2>::zero().as_rows().map(|row| {
            let decomposed = decompose_proven_finite_row(&row);
            assert_eq!(decomposed.min_exponent(), None);
            let scale = ScaleExponent::for_decomposed(&decomposed);
            assert_eq!(scale, ScaleExponent::ZERO);
            assert_eq!(scale.get(), 0);
            build_big_int_vector(decomposed.components(), scale)
        });
        assert_eq!(
            rows,
            [
                [BigInt::from(0), BigInt::from(0)],
                [BigInt::from(0), BigInt::from(0)]
            ]
        );
    }

    #[test]
    fn matrix_and_rhs_scales_are_derived_independently() {
        let tiny = f64::from_bits(1);
        let matrix = Matrix::<2>::try_from_rows([[f64::MAX, 0.0], [0.0, 1.0]]).unwrap();
        let rhs = Vector::<2>::try_new([tiny, 0.0]).unwrap();
        let rows = matrix
            .as_rows()
            .map(|row| decompose_proven_finite_row(&row));
        let rhs = decompose_proven_finite_row(rhs.as_array());

        assert_eq!(
            rows.iter().filter_map(Decomposed::min_exponent).min(),
            Some(0)
        );
        assert_eq!(rows[0].min_exponent(), Some(971));
        assert_eq!(rhs.min_exponent(), Some(-1074));

        let matrix_scale = ScaleExponent::for_decomposed(&rows[1]);
        let rhs_scale = ScaleExponent::for_decomposed(&rhs);
        assert_eq!(matrix_scale.get(), 0);
        assert_eq!(matrix_scale.shift_for(0), 0);
        assert_eq!(rhs_scale.get(), -1074);
        assert_eq!(rhs_scale.shift_for(-1074), 0);
    }

    proptest! {
        #[test]
        fn derived_scale_yields_nonnegative_shifts(bits in any::<[u64; 4]>()) {
            let values = bits.map(f64::from_bits);
            prop_assume!(values.iter().all(|value| value.is_finite()));
            let matrix = Matrix::<2>::try_from_rows([
                [values[0], values[1]],
                [values[2], values[3]],
            ]).unwrap();
            for row in matrix.as_rows() {
                let decomposed = decompose_proven_finite_row(row);
                let scale = ScaleExponent::for_decomposed(&decomposed);
                for component in decomposed.components() {
                    if let Some(exponent) = component.exponent() {
                        prop_assert!(exponent >= scale.get());
                        prop_assert_eq!(
                            scale.shift_for(exponent),
                            u32::try_from(exponent - scale.get()).unwrap(),
                        );
                    }
                }
            }
        }
    }
}
