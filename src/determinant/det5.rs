#![forbid(unsafe_code)]

//! Shared 5×5 expansion for direct determinants, signs and guarded LU dispatch. The
//! [rounding analysis](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#guarded-order-five-determinants)
//! covers the FMA order below, subnormal intermediates and rounding of the bound.

use super::{DeterminantWithErrorBound, det5_replay::rounded_det5};
use crate::{ArithmeticOperation, LaError, Matrix};

const MAX_SCALE: f64 = f64::from_bits((1023 + 192) << 52);
const MIN_SCALE: f64 = 1.0 / MAX_SCALE;
const ERROR_FACTOR: f64 = 1024.0 * f64::EPSILON; // 2^-42
const ERROR_MARGIN: f64 = f64::from_bits((1023 + 37) << 52); // 2^37

/// Demand a small relative error as well as a certified sign. Leave equality,
/// cancellation and extreme scales to the original zero-tolerance LU path.
#[inline]
pub(super) const fn guarded<const D: usize>(matrix: &Matrix<D>) -> Option<f64> {
    let Some(pair) = estimate(matrix) else {
        return None;
    };
    if pair.determinant.abs() > ERROR_MARGIN * pair.absolute_error_bound {
        Some(pair.determinant)
    } else {
        None
    }
}

/// The direct APIs cannot fall back to LU. Replay the signed products exactly
/// when the scale check fails or the expansion fails to separate zero.
#[inline]
pub(super) const fn direct<const D: usize>(
    matrix: &Matrix<D>,
) -> Result<DeterminantWithErrorBound, LaError> {
    if let Some(pair) = estimate(matrix)
        && pair.determinant.abs() > pair.absolute_error_bound
    {
        return Ok(pair);
    }
    let Some(determinant) = rounded_det5(matrix.as_rows()) else {
        return Err(LaError::non_finite_computation_scalar(
            ArithmeticOperation::Determinant,
        ));
    };
    // One final nearest-even rounding. Cover half a spacing on either
    // side of the result, including the fixed spacing near zero.
    Ok(DeterminantWithErrorBound {
        determinant,
        absolute_error_bound: (determinant.abs() * f64::EPSILON).max(f64::from_bits(1)),
    })
}

#[inline]
pub(super) const fn estimate<const D: usize>(
    matrix: &Matrix<D>,
) -> Option<DeterminantWithErrorBound> {
    let rows = matrix.as_rows();
    let [r0, r1, r2, r3, r4] = rows.as_slice() else {
        return None;
    };

    let mut scale = 0.0_f64;
    let mut i = 0;
    while i < 5 {
        let r = &rows[i];
        let largest = r[0]
            .abs()
            .max(r[1].abs())
            .max(r[2].abs().max(r[3].abs()))
            .max(r[4].abs());
        scale = scale.max(largest);
        i += 1;
    }
    if scale < MIN_SCALE || scale > MAX_SCALE {
        return None;
    }

    // The bound and margin stay normal, and no minor can overflow, even
    // for a zero coefficient. Tiny terms are covered by the absolute bound.
    let square = scale * scale;
    let fifth = (square * square) * scale;
    Some(DeterminantWithErrorBound {
        determinant: expansion(r0, r1, r2, r3, r4),
        absolute_error_bound: ERROR_FACTOR * fifth,
    })
}

/// Expand each minor along its first row. Subscripts select columns from
/// the trailing rows, so every smaller minor is evaluated just once.
#[inline]
const fn expansion<const D: usize>(
    r0: &[f64; D],
    r1: &[f64; D],
    r2: &[f64; D],
    r3: &[f64; D],
    r4: &[f64; D],
) -> f64 {
    let s01 = r3[0].mul_add(r4[1], -(r3[1] * r4[0]));
    let s02 = r3[0].mul_add(r4[2], -(r3[2] * r4[0]));
    let s03 = r3[0].mul_add(r4[3], -(r3[3] * r4[0]));
    let s04 = r3[0].mul_add(r4[4], -(r3[4] * r4[0]));
    let s12 = r3[1].mul_add(r4[2], -(r3[2] * r4[1]));
    let s13 = r3[1].mul_add(r4[3], -(r3[3] * r4[1]));
    let s14 = r3[1].mul_add(r4[4], -(r3[4] * r4[1]));
    let s23 = r3[2].mul_add(r4[3], -(r3[3] * r4[2]));
    let s24 = r3[2].mul_add(r4[4], -(r3[4] * r4[2]));
    let s34 = r3[3].mul_add(r4[4], -(r3[4] * r4[3]));

    let t012 = r2[0].mul_add(s12, (-r2[1]).mul_add(s02, r2[2] * s01));
    let t013 = r2[0].mul_add(s13, (-r2[1]).mul_add(s03, r2[3] * s01));
    let t014 = r2[0].mul_add(s14, (-r2[1]).mul_add(s04, r2[4] * s01));
    let t023 = r2[0].mul_add(s23, (-r2[2]).mul_add(s03, r2[3] * s02));
    let t024 = r2[0].mul_add(s24, (-r2[2]).mul_add(s04, r2[4] * s02));
    let t034 = r2[0].mul_add(s34, (-r2[3]).mul_add(s04, r2[4] * s03));
    let t123 = r2[1].mul_add(s23, (-r2[2]).mul_add(s13, r2[3] * s12));
    let t124 = r2[1].mul_add(s24, (-r2[2]).mul_add(s14, r2[4] * s12));
    let t134 = r2[1].mul_add(s34, (-r2[3]).mul_add(s14, r2[4] * s13));
    let t234 = r2[2].mul_add(s34, (-r2[3]).mul_add(s24, r2[4] * s23));

    let q0123 = r1[0].mul_add(
        t123,
        (-r1[1]).mul_add(t023, r1[2].mul_add(t013, -r1[3] * t012)),
    );
    let q0124 = r1[0].mul_add(
        t124,
        (-r1[1]).mul_add(t024, r1[2].mul_add(t014, -r1[4] * t012)),
    );
    let q0134 = r1[0].mul_add(
        t134,
        (-r1[1]).mul_add(t034, r1[3].mul_add(t014, -r1[4] * t013)),
    );
    let q0234 = r1[0].mul_add(
        t234,
        (-r1[2]).mul_add(t034, r1[3].mul_add(t024, -r1[4] * t023)),
    );
    let q1234 = r1[1].mul_add(
        t234,
        (-r1[2]).mul_add(t134, r1[3].mul_add(t124, -r1[4] * t123)),
    );

    r0[0].mul_add(
        q1234,
        (-r0[1]).mul_add(
            q0234,
            r0[2].mul_add(q0134, (-r0[3]).mul_add(q0124, r0[4] * q0123)),
        ),
    )
}

#[cfg(test)]
mod tests {
    use core::hint::black_box;

    use super::{MAX_SCALE, MIN_SCALE, Matrix, estimate, guarded};
    use crate::{ArithmeticOperation, DeterminantSign, FactorizationKind, LaError, Tolerance};

    fn assert_direct(matrix: &Matrix<5>, expected: f64) {
        let pair = matrix.det_direct_with_errbound().unwrap().unwrap();
        assert_eq!(pair.determinant().to_bits(), expected.to_bits());
        assert_eq!(
            matrix.det_direct().unwrap().map(f64::to_bits),
            Some(expected.to_bits())
        );
        assert!(pair.absolute_error_bound().is_finite());
    }

    fn diagonal(entries: [f64; 5]) -> Matrix<5> {
        let mut rows = [[0.0; 5]; 5];
        for (i, value) in entries.into_iter().enumerate() {
            rows[i][i] = value;
        }
        black_box(Matrix::try_from_rows(rows).unwrap())
    }

    #[test]
    fn scale_window_includes_both_endpoints() {
        for scale in [MIN_SCALE, MAX_SCALE] {
            let m = diagonal([scale; 5]);
            let pair = estimate(&m).unwrap();
            assert!(pair.absolute_error_bound().is_normal());
            assert_eq!(guarded(&m), Some(scale.powi(5)));
            assert_eq!(m.det(), Ok(scale.powi(5)));
        }
        for scale in [MIN_SCALE.next_down(), MAX_SCALE.next_up()] {
            let m = diagonal([scale; 5]);
            assert_eq!(estimate(&m), None);
            assert_eq!(m.det(), m.lu(Tolerance::ZERO).unwrap().det());
        }
    }

    #[test]
    fn relative_margin_is_strict_for_both_signs() {
        let cutoff = 1.0_f64 / 32.0;
        for sign in [-1.0, 1.0] {
            for x in [cutoff.next_down(), cutoff, cutoff.next_up()] {
                let m = diagonal([sign * x, 1.0, 1.0, 1.0, 1.0]);
                assert_eq!(guarded(&m), (x > cutoff).then_some(sign * x));
                assert_eq!(m.det(), Ok(sign * x));
            }
        }
    }

    #[test]
    fn every_signed_term_has_the_right_columns_and_parity() {
        // Select each of the 5! permutations once by successive swaps.
        for mut code in 0..120 {
            let mut rows = Matrix::<5>::identity().into_rows();
            let mut sign = 1.0;
            for i in (1..5).rev() {
                let j = code % (i + 1);
                code /= i + 1;
                if i != j {
                    rows.swap(i, j);
                    sign = -sign;
                }
            }
            let m = black_box(Matrix::try_from_rows(rows).unwrap());
            assert_eq!(guarded(&m), Some(sign));
            assert_eq!(m.det(), Ok(sign));
            assert_direct(&m, sign);
            // Force replay for each permutation while preserving its sign.
            for entry in &mut rows[0] {
                *entry *= 2.0_f64.powi(900);
            }
            for entry in &mut rows[1] {
                *entry *= 2.0_f64.powi(-900);
            }
            assert_direct(&Matrix::try_from_rows(rows).unwrap(), sign);
        }
    }

    #[test]
    fn lu_recovers_a_determinant_lost_to_cancellation() {
        // The expansion rounds (1 + t)(1 - t) to one. LU subtracts with an FMA.
        let t = 2.0_f64.powi(-28);
        let mut rows = Matrix::<5>::identity().into_rows();
        rows[0][1] = 1.0 + t;
        rows[1][0] = 1.0 - t;
        let m = black_box(Matrix::try_from_rows(rows).unwrap());
        assert_eq!(estimate(&m).unwrap().determinant().abs().to_bits(), 0);
        assert_eq!(guarded(&m), None);
        assert_eq!(m.det(), Ok(t * t));
        assert_direct(&m, t * t);
    }

    #[test]
    fn duplicate_rows_with_a_rounding_residual_preserve_the_lu_error() {
        let mut rows = Matrix::<5>::identity().into_rows();
        rows[0] = [0.1, 0.2, 0.0, 0.0, 0.0];
        rows[1] = rows[0];
        let m = black_box(Matrix::try_from_rows(rows).unwrap());
        assert_ne!(estimate(&m).unwrap().determinant(), 0.0);
        assert_eq!(guarded(&m), None);
        assert_direct(&m, 0.0);
        assert_eq!(
            m.det(),
            Err(LaError::singular_numerical(
                1,
                FactorizationKind::Lu,
                0.0,
                0.0
            ))
        );
    }

    #[test]
    fn extreme_diagonals_use_scaled_lu_products_in_either_order() {
        let big = 2.0_f64.powi(600);
        for (x, y) in [(big, big.recip()), (big.recip(), big)] {
            let m = diagonal([x, x, y, y, 1.0]);
            assert_eq!(guarded(&m), None);
            assert_eq!(m.det(), Ok(1.0));
            assert_direct(&m, 1.0);
        }
    }

    #[test]
    fn extreme_replay_and_sign_are_const_evaluable() {
        const BIG: f64 = f64::from_bits((1023 + 600) << 52);
        const SMALL: f64 = 1.0 / BIG;
        const MATRIX: Matrix<5> = match Matrix::try_from_rows([
            [0.0, BIG, 0.0, 0.0, 0.0],
            [BIG, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, SMALL, 0.0],
            [0.0, 0.0, 0.0, 0.0, SMALL],
        ]) {
            Ok(matrix) => matrix,
            Err(_) => panic!("finite test matrix"),
        };
        const VALUE: Result<Option<f64>, LaError> = MATRIX.det_direct();
        const PAIR: Result<Option<super::DeterminantWithErrorBound>, LaError> =
            MATRIX.det_direct_with_errbound();
        const SIGN: Option<DeterminantSign> = match PAIR {
            Ok(Some(pair)) => pair.certified_nonzero_sign(),
            _ => None,
        };
        assert_eq!(VALUE, Ok(Some(-1.0)));
        assert_eq!(
            PAIR.unwrap().unwrap().determinant().to_bits(),
            (-1.0_f64).to_bits()
        );
        assert_eq!(SIGN, Some(DeterminantSign::Negative));
    }

    #[test]
    fn replay_rounds_subnormal_ties_and_preserves_signed_underflow() {
        let tiny = f64::from_bits(1);
        for sign in [-1.0, 1.0] {
            for (factor, rounded) in [(0.5, 0.0), (1.0, tiny), (1.5, 2.0 * tiny)] {
                let m = diagonal([sign * tiny, factor, 1.0, 1.0, 1.0]);
                assert_direct(&m, sign * rounded);
                let pair = m.det_direct_with_errbound().unwrap().unwrap();
                assert_eq!(pair.absolute_error_bound().to_bits(), 1);
                assert_eq!(pair.certified_nonzero_sign().is_some(), rounded > tiny);
            }
        }
    }

    #[test]
    fn replay_cancels_overflowing_terms_before_final_rounding() {
        let repeated = Matrix::try_from_rows([[f64::MAX; 5]; 5]).unwrap();
        assert_direct(&repeated, 0.0);
        for sign in [-1.0, 1.0] {
            assert_direct(
                &diagonal([sign * f64::MAX, 1.0, 1.0, 1.0, 1.0]),
                sign * f64::MAX,
            );
            let m = diagonal([sign * f64::MAX, 2.0, 1.0, 1.0, 1.0]);
            let overflow = LaError::non_finite_computation_scalar(ArithmeticOperation::Determinant);
            assert_eq!(m.det_direct(), Err(overflow));
            assert_eq!(m.det_direct_with_errbound(), Err(overflow));
        }
    }

    #[cfg(feature = "exact")]
    mod exact {
        use proptest::{array, prelude::*};

        use super::{MIN_SCALE, Matrix, Tolerance, estimate, guarded};
        use crate::{BigRational, FromPrimitive, Signed};

        fn lift(value: f64) -> BigRational {
            BigRational::from_f64(value).unwrap()
        }

        fn check(m: &Matrix<5>) {
            // Bareiss on the exact binary64 inputs is independent of the expansion.
            let exact = m.det_exact().unwrap();
            let pair = estimate(m).unwrap();
            let error = (lift(pair.determinant()) - &exact).abs();
            let bound = lift(pair.absolute_error_bound());
            assert!(error <= bound);
            assert_eq!(m.det_sign_filter(), pair.certified_nonzero_sign());
            if pair.certified_nonzero_sign().is_some() {
                assert_eq!(m.det_direct_with_errbound(), Ok(Some(pair)));
                assert_eq!(m.det_direct(), Ok(Some(pair.determinant())));
            }
            if exact == BigRational::ZERO {
                super::assert_direct(m, 0.0);
            }
            let scale = m
                .as_rows()
                .iter()
                .flatten()
                .copied()
                .map(f64::abs)
                .fold(0.0, f64::max);
            // The computed bound must dominate the analytic one even when
            // the three multiplications forming the fifth power round down.
            assert!(bound >= lift(810.0 * f64::EPSILON) * lift(scale).pow(5));
            if let Some(value) = guarded(m) {
                assert!(error * lift(2.0_f64.powi(37)) < exact.abs());
                assert_eq!(m.det(), Ok(value));
                assert!(m.lu(Tolerance::ZERO).unwrap().det().unwrap().is_normal());
            } else {
                let lu = m.lu(Tolerance::ZERO).and_then(|lu| lu.det());
                assert_eq!(m.det().map(f64::to_bits), lu.map(f64::to_bits));
            }
        }

        #[test]
        fn gradual_underflow_in_a_minor_is_covered_by_the_bound() {
            let mut rows = super::diagonal([MIN_SCALE; 5]).into_rows();
            // Both entries are nonzero, but their product rounds to zero.
            rows[3][4] = f64::from_bits(1);
            rows[4][3] = MIN_SCALE;
            let m = Matrix::try_from_rows(rows).unwrap();
            assert_eq!(guarded(&m), Some(MIN_SCALE.powi(5)));
            assert_ne!(lift(m.det().unwrap()), m.det_exact().unwrap());
            check(&m);
        }

        proptest! {
            #[test]
            fn shared_minors_enclose_exact_determinants(
                values in array::uniform5(array::uniform5(-1.0_f64..1.0)),
                exponent in -192_i32..=191,
                significand in 1.0_f64..2.0,
                position in 0_usize..25,
            ) {
                let scale = significand * 2.0_f64.powi(exponent);
                let mut rows = values.map(|row| row.map(|v| v * scale));
                // Keep the maximum within the proven window, even at its lower end.
                rows[position / 5][position % 5] = scale;
                let m = Matrix::try_from_rows(rows).unwrap();
                check(&m);
                rows[(position / 5 + 1) % 5] = rows[position / 5];
                let singular = Matrix::try_from_rows(rows).unwrap();
                assert_eq!(guarded(&singular), None);
                check(&singular);
            }
        }
    }
}
