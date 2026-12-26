#![forbid(unsafe_code)]

//! Exact determinants and certified determinant signs.
//!
//! All determinant methods (`det_exact`, `det_exact_f64`,
//! `det_exact_rounded_f64`, and `det_sign_exact`) share the same integer-scaled
//! determinant core. Each proven-finite f64 entry is decomposed via
//! `decompose_proven_finite_f64` into `mantissa × 2^exponent`, then each row
//! is scaled to a `BigInt` row (shifting by `e - e_row`, where `e_row` is
//! that row's minimum non-zero exponent). D≤4 uses direct integer expansions; larger
//! matrices use fraction-free Bareiss elimination \[7\] entirely in `BigInt`
//! arithmetic — no `BigRational`, no GCD, no denominator tracking. The result
//! is `(det_int, total_exp)` where `det = det_int × 2^Σ e_row`. `det_exact`
//! uses `dyadic_to_rational` to reconstruct a reduced `BigRational`.
//! `det_exact_f64` converts the same pair only when the exact value fits in
//! finite binary64. `det_exact_rounded_f64` allows rounding to finite binary64.
//! The integer fallback in `det_sign_exact` reads the sign directly from
//! `det_int` because the scale factor is always positive.
//!
//! [`Matrix::det_sign_exact`] follows the adaptive approach of Shewchuk's
//! robust geometric predicates \[8\]. For D ≤ 5, the direct expansion
//! supplies the estimate and bound for the
//! [strict sign test](crate::DeterminantWithErrorBound::certified_nonzero_sign).
//! A certified nonzero sign requires no allocation. Otherwise, including
//! when the filter overflows or has no bound, the integer core resolves
//! the sign. D ≥ 6 uses that core directly.

use super::bareiss::{BareissResult, bareiss_forward_eliminate};
use super::conversion::{dyadic_to_exact_f64, dyadic_to_rational, dyadic_to_rounded_f64};
use super::decomposition::{ScaleExponent, build_big_int_vector, decompose_proven_finite_row};
use crate::{DeterminantSign, LaError, Matrix};
use core::hint::cold_path;
use core::mem::take;
use num_bigint::{BigInt, Sign};
use num_rational::BigRational;
use std::array::from_fn;

impl DeterminantSign {
    /// Map the integer determinant's sign back to the input matrix.
    ///
    /// Binary64 rows are scaled by powers of two and rational rows by positive
    /// common denominators. Both scaling operations preserve the sign.
    pub(crate) const fn from_integer_sign(sign: Sign) -> Self {
        match sign {
            Sign::Minus => Self::Negative,
            Sign::NoSign => Self::Zero,
            Sign::Plus => Self::Positive,
        }
    }
}

/// Compute a 2×2 determinant from a scaled integer matrix.
#[inline]
pub(super) fn det2_big_int<const D: usize>(a: &[[BigInt; D]; D]) -> BigInt {
    &a[0][0] * &a[1][1] - &a[0][1] * &a[1][0]
}

/// Compute an exact 3×3 determinant from borrowed scaled-integer entries.
///
/// This fixed-shape kernel serves both the direct D=3 determinant path and the
/// 3×3 minors used by the D=4 expansion. Borrowing entries avoids cloning
/// [`BigInt`] values while keeping every operation in exact integer arithmetic.
#[inline]
fn det3_big_int_entries(a: [[&BigInt; 3]; 3]) -> BigInt {
    let m00 = a[1][1] * a[2][2] - a[1][2] * a[2][1];
    let m01 = a[1][0] * a[2][2] - a[1][2] * a[2][0];
    let m02 = a[1][0] * a[2][1] - a[1][1] * a[2][0];
    a[0][0] * m00 - a[0][1] * m01 + a[0][2] * m02
}

/// Compute a 3×3 determinant from a scaled integer matrix.
#[inline]
fn det3_big_int<const D: usize>(a: &[[BigInt; D]; D]) -> BigInt {
    det3_big_int_entries([
        [&a[0][0], &a[0][1], &a[0][2]],
        [&a[1][0], &a[1][1], &a[1][2]],
        [&a[2][0], &a[2][1], &a[2][2]],
    ])
}

/// Compute a 4×4 determinant from a scaled integer matrix.
///
/// [`det_big_int`] dispatches here only for D=4. When every first-row entry is
/// non-zero, sharing six lower-row minors avoids repeating their products;
/// otherwise, separate cofactors skip work for zero entries. Both expansions
/// use exact [`BigInt`] arithmetic, preserving the determinant value and sign
/// required by the public exact APIs.
#[inline]
fn det4_big_int<const D: usize>(a: &[[BigInt; D]; D]) -> BigInt {
    if a[0][..4].iter().all(|value| value.sign() != Sign::NoSign) {
        // Six lower-row minors serve all four cofactors. Consume each
        // temporary on its last use so BigInt can reuse its storage.
        let m01 = &a[2][0] * &a[3][1] - &a[2][1] * &a[3][0];
        let m02 = &a[2][0] * &a[3][2] - &a[2][2] * &a[3][0];
        let m03 = &a[2][0] * &a[3][3] - &a[2][3] * &a[3][0];
        let m12 = &a[2][1] * &a[3][2] - &a[2][2] * &a[3][1];
        let m13 = &a[2][1] * &a[3][3] - &a[2][3] * &a[3][1];
        let m23 = &a[2][2] * &a[3][3] - &a[2][3] * &a[3][2];
        let c00 = &a[1][1] * &m23 - &a[1][2] * &m13 + &a[1][3] * &m12;
        let mut det = &a[0][0] * c00;
        let c01 = &a[1][0] * m23 - &a[1][2] * &m03 + &a[1][3] * &m02;
        det -= &a[0][1] * c01;
        let c02 = &a[1][0] * m13 - &a[1][1] * m03 + &a[1][3] * &m01;
        det += &a[0][2] * c02;
        let c03 = &a[1][0] * m12 - &a[1][1] * m02 + &a[1][2] * m01;
        return det - &a[0][3] * c03;
    }

    let mut det = BigInt::ZERO;

    if a[0][0].sign() != Sign::NoSign {
        let c00 = det3_big_int_entries([
            [&a[1][1], &a[1][2], &a[1][3]],
            [&a[2][1], &a[2][2], &a[2][3]],
            [&a[3][1], &a[3][2], &a[3][3]],
        ]);
        det += &a[0][0] * c00;
    }
    if a[0][1].sign() != Sign::NoSign {
        let c01 = det3_big_int_entries([
            [&a[1][0], &a[1][2], &a[1][3]],
            [&a[2][0], &a[2][2], &a[2][3]],
            [&a[3][0], &a[3][2], &a[3][3]],
        ]);
        det -= &a[0][1] * c01;
    }
    if a[0][2].sign() != Sign::NoSign {
        let c02 = det3_big_int_entries([
            [&a[1][0], &a[1][1], &a[1][3]],
            [&a[2][0], &a[2][1], &a[2][3]],
            [&a[3][0], &a[3][1], &a[3][3]],
        ]);
        det += &a[0][2] * c02;
    }
    if a[0][3].sign() != Sign::NoSign {
        let c03 = det3_big_int_entries([
            [&a[1][0], &a[1][1], &a[1][2]],
            [&a[2][0], &a[2][1], &a[2][2]],
            [&a[3][0], &a[3][1], &a[3][2]],
        ]);
        det -= &a[0][3] * c03;
    }

    det
}

/// Compute the determinant of an integer matrix with direct expansions for
/// D≤4 and fraction-free Bareiss elimination otherwise.
pub(crate) fn det_big_int<const D: usize>(mut a: [[BigInt; D]; D]) -> BigInt {
    if D == 0 {
        return BigInt::ONE;
    }

    match D {
        1 => take(&mut a[0][0]),
        2 => det2_big_int(&a),
        3 => det3_big_int(&a),
        4 => det4_big_int(&a),
        _ => {
            let odd_swaps = match bareiss_forward_eliminate::<D, false>(&mut a, None) {
                BareissResult::Upper { odd_swaps } => odd_swaps,
                BareissResult::Singular { .. } => {
                    cold_path();
                    return BigInt::ZERO;
                }
            };

            let determinant = take(&mut a[D - 1][D - 1]);
            if odd_swaps { -determinant } else { determinant }
        }
    }
}

/// Check the sum of the determinant's row scale exponents.
///
/// This centralizes the scale-overflow classification used by exact
/// determinant value APIs. Sign-only evaluation deliberately bypasses this
/// bookkeeping because a positive binary scale cannot change determinant sign.
///
/// # Errors
/// Returns [`LaError::DeterminantScaleOverflow`] if the final sum does not fit
/// the internal `i32` exponent representation. The error retains the rejected
/// sum and the minimum exponent among non-zero matrix entries.
fn determinant_scale_exp<const D: usize>(total: i64, e_min: i32) -> Result<i32, LaError> {
    let Ok(total_exp) = i32::try_from(total) else {
        cold_path();
        return Err(LaError::DeterminantScaleOverflow {
            dim: D,
            min_exponent: e_min,
            total_exponent: Some(total),
        });
    };
    Ok(total_exp)
}

/// Compute the determinant integer and its independent row scales.
///
/// Returns `(det_int, scales)` where the true determinant is
/// `det_int × 2^Σ scales`. Since that scale factor is always positive,
/// callers interested only in the sign do not need to sum the scales.
///
/// Elimination uses `BigInt` — no `BigRational`, no GCD, no denominator
/// tracking.  Each f64 entry is decomposed into `mantissa × 2^exponent` and
/// scaled to its row's base `2^e_row` so every entry becomes an integer. D≤4
/// uses direct determinant expansions; larger matrices use Bareiss elimination
/// whose inner-loop division is exact (guaranteed by the algorithm).
///
#[expect(
    clippy::inline_always,
    reason = "keep the measured row-scaling prototype's fixed-dimension code generation"
)]
#[inline(always)]
fn scaled_det_int_finite<const D: usize>(m: &Matrix<D>) -> (BigInt, [ScaleExponent; D]) {
    let mut scales = [ScaleExponent::ZERO; D];
    let mut has_zero_row = false;
    let a: [[BigInt; D]; D] = from_fn(|row| {
        let decomposed = decompose_proven_finite_row(&m.as_rows()[row]);
        has_zero_row |= decomposed.min_exponent().is_none();
        let scale = ScaleExponent::for_decomposed(&decomposed);
        scales[row] = scale;
        build_big_int_vector(decomposed.components(), scale)
    });
    if has_zero_row {
        return (BigInt::ZERO, scales);
    }
    (det_big_int(a), scales)
}

/// Compute the exact determinant as an integer plus one total binary scale.
///
/// Zero determinants use exponent zero because their value is independent of
/// scale. Non-zero determinants validate `Σ e_row` for the value-producing
/// exact APIs; sign-only callers use [`scaled_det_int_finite`] directly.
fn exact_det_int_finite<const D: usize>(m: &Matrix<D>) -> Result<(BigInt, i32), LaError> {
    let (det_int, scales) = scaled_det_int_finite(m);
    if det_int.sign() == Sign::NoSign {
        return Ok((det_int, 0));
    }
    // Sum in a wider type so cancellation cannot cause intermediate overflow.
    // On Rust's 16/32/64-bit targets, any addressable D×D binary64 matrix has
    // D < 2^31. Row exponents lie in [-1074, 1023], so every partial sum has
    // magnitude below 2^42 and fits in i64, even when the final i32 sum does not.
    let total = scales.iter().map(|scale| i64::from(scale.get())).sum();
    let minimum = scales.iter().map(|scale| scale.get()).min().unwrap_or(0);
    let total_exp = determinant_scale_exp::<D>(total, minimum)?;
    Ok((det_int, total_exp))
}

impl<const D: usize> Matrix<D> {
    /// Exact determinant using arbitrary-precision rational arithmetic.
    ///
    /// Requires the `exact` Cargo feature.
    ///
    /// Returns the determinant as an exact [`BigRational`] value. Every finite
    /// `f64` is exactly representable as a rational, so the conversion is
    /// lossless and the result is exact for the stored binary64 entries. It
    /// cannot recover precision lost before matrix construction.
    ///
    /// # When to use
    ///
    /// Use this when you need the exact determinant *value* — for example,
    /// volume computation over stored coordinates or distinguishing simplices
    /// that are exactly degenerate at those coordinates from near-degenerate
    /// ones. If you only need the *sign*, prefer
    /// [`det_sign_exact`](Self::det_sign_exact) which has a fast f64 filter.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let m = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
    /// let det = m.det_exact()?;
    /// // det = 1*4 - 2*3 = -2  (exact)
    /// assert_eq!(det, BigRational::from_integer((-2).into()));
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::DeterminantScaleOverflow`] if determinant scaling
    /// overflows the internal exponent representation.
    #[inline]
    pub fn det_exact(&self) -> Result<BigRational, LaError> {
        let (det_int, total_exp) = exact_det_int_finite(self)?;
        Ok(dyadic_to_rational(det_int, total_exp))
    }

    /// Exact determinant converted to `f64`.
    ///
    /// Requires the `exact` Cargo feature.
    ///
    /// Computes the exact determinant with the same integer-scaled core used by
    /// [`det_exact`](Self::det_exact), then converts the exact scaled integer
    /// result to `f64` only if the result is exactly representable as a finite
    /// binary64 value. The candidate conversion follows IEEE 754
    /// round-to-nearest, ties-to-even, but is returned only when no rounding is
    /// required.
    ///
    /// When callers also need the exact value or may recover with explicit
    /// rounding, compute [`det_exact`](Self::det_exact) once and use
    /// [`crate::ExactF64Conversion`] on the returned [`BigRational`].
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let m = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
    /// let det = m.det_exact_f64()?;
    /// assert!((det - (-2.0)).abs() <= f64::EPSILON);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::DeterminantScaleOverflow`] if determinant scaling
    /// overflows the internal exponent representation.
    ///
    /// Returns [`LaError::Unrepresentable`] with
    /// [`crate::UnrepresentableReason::RequiresRounding`] if the determinant needs
    /// rounding to fit in a finite `f64`, or [`crate::UnrepresentableReason::NotFinite`]
    /// if even the rounded result would overflow.
    #[inline]
    pub fn det_exact_f64(&self) -> Result<f64, LaError> {
        let (det_int, total_exp) = exact_det_int_finite(self)?;
        dyadic_to_exact_f64(&det_int, i128::from(total_exp), None)
    }

    /// Exact determinant rounded to `f64`.
    ///
    /// Requires the `exact` Cargo feature.
    ///
    /// Computes the exact determinant with the same integer-scaled core used by
    /// [`det_exact`](Self::det_exact), then rounds the exact value to a finite
    /// binary64 value using IEEE 754 round-to-nearest, ties-to-even. Unlike
    /// [`det_exact_f64`](Self::det_exact_f64), this method is intentionally lossy
    /// and may round dyadic determinants that exceed binary64 precision or
    /// underflow its range. Determinants of finite binary64 entries are always
    /// dyadic, but need not themselves be representable in binary64.
    ///
    /// # Examples
    /// ```
    /// use core::assert_matches;
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let m = Matrix::<2>::try_from_rows([
    ///     [1.0 + f64::EPSILON, 0.0],
    ///     [0.0, 1.0 - f64::EPSILON],
    /// ])?;
    ///
    /// assert_matches!(
    ///     m.det_exact_f64(),
    ///     Err(LaError::Unrepresentable {
    ///         index: None,
    ///         reason: UnrepresentableReason::RequiresRounding,
    ///         ..
    ///     })
    /// );
    /// assert_eq!(m.det_exact_rounded_f64()?.to_bits(), 1.0f64.to_bits());
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::DeterminantScaleOverflow`] if determinant scaling
    /// overflows the internal exponent representation.
    ///
    /// Returns [`LaError::Unrepresentable`] with [`crate::UnrepresentableReason::NotFinite`]
    /// if the determinant cannot be rounded to a finite `f64`.
    #[inline]
    pub fn det_exact_rounded_f64(&self) -> Result<f64, LaError> {
        let (det_int, total_exp) = exact_det_int_finite(self)?;
        dyadic_to_rounded_f64(&det_int, i128::from(total_exp), None)
    }

    /// Exact determinant sign using adaptive-precision arithmetic.
    ///
    /// Requires the `exact` Cargo feature.
    ///
    /// Returns [`DeterminantSign::Positive`], [`DeterminantSign::Negative`], or
    /// [`DeterminantSign::Zero`] according to the determinant that is exact for
    /// the stored binary64 entries. This cannot recover precision lost before
    /// matrix construction.
    ///
    /// For D ≤ 5, the floating-point expansion in [`Self::det_direct_with_errbound`] and the
    /// [strict sign test](crate::DeterminantWithErrorBound::certified_nonzero_sign)
    /// can certify a nonzero sign without allocation. If the bound is unavailable
    /// or inconclusive, or if the filter overflows, the integer fallback uses
    /// direct [`BigInt`] formulas through D = 4 and fraction-free Bareiss
    /// elimination from D = 5. At D = 5 this skips the direct API's rounded
    /// replay. D ≥ 6 skips the filter. No path constructs a rational determinant.
    ///
    /// # When to use
    ///
    /// Call this method directly when you need a definitive sign, including
    /// exact zero. Applying the filter yourself first would repeat work on
    /// fallback. For the determinant value, see [`Self::det_exact`].
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// let m = Matrix::<3>::try_from_rows([
    ///     [1.0, 2.0, 3.0],
    ///     [4.0, 5.0, 6.0],
    ///     [7.0, 8.0, 9.0],
    /// ])?;
    /// // This matrix is singular (row 3 = 2 × row 2 − row 1 in exact arithmetic).
    /// assert_eq!(m.det_sign_exact(), DeterminantSign::Zero);
    ///
    /// assert_eq!(Matrix::<3>::identity().det_sign_exact(), DeterminantSign::Positive);
    /// # Ok::<(), LaError>(())
    /// ```
    #[inline]
    pub fn det_sign_exact(&self) -> DeterminantSign {
        if let Some(sign) = self.det_sign_filter() {
            return sign;
        }

        cold_path();
        let (det_int, _) = scaled_det_int_finite(self);
        DeterminantSign::from_integer_sign(det_int.sign())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::test_support::{assert_unrepresentable, f64_to_big_rational, hilbert};
    use crate::{
        ArithmeticOperation, ExactF64Conversion, NonFiniteLocation, NonFiniteOrigin,
        UnrepresentableReason,
    };
    use core::assert_matches;
    use num_traits::Signed;
    use pastey::paste;

    // -----------------------------------------------------------------------
    // D=4 determinant regression
    #[test]
    fn det4_matches_bareiss_across_sparse_wide_and_singular_inputs() {
        let coefficients = [
            [11_i32, 2, -3, 4],
            [2, 13, 5, -1],
            [3, -2, 17, 6],
            [-1, 4, 2, 19],
        ];
        for shift in [0_u32, 80, 256, 1024] {
            for mask in 0..16_u8 {
                let mut rows: [[BigInt; 4]; 4] = from_fn(|i| {
                    from_fn(|j| {
                        if i == 0 && mask & (1 << j) == 0 {
                            BigInt::from(0)
                        } else {
                            (BigInt::from(coefficients[i][j]) << shift) + BigInt::from(i + j)
                        }
                    })
                });
                for variant in 0..3 {
                    if variant == 1 {
                        rows.swap(0, 2);
                    } else if variant == 2 {
                        rows[1] = rows[0].clone();
                    }
                    let mut eliminated = rows.clone();
                    let expected =
                        match bareiss_forward_eliminate::<_, false>(&mut eliminated, None) {
                            BareissResult::Upper { odd_swaps } => {
                                let det = take(&mut eliminated[3][3]);
                                if odd_swaps { -det } else { det }
                            }
                            BareissResult::Singular { .. } => BigInt::from(0),
                        };
                    assert_eq!(
                        det4_big_int(&rows),
                        expected,
                        "shift={shift}, mask={mask}, variant={variant}"
                    );
                }
            }
        }
    }

    // -----------------------------------------------------------------------
    // Macro-generated per-dimension tests (D=2..5)
    // -----------------------------------------------------------------------

    macro_rules! gen_exact_identity_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<exact_identity_paths_ $d d>]() {
                    let matrix = Matrix::<$d>::identity();
                    let one = BigRational::from_integer(BigInt::from(1));

                    assert_eq!(matrix.det_exact().unwrap(), one);
                    assert_eq!(matrix.det_exact_f64().unwrap().to_bits(), 1.0_f64.to_bits());
                    assert_eq!(
                        matrix.det_exact_rounded_f64().unwrap().to_bits(),
                        1.0_f64.to_bits()
                    );
                    assert_eq!(matrix.det_sign_exact(), DeterminantSign::Positive);
                }
            }
        };
    }

    gen_exact_identity_tests!(2);
    gen_exact_identity_tests!(3);
    gen_exact_identity_tests!(4);
    gen_exact_identity_tests!(5);

    /// For D ≤ 5, `det_exact_f64` should agree with `det_direct` on matrices
    /// whose exact determinant is representable in f64.
    macro_rules! gen_det_exact_f64_agrees_with_det_direct {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<det_exact_f64_agrees_with_det_direct_ $d d>]() {
                    // Power-of-two diagonal entries make the determinant
                    // exactly representable in binary64.
                    let mut rows = [[0.0f64; $d]; $d];
                    let mut value = 2.0;
                    for (i, row) in rows.iter_mut().enumerate() {
                        row[i] = value;
                        value *= 2.0;
                    }
                    let m = Matrix::<$d>::try_from_rows(rows).unwrap();
                    let exact = m.det_exact_f64().unwrap();
                    let direct = m.det_direct().unwrap().unwrap();
                    assert_eq!(exact.to_bits(), direct.to_bits());
                }
            }
        };
    }

    gen_det_exact_f64_agrees_with_det_direct!(2);
    gen_det_exact_f64_agrees_with_det_direct!(3);
    gen_det_exact_f64_agrees_with_det_direct!(4);
    gen_det_exact_f64_agrees_with_det_direct!(5);

    #[test]
    fn det_sign_exact_d0_is_positive() {
        assert_eq!(
            Matrix::<0>::zero().det_sign_exact(),
            DeterminantSign::Positive
        );
    }

    #[test]
    fn det_sign_exact_d1_positive() {
        let m = Matrix::<1>::try_from_rows([[42.0]]).unwrap();
        assert_eq!(m.det_sign_exact(), DeterminantSign::Positive);
    }

    #[test]
    fn det_sign_exact_d1_negative() {
        let m = Matrix::<1>::try_from_rows([[-3.5]]).unwrap();
        assert_eq!(m.det_sign_exact(), DeterminantSign::Negative);
    }

    #[test]
    fn det_sign_exact_d1_zero() {
        let m = Matrix::<1>::try_from_rows([[0.0]]).unwrap();
        assert_eq!(m.det_sign_exact(), DeterminantSign::Zero);
    }

    #[test]
    fn det_sign_exact_singular_duplicate_rows() {
        let m = Matrix::<3>::try_from_rows([
            [1.0, 2.0, 3.0],
            [4.0, 5.0, 6.0],
            [1.0, 2.0, 3.0], // duplicate of row 0
        ])
        .unwrap();
        assert_eq!(m.det_sign_exact(), DeterminantSign::Zero);
    }

    #[test]
    fn det_sign_exact_singular_linear_combination() {
        // Row 2 = row 0 + row 1 in exact arithmetic.
        let m = Matrix::<3>::try_from_rows([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [5.0, 7.0, 9.0]])
            .unwrap();
        assert_eq!(m.det_sign_exact(), DeterminantSign::Zero);
    }

    #[test]
    fn det_sign_exact_negative_det_row_swap() {
        // Swapping two rows of the identity negates the determinant.
        let m = Matrix::<3>::try_from_rows([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
            .unwrap();
        assert_eq!(m.det_sign_exact(), DeterminantSign::Negative);
    }

    #[test]
    fn det_sign_exact_negative_det_known() {
        // det([[1,2],[3,4]]) = 1*4 - 2*3 = -2
        let m = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]]).unwrap();
        assert_eq!(m.det_sign_exact(), DeterminantSign::Negative);
    }

    #[test]
    fn det_sign_exact_agrees_with_det_for_spd() {
        // SPD matrix → positive determinant.
        let m = Matrix::<3>::try_from_rows([[4.0, 2.0, 0.0], [2.0, 5.0, 1.0], [0.0, 1.0, 3.0]])
            .unwrap();
        assert_eq!(m.det_sign_exact(), DeterminantSign::Positive);
        assert!(m.det().unwrap() > 0.0);
    }

    /// Near-singular matrix with an exact perturbation.
    ///
    /// The base matrix `[[1,2,3],[4,5,6],[7,8,9]]` is exactly singular (rows in
    /// arithmetic progression).  Adding `2^-50` to entry (0,0) makes
    /// `det = 2^-50 × cofactor(0,0) = 2^-50 × (5×9 − 6×8) = −3 × 2^-50 < 0`.
    /// Both f64 `det_direct()` and `det_sign_exact()` should agree here.
    #[test]
    fn det_sign_exact_near_singular_perturbation() {
        let perturbation = f64::from_bits(0x3CD0_0000_0000_0000); // 2^-50
        let m = Matrix::<3>::try_from_rows([
            [1.0 + perturbation, 2.0, 3.0],
            [4.0, 5.0, 6.0],
            [7.0, 8.0, 9.0],
        ])
        .unwrap();
        // Exact: det = perturbation × (5×9 − 6×8) = perturbation × (−3) < 0.
        assert_eq!(m.det_sign_exact(), DeterminantSign::Negative);
    }

    #[test]
    fn det_sign_exact_subnormal_entries() {
        // Subnormal f64 values should convert losslessly.
        let tiny = 5e-324_f64; // smallest positive subnormal
        assert!(tiny.is_subnormal());

        let m = Matrix::<2>::try_from_rows([[tiny, 0.0], [0.0, tiny]]).unwrap();
        // det = tiny^2 > 0
        assert_eq!(m.det_sign_exact(), DeterminantSign::Positive);
    }

    #[test]
    fn det_sign_exact_falls_back_when_subnormal_rounding_reverses_direct_sign() {
        let scale = 2.0_f64.powi(-360);
        let matrix = Matrix::<3>::try_from_rows([
            [-5.0 * scale, 3.0 * scale, 6.0 * scale],
            [0.0, -7.0 * scale, -7.0 * scale],
            [2.0 * scale, -3.0 * scale, -4.0 * scale],
        ])
        .unwrap();

        assert_eq!(
            matrix.det_direct().unwrap().unwrap().to_bits(),
            (-f64::from_bits(1)).to_bits()
        );
        assert_eq!(matrix.det_direct_with_errbound(), Ok(None));
        assert!(matrix.det_exact().unwrap().is_positive());
        assert_eq!(matrix.det_sign_exact(), DeterminantSign::Positive);
    }

    #[test]
    fn det_sign_exact_falls_back_for_bit_exact_underflow_counterexample() {
        let matrix = Matrix::<3>::try_from_rows([
            [
                f64::from_bits(9_218_868_437_227_405_311),
                f64::from_bits(13_830_554_455_654_793_216),
                0.0,
            ],
            [
                f64::from_bits(6_790_500_848_393_242_208),
                f64::from_bits(2_184_621_143_747_520_227),
                f64::from_bits(2_187_555_472_467_513_745),
            ],
            [
                0.0,
                f64::from_bits(2_184_859_204_554_904_434),
                f64::from_bits(2_184_762_736_385_916_910),
            ],
        ])
        .unwrap();

        assert!(matrix.det_direct().unwrap().unwrap().is_sign_positive());
        assert_eq!(matrix.det_direct_with_errbound(), Ok(None));
        assert!(matrix.det_exact().unwrap().is_negative());
        assert_eq!(matrix.det_sign_exact(), DeterminantSign::Negative);
    }

    #[test]
    fn det_sign_exact_pivot_needed_5x5() {
        // Permutation matrix with a single swap (rows 0↔1) → det = −1.
        let m = Matrix::<5>::try_from_rows([
            [0.0, 1.0, 0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.0],
        ])
        .unwrap();
        assert_eq!(m.det_sign_filter(), Some(DeterminantSign::Negative));
        assert_eq!(m.det_sign_exact(), DeterminantSign::Negative);

        // Force Bareiss pivoting with a negative determinant too small to
        // survive rounding to binary64, even with exact product replay.
        let mut rows = m.into_rows();
        rows[3][3] = f64::from_bits(1);
        rows[4][4] = 0.5;
        let tiny = Matrix::try_from_rows(rows).unwrap();
        assert_eq!(tiny.det_sign_filter(), None);
        assert_eq!(tiny.det_sign_exact(), DeterminantSign::Negative);
    }

    #[test]
    fn det_sign_exact_5x5_known() {
        // det of a permutation matrix with two swaps = +1 (even permutation).
        let m = Matrix::<5>::try_from_rows([
            [0.0, 1.0, 0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.0],
        ])
        .unwrap();
        // Two transpositions → even permutation → det = +1
        assert_eq!(m.det_sign_exact(), DeterminantSign::Positive);
    }

    #[test]
    fn determinant_scale_exp_accepts_reconstructed_row_sum() {
        assert_eq!(determinant_scale_exp::<4>(-4296, -1074), Ok(-4296));
        assert_eq!(determinant_scale_exp::<4>(0, -1074), Ok(0));
        assert_eq!(determinant_scale_exp::<0>(0, 0), Ok(0));
    }

    #[test]
    fn determinant_scale_exp_rejects_positive_overflow() {
        let total = i64::from(i32::MAX) + 1;
        let error = determinant_scale_exp::<3_000_000>(total, 1023).unwrap_err();
        assert_eq!(
            error,
            LaError::DeterminantScaleOverflow {
                dim: 3_000_000,
                min_exponent: 1023,
                total_exponent: Some(total),
            }
        );
        assert!(
            error
                .to_string()
                .contains("row exponent sum 2147483648 is outside the i32 range")
        );
    }

    #[test]
    fn determinant_scale_exp_rejects_negative_overflow() {
        let total = -1074 * 3_000_000_i64;
        assert_eq!(
            determinant_scale_exp::<3_000_000>(total, -1074),
            Err(LaError::DeterminantScaleOverflow {
                dim: 3_000_000,
                min_exponent: -1074,
                total_exponent: Some(total),
            })
        );
    }

    // -----------------------------------------------------------------------
    // Exact scaled-integer determinant tests
    // -----------------------------------------------------------------------

    #[test]
    fn exact_det_int_d0() {
        let m = Matrix::<0>::zero();
        let (det, exp) = exact_det_int_finite(&m).unwrap();
        assert_eq!(det, BigInt::from(1));
        assert_eq!(exp, 0);
    }

    /// Table-driven coverage of the D=1 fast-path: each 1×1 matrix
    /// decomposes to `(±mant, exp)` directly.  Includes an integer, zero,
    /// a negative fractional, and a positive fractional case — the
    /// combinations that exercise the sign handling, the all-zero early
    /// return, trailing-zero stripping, and negative exponent scaling.
    #[test]
    fn exact_det_int_d1_cases() {
        let cases: &[(f64, i64, i32)] = &[
            // (input, expected_det_int, expected_exp)
            (7.0, 7, 0),    // integer → (7, 0)
            (0.0, 0, 0),    // all-zero early return → (0, 0)
            (-3.5, -7, -1), // -3.5 = -7 × 2^(-1)
            (0.5, 1, -1),   // 0.5  =  1 × 2^(-1)
        ];
        for &(input, expected_det_int, expected_exp) in cases {
            let m = Matrix::<1>::try_from_rows([[input]]).unwrap();
            let (det, exp) = exact_det_int_finite(&m).unwrap();
            assert_eq!(
                det,
                BigInt::from(expected_det_int),
                "det_int for input={input}"
            );
            assert_eq!(exp, expected_exp, "exp for input={input}");
        }
    }

    #[test]
    fn exact_det_int_d2_known() {
        // det([[1,2],[3,4]]) = -2
        let m = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]]).unwrap();
        let (det_int, total_exp) = exact_det_int_finite(&m).unwrap();
        // Reconstruct and verify.
        let det = dyadic_to_rational(det_int, total_exp);
        assert_eq!(det, BigRational::from_integer(BigInt::from(-2)));
    }

    #[test]
    fn exact_det_int_all_zeros() {
        let m = Matrix::<3>::zero();
        let (det, _) = exact_det_int_finite(&m).unwrap();
        assert_eq!(det, BigInt::from(0));
    }

    #[test]
    fn exact_det_int_fractional_entries() {
        // Entries with negative exponents: 0.5 = 1×2^(-1), 0.25 = 1×2^(-2).
        // det([[0.5, 0.25], [1.0, 1.0]]) = 0.5×1.0 − 0.25×1.0 = 0.25
        let m = Matrix::<2>::try_from_rows([[0.5, 0.25], [1.0, 1.0]]).unwrap();
        let (det_int, total_exp) = exact_det_int_finite(&m).unwrap();
        let det = dyadic_to_rational(det_int, total_exp);
        assert_eq!(det, BigRational::new(BigInt::from(1), BigInt::from(4)));
    }

    #[test]
    fn exact_det_int_d3_direct_expansion_handles_zero_diagonal() {
        // A zero diagonal entry does not require pivoting in the direct D=3 expansion.
        let m = Matrix::<3>::try_from_rows([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
            .unwrap();
        let (det_int, total_exp) = exact_det_int_finite(&m).unwrap();
        let det = dyadic_to_rational(det_int, total_exp);
        assert_eq!(det, BigRational::from_integer(BigInt::from(-1)));
    }

    // -----------------------------------------------------------------------
    // Public exact determinant wrapper tests
    // -----------------------------------------------------------------------

    #[test]
    fn det_exact_d1_returns_entry() {
        let det = Matrix::<1>::try_from_rows([[7.0]])
            .unwrap()
            .det_exact()
            .unwrap();
        assert_eq!(det, f64_to_big_rational(7.0));
    }

    #[test]
    fn det_exact_d3_direct_expansion_handles_zero_diagonal() {
        // Direct D=3 expansion handles a zero diagonal entry without pivoting.
        let m = Matrix::<3>::try_from_rows([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
            .unwrap();
        let det = m.det_exact().unwrap();
        // det of this permutation matrix = -1
        assert_eq!(det, BigRational::from_integer(BigInt::from(-1)));
    }

    #[test]
    fn det_exact_d3_singular_zero_column_returns_zero() {
        // A zero column makes the direct D=3 determinant exactly zero.
        let m = Matrix::<3>::try_from_rows([[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
            .unwrap();
        let det = m.det_exact().unwrap();
        assert_eq!(det, BigRational::from_integer(BigInt::from(0)));
    }

    #[test]
    fn overflowing_determinant_has_exact_sign_but_no_finite_f64_conversion() {
        // The exact determinant is big² > 0, beyond the binary64 range.
        let big = f64::MAX / 2.0;
        let m = Matrix::<3>::try_from_rows([[0.0, 0.0, 1.0], [big, 0.0, 1.0], [0.0, big, 1.0]])
            .unwrap();
        assert_eq!(m.det_sign_exact(), DeterminantSign::Positive);
        assert_unrepresentable(&m.det_exact_f64(), None, UnrepresentableReason::NotFinite);
        assert_unrepresentable(
            &m.det_exact_rounded_f64(),
            None,
            UnrepresentableReason::NotFinite,
        );
    }

    // -----------------------------------------------------------------------
    // det_exact: dimension-specific tests
    // -----------------------------------------------------------------------

    #[test]
    fn det_exact_d0_is_one() {
        let det = Matrix::<0>::zero().det_exact().unwrap();
        assert_eq!(det, BigRational::from_integer(BigInt::from(1)));
    }

    #[test]
    fn det_exact_known_2x2() {
        // det([[1,2],[3,4]]) = 1*4 - 2*3 = -2
        let m = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]]).unwrap();
        let det = m.det_exact().unwrap();
        assert_eq!(det, BigRational::from_integer(BigInt::from(-2)));
    }

    #[test]
    fn det_exact_known_dense_4x4() {
        let m = Matrix::<4>::try_from_rows([
            [4.0, 1.0, 3.0, 2.0],
            [0.0, 5.0, 2.0, 1.0],
            [7.0, 2.0, 6.0, 3.0],
            [1.0, 8.0, 4.0, 9.0],
        ])
        .unwrap();

        assert_eq!(
            m.det_exact(),
            Ok(BigRational::from_integer(BigInt::from(92)))
        );
    }

    #[test]
    fn det_exact_singular_returns_zero() {
        // Rows in arithmetic progression → exactly singular.
        let m = Matrix::<3>::try_from_rows([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]])
            .unwrap();
        let det = m.det_exact().unwrap();
        assert_eq!(det, BigRational::from_integer(BigInt::from(0)));
    }

    #[test]
    fn det_exact_near_singular_perturbation() {
        // Same 2^-50 perturbation case: exact det = -3 × 2^-50.
        let perturbation = f64::from_bits(0x3CD0_0000_0000_0000); // 2^-50
        let m = Matrix::<3>::try_from_rows([
            [1.0 + perturbation, 2.0, 3.0],
            [4.0, 5.0, 6.0],
            [7.0, 8.0, 9.0],
        ])
        .unwrap();
        let det = m.det_exact().unwrap();
        // det should be exactly -3 × 2^-50.
        let expected = BigRational::new(BigInt::from(-3), BigInt::from(1u64 << 50));
        assert_eq!(det, expected);
    }

    #[test]
    fn det_exact_5x5_permutation() {
        // Single swap (rows 0↔1) → det = -1.
        let m = Matrix::<5>::try_from_rows([
            [0.0, 1.0, 0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.0],
        ])
        .unwrap();
        let det = m.det_exact().unwrap();
        assert_eq!(det, BigRational::from_integer(BigInt::from(-1)));
    }

    // -----------------------------------------------------------------------
    // det_exact_f64: dimension-specific tests
    // -----------------------------------------------------------------------

    #[test]
    fn det_exact_f64_known_2x2() {
        let m = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]]).unwrap();
        let det = m.det_exact_f64().unwrap();
        assert!((det - (-2.0)).abs() <= f64::EPSILON);
    }

    #[test]
    fn det_exact_f64_underflow_returns_err_for_nonzero_exact_result() {
        let tiny = f64::from_bits(1);
        let m = Matrix::<2>::try_from_rows([[tiny, 0.0], [0.0, tiny]]).unwrap();

        assert!(m.det_exact().unwrap().is_positive());
        assert_unrepresentable(
            &m.det_exact_f64(),
            None,
            UnrepresentableReason::RequiresRounding,
        );
    }

    #[test]
    fn det_exact_f64_rejects_inexact_rounding() {
        let m = Matrix::<2>::try_from_rows([[1.0 + f64::EPSILON, 0.0], [0.0, 1.0 - f64::EPSILON]])
            .unwrap();

        assert_eq!(
            m.det_exact(),
            Ok(BigRational::new(
                (BigInt::from(1_u128) << 104_u32) - BigInt::from(1),
                BigInt::from(1_u128 << 104),
            ))
        );
        assert_unrepresentable(
            &m.det_exact_f64(),
            None,
            UnrepresentableReason::RequiresRounding,
        );
    }

    #[test]
    fn det_exact_f64_accepts_max_finite_binary64() {
        let m = Matrix::<1>::try_from_rows([[f64::MAX]]).unwrap();

        assert_eq!(m.det_exact_f64().unwrap().to_bits(), f64::MAX.to_bits());
    }

    /// Determinant of the large-entry 3×3 is roughly `big^3`, which
    /// overflows `f64`. `det_direct()` therefore reports a computed
    /// [`LaError::NonFinite`], the fast filter inside `det_sign_exact`
    /// treats that as inconclusive, and the direct `BigInt` fallback resolves
    /// the positive sign correctly. `det_exact_f64` must report `Unrepresentable`.
    #[test]
    fn det_sign_exact_large_entries_3x3_positive() {
        let big = f64::MAX / 2.0;
        let a = Matrix::<3>::try_from_rows([[big, 1.0, 1.0], [1.0, big, 1.0], [1.0, 1.0, big]])
            .unwrap();
        // Fast filter is inconclusive (big^3 overflows f64 to +∞), so
        // this exercises the direct `BigInt` cold path.
        assert_matches!(
            a.det_direct(),
            Err(LaError::NonFinite {
                location: NonFiniteLocation::Scalar,
                origin: NonFiniteOrigin::Computation {
                    operation: ArithmeticOperation::Determinant,
                    ..
                },
                ..
            })
        );
        assert_eq!(a.det_sign_exact(), DeterminantSign::Positive);
        // Cross-validate: the exact `BigRational` determinant must agree
        // on sign with `det_sign_exact`, and `det_exact_f64` must reject the
        // conversion (the value is representable in BigRational but far exceeds f64).
        assert!(a.det_exact().unwrap().is_positive());
        assert_unrepresentable(&a.det_exact_f64(), None, UnrepresentableReason::NotFinite);
    }

    /// Hilbert matrices are symmetric positive-definite, so
    /// `det_sign_exact` must return [`DeterminantSign::Positive`] for every D.
    /// For D=2..=5 the floating-point estimate certifies the sign despite
    /// the small Hilbert determinant. D=6 goes straight to Bareiss.
    macro_rules! gen_det_sign_exact_hilbert_positive_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<det_sign_exact_hilbert_positive_ $d d>]() {
                    let h = hilbert::<$d>();
                    let expected_filter = ($d <= 5).then_some(DeterminantSign::Positive);
                    assert_eq!(h.det_sign_filter(), expected_filter);
                    assert_eq!(h.det_sign_exact(), DeterminantSign::Positive);
                }
            }
        };
    }

    gen_det_sign_exact_hilbert_positive_tests!(2);
    gen_det_sign_exact_hilbert_positive_tests!(3);
    gen_det_sign_exact_hilbert_positive_tests!(4);
    gen_det_sign_exact_hilbert_positive_tests!(5);
    gen_det_sign_exact_hilbert_positive_tests!(6);

    // -----------------------------------------------------------------------
    // A 1×1 determinant exercises the complete binary64-to-rational path.
    // -----------------------------------------------------------------------

    fn scalar_determinant(value: f64) -> BigRational {
        Matrix::try_from_rows([[value]])
            .unwrap()
            .det_exact()
            .unwrap()
    }

    #[test]
    fn det_exact_1x1_scalar_cases() {
        let cases = [
            ("positive zero", 0.0, 0, 1),
            ("negative zero", -0.0, 0, 1),
            ("one", 1.0, 1, 1),
            ("negative one", -1.0, -1, 1),
            ("half", 0.5, 1, 2),
            ("quarter", 0.25, 1, 4),
            ("negative three and a half", -3.5, -7, 2),
            ("integer", 42.0, 42, 1),
            ("power of two", 1024.0, 1024, 1),
        ];

        for (label, value, numerator, denominator) in cases {
            assert_eq!(
                scalar_determinant(value),
                BigRational::new(BigInt::from(numerator), BigInt::from(denominator)),
                "{label}"
            );
        }
    }

    #[test]
    fn det_exact_1x1_subnormal() {
        let tiny = 5e-324_f64; // smallest positive subnormal
        assert!(tiny.is_subnormal());
        let r = scalar_determinant(tiny);
        // 5e-324 = 1 × 2^(-1074)
        assert_eq!(
            r,
            BigRational::new(BigInt::from(1), BigInt::from(1u32) << 1074u32)
        );
    }

    #[test]
    fn det_exact_1x1_already_lowest_terms() {
        // 0.5 should produce numer=1, denom=2 (already reduced).
        let r = scalar_determinant(0.5);
        assert_eq!(*r.numer(), BigInt::from(1));
        assert_eq!(*r.denom(), BigInt::from(2));
    }

    #[test]
    fn det_exact_1x1_round_trip() {
        let values = [
            -0.0,
            0.0,
            1.0,
            -1.0,
            0.5,
            0.25,
            0.1,
            42.0,
            -3.5,
            1e10,
            1e-10,
            f64::MAX / 2.0,
            f64::MIN_POSITIVE,
            5e-324,
        ];
        for &v in &values {
            let r = scalar_determinant(v);
            assert_eq!(r, f64_to_big_rational(v));
            let back = r.try_to_f64().unwrap();
            // Rational zero has no sign.
            let expected = if v == 0.0 { 0.0 } else { v };
            assert_eq!(
                expected.to_bits(),
                back.to_bits(),
                "round-trip failed for {v}: got {back}"
            );
        }
    }
}
