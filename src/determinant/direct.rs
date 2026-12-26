#![forbid(unsafe_code)]

//! Closed-form determinants through order five, sign filtering and LU dispatch.

use core::hint::cold_path;

use super::scaled_product::diagonal_product;
use super::{DeterminantWithErrorBound, det5};
use crate::{
    ArithmeticOperation, ERR_COEFF_2, ERR_COEFF_3, ERR_COEFF_4, LaError, Matrix, Tolerance,
};

/// Rounded arithmetic result together with proof that gradual underflow could
/// not have changed that operation's result.
///
/// The determinant filter may only use its relative-error coefficients while
/// every rounded operation in both the determinant and absolute-Leibniz trees
/// stays in the normal range. Exact structural zeros are safe; cancellation to
/// zero is conservatively treated as inconclusive.
#[derive(Clone, Copy, Debug, PartialEq)]
struct FilterArithmetic<const TRACK_UNDERFLOW: bool> {
    value: f64,
    underflow_safe: bool,
}

impl<const TRACK_UNDERFLOW: bool> FilterArithmetic<TRACK_UNDERFLOW> {
    /// Return whether a rounded result is normal or non-finite.
    ///
    /// A single exponent-field test keeps the overwhelmingly common normal
    /// path cheap. Callers inspect operands only when the result is zero or
    /// subnormal so they can distinguish structural zero from range loss.
    #[expect(
        clippy::inline_always,
        reason = "determinant hot-path specialization must eliminate unused safety state"
    )]
    #[inline(always)]
    const fn has_nonzero_exponent(value: f64) -> bool {
        value.to_bits() & 0x7ff0_0000_0000_0000 != 0
    }

    /// Ordinary floating-point multiplication.
    #[expect(
        clippy::inline_always,
        reason = "determinant hot-path specialization must eliminate unused safety state"
    )]
    #[inline(always)]
    const fn multiply(lhs: f64, rhs: f64) -> Self {
        let value = lhs * rhs;
        Self {
            value,
            underflow_safe: !TRACK_UNDERFLOW
                || Self::has_nonzero_exponent(value)
                || lhs == 0.0
                || rhs == 0.0,
        }
    }

    /// Ordinary addition of the non-negative terms used by the error-bound tree.
    #[expect(
        clippy::inline_always,
        reason = "determinant hot-path specialization must eliminate unused safety state"
    )]
    #[inline(always)]
    const fn add_non_negative(lhs: f64, rhs: f64) -> Self {
        let value = lhs + rhs;
        Self {
            value,
            underflow_safe: !TRACK_UNDERFLOW
                || Self::has_nonzero_exponent(value)
                || (lhs == 0.0 && rhs == 0.0),
        }
    }

    /// Fused multiply-add.
    #[expect(
        clippy::inline_always,
        reason = "determinant hot-path specialization must eliminate unused safety state"
    )]
    #[inline(always)]
    const fn mul_add(lhs: f64, rhs: f64, addend: f64) -> Self {
        let value = lhs.mul_add(rhs, addend);
        Self {
            value,
            underflow_safe: !TRACK_UNDERFLOW
                || Self::has_nonzero_exponent(value)
                || ((lhs == 0.0 || rhs == 0.0) && addend == 0.0),
        }
    }
}

/// A finite D=4 matrix proven safe for shared-minor determinant and permanent
/// evaluation.
///
/// Construction proves both the fixed dimension and that every coefficient in
/// the first two rows is non-zero. The latter makes every shared 2×2 minor part
/// of an active Leibniz term, so the dense kernel cannot evaluate an overflowing
/// minor solely for a mathematically absent term.
#[repr(transparent)]
#[derive(Clone, Copy)]
struct Det4SharedMinorInput<'a, const D: usize> {
    matrix: &'a Matrix<D>,
}

impl<'a, const D: usize> Det4SharedMinorInput<'a, D> {
    /// Parse a matrix into the shared-minor D=4 domain.
    ///
    /// `None` selects the guarded determinant path; it does not represent an
    /// invalid public matrix.
    #[expect(
        clippy::inline_always,
        reason = "the D=4 determinant hot path must eliminate its proof wrapper"
    )]
    #[inline(always)]
    const fn try_new(matrix: &'a Matrix<D>) -> Option<Self> {
        if D != 4 {
            return None;
        }

        let r = matrix.as_rows();
        let shared_minors_are_active = (r[0][0] != 0.0)
            && (r[0][1] != 0.0)
            && (r[0][2] != 0.0)
            && (r[0][3] != 0.0)
            && (r[1][0] != 0.0)
            && (r[1][1] != 0.0)
            && (r[1][2] != 0.0)
            && (r[1][3] != 0.0);

        if shared_minors_are_active {
            Some(Self { matrix })
        } else {
            None
        }
    }
}

impl<const D: usize> Matrix<D> {
    /// Closed-form determinant for dimensions 0–5, bypassing LU factorization.
    ///
    /// Returns `Ok(Some(det))` for a finite result through D = 5 and
    /// `Ok(None)` for D ≥ 6. The empty determinant (D = 0) is `1.0`.
    /// Triangular 3×3 and 4×4 matrices use their diagonal product with
    /// exact replay near the range limits. At D = 5, an out-of-range scale
    /// or inconclusive sign triggers exact summation of the signed products
    /// on the stack and one final rounding. The floating-point formulas use fused
    /// multiply-add where applicable. Cancellation or underflow can change
    /// the sign of an uncertified estimate. Use the
    /// [estimate and bound](Self::det_direct_with_errbound) to test its sign.
    ///
    /// For a determinant that works for any dimension (including an LU fallback),
    /// use [`det`](Self::det).
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let m = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
    /// assert_eq!(m.det_direct()?, Some(-2.0));
    ///
    /// // D = 0 is the empty product.
    /// assert_eq!(Matrix::<0>::zero().det_direct()?, Some(1.0));
    ///
    /// assert_eq!(Matrix::<5>::identity().det_direct()?, Some(1.0));
    /// assert!(Matrix::<6>::identity().det_direct()?.is_none());
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::NonFinite`] when the closed-form determinant overflows
    /// to NaN or infinity.
    #[expect(
        clippy::inline_always,
        reason = "keep the measured 3×3 closed form inlined alongside the triangular range check"
    )]
    #[inline(always)]
    pub const fn det_direct(&self) -> Result<Option<f64>, LaError> {
        if D == 5 {
            return match det5::direct(self) {
                Ok(pair) => Ok(Some(pair.determinant)),
                Err(error) => Err(error),
            };
        }
        if self.use_triangular_product() {
            return match diagonal_product(self.as_rows(), false) {
                Some(det) => Ok(Some(det)),
                None => Err(LaError::non_finite_computation_scalar(
                    ArithmeticOperation::Determinant,
                )),
            };
        }
        let Some(det) = self.det_direct_arithmetic::<false>() else {
            cold_path();
            return Ok(None);
        };

        Self::computed_scalar_result(ArithmeticOperation::Determinant, det.value)
    }

    /// For triangular 3×3 and 4×4 matrices, only the diagonal contributes.
    /// A cofactor could overflow or underflow before the remaining entries
    /// restore its scale. D ≤ 2 already needs at most one product per term.
    #[inline]
    const fn use_triangular_product(&self) -> bool {
        if D != 3 && D != 4 {
            return false;
        }
        let rows = self.as_rows();
        let mut upper = true;
        let mut lower = true;
        let mut i = 1;
        while i < D {
            let mut j = 0;
            while j < i {
                upper &= rows[i][j] == 0.0;
                lower &= rows[j][i] == 0.0;
                if !upper && !lower {
                    return false;
                }
                j += 1;
            }
            i += 1;
        }
        true
    }

    /// Evaluate the closed-form determinant while certifying every rounded
    /// operation against gradual underflow.
    #[expect(
        clippy::inline_always,
        reason = "det_direct callers must eliminate unused filter-safety bookkeeping"
    )]
    #[inline(always)]
    const fn det_direct_arithmetic<const TRACK_UNDERFLOW: bool>(
        &self,
    ) -> Option<FilterArithmetic<TRACK_UNDERFLOW>> {
        let rows = self.as_rows();
        match D {
            0 => Some(FilterArithmetic {
                value: 1.0,
                underflow_safe: true,
            }),
            1 => Some(FilterArithmetic {
                value: rows[0][0],
                underflow_safe: true,
            }),
            2 => {
                let a = rows[0][0];
                let b = rows[0][1];
                let c = rows[1][0];
                let d = rows[1][1];
                let subtrahend = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(b, c);
                let mut det = FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(a, d, -subtrahend.value);
                det.underflow_safe &= subtrahend.underflow_safe;
                Some(det)
            }
            3 => Some(Self::det3_elements::<TRACK_UNDERFLOW>(
                [rows[0][0], rows[0][1], rows[0][2]],
                [rows[1][0], rows[1][1], rows[1][2]],
                [rows[2][0], rows[2][1], rows[2][2]],
            )),
            4 => {
                if !TRACK_UNDERFLOW && let Some(input) = Det4SharedMinorInput::try_new(self) {
                    return Some(FilterArithmetic {
                        value: Self::det4_dense_elements(input),
                        underflow_safe: true,
                    });
                }

                let mut det = if rows[0][3] == 0.0 {
                    FilterArithmetic {
                        value: 0.0,
                        underflow_safe: true,
                    }
                } else {
                    let c03 = Self::det3_elements::<TRACK_UNDERFLOW>(
                        [rows[1][0], rows[1][1], rows[1][2]],
                        [rows[2][0], rows[2][1], rows[2][2]],
                        [rows[3][0], rows[3][1], rows[3][2]],
                    );
                    let mut term =
                        FilterArithmetic::<TRACK_UNDERFLOW>::multiply(rows[0][3], c03.value);
                    term.value = -term.value;
                    term.underflow_safe &= c03.underflow_safe;
                    term
                };
                if rows[0][2] != 0.0 {
                    let c02 = Self::det3_elements::<TRACK_UNDERFLOW>(
                        [rows[1][0], rows[1][1], rows[1][3]],
                        [rows[2][0], rows[2][1], rows[2][3]],
                        [rows[3][0], rows[3][1], rows[3][3]],
                    );
                    let prior_safe = det.underflow_safe && c02.underflow_safe;
                    det = FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(
                        rows[0][2], c02.value, det.value,
                    );
                    det.underflow_safe &= prior_safe;
                }
                if rows[0][1] != 0.0 {
                    let c01 = Self::det3_elements::<TRACK_UNDERFLOW>(
                        [rows[1][0], rows[1][2], rows[1][3]],
                        [rows[2][0], rows[2][2], rows[2][3]],
                        [rows[3][0], rows[3][2], rows[3][3]],
                    );
                    let prior_safe = det.underflow_safe && c01.underflow_safe;
                    det = FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(
                        -rows[0][1],
                        c01.value,
                        det.value,
                    );
                    det.underflow_safe &= prior_safe;
                }
                if rows[0][0] != 0.0 {
                    let c00 = Self::det3_elements::<TRACK_UNDERFLOW>(
                        [rows[1][1], rows[1][2], rows[1][3]],
                        [rows[2][1], rows[2][2], rows[2][3]],
                        [rows[3][1], rows[3][2], rows[3][3]],
                    );
                    let prior_safe = det.underflow_safe && c00.underflow_safe;
                    det = FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(
                        rows[0][0], c00.value, det.value,
                    );
                    det.underflow_safe &= prior_safe;
                }

                Some(det)
            }
            _ => None,
        }
    }

    /// Evaluate the proof-bearing 4×4 cofactor expansion with shared 2×2 minors.
    ///
    /// When no intermediate undergoes gradual underflow, the rounding error is
    /// bounded by `ERR_COEFF_4 · p(|A|)`, where `p(|A|)` is the absolute Leibniz
    /// sum. Use [`Self::det_direct_with_errbound`] for the matching bound.
    #[expect(
        clippy::inline_always,
        reason = "the D=4 determinant hot path must inline its shared-minor expansion"
    )]
    #[inline(always)]
    const fn det4_dense_elements(input: Det4SharedMinorInput<'_, D>) -> f64 {
        let r = input.matrix.as_rows();
        let s23 = r[2][2].mul_add(r[3][3], -(r[2][3] * r[3][2]));
        let s13 = r[2][1].mul_add(r[3][3], -(r[2][3] * r[3][1]));
        let s12 = r[2][1].mul_add(r[3][2], -(r[2][2] * r[3][1]));
        let s03 = r[2][0].mul_add(r[3][3], -(r[2][3] * r[3][0]));
        let s02 = r[2][0].mul_add(r[3][2], -(r[2][2] * r[3][0]));
        let s01 = r[2][0].mul_add(r[3][1], -(r[2][1] * r[3][0]));

        let c00 = r[1][1].mul_add(s23, (-r[1][2]).mul_add(s13, r[1][3] * s12));
        let c01 = r[1][0].mul_add(s23, (-r[1][2]).mul_add(s03, r[1][3] * s02));
        let c02 = r[1][0].mul_add(s13, (-r[1][1]).mul_add(s03, r[1][3] * s01));
        let c03 = r[1][0].mul_add(s12, (-r[1][1]).mul_add(s02, r[1][2] * s01));

        r[0][0].mul_add(
            c00,
            (-r[0][1]).mul_add(c01, r[0][2].mul_add(c02, -(r[0][3] * c03))),
        )
    }

    /// Evaluate the dense 4×4 absolute permanent with shared 2×2 minors.
    ///
    /// The proof carried by `input` makes every shared minor part of an active
    /// Leibniz term. The caller separately establishes a wide exponent margin,
    /// so this branch-free kernel cannot hide gradual underflow or evaluate an
    /// overflowing minor for a mathematically absent term.
    #[expect(
        clippy::inline_always,
        reason = "the D=4 determinant filter must inline its shared-minor permanent"
    )]
    #[inline(always)]
    const fn det4_dense_abs_permanent_elements(input: Det4SharedMinorInput<'_, D>) -> f64 {
        let r = input.matrix.as_rows();
        let sp23 = (r[2][2] * r[3][3]).abs() + (r[2][3] * r[3][2]).abs();
        let sp13 = (r[2][1] * r[3][3]).abs() + (r[2][3] * r[3][1]).abs();
        let sp12 = (r[2][1] * r[3][2]).abs() + (r[2][2] * r[3][1]).abs();
        let sp03 = (r[2][0] * r[3][3]).abs() + (r[2][3] * r[3][0]).abs();
        let sp02 = (r[2][0] * r[3][2]).abs() + (r[2][2] * r[3][0]).abs();
        let sp01 = (r[2][0] * r[3][1]).abs() + (r[2][1] * r[3][0]).abs();

        let pc0 = r[1][3]
            .abs()
            .mul_add(sp12, r[1][2].abs().mul_add(sp13, r[1][1].abs() * sp23));
        let pc1 = r[1][3]
            .abs()
            .mul_add(sp02, r[1][2].abs().mul_add(sp03, r[1][0].abs() * sp23));
        let pc2 = r[1][3]
            .abs()
            .mul_add(sp01, r[1][1].abs().mul_add(sp03, r[1][0].abs() * sp13));
        let pc3 = r[1][2]
            .abs()
            .mul_add(sp01, r[1][1].abs().mul_add(sp02, r[1][0].abs() * sp12));

        r[0][3].abs().mul_add(
            pc3,
            r[0][2]
                .abs()
                .mul_add(pc2, r[0][1].abs().mul_add(pc1, r[0][0].abs() * pc0)),
        )
    }

    /// Compute a floating-point determinant using direct formulas or pivoted LU.
    ///
    /// This method calls [`Self::det_direct`] through D = 4. At D = 5 it tries
    /// a shared-minor expansion and accepts it only when its absolute error
    /// bound is less than 2^-37 times the estimate's magnitude. Otherwise,
    /// and always for D > 5, it uses [`Self::lu`] with zero pivot tolerance.
    /// The returned value carries no certificate and can differ from [`Lu::det`](crate::Lu::det).
    /// For a [bounded estimate](Self::det_direct_with_errbound) or a definitive
    /// sign, see the [adaptive guide](crate::guide::adaptive).
    ///
    /// For D ≥ 5, the zero-tolerance LU fallback returns
    /// [`LaError::Singular`] when elimination cannot produce a non-zero pivot.
    /// Floating-point elimination cannot in general distinguish an exactly
    /// singular matrix from a non-singular matrix whose intermediate pivot
    /// rounded to zero, so this method never converts that numerical failure into
    /// an exact `0.0` result.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let det = Matrix::<3>::identity().det()?;
    /// assert!((det - 1.0).abs() <= 1e-12);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// Near either range limit, [`Lu::det`](crate::Lu::det) rounds the exact product of its
    /// stored pivots once. Elimination intermediates and ordinary diagonal
    /// products remain subject to binary64 rounding.
    ///
    /// # Errors
    /// Returns [`LaError::Singular`] if the D ≥ 5 LU fallback cannot produce a
    /// non-zero pivot, including when a non-zero mathematical intermediate rounds
    /// to zero during elimination. Returns [`LaError::NonFinite`] if a D ≤ 4
    /// closed-form result is non-finite, if the LU fallback computes a
    /// non-finite factorization cell, or if its final product rounds to infinity.
    #[expect(
        clippy::inline_always,
        reason = "keep the small determinant guards inlined at the caller"
    )]
    #[inline(always)]
    pub fn det(self) -> Result<f64, LaError> {
        if D == 3 {
            let r = self.as_rows();
            // All three cofactors are active and (0, 1) and (1, 0) rule
            // out both triangular forms. The inlined det_direct call can
            // reduce to the dense expansion and its finite-result check.
            if r[0][0] != 0.0
                && r[0][1] != 0.0
                && r[0][2] != 0.0
                && r[1][0] != 0.0
                && let Some(det) = self.det_direct()?
            {
                return Ok(det);
            }
        } else if D == 5
            && let Some(det) = det5::guarded(&self)
        {
            return Ok(det);
        }
        self.det_general()
    }

    // Keep the full dispatch separate so inlining the guards does not
    // force the triangular, sparse and LU paths into every caller.
    #[inline]
    fn det_general(self) -> Result<f64, LaError> {
        if D <= 4
            && let Some(d) = self.det_direct()?
        {
            return Ok(d);
        }
        self.lu(Tolerance::ZERO)?.det()
    }

    /// Compute [`Self::det_direct`] and its certified absolute error bound together.
    ///
    /// For D ≤ 5, `Ok(Some(pair))` gives the estimate and its certified
    /// absolute error bound in one call. The bound covers the difference
    /// between the estimate and the exact determinant of the stored entries.
    /// For D = 0 or 1 the determinant is exact and the bound is zero.
    ///
    /// For D = 2 through 4, the bound uses the absolute Leibniz sum and
    /// [`ERR_COEFF_2`], [`ERR_COEFF_3`], or [`ERR_COEFF_4`]. For a triangular
    /// 3×3 or 4×4 matrix the absolute sum reduces to the magnitude of the
    /// diagonal product. A zero diagonal entry gives an exact zero bound
    /// in that case. Gradual underflow can invalidate this analysis and
    /// cause these dimensions to return `Ok(None)`.
    ///
    /// At D = 5 the shared-minor expansion uses a bound of 2^-42 times
    /// the computed fifth power of the largest entry magnitude. Exact replay
    /// bounds only the final rounding, including gradual underflow. D ≥ 6
    /// returns `Ok(None)`.
    ///
    /// Use [`DeterminantWithErrorBound::absolute_error_bound`] to extract the
    /// bound alone. The [sign test](DeterminantWithErrorBound::certified_nonzero_sign)
    /// can still be inconclusive when the estimate's magnitude is at most the
    /// bound. See the [adaptive guide](crate::guide::adaptive) for fallback.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let matrix = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
    /// let estimate = matrix.det_direct_with_errbound()?;
    /// assert_eq!(estimate.map(|value| value.determinant()), Some(-2.0));
    /// let bound = estimate.map(DeterminantWithErrorBound::absolute_error_bound);
    /// assert!(bound.is_some_and(|b| (0.0..1.0e-12).contains(&b)));
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::NonFinite`] if the determinant or bound computation
    /// produces NaN or infinity. If both fail, [`ArithmeticOperation::DeterminantErrorBound`]
    /// takes precedence over [`ArithmeticOperation::Determinant`]. A non-finite
    /// determinant remains an error even when underflow prevents certification.
    #[inline]
    pub const fn det_direct_with_errbound(
        &self,
    ) -> Result<Option<DeterminantWithErrorBound>, LaError> {
        if D == 5 {
            return match det5::direct(self) {
                Ok(pair) => Ok(Some(pair)),
                Err(error) => Err(error),
            };
        }
        if self.use_triangular_product() {
            // The absolute permanent is exactly |det|. Both trees reduce
            // to a single product, so they can share its rounded magnitude.
            let rows = self.as_rows();
            let Some(determinant) = diagonal_product(rows, false) else {
                return Err(LaError::non_finite_computation_scalar(
                    ArithmeticOperation::DeterminantErrorBound,
                ));
            };
            let mut i = 0;
            while determinant == 0.0 && i < D {
                if rows[i][i] == 0.0 {
                    return Ok(Some(DeterminantWithErrorBound {
                        determinant,
                        absolute_error_bound: 0.0,
                    }));
                }
                i += 1;
            }
            let coefficient = if D == 3 { ERR_COEFF_3 } else { ERR_COEFF_4 };
            return match Self::roundoff_bound(
                coefficient,
                FilterArithmetic::<true> {
                    value: determinant.abs(),
                    underflow_safe: determinant.is_normal(),
                },
            ) {
                Ok(Some(absolute_error_bound)) => Ok(Some(DeterminantWithErrorBound {
                    determinant,
                    absolute_error_bound,
                })),
                Ok(None) => Ok(None),
                Err(error) => Err(error),
            };
        }
        if self.can_skip_det_underflow_tracking() {
            self.det_with_bound_arithmetic::<false>()
        } else {
            self.det_with_bound_arithmetic::<true>()
        }
    }

    /// The exact sign caller already has an integer fallback. Skip rounding
    /// a second expansion that could underflow and still leave the sign unknown.
    #[cfg(feature = "exact")]
    #[inline]
    pub(crate) fn det_sign_filter(&self) -> Option<super::DeterminantSign> {
        let pair = if D == 5 {
            det5::estimate(self)?
        } else {
            self.det_direct_with_errbound().ok()??
        };
        pair.certified_nonzero_sign()
    }

    /// Return whether every non-zero entry is large enough that the complete
    /// D≤4 determinant and permanent trees cannot gradually underflow.
    ///
    /// The `2^-16` threshold leaves hundreds of binary exponent bits of margin
    /// even after the D=4 tree's products, FMAs, and binary64 rounding steps.
    /// Overflow remains possible and is classified after evaluation. Inputs
    /// below this conservative threshold use per-operation tracking instead.
    const fn can_skip_det_underflow_tracking(&self) -> bool {
        const MIN_MAGNITUDE_BITS: u64 = 1007_u64 << 52; // 2^-16
        const MAGNITUDE_MASK: u64 = !(1_u64 << 63);

        if D > 4 {
            return false;
        }

        let mut row = 0;
        while row < D {
            let mut col = 0;
            while col < D {
                let magnitude_bits = self.as_rows()[row][col].to_bits() & MAGNITUDE_MASK;
                if magnitude_bits != 0 && magnitude_bits < MIN_MAGNITUDE_BITS {
                    return false;
                }
                col += 1;
            }
            row += 1;
        }
        true
    }

    /// Evaluate the determinant and its bound with the same underflow policy.
    const fn det_with_bound_arithmetic<const TRACK_UNDERFLOW: bool>(
        &self,
    ) -> Result<Option<DeterminantWithErrorBound>, LaError> {
        let Some(det) = self.det_direct_arithmetic::<TRACK_UNDERFLOW>() else {
            cold_path();
            return Ok(None);
        };
        // Classify overflow in both trees before underflow can withhold a certificate.
        let bound = match self.det_bound_arithmetic::<TRACK_UNDERFLOW>() {
            Ok(bound) => bound,
            Err(error) => return Err(error),
        };
        if !det.value.is_finite() {
            cold_path();
            return Err(LaError::non_finite_computation_scalar(
                ArithmeticOperation::Determinant,
            ));
        }
        let (true, Some(absolute_error_bound)) = (det.underflow_safe, bound) else {
            cold_path();
            return Ok(None);
        };
        Ok(Some(DeterminantWithErrorBound {
            determinant: det.value,
            absolute_error_bound,
        }))
    }

    /// Evaluate the bound independently of underflow in the determinant tree.
    const fn det_bound_arithmetic<const TRACK_UNDERFLOW: bool>(
        &self,
    ) -> Result<Option<f64>, LaError> {
        match D {
            0 | 1 => Self::computed_scalar_result(ArithmeticOperation::DeterminantErrorBound, 0.0),
            2 => {
                let r = self.as_rows();
                let product_0 = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r[0][0], r[1][1]);
                let product_1 = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r[0][1], r[1][0]);
                let mut permanent = FilterArithmetic::<TRACK_UNDERFLOW>::add_non_negative(
                    product_0.value.abs(),
                    product_1.value.abs(),
                );
                permanent.underflow_safe &= product_0.underflow_safe && product_1.underflow_safe;
                Self::roundoff_bound(ERR_COEFF_2, permanent)
            }
            3 => {
                let r = self.as_rows();
                let permanent = Self::det3_abs_permanent_elements::<TRACK_UNDERFLOW>(
                    [r[0][0], r[0][1], r[0][2]],
                    [r[1][0], r[1][1], r[1][2]],
                    [r[2][0], r[2][1], r[2][2]],
                );
                Self::roundoff_bound(ERR_COEFF_3, permanent)
            }
            4 => self.det4_errbound::<TRACK_UNDERFLOW>(),
            _ => {
                cold_path();
                Ok(None)
            }
        }
    }

    /// Compute the D=4 determinant error bound after the dimension dispatch.
    const fn det4_errbound<const TRACK_UNDERFLOW: bool>(&self) -> Result<Option<f64>, LaError> {
        if !TRACK_UNDERFLOW && let Some(input) = Det4SharedMinorInput::try_new(self) {
            return Self::roundoff_bound(
                ERR_COEFF_4,
                FilterArithmetic::<TRACK_UNDERFLOW> {
                    value: Self::det4_dense_abs_permanent_elements(input),
                    underflow_safe: true,
                },
            );
        }

        let r = self.as_rows();
        let mut permanent = if r[0][3] == 0.0 {
            FilterArithmetic {
                value: 0.0,
                underflow_safe: true,
            }
        } else {
            let pc3 = Self::det3_abs_permanent_elements::<TRACK_UNDERFLOW>(
                [r[1][0], r[1][1], r[1][2]],
                [r[2][0], r[2][1], r[2][2]],
                [r[3][0], r[3][1], r[3][2]],
            );
            let mut term = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r[0][3].abs(), pc3.value);
            term.underflow_safe &= pc3.underflow_safe;
            term
        };
        if r[0][2] != 0.0 {
            let pc2 = Self::det3_abs_permanent_elements::<TRACK_UNDERFLOW>(
                [r[1][0], r[1][1], r[1][3]],
                [r[2][0], r[2][1], r[2][3]],
                [r[3][0], r[3][1], r[3][3]],
            );
            let prior_safe = permanent.underflow_safe && pc2.underflow_safe;
            permanent = FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(
                r[0][2].abs(),
                pc2.value,
                permanent.value,
            );
            permanent.underflow_safe &= prior_safe;
        }
        if r[0][1] != 0.0 {
            let pc1 = Self::det3_abs_permanent_elements::<TRACK_UNDERFLOW>(
                [r[1][0], r[1][2], r[1][3]],
                [r[2][0], r[2][2], r[2][3]],
                [r[3][0], r[3][2], r[3][3]],
            );
            let prior_safe = permanent.underflow_safe && pc1.underflow_safe;
            permanent = FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(
                r[0][1].abs(),
                pc1.value,
                permanent.value,
            );
            permanent.underflow_safe &= prior_safe;
        }
        if r[0][0] != 0.0 {
            let pc0 = Self::det3_abs_permanent_elements::<TRACK_UNDERFLOW>(
                [r[1][1], r[1][2], r[1][3]],
                [r[2][1], r[2][2], r[2][3]],
                [r[3][1], r[3][2], r[3][3]],
            );
            let prior_safe = permanent.underflow_safe && pc0.underflow_safe;
            permanent = FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(
                r[0][0].abs(),
                pc0.value,
                permanent.value,
            );
            permanent.underflow_safe &= prior_safe;
        }
        Self::roundoff_bound(ERR_COEFF_4, permanent)
    }

    /// Evaluate a 3×3 determinant expansion with a guarded sparse fallback.
    ///
    /// When all three first-row coefficients are non-zero, one branch-free
    /// closed form is used. The sparse fallback protects the public
    /// [`det_direct`](Self::det_direct) contract: a mathematically absent term
    /// must not compute an overflowing minor and poison the determinant with
    /// `0.0 * inf == NaN`. Nonzero terms keep the same fused multiply-add
    /// ordering as the closed-form expansion.
    #[expect(
        clippy::inline_always,
        reason = "det_direct callers must eliminate unused filter-safety bookkeeping"
    )]
    #[inline(always)]
    const fn det3_elements<const TRACK_UNDERFLOW: bool>(
        r0: [f64; 3],
        r1: [f64; 3],
        r2: [f64; 3],
    ) -> FilterArithmetic<TRACK_UNDERFLOW> {
        let dense = (r0[0] != 0.0) && (r0[1] != 0.0) && (r0[2] != 0.0);
        if !TRACK_UNDERFLOW && dense {
            let m00 = r1[1].mul_add(r2[2], -(r1[2] * r2[1]));
            let m01 = r1[0].mul_add(r2[2], -(r1[2] * r2[0]));
            let m02 = r1[0].mul_add(r2[1], -(r1[1] * r2[0]));
            return FilterArithmetic {
                value: r0[0].mul_add(m00, (-r0[1]).mul_add(m01, r0[2] * m02)),
                underflow_safe: true,
            };
        }

        let mut det = if r0[2] == 0.0 {
            FilterArithmetic {
                value: 0.0,
                underflow_safe: true,
            }
        } else {
            let subtrahend = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r1[1], r2[0]);
            let mut m02 =
                FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(r1[0], r2[1], -subtrahend.value);
            m02.underflow_safe &= subtrahend.underflow_safe;
            let mut term = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r0[2], m02.value);
            term.underflow_safe &= m02.underflow_safe;
            term
        };
        if r0[1] != 0.0 {
            let subtrahend = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r1[2], r2[0]);
            let mut m01 =
                FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(r1[0], r2[2], -subtrahend.value);
            m01.underflow_safe &= subtrahend.underflow_safe;
            let prior_safe = det.underflow_safe && m01.underflow_safe;
            det = FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(-r0[1], m01.value, det.value);
            det.underflow_safe &= prior_safe;
        }
        if r0[0] != 0.0 {
            let subtrahend = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r1[2], r2[1]);
            let mut m00 =
                FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(r1[1], r2[2], -subtrahend.value);
            m00.underflow_safe &= subtrahend.underflow_safe;
            let prior_safe = det.underflow_safe && m00.underflow_safe;
            det = FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(r0[0], m00.value, det.value);
            det.underflow_safe &= prior_safe;
        }
        det
    }

    /// Evaluate a 3×3 absolute permanent while skipping zero coefficients.
    ///
    /// This mirrors [`det3_elements`](Self::det3_elements) for error-bound
    /// computation: absent determinant terms should not force evaluation of an
    /// overflowing absolute minor.
    #[expect(
        clippy::inline_always,
        reason = "error-bound call-site specialization avoids tracked-helper overhead"
    )]
    #[inline(always)]
    const fn det3_abs_permanent_elements<const TRACK_UNDERFLOW: bool>(
        r0: [f64; 3],
        r1: [f64; 3],
        r2: [f64; 3],
    ) -> FilterArithmetic<TRACK_UNDERFLOW> {
        let dense = (r0[0] != 0.0) && (r0[1] != 0.0) && (r0[2] != 0.0);
        if !TRACK_UNDERFLOW && dense {
            let pm00 = (r1[1] * r2[2]).abs() + (r1[2] * r2[1]).abs();
            let pm01 = (r1[0] * r2[2]).abs() + (r1[2] * r2[0]).abs();
            let pm02 = (r1[0] * r2[1]).abs() + (r1[1] * r2[0]).abs();
            return FilterArithmetic {
                value: r0[2]
                    .abs()
                    .mul_add(pm02, r0[1].abs().mul_add(pm01, r0[0].abs() * pm00)),
                underflow_safe: true,
            };
        }

        let mut permanent = if r0[2] == 0.0 {
            FilterArithmetic {
                value: 0.0,
                underflow_safe: true,
            }
        } else {
            let product_0 = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r1[0], r2[1]);
            let product_1 = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r1[1], r2[0]);
            let mut pm02 = FilterArithmetic::<TRACK_UNDERFLOW>::add_non_negative(
                product_0.value.abs(),
                product_1.value.abs(),
            );
            pm02.underflow_safe &= product_0.underflow_safe && product_1.underflow_safe;
            let mut term = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r0[2].abs(), pm02.value);
            term.underflow_safe &= pm02.underflow_safe;
            term
        };
        if r0[1] != 0.0 {
            let product_0 = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r1[0], r2[2]);
            let product_1 = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r1[2], r2[0]);
            let mut pm01 = FilterArithmetic::<TRACK_UNDERFLOW>::add_non_negative(
                product_0.value.abs(),
                product_1.value.abs(),
            );
            pm01.underflow_safe &= product_0.underflow_safe && product_1.underflow_safe;
            let prior_safe = permanent.underflow_safe && pm01.underflow_safe;
            permanent = FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(
                r0[1].abs(),
                pm01.value,
                permanent.value,
            );
            permanent.underflow_safe &= prior_safe;
        }
        if r0[0] != 0.0 {
            let product_0 = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r1[1], r2[2]);
            let product_1 = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(r1[2], r2[1]);
            let mut pm00 = FilterArithmetic::<TRACK_UNDERFLOW>::add_non_negative(
                product_0.value.abs(),
                product_1.value.abs(),
            );
            pm00.underflow_safe &= product_0.underflow_safe && product_1.underflow_safe;
            let prior_safe = permanent.underflow_safe && pm00.underflow_safe;
            permanent = FilterArithmetic::<TRACK_UNDERFLOW>::mul_add(
                r0[0].abs(),
                pm00.value,
                permanent.value,
            );
            permanent.underflow_safe &= prior_safe;
        }
        permanent
    }

    /// Finish a determinant error bound only when its full arithmetic tree is
    /// outside the gradual-underflow regime.
    const fn roundoff_bound<const TRACK_UNDERFLOW: bool>(
        coefficient: f64,
        permanent: FilterArithmetic<TRACK_UNDERFLOW>,
    ) -> Result<Option<f64>, LaError> {
        let bound = FilterArithmetic::<TRACK_UNDERFLOW>::multiply(coefficient, permanent.value);
        // Underflow can invalidate a finite certificate. It must not hide
        // overflow elsewhere in the same absolute sum.
        match Self::computed_scalar_result(ArithmeticOperation::DeterminantErrorBound, bound.value)
        {
            Ok(_) if !permanent.underflow_safe || !bound.underflow_safe => {
                cold_path();
                Ok(None)
            }
            result => result,
        }
    }

    /// Return a computed scalar result for a matrix with finite stored entries.
    const fn computed_scalar_result(
        operation: ArithmeticOperation,
        value: f64,
    ) -> Result<Option<f64>, LaError> {
        if value.is_finite() {
            Ok(Some(value))
        } else {
            Err(LaError::non_finite_computation_scalar(operation))
        }
    }
}

#[cfg(test)]
mod tests {
    use core::hint::black_box;

    use approx::assert_abs_diff_eq;
    use pastey::paste;

    use super::*;
    use crate::{DEFAULT_SINGULAR_TOL, DeterminantSign, FactorizationKind};

    // === det_direct tests ===

    #[test]
    fn det_direct_d0_is_one() {
        assert_eq!(Matrix::<0>::zero().det_direct(), Ok(Some(1.0)));
    }

    #[test]
    fn det_direct_d1_returns_element() {
        let m = Matrix::<1>::try_from_rows([[42.0]]).unwrap();
        assert_eq!(m.det_direct(), Ok(Some(42.0)));
    }

    #[test]
    fn det_direct_d2_known_value() {
        // [[1,2],[3,4]] → det = 1*4 - 2*3 = -2
        // black_box prevents compile-time constant folding of the const fn.
        let m = black_box(Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]]).unwrap());
        assert_abs_diff_eq!(m.det_direct().unwrap().unwrap(), -2.0, epsilon = 1e-15);
    }

    #[test]
    fn det_direct_d3_known_value() {
        // Classic 3×3: det = 0
        let m = black_box(
            Matrix::<3>::try_from_rows([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]])
                .unwrap(),
        );
        assert_abs_diff_eq!(m.det_direct().unwrap().unwrap(), 0.0, epsilon = 1e-12);
    }

    #[test]
    fn det_direct_d3_dense_known_value() {
        // det = 1*(5*8 - 7*6) - 2*(4*8 - 7*2) + 3*(4*6 - 5*2) = 4
        let m = black_box(
            Matrix::<3>::try_from_rows([[1.0, 2.0, 3.0], [4.0, 5.0, 7.0], [2.0, 6.0, 8.0]])
                .unwrap(),
        );
        let direct = m.det_direct().unwrap().unwrap();
        let paired = m.det_direct_with_errbound().unwrap().unwrap();

        assert_abs_diff_eq!(direct, 4.0, epsilon = 1e-12);
        assert_eq!(paired.determinant().to_bits(), direct.to_bits());
    }

    #[test]
    fn det_direct_d3_preserves_cancellation_residual() {
        // Subtracting row zero from the other rows gives diagonal entries
        // 1, t and -t. Rounding (1 + t)(1 - t) before subtracting 1 loses -t².
        let t = 2.0_f64.powi(-30);
        let m = black_box(
            Matrix::try_from_rows([[1.0, 1.0, 1.0], [1.0, 1.0 + t, 1.0], [1.0, 1.0, 1.0 - t]])
                .unwrap(),
        );
        let expected = -t * t;
        assert_eq!(m.det_direct(), Ok(Some(expected)));
        assert_eq!(m.det(), Ok(expected));
        let pair = m.det_direct_with_errbound().unwrap().unwrap();
        assert_eq!(pair.determinant().to_bits(), expected.to_bits());
    }

    #[test]
    fn det_direct_d3_dense_first_row_can_still_be_triangular() {
        // The trailing minor b² overflows, but the diagonal product is b.
        let b = 2.0_f64.powi(600);
        let m = black_box(
            Matrix::try_from_rows([[1.0 / b, 1.0, 1.0], [0.0, b, 1.0], [0.0, 0.0, b]]).unwrap(),
        );
        assert_eq!(m.det_direct(), Ok(Some(b)));
        assert_eq!(m.det(), Ok(b));
    }

    #[test]
    fn det_direct_d3_skips_each_inactive_overflowing_minor() {
        let b = 2.0_f64.powi(600);
        // The zero coefficient suppresses b². Cycling the columns is even.
        let mut rows = [[-0.0, 1.0, 1.0], [1.0, b, 0.0], [1.0, 0.0, b]];
        for _ in 0..3 {
            let m = black_box(Matrix::try_from_rows(rows).unwrap());
            assert_eq!(m.det_direct(), Ok(Some(-2.0 * b)));
            assert_eq!(m.det(), Ok(-2.0 * b));
            for row in &mut rows {
                row.rotate_left(1);
            }
        }
    }

    fn dense_overflow_d3() -> Matrix<3> {
        // The unscaled matrix has determinant 54, so scaling every entry by
        // 1.6e102 gives a determinant of approximately 2.21e308.
        let scale = 1.6e102;
        black_box(
            Matrix::<3>::try_from_rows([
                [4.0 * scale, scale, scale],
                [scale, 4.0 * scale, scale],
                [scale, scale, 4.0 * scale],
            ])
            .unwrap(),
        )
    }

    #[test]
    fn det_direct_d3_dense_reports_legitimate_overflow() {
        let m = dense_overflow_d3();
        let expected = LaError::non_finite_computation_scalar(ArithmeticOperation::Determinant);

        assert_eq!(m.det_direct(), Err(expected));
        assert_eq!(m.det(), Err(expected));
    }

    #[test]
    fn det_direct_with_errbound_d3_dense_reports_legitimate_overflow() {
        let m = dense_overflow_d3();
        let expected =
            LaError::non_finite_computation_scalar(ArithmeticOperation::DeterminantErrorBound);

        assert_eq!(m.det_direct_with_errbound(), Err(expected));
    }

    #[test]
    fn det_direct_d3_nonsingular() {
        // [[2,1,0],[0,3,1],[1,0,2]] → det = 2*(6-0) - 1*(0-1) + 0 = 13
        let m = black_box(
            Matrix::<3>::try_from_rows([[2.0, 1.0, 0.0], [0.0, 3.0, 1.0], [1.0, 0.0, 2.0]])
                .unwrap(),
        );
        assert_abs_diff_eq!(m.det_direct().unwrap().unwrap(), 13.0, epsilon = 1e-12);
    }

    #[test]
    fn det_direct_d4_known_value() {
        // Diagonal matrix: det = product of diagonal entries.
        let mut rows = [[0.0f64; 4]; 4];
        rows[0][0] = 2.0;
        rows[1][1] = 3.0;
        rows[2][2] = 5.0;
        rows[3][3] = 7.0;
        let m = black_box(Matrix::<4>::try_from_rows(rows).unwrap());
        assert_abs_diff_eq!(m.det_direct().unwrap().unwrap(), 210.0, epsilon = 1e-12);
    }

    #[test]
    fn det_direct_d4_dense_known_value() {
        let m = black_box(
            Matrix::<4>::try_from_rows([
                [4.0, 1.0, 3.0, 2.0],
                [1.0, 5.0, 2.0, 1.0],
                [7.0, 2.0, 6.0, 3.0],
                [1.0, 8.0, 4.0, 9.0],
            ])
            .unwrap(),
        );
        let direct = m.det_direct().unwrap().unwrap();
        let paired = m.det_direct_with_errbound().unwrap().unwrap();

        assert_abs_diff_eq!(direct, 112.0, epsilon = 1e-12);
        assert_eq!(paired.determinant().to_bits(), direct.to_bits());
    }

    fn dense_overflow_d4() -> Matrix<4> {
        // The unscaled matrix has determinant 189, so scaling every entry by
        // 3.2e76 gives a determinant of approximately 1.98e308.
        let scale = 3.2e76;
        black_box(
            Matrix::<4>::try_from_rows([
                [4.0 * scale, scale, scale, scale],
                [scale, 4.0 * scale, scale, scale],
                [scale, scale, 4.0 * scale, scale],
                [scale, scale, scale, 4.0 * scale],
            ])
            .unwrap(),
        )
    }

    #[test]
    fn det_direct_d4_dense_reports_legitimate_overflow() {
        let m = dense_overflow_d4();
        let expected = LaError::non_finite_computation_scalar(ArithmeticOperation::Determinant);

        assert_eq!(m.det_direct(), Err(expected));
        assert_eq!(m.det(), Err(expected));
    }

    #[test]
    fn det_direct_with_errbound_d4_dense_reports_legitimate_overflow() {
        let m = dense_overflow_d4();
        let expected =
            LaError::non_finite_computation_scalar(ArithmeticOperation::DeterminantErrorBound);

        assert_eq!(m.det_direct_with_errbound(), Err(expected));
    }

    #[test]
    fn det_direct_d4_sparse_second_row_skips_inactive_overflowing_minors() {
        let m = black_box(
            Matrix::<4>::try_from_rows([
                [1.0e-300, 1.0, 1.0, 1.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 1.0e300, 1.0, 1.0e300],
                [0.0, 1.0e300, 0.0, 1.0e300],
            ])
            .unwrap(),
        );

        assert_eq!(m.det_direct(), Ok(Some(1.0)));
        assert_eq!(m.det(), Ok(1.0));
    }

    #[test]
    fn det_direct_d6_returns_none() {
        assert_eq!(Matrix::<6>::identity().det_direct(), Ok(None));
    }

    #[test]
    fn det_direct_d8_returns_none() {
        assert_eq!(Matrix::<8>::zero().det_direct(), Ok(None));
    }

    #[test]
    fn det_d5_rejects_lu_product_overflow() {
        let m = Matrix::<5>::try_from_rows([
            [1.0e100, 0.0, 0.0, 0.0, 0.0],
            [0.0, 1.0e100, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0e100, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0e100, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.0e100],
        ])
        .unwrap();
        assert_eq!(
            m.det(),
            Err(LaError::non_finite_computation_step(
                ArithmeticOperation::Determinant,
                4
            ))
        );
    }

    #[test]
    fn det_d5_rejects_lu_trailing_update_overflow() {
        let m = Matrix::<5>::try_from_rows([
            [1.0, f64::MAX, 0.0, 0.0, 0.0],
            [-1.0, f64::MAX, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.0],
        ])
        .unwrap();

        assert_eq!(
            m.det(),
            Err(LaError::non_finite_computation_matrix(
                ArithmeticOperation::LuFactorization,
                1,
                1
            ))
        );
    }

    macro_rules! gen_det_direct_agrees_with_lu {
        ($d:literal) => {
            paste! {
                #[test]
                #[expect(
                    clippy::cast_precision_loss,
                    reason = "r, c, and D are tiny test integers exactly representable as f64"
                )]
                fn [<det_direct_agrees_with_lu_ $d d>]() {
                    // Well-conditioned matrix: diagonally dominant.
                    let mut rows = [[0.0f64; $d]; $d];
                    for r in 0..$d {
                        for c in 0..$d {
                            rows[r][c] = if r == c {
                                (r as f64) + f64::from($d) + 1.0
                            } else {
                                0.1 / ((r + c + 1) as f64)
                            };
                        }
                    }
                    let m = Matrix::<$d>::try_from_rows(rows).unwrap();
                    let direct = m.det_direct().unwrap().unwrap();
                    let lu_det = m.lu(DEFAULT_SINGULAR_TOL).unwrap().det().unwrap();
                    let eps = lu_det.abs().mul_add(1e-12, 1e-12);
                    assert_abs_diff_eq!(direct, lu_det, epsilon = eps);
                }
            }
        };
    }

    gen_det_direct_agrees_with_lu!(1);
    gen_det_direct_agrees_with_lu!(2);
    gen_det_direct_agrees_with_lu!(3);
    gen_det_direct_agrees_with_lu!(4);
    gen_det_direct_agrees_with_lu!(5);

    #[test]
    fn det_direct_identity_all_dims() {
        assert_abs_diff_eq!(
            Matrix::<1>::identity().det_direct().unwrap().unwrap(),
            1.0,
            epsilon = 0.0
        );
        assert_abs_diff_eq!(
            Matrix::<2>::identity().det_direct().unwrap().unwrap(),
            1.0,
            epsilon = 0.0
        );
        assert_abs_diff_eq!(
            Matrix::<3>::identity().det_direct().unwrap().unwrap(),
            1.0,
            epsilon = 0.0
        );
        assert_abs_diff_eq!(
            Matrix::<4>::identity().det_direct().unwrap().unwrap(),
            1.0,
            epsilon = 0.0
        );
        assert_abs_diff_eq!(
            Matrix::<5>::identity().det_direct().unwrap().unwrap(),
            1.0,
            epsilon = 0.0
        );
    }

    #[test]
    fn det_direct_zero_matrix() {
        assert_abs_diff_eq!(
            Matrix::<2>::zero().det_direct().unwrap().unwrap(),
            0.0,
            epsilon = 0.0
        );
        assert_abs_diff_eq!(
            Matrix::<3>::zero().det_direct().unwrap().unwrap(),
            0.0,
            epsilon = 0.0
        );
        assert_abs_diff_eq!(
            Matrix::<4>::zero().det_direct().unwrap().unwrap(),
            0.0,
            epsilon = 0.0
        );
        assert_abs_diff_eq!(
            Matrix::<5>::zero().det_direct().unwrap().unwrap(),
            0.0,
            epsilon = 0.0
        );
    }

    macro_rules! gen_det_singular_zero_matrix_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<det_singular_zero_matrix_returns_zero_ $d d>]() {
                    assert_abs_diff_eq!(
                        Matrix::<$d>::zero().det().unwrap(),
                        0.0,
                        epsilon = 0.0
                    );
                }
            }
        };
    }

    gen_det_singular_zero_matrix_tests!(2);
    gen_det_singular_zero_matrix_tests!(3);
    gen_det_singular_zero_matrix_tests!(4);

    #[test]
    fn det_singular_zero_matrix_d5_preserves_lu_error() {
        assert_eq!(
            Matrix::<5>::zero().det(),
            Err(LaError::singular_numerical(
                0,
                FactorizationKind::Lu,
                0.0,
                0.0
            ))
        );
    }

    #[test]
    fn det_d5_does_not_turn_elimination_underflow_into_exact_zero() {
        let min_subnormal = f64::from_bits(1);
        let two_pow_800 = f64::from_bits(1823_u64 << 52);
        let m = Matrix::<5>::try_from_rows([
            [2.0, min_subnormal, 0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, two_pow_800, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.0],
        ])
        .unwrap();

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
    fn det_d5_ignores_pivot_tolerance_for_tiny_nonsingular_matrix() {
        // A small nonzero determinant is still a determinant. `det` must not
        // flatten the value to zero merely because the default LU tolerance
        // would reject a pivot this small.
        let m = Matrix::<5>::try_from_rows([
            [1e-13, 0.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.0],
        ])
        .unwrap();

        assert_abs_diff_eq!(m.det().unwrap(), 1e-13, epsilon = 0.0);
        assert_eq!(
            m.lu(DEFAULT_SINGULAR_TOL),
            Err(LaError::singular_numerical(
                0,
                FactorizationKind::Lu,
                1e-13,
                DEFAULT_SINGULAR_TOL.get()
            ))
        );
    }

    #[test]
    fn det_returns_non_finite_error_for_overflow_with_finite_entries() {
        // Construction accepts every entry. Multiplying the diagonal entries
        // overflows during determinant evaluation.
        let m = Matrix::<2>::try_from_rows([[1e300, 0.0], [0.0, 1e300]]).unwrap();
        assert_eq!(
            m.det(),
            Err(LaError::non_finite_computation_scalar(
                ArithmeticOperation::Determinant
            ))
        );
    }

    // === det_direct const-evaluability tests (D = 2..=5) ===
    //
    // Every dimension hits a distinct arm of the `match D { … }` body inside
    // `det_direct`, so exercising each at compile time is the tightest
    // const-fn proof available.

    macro_rules! gen_det_direct_const_eval_tests {
        ($d:literal) => {
            paste! {
                /// `Matrix::<D>::det_direct()` on the identity must const-evaluate
                /// to `Ok(Some(1.0))` for every closed-form dimension through D = 5.
                #[test]
                fn [<det_direct_const_eval_ $d d>]() {
                    const DET: Result<Option<f64>, LaError> = Matrix::<$d>::identity().det_direct();
                    assert_eq!(DET, Ok(Some(1.0)));
                }
            }
        };
    }

    gen_det_direct_const_eval_tests!(2);
    gen_det_direct_const_eval_tests!(3);
    gen_det_direct_const_eval_tests!(4);
    gen_det_direct_const_eval_tests!(5);

    #[test]
    fn det_direct_const_eval_d6_is_none() {
        const DET: Result<Option<f64>, LaError> = Matrix::<6>::identity().det_direct();
        assert_eq!(DET, Ok(None));
    }

    // === Direct determinant estimates and certified error bounds ===

    #[test]
    fn det_direct_with_errbound_d3_non_identity() {
        let m = Matrix::<3>::try_from_rows([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 10.0]])
            .unwrap();
        let pair = m.det_direct_with_errbound().unwrap().unwrap();
        assert_abs_diff_eq!(pair.determinant(), -3.0, epsilon = 0.0);
        // The absolute Leibniz sum is 98 + 2 × 82 + 3 × 67.
        assert_abs_diff_eq!(
            pair.absolute_error_bound(),
            ERR_COEFF_3 * 463.0,
            epsilon = 0.0
        );
    }

    #[test]
    fn det_direct_with_errbound_d4_non_identity() {
        let m = Matrix::<4>::try_from_rows([
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 2.0, 0.0, 0.0],
            [0.0, 0.0, 3.0, 0.0],
            [0.0, 0.0, 0.0, 4.0],
        ])
        .unwrap();
        let pair = m.det_direct_with_errbound().unwrap().unwrap();
        assert_abs_diff_eq!(pair.determinant(), 24.0, epsilon = 0.0);
        assert_abs_diff_eq!(
            pair.absolute_error_bound(),
            ERR_COEFF_4 * 24.0,
            epsilon = 0.0
        );
    }

    #[test]
    fn det_direct_with_errbound_d4_includes_last_column_after_cancellation() {
        let m = Matrix::<4>::try_from_rows([
            [1.0, 0.0, 0.0, 2.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [3.0, 0.0, 0.0, 5.0],
        ])
        .unwrap();
        let pair = m.det_direct_with_errbound().unwrap().unwrap();
        // The two nonzero terms subtract in the determinant but add in the bound.
        assert_abs_diff_eq!(pair.determinant(), 5.0 - 6.0, epsilon = 0.0);
        assert_abs_diff_eq!(
            pair.absolute_error_bound(),
            ERR_COEFF_4 * (5.0 + 6.0),
            epsilon = 0.0
        );
    }

    #[test]
    fn det_bound_fast_path_matches_underflow_tracking() {
        let threshold = f64::from_bits(1007_u64 << 52); // 2^-16
        let at_threshold = Matrix::<2>::try_from_rows([[threshold, 0.0], [0.0, 2.0]]).unwrap();
        assert!(at_threshold.can_skip_det_underflow_tracking());

        let tracked = at_threshold
            .det_with_bound_arithmetic::<true>()
            .unwrap()
            .expect("the threshold matrix must have a certified bound");
        assert_eq!(at_threshold.det_direct_with_errbound(), Ok(Some(tracked)));

        let just_below = f64::from_bits(threshold.to_bits() - 1);
        let below_threshold = Matrix::<2>::try_from_rows([[just_below, 0.0], [0.0, 2.0]]).unwrap();
        assert!(!below_threshold.can_skip_det_underflow_tracking());
        assert!(!Matrix::<5>::identity().can_skip_det_underflow_tracking());
    }

    #[test]
    fn det_direct_with_errbound_covers_zero_and_one_dimensions() {
        let empty = Matrix::<0>::zero()
            .det_direct_with_errbound()
            .unwrap()
            .unwrap();
        assert_abs_diff_eq!(empty.determinant(), 1.0, epsilon = 0.0);
        assert_abs_diff_eq!(empty.absolute_error_bound(), 0.0, epsilon = 0.0);
        assert_eq!(
            empty.certified_nonzero_sign(),
            Some(DeterminantSign::Positive)
        );

        for (value, sign) in [
            (-7.0, Some(DeterminantSign::Negative)),
            (42.0, Some(DeterminantSign::Positive)),
            (0.0, None),
            (-0.0, None),
        ] {
            let scalar = Matrix::try_from_rows([[value]])
                .unwrap()
                .det_direct_with_errbound()
                .unwrap()
                .unwrap();
            assert_eq!(scalar.determinant().to_bits(), value.to_bits());
            assert_abs_diff_eq!(scalar.absolute_error_bound(), 0.0, epsilon = 0.0);
            assert_eq!(scalar.certified_nonzero_sign(), sign);
        }
    }

    #[test]
    fn det_direct_with_errbound_pairs_the_closed_form_values() {
        let matrix = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]]).unwrap();
        let estimate = matrix.det_direct_with_errbound().unwrap().unwrap();

        assert_abs_diff_eq!(
            estimate.determinant(),
            matrix.det_direct().unwrap().unwrap(),
            epsilon = 0.0
        );
        assert_abs_diff_eq!(
            estimate.absolute_error_bound(),
            ERR_COEFF_2 * (4.0_f64 + 6.0_f64),
            epsilon = 0.0
        );
    }

    #[test]
    fn det_direct_with_errbound_d6_returns_none() {
        assert_eq!(Matrix::<6>::identity().det_direct_with_errbound(), Ok(None));
    }

    #[test]
    fn det_direct_with_errbound_rejects_computed_overflow() {
        let m = Matrix::<2>::try_from_rows([[1e300, 0.0], [0.0, 1e300]]).unwrap();
        assert_eq!(
            m.det_direct(),
            Err(LaError::non_finite_computation_scalar(
                ArithmeticOperation::Determinant
            ))
        );
        assert_eq!(
            m.det_direct_with_errbound(),
            Err(LaError::non_finite_computation_scalar(
                ArithmeticOperation::DeterminantErrorBound
            ))
        );
    }

    #[test]
    fn det_direct_with_errbound_reports_bound_overflow_after_cancellation() {
        // The determinant subtracts equal products. The bound adds their magnitudes.
        let m = Matrix::<2>::try_from_rows([[f64::MAX; 2], [1.0; 2]]).unwrap();
        assert_eq!(m.det_direct(), Ok(Some(0.0)));
        assert_eq!(
            m.det_direct_with_errbound(),
            Err(LaError::non_finite_computation_scalar(
                ArithmeticOperation::DeterminantErrorBound
            ))
        );
    }

    macro_rules! gen_det_pair_const_eval_tests {
        ($d:literal, $coefficient:ident) => {
            paste! {
                #[test]
                fn [<det_direct_with_errbound_const_eval_ $d d>]() {
                    const PAIR: Result<Option<DeterminantWithErrorBound>, LaError> =
                        Matrix::<$d>::identity().det_direct_with_errbound();
                    let pair = PAIR.unwrap().unwrap();
                    assert!(pair.absolute_error_bound() > 0.0);
                    assert_abs_diff_eq!(pair.determinant(), 1.0, epsilon = 0.0);
                    assert_abs_diff_eq!(pair.absolute_error_bound(), $coefficient, epsilon = 0.0);
                }
            }
        };
    }

    gen_det_pair_const_eval_tests!(2, ERR_COEFF_2);
    gen_det_pair_const_eval_tests!(3, ERR_COEFF_3);
    gen_det_pair_const_eval_tests!(4, ERR_COEFF_4);

    #[test]
    fn det_direct_with_errbound_const_eval_d5() {
        const PAIR: Result<Option<DeterminantWithErrorBound>, LaError> =
            Matrix::<5>::identity().det_direct_with_errbound();
        let pair = PAIR.unwrap().unwrap();
        assert_eq!(pair.determinant().to_bits(), 1.0_f64.to_bits());
        assert_eq!(
            pair.absolute_error_bound().to_bits(),
            (1024.0 * f64::EPSILON).to_bits()
        );
        assert_eq!(
            pair.certified_nonzero_sign(),
            Some(DeterminantSign::Positive)
        );
    }

    #[test]
    fn det_direct_with_errbound_const_eval_d6_is_none() {
        const PAIR: Result<Option<DeterminantWithErrorBound>, LaError> =
            Matrix::<6>::identity().det_direct_with_errbound();
        assert_eq!(PAIR, Ok(None));
    }
}
