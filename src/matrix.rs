#![forbid(unsafe_code)]

//! Fixed-size, stack-allocated square matrices.

use core::hint::cold_path;

use crate::norm::scaled_norm_inf;
use crate::{ArithmeticOperation, LaError, Ldlt, Lu, Tolerance};

/// Enter the exact row-sum fallback one binade before overflow.
const UPPER_BINADE: f64 = f64::from_bits(2046_u64 << 52);

/// Finite fixed-size square matrix `D×D`, stored inline.
///
/// `Matrix` is designed for small, robustness-sensitive systems where stack
/// allocation and const-generic dimensions are useful. For large, dynamic, sparse,
/// or parallel workloads, prefer a broader linear-algebra crate such as
/// [`nalgebra`](https://crates.io/crates/nalgebra) or
/// [`faer`](https://crates.io/crates/faer).
///
/// Public construction and mutation reject NaN and infinity through
/// [`try_from_rows`](Self::try_from_rows) and [`set`](Self::set). The storage
/// field is private, so every entry in a `Matrix` is finite.
/// Algorithms therefore do not re-scan stored entries at every use; user-visible
/// non-finite errors come from construction/mutation boundaries or from values
/// computed during arithmetic, such as overflowed elimination or determinant
/// intermediates.
///
/// # Examples
/// Solve a square system with [`Self::lu`] and [`Lu::solve`].
///
/// ```
/// use la_stack::prelude::*;
///
/// # fn main() -> Result<(), LaError> {
/// let a = Matrix::try_from_rows([[2.0, 1.0], [0.0, 4.0]])?;
/// let rhs = Vector::try_new([5.0, 4.0])?;
/// let x = a.lu(DEFAULT_SINGULAR_TOL)?.solve(rhs)?;
/// assert_eq!(x.as_array(), &[2.0, 1.0]);
/// # Ok(())
/// # }
/// ```
///
/// # Construction
///
/// Direct field construction is intentionally unavailable to downstream callers:
///
/// ```compile_fail
/// use la_stack::Matrix;
///
/// let _ = Matrix::<2> {
///     rows: [[1.0, f64::NAN], [0.0, 1.0]],
/// };
/// ```
#[must_use]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Matrix<const D: usize> {
    rows: [[f64; D]; D],
}

/// A finite [`Matrix`] proven exactly symmetric for LDLT factorization.
///
/// Mirrored entries have equal numeric values; IEEE-754 signed zeros may have
/// different bit patterns because `+0.0 == -0.0`.
#[must_use]
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct SymmetricMatrix<const D: usize> {
    matrix: Matrix<D>,
}

/// Return the first non-finite stored cell in row-major order.
#[inline]
pub(crate) const fn first_non_finite_cell<const R: usize, const C: usize>(
    rows: &[[f64; C]; R],
) -> Option<(usize, usize)> {
    let mut r = 0;
    while r < R {
        let mut c = 0;
        while c < C {
            if !rows[r][c].is_finite() {
                return Some((r, c));
            }
            c += 1;
        }
        r += 1;
    }
    None
}

impl<const D: usize> SymmetricMatrix<D> {
    /// Consume the wrapper and return the underlying matrix.
    #[inline]
    pub(crate) const fn into_matrix(self) -> Matrix<D> {
        self.matrix
    }

    /// Validate that every mirrored pair has exactly the same finite value.
    ///
    /// IEEE-754 signed zeros compare equal, so `+0.0` and `-0.0` satisfy this
    /// mathematical-symmetry proof even though their bit patterns differ.
    ///
    /// # Errors
    /// Returns [`LaError::Asymmetric`] for the first unequal off-diagonal pair.
    #[inline]
    #[expect(
        clippy::float_cmp,
        reason = "LDLT requires exact mirrored-entry equality to factor the supplied operator"
    )]
    fn try_new(matrix: Matrix<D>) -> Result<Self, LaError> {
        for row in 0..D {
            for col in (row + 1)..D {
                let upper = matrix.rows[row][col];
                let lower = matrix.rows[col][row];
                if upper != lower {
                    cold_path();
                    return Err(LaError::asymmetric(row, col, D, upper, lower));
                }
            }
        }

        Ok(Self { matrix })
    }
}

impl<const D: usize> Matrix<D> {
    /// Try to create a finite matrix from row-major storage.
    ///
    /// This is the public raw-storage boundary for matrices. Successful
    /// construction makes the returned [`Matrix`] a finite-storage proof.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let m = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
    /// assert_eq!(m.get(0, 1), Some(2.0));
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::NonFinite`] with matrix coordinates for the first
    /// offending entry in row-major order when `rows` contains NaN or infinity.
    #[inline]
    pub const fn try_from_rows(rows: [[f64; D]; D]) -> Result<Self, LaError> {
        if let Some((row, col)) = first_non_finite_cell(&rows) {
            Err(LaError::non_finite_input_matrix(row, col))
        } else {
            Ok(Self::from_rows_unchecked(rows))
        }
    }

    /// Construct a matrix without checking that entries are finite.
    ///
    /// This module-private escape hatch is reserved for finite literals and
    /// algorithm outputs whose finite invariant is visible at the call site.
    /// Computed outputs must be validated before becoming observable API values.
    #[inline]
    const fn from_rows_unchecked(rows: [[f64; D]; D]) -> Self {
        Self { rows }
    }

    /// Borrow the finite row-major backing array.
    ///
    /// The returned view is tied to this [`Matrix`], so callers can inspect the
    /// canonical storage without copying it or bypassing the finite-value
    /// invariant.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let matrix = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
    /// assert_eq!(matrix.as_rows(), &[[1.0, 2.0], [3.0, 4.0]]);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// A live view keeps the matrix immutably borrowed, so validated mutation
    /// cannot occur until the view is no longer used:
    ///
    /// ```compile_fail,E0502
    /// use la_stack::Matrix;
    ///
    /// let mut matrix = Matrix::<2>::identity();
    /// let rows = matrix.as_rows();
    /// assert!(matrix.set(0, 0, 5.0).is_ok());
    /// assert_eq!(rows[0][0], 1.0);
    /// ```
    #[inline]
    #[must_use]
    pub const fn as_rows(&self) -> &[[f64; D]; D] {
        &self.rows
    }

    /// Consume this matrix and return its finite row-major backing array.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let matrix = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
    /// assert_eq!(matrix.into_rows(), [[1.0, 2.0], [3.0, 4.0]]);
    /// # Ok(())
    /// # }
    /// ```
    #[inline]
    #[must_use]
    pub const fn into_rows(self) -> [[f64; D]; D] {
        self.rows
    }

    /// All-zeros finite matrix.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// let z = Matrix::<2>::zero();
    /// assert_eq!(z.get(1, 1), Some(0.0));
    /// ```
    #[inline]
    pub const fn zero() -> Self {
        Self::from_rows_unchecked([[0.0; D]; D])
    }

    /// Finite identity matrix.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// let i = Matrix::<3>::identity();
    /// assert_eq!(i.get(0, 0), Some(1.0));
    /// assert_eq!(i.get(0, 1), Some(0.0));
    /// assert_eq!(i.get(2, 2), Some(1.0));
    /// ```
    #[inline]
    pub const fn identity() -> Self {
        let mut m = Self::zero();

        let mut i = 0;
        while i < D {
            m.rows[i][i] = 1.0;
            i += 1;
        }

        m
    }

    /// Get a finite element with bounds checking.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let m = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
    /// assert_eq!(m.get(1, 0), Some(3.0));
    /// assert_eq!(m.get(2, 0), None);
    /// # Ok(())
    /// # }
    /// ```
    #[inline]
    #[must_use]
    pub const fn get(&self, row: usize, col: usize) -> Option<f64> {
        if row < D && col < D {
            Some(self.rows[row][col])
        } else {
            None
        }
    }

    /// Get a finite element, preserving index context on failure.
    ///
    /// Prefer [`get`](Self::get) for const or hot paths that only need
    /// `Option`-style absence.  Use this method at public runtime boundaries
    /// where row, column, and dimension context should survive in a typed error.
    ///
    /// # Examples
    /// ```
    /// use core::assert_matches;
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let m = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
    /// assert_eq!(m.try_get(1, 0)?, 3.0);
    /// assert_matches!(
    ///     m.try_get(2, 0),
    ///     Err(LaError::IndexOutOfBounds {
    ///         row: 2,
    ///         col: 0,
    ///         dim: 2,
    ///         ..
    ///     })
    /// );
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::IndexOutOfBounds`] when either index is not `< D`.
    #[inline]
    pub const fn try_get(&self, row: usize, col: usize) -> Result<f64, LaError> {
        match self.get(row, col) {
            Some(value) => Ok(value),
            None => Err(LaError::index_out_of_bounds(row, col, D)),
        }
    }

    /// Set a finite element with bounds checking.
    ///
    /// Bounds are checked before the value. A rejected write preserves
    /// every entry bit for bit, including the sign of zero.
    ///
    /// # Examples
    /// ```
    /// use core::assert_matches;
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let mut m = Matrix::<2>::zero();
    /// assert_eq!(m.set(0, 1, 2.5), Ok(()));
    /// assert_eq!(m.get(0, 1), Some(2.5));
    /// assert_matches!(
    ///     m.set(10, 0, 1.0),
    ///     Err(LaError::IndexOutOfBounds {
    ///         row: 10,
    ///         col: 0,
    ///         dim: 2,
    ///         ..
    ///     })
    /// );
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::IndexOutOfBounds`] when either index is not `< D`.
    /// Returns [`LaError::NonFinite`] when `value` is NaN or infinity.
    #[inline]
    pub const fn set(&mut self, row: usize, col: usize, value: f64) -> Result<(), LaError> {
        if row >= D || col >= D {
            return Err(LaError::index_out_of_bounds(row, col, D));
        }
        if !value.is_finite() {
            return Err(LaError::non_finite_input_matrix(row, col));
        }
        self.rows[row][col] = value;
        Ok(())
    }

    /// Infinity norm (maximum absolute row sum).
    ///
    /// This is the induced matrix L∞ norm: `‖A‖∞ = maxᵢ Σⱼ |Aᵢⱼ|`, not
    /// the largest absolute entry. Each row contributes its L₁ norm.
    ///
    /// # Non-finite handling
    /// Row sums use ordinary left-to-right addition. If any sum reaches
    /// `2^1023` or overflows, the norm is recomputed exactly and rounded to `f64`.
    /// The returned norm has no certified absolute error bound.
    ///
    /// # Examples
    /// ```
    /// use core::assert_matches;
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let m = Matrix::<2>::try_from_rows([[1.0, -2.0], [3.0, 4.0]])?;
    /// assert!((m.norm_inf()? - 7.0).abs() <= 1e-12);
    ///
    /// // Raw NaN entries are rejected with coordinates.
    /// assert_matches!(
    ///     Matrix::<2>::try_from_rows([[f64::NAN, 1.0], [2.0, 3.0]]),
    ///     Err(LaError::NonFinite {
    ///         location: NonFiniteLocation::MatrixCell { row: 0, col: 0, .. },
    ///         origin: NonFiniteOrigin::Input,
    ///         ..
    ///     })
    /// );
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::NonFinite`] at the first matrix cell whose exact
    /// absolute row prefix rounds to infinity.
    #[inline]
    pub const fn norm_inf(&self) -> Result<f64, LaError> {
        match self.ordinary_norm_inf(UPPER_BINADE) {
            Some(norm) => Ok(norm),
            None => scaled_norm_inf(&self.rows, 1.0, ArithmeticOperation::MatrixInfinityNorm),
        }
    }

    /// Return the ordinary row maximum only when exact summation is unnecessary.
    /// Callers that need a scale can then apply it before the single rounding.
    #[inline]
    const fn ordinary_norm_inf(&self, replay_at: f64) -> Option<f64> {
        let mut max_row_sum: f64 = 0.0;

        let mut r = 0;
        while r < D {
            let row = &self.rows[r];
            let mut row_sum: f64 = 0.0;
            let mut c = 0;
            while c < D {
                row_sum += row[c].abs();
                c += 1;
            }
            if row_sum > max_row_sum {
                max_row_sum = row_sum;
            }
            r += 1;
        }

        // All inputs are finite and nonnegative after abs. Even an
        // overflowing prefix remains +∞ through the final maximum.
        if max_row_sum >= replay_at {
            cold_path();
            return None;
        }
        Some(max_row_sum)
    }

    /// Returns `true` if the matrix is approximately symmetric within a relative tolerance.
    ///
    /// Two entries `self[r][c]` and `self[c][r]` are considered equal (for the
    /// purposes of symmetry) when
    /// `|self[r][c] - self[c][r]| <= rel_tol * max(1.0, norm_inf(self))`.
    /// This is a diagnostic predicate for applications that have an
    /// approximation-specific symmetry threshold. It is not the precondition
    /// used by [`ldlt`](Self::ldlt), which requires exact mirrored-entry
    /// equality so the returned factors represent the original matrix.
    ///
    /// Use [`first_asymmetry`](Self::first_asymmetry) to locate the first
    /// offending pair when this returns `Ok(false)`.
    ///
    /// The `rel_tol` argument is a [`Tolerance`], so raw caller input must be
    /// finite and non-negative before it can reach this predicate. Use
    /// [`Tolerance::try_new`] when accepting a raw `f64`; negative, NaN, and
    /// infinite tolerances return
    /// [`LaError::InvalidTolerance`].
    ///
    /// # Overflow handling
    /// If the computed maximum row sum reaches `2^1021`, every positive
    /// tolerance uses exact scaled row sums rounded once. This keeps a
    /// larger tolerance from rejecting a previously accepted pair.
    /// Smaller matrices also use this path if the scaled threshold reaches
    /// `2^1023`, where rounding the norm first could cause false overflow.
    /// A finite matrix can return [`LaError::NonFinite`] with matrix coordinates
    /// if computing the scaled symmetry tolerance overflows to NaN or infinity.
    /// If both stored entries are finite but their difference overflows to ±∞,
    /// the pair is reported as asymmetric.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let a = Matrix::<2>::try_from_rows([[4.0, 2.0], [2.0, 3.0]])?;
    /// let tol = Tolerance::try_new(1e-12)?;
    /// assert!(a.is_symmetric(tol)?);
    ///
    /// let b = Matrix::<2>::try_from_rows([[4.0, 2.0], [3.0, 3.0]])?;
    /// assert!(!b.is_symmetric(tol)?);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::NonFinite`] with matrix coordinates when computing the
    /// scaled symmetry tolerance overflows to NaN or infinity.
    #[inline]
    pub fn is_symmetric(&self, rel_tol: Tolerance) -> Result<bool, LaError> {
        Ok(self.first_asymmetry(rel_tol)?.is_none())
    }

    /// Returns the indices `(r, c)` (with `r < c`) of the first off-diagonal
    /// pair that violates approximate symmetry, or `None` if the matrix is
    /// symmetric within `rel_tol`.
    ///
    /// Iteration order is row-major over the strict upper triangle, so the
    /// returned indices are the lexicographically smallest such pair.  The
    /// predicate is the same as [`is_symmetric`](Self::is_symmetric):
    /// `|self[r][c] - self[c][r]| <= rel_tol * max(1.0, norm_inf(self))`.
    /// It is intentionally distinct from the exact equality required by
    /// [`ldlt`](Self::ldlt).
    ///
    /// A finite matrix can return [`LaError::NonFinite`] with matrix coordinates
    /// if computing the scaled symmetry tolerance overflows to NaN or infinity.
    /// If both stored entries are finite but their difference overflows to ±∞,
    /// the pair is reported as asymmetric.
    ///
    /// The `rel_tol` argument is a [`Tolerance`], so raw caller input must be
    /// finite and non-negative before it can reach this predicate. Use
    /// [`Tolerance::try_new`] when accepting a raw `f64`; negative, NaN, and
    /// infinite tolerances return
    /// [`LaError::InvalidTolerance`].
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let a = Matrix::<3>::try_from_rows([
    ///     [1.0, 2.0, 0.0],
    ///     [2.0, 4.0, 5.0],
    ///     [0.0, 6.0, 9.0], // 6.0 breaks symmetry with a[1][2] = 5.0
    /// ])?;
    /// let tol = Tolerance::try_new(1e-12)?;
    /// assert_eq!(a.first_asymmetry(tol)?, Some((1, 2)));
    /// assert_eq!(Matrix::<3>::identity().first_asymmetry(tol)?, None);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::NonFinite`] with matrix coordinates when computing the
    /// scaled symmetry tolerance overflows to NaN or infinity.
    #[inline]
    pub fn first_asymmetry(&self, rel_tol: Tolerance) -> Result<Option<(usize, usize)>, LaError> {
        let eps = self.symmetry_epsilon(rel_tol)?;
        for r in 0..D {
            for c in (r + 1)..D {
                let upper = self.rows[r][c];
                let lower = self.rows[c][r];

                let diff = (upper - lower).abs();
                if !diff.is_finite() || diff > eps {
                    cold_path();
                    return Ok(Some((r, c)));
                }
            }
        }
        Ok(None)
    }

    /// Compute an LU decomposition with partial pivoting.
    ///
    /// `D = 0` follows the empty-matrix convention: factorization succeeds,
    /// [`Lu::det`](crate::Lu::det) returns `1.0`, and solving a length-zero
    /// right-hand side returns a length-zero [`Vector`](crate::Vector).
    /// Partial pivoting provides no certified error bound. See the
    /// [stability references](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#lu-decomposition-gaussian-elimination-with-partial-pivoting)
    /// \[1-3, 11-12\].
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let a = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
    /// let b = Vector::<2>::try_new([5.0, 11.0])?;
    /// let x = a.lu(DEFAULT_SINGULAR_TOL)?.solve(b)?.into_array();
    ///
    /// assert!((x[0] - 1.0).abs() <= 1e-12);
    /// assert!((x[1] - 2.0).abs() <= 1e-12);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// Empty matrices use the standard empty-product convention:
    ///
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let lu = Matrix::<0>::zero().lu(DEFAULT_SINGULAR_TOL)?;
    ///
    /// assert_eq!(lu.det()?, 1.0);
    /// assert!(lu.solve(Vector::<0>::zero())?.into_array().is_empty());
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// The `tol` argument is a [`Tolerance`], so raw caller input must be
    /// finite and non-negative before it can reach factorization. Use
    /// [`Tolerance::try_new`] when accepting a raw `f64`; negative, NaN, and
    /// infinite tolerances return
    /// [`LaError::InvalidTolerance`].
    ///
    /// # Errors
    /// Returns [`LaError::Singular`] if, for some column `k`, the largest-magnitude candidate pivot
    /// in that column satisfies `|pivot| <= tol` (so no numerically usable pivot exists).
    /// Returns [`LaError::NonFinite`] if an elimination intermediate overflows
    /// to NaN/∞ before it can be stored in the returned [`Lu`].
    #[inline]
    pub fn lu(self, tol: Tolerance) -> Result<Lu<D>, LaError> {
        Lu::factor_finite(self, tol)
    }

    /// Compute an LDLT factorization (`A = L D Lᵀ`) without pivoting.
    ///
    /// `D = 0` follows the empty-matrix convention: factorization succeeds,
    /// [`Ldlt::det`](crate::Ldlt::det) returns `1.0`, and solving a length-zero
    /// right-hand side returns a length-zero [`Vector`](crate::Vector).
    ///
    /// This is intended for exactly symmetric positive-definite matrices such
    /// as nonsingular Gram matrices. Each computed pivot must exceed `tol`.
    /// Rounding can affect these tests, so success does not certify exact
    /// positive definiteness. See the [Cholesky and LDLT references](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#ref-4)
    /// \[4-6, 11-12\] for background and pivoted alternatives.
    ///
    /// # Symmetry validation
    /// The input matrix `self` must be exactly symmetric: every mirrored pair
    /// must satisfy `self[i][j] == self[j][i]`. IEEE-754 signed zeros compare
    /// equal and are therefore accepted. Exact equality is a correctness
    /// invariant, not merely a performance hint: LDLT reads only the lower
    /// triangle, so accepting an approximate mismatch would factor a different
    /// operator than the matrix supplied by the caller. Asymmetric inputs return
    /// [`LaError::Asymmetric`] before factorization starts.
    ///
    /// [`is_symmetric`](Self::is_symmetric) remains available as a
    /// tolerance-based diagnostic, but `Ok(true)` from that method does not
    /// establish this exact LDLT precondition. If you need a general-purpose
    /// factorization for a non-symmetric matrix, use [`lu`](Self::lu) instead.
    ///
    /// The `tol` argument is a [`Tolerance`], so raw caller input must be
    /// finite and non-negative before it can reach factorization. Use
    /// [`Tolerance::try_new`] when accepting a raw `f64`; negative, NaN, and
    /// infinite tolerances return
    /// [`LaError::InvalidTolerance`].
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// // Note the symmetric layout: a[0][1] == a[1][0] == 2.0.
    /// let a = Matrix::<2>::try_from_rows([[4.0, 2.0], [2.0, 3.0]])?;
    /// let ldlt = a.ldlt(DEFAULT_SINGULAR_TOL)?;
    ///
    /// // det(A) = 8
    /// assert!((ldlt.det()? - 8.0).abs() <= 1e-12);
    ///
    /// // Solve A x = b
    /// let b = Vector::<2>::try_new([1.0, 2.0])?;
    /// let x = ldlt.solve(b)?.into_array();
    /// assert!((x[0] - (-0.125)).abs() <= 1e-12);
    /// assert!((x[1] - 0.75).abs() <= 1e-12);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// Empty matrices use the standard empty-product convention:
    ///
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let ldlt = Matrix::<0>::zero().ldlt(DEFAULT_SINGULAR_TOL)?;
    ///
    /// assert_eq!(ldlt.det()?, 1.0);
    /// assert!(ldlt.solve(Vector::<0>::zero())?.into_array().is_empty());
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::NotPositiveSemidefinite`] if a pivot is negative or a
    /// zero pivot retains a non-zero coupling below it.
    /// Returns [`LaError::Singular`] if a zero pivot has no remaining coupling,
    /// or if a positive pivot satisfies `d <= tol`. Both are numerical
    /// rejections recorded as [`crate::SingularityReason::Numerical`].
    /// Returns [`LaError::NonFinite`] if factorization computes a non-finite
    /// intermediate.
    /// Returns [`LaError::Asymmetric`] if the input matrix is not symmetric.
    #[inline]
    pub fn ldlt(self, tol: Tolerance) -> Result<Ldlt<D>, LaError> {
        Ldlt::factor_symmetric(SymmetricMatrix::try_new(self)?, tol)
    }

    /// Compute the approximate-symmetry tolerance scale for a finite matrix.
    ///
    /// Use the norm-first formula in the ordinary range. Near overflow,
    /// round each exact scaled sum and retain the first failing cell.
    fn symmetry_epsilon(&self, rel_tol: Tolerance) -> Result<f64, LaError> {
        let rel_tol = rel_tol.get();

        if rel_tol == 0.0 {
            return Ok(rel_tol);
        }

        // Switching summation methods as tol grows can lower the rounded
        // threshold. Allow that switch only when it cannot affect a pair:
        // each entry is at most norm, so differences stay below 2^1022,
        // well below the 2^1023 transition even after rounding.
        if let Some(norm) = self.ordinary_norm_inf(UPPER_BINADE / 4.0) {
            let scale = if norm > 1.0 { norm } else { 1.0 };
            let eps = rel_tol * scale;
            if eps < UPPER_BINADE {
                return Ok(eps);
            }
        }

        // Rounding a large norm before scaling can shift the threshold by
        // one ulp or overflow even when the scaled sum is finite.
        let scaled = scaled_norm_inf(&self.rows, rel_tol, ArithmeticOperation::SymmetryCheck)?;
        Ok(rel_tol.max(scaled))
    }
}

impl<const D: usize> Default for Matrix<D> {
    #[inline]
    fn default() -> Self {
        Self::zero()
    }
}

#[cfg(test)]
mod tests {
    use core::array::from_fn;

    use approx::assert_abs_diff_eq;
    use pastey::paste;

    use super::*;
    use crate::{DEFAULT_SINGULAR_TOL, Vector};

    macro_rules! gen_matrix_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<matrix_try_from_rows_get_set_bounds_checked_ $d d>]() {
                    let mut rows = [[0.0f64; $d]; $d];
                    rows[0][0] = 1.0;
                    rows[$d - 1][$d - 1] = -2.0;

                    let mut m = Matrix::<$d>::try_from_rows(rows).unwrap();

                    assert_eq!(m.get(0, 0), Some(1.0));
                    assert_eq!(m.get($d - 1, $d - 1), Some(-2.0));
                    assert_eq!(m.try_get(0, 0), Ok(1.0));
                    assert_eq!(m.try_get($d - 1, $d - 1), Ok(-2.0));

                    // Out-of-bounds is None.
                    assert_eq!(m.get($d, 0), None);
                    assert_eq!(
                        m.try_get($d, 0),
                        Err(LaError::IndexOutOfBounds {
                            row: $d,
                            col: 0,
                            dim: $d,
                        })
                    );

                    // Out-of-bounds set fails.
                    let before_failed_set = m;
                    assert_eq!(
                        m.set($d, 0, 3.0),
                        Err(LaError::IndexOutOfBounds {
                            row: $d,
                            col: 0,
                            dim: $d,
                        })
                    );
                    assert_eq!(m, before_failed_set);
                    assert_eq!(
                        m.set(0, $d, 3.0),
                        Err(LaError::IndexOutOfBounds {
                            row: 0,
                            col: $d,
                            dim: $d,
                        })
                    );
                    assert_eq!(m, before_failed_set);
                    assert_eq!(m.get(0, 0), Some(1.0));

                    // In-bounds set works.
                    assert_eq!(m.set(0, $d - 1, 3.0), Ok(()));
                    assert_eq!(m.get(0, $d - 1), Some(3.0));
                    assert_eq!(m.set($d - 1, 0, 4.0), Ok(()));
                    assert_eq!(m.try_get($d - 1, 0), Ok(4.0));
                }

                #[test]
                fn [<matrix_set_rejects_non_finite_and_preserves_storage_ $d d>]() {
                    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                        let mut m = Matrix::<$d>::identity();
                        let before = m;
                        assert_eq!(
                            m.set($d - 1, 0, value),
                            Err(LaError::non_finite_input_matrix($d - 1, 0))
                        );
                        assert_eq!(m, before);
                    }
                }

                #[test]
                fn [<matrix_try_from_rows_rejects_non_finite_ $d d>]() {
                    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                        let mut rows = [[0.0f64; $d]; $d];
                        rows[$d - 1][$d - 1] = value;
                        assert_eq!(
                            Matrix::<$d>::try_from_rows(rows),
                            Err(LaError::non_finite_input_matrix($d - 1, $d - 1))
                        );
                    }

                    let mut rows = [[0.0f64; $d]; $d];
                    rows[0][$d - 1] = f64::INFINITY;
                    rows[$d - 1][0] = f64::NAN;
                    assert_eq!(
                        Matrix::<$d>::try_from_rows(rows),
                        Err(LaError::non_finite_input_matrix(0, $d - 1))
                    );
                }

                #[test]
                fn [<matrix_zero_and_default_are_zero_ $d d>]() {
                    let z = Matrix::<$d>::zero();
                    assert_abs_diff_eq!(z.norm_inf().unwrap(), 0.0, epsilon = 0.0);

                    let d = Matrix::<$d>::default();
                    assert_abs_diff_eq!(d.norm_inf().unwrap(), 0.0, epsilon = 0.0);
                }

                #[test]
                fn [<matrix_norm_inf_max_row_sum_ $d d>]() {
                    let mut rows = [[0.0f64; $d]; $d];

                    // Row 0 has a smaller absolute row sum.
                    for c in 0..$d {
                        rows[0][c] = 0.5;
                    }

                    // The last row has absolute row sum = D.
                    for c in 0..$d {
                        rows[$d - 1][c] = -1.0;
                    }

                    let m = Matrix::<$d>::try_from_rows(rows).unwrap();
                    assert_abs_diff_eq!(m.norm_inf().unwrap(), f64::from($d), epsilon = 0.0);
                }

                #[test]
                fn [<matrix_norm_inf_reports_first_overflowing_column_ $d d>]() {
                    let mut rows = [[0.0f64; $d]; $d];
                    rows[$d - 1][0] = f64::MAX;
                    rows[$d - 1][1] = f64::MAX;

                    let m = Matrix::<$d>::try_from_rows(rows).unwrap();
                    assert_eq!(
                        m.norm_inf(),
                        Err(LaError::non_finite_computation_matrix(
                            ArithmeticOperation::MatrixInfinityNorm,
                            $d - 1,
                            1,
                        ))
                    );
                }

                #[test]
                fn [<matrix_norm_inf_reports_first_overflowing_row_ $d d>]() {
                    let mut rows = [[0.0f64; $d]; $d];
                    rows[0][0] = f64::MAX;
                    rows[0][$d - 1] = f64::MAX;
                    rows[$d - 1][0] = f64::MAX;
                    rows[$d - 1][1] = f64::MAX;

                    let m = Matrix::<$d>::try_from_rows(rows).unwrap();
                    assert_eq!(
                        m.norm_inf(),
                        Err(LaError::non_finite_computation_matrix(
                            ArithmeticOperation::MatrixInfinityNorm,
                            0,
                            $d - 1,
                        ))
                    );
                }

                #[test]
                fn [<matrix_identity_lu_det_solve_ $d d>]() {
                    let m = Matrix::<$d>::identity();

                    // Identity has ones on diag and zeros off diag.
                    for r in 0..$d {
                        for c in 0..$d {
                            let expected = if r == c { 1.0 } else { 0.0 };
                            assert_abs_diff_eq!(m.get(r, c).unwrap(), expected, epsilon = 0.0);
                        }
                    }

                    // Determinant is 1.
                    let det = m.det().unwrap();
                    assert_abs_diff_eq!(det, 1.0, epsilon = 1e-12);

                    // LU solve on identity returns the RHS.
                    let lu = m.lu(DEFAULT_SINGULAR_TOL).unwrap();

                    let b_arr = from_fn(|i| f64::from(u32::try_from(i + 1).unwrap()));
                    let b = Vector::<$d>::new(b_arr);
                    let x = lu.solve(b).unwrap().into_array();

                    for (x_i, b_i) in x.iter().zip(b_arr.iter()) {
                        assert_abs_diff_eq!(*x_i, *b_i, epsilon = 1e-12);
                    }
                }

            }
        };
    }

    // Mirror delaunay-style multi-dimension tests.
    gen_matrix_tests!(2);
    gen_matrix_tests!(3);
    gen_matrix_tests!(4);
    gen_matrix_tests!(5);

    #[test]
    fn matrix_norm_inf_preserves_left_to_right_row_sum_order() {
        let large = 9_007_199_254_740_992.0;
        let matrix =
            Matrix::<4>::try_from_rows([[large, 1.0, 1.0, 1.0], [0.0; 4], [0.0; 4], [0.0; 4]])
                .unwrap();

        assert_eq!(matrix.norm_inf(), Ok(large));
    }

    #[test]
    fn matrix_norm_inf_detects_overflow_lost_to_prefix_rounding() {
        // Neither quarter-ulp changes MAX on its own. Together they
        // reach the overflow midpoint, which rounds to infinity.
        let quarter = f64::from_bits((1023 + 969) << 52);
        let matrix =
            Matrix::try_from_rows([[0.0; 3], [f64::MAX, -quarter, quarter], [0.0; 3]]).unwrap();
        assert_eq!(
            matrix.norm_inf(),
            Err(LaError::non_finite_computation_matrix(
                ArithmeticOperation::MatrixInfinityNorm,
                1,
                2,
            ))
        );
        assert_eq!(
            matrix.first_asymmetry(Tolerance::try_new(1.0).unwrap()),
            Err(LaError::non_finite_computation_matrix(
                ArithmeticOperation::SymmetryCheck,
                1,
                2
            ))
        );
        assert_eq!(
            matrix.symmetry_epsilon(Tolerance::try_new(0.5).unwrap()),
            Ok(f64::from_bits(2046_u64 << 52))
        );
    }

    #[test]
    fn matrix_norm_inf_recovers_a_finite_sum_after_premature_overflow() {
        // The first two terms round up to MAX. Adding half an ulp to that
        // rounded prefix would overflow, but the exact sum is MAX + 1/4 ulp.
        let quarter = f64::from_bits((1023 + 969) << 52);
        let matrix = Matrix::try_from_rows([
            [f64::MAX.next_down(), 3.0 * quarter, -2.0 * quarter],
            [0.0; 3],
            [0.0; 3],
        ])
        .unwrap();
        assert_eq!(matrix.norm_inf(), Ok(f64::MAX));
        assert_eq!(
            matrix.symmetry_epsilon(Tolerance::try_new(1.0).unwrap()),
            Ok(f64::MAX)
        );
    }

    #[test]
    fn matrix_norm_inf_tie_is_broken_by_the_least_subnormal() {
        let large = f64::from_bits(2046_u64 << 52);
        let half_ulp = f64::from_bits((1023 + 970) << 52);
        for (tail, expected) in [(0.0, large), (f64::from_bits(1), large.next_up())] {
            let mut row = [large, -half_ulp, tail];
            for _ in 0..3 {
                let matrix = Matrix::try_from_rows([row, [0.0; 3], [0.0; 3]]).unwrap();
                assert_eq!(matrix.norm_inf(), Ok(expected));
                row.rotate_left(1);
            }
        }
    }

    // === norm_inf const-evaluability tests (D = 2..=5) ===

    macro_rules! gen_norm_inf_const_eval_tests {
        ($d:literal) => {
            paste! {
                /// `Matrix::<D>::norm_inf()` on the identity must const-evaluate
                /// to `1.0` for every `D ≥ 1` — each row has a single `1.0`
                /// entry, so the max absolute row sum is exactly `1.0`.
                #[test]
                fn [<norm_inf_const_eval_ $d d>]() {
                    const NORM: Result<f64, LaError> = Matrix::<$d>::identity().norm_inf();
                    assert!((NORM.unwrap() - 1.0).abs() <= 1e-12);
                }
            }
        };
    }

    gen_norm_inf_const_eval_tests!(2);
    gen_norm_inf_const_eval_tests!(3);
    gen_norm_inf_const_eval_tests!(4);
    gen_norm_inf_const_eval_tests!(5);

    // === is_symmetric / first_asymmetry (public LDLT preconditions helpers) ===

    macro_rules! gen_is_symmetric_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<is_symmetric_true_for_identity_ $d d>]() {
                    let m = Matrix::<$d>::identity();
                    assert!(m.is_symmetric(Tolerance::try_new(1e-12).unwrap()).unwrap());
                    assert_eq!(m.first_asymmetry(Tolerance::try_new(1e-12).unwrap()).unwrap(), None);
                }

                #[test]
                fn [<is_symmetric_true_for_zero_ $d d>]() {
                    let m = Matrix::<$d>::zero();
                    assert!(m.is_symmetric(Tolerance::try_new(1e-12).unwrap()).unwrap());
                    assert_eq!(m.first_asymmetry(Tolerance::try_new(1e-12).unwrap()).unwrap(), None);
                }

                #[test]
                fn [<is_symmetric_true_for_constructed_symmetric_ $d d>]() {
                    // Construct A = M + Mᵀ so A is provably symmetric.
                    let mut m = [[0.0f64; $d]; $d];
                    for r in 0..$d {
                        for c in 0..$d {
                            #[expect(
                                clippy::cast_precision_loss,
                                reason = "matrix test indices are at most five and exactly representable as f64"
                            )]
                            {
                                m[r][c] = (r * $d + c) as f64;
                            }
                        }
                    }
                    let mut sym = [[0.0f64; $d]; $d];
                    for r in 0..$d {
                        for c in 0..$d {
                            sym[r][c] = m[r][c] + m[c][r];
                        }
                    }
                    let a = Matrix::<$d>::try_from_rows(sym).unwrap();
                    assert!(a.is_symmetric(Tolerance::try_new(1e-12).unwrap()).unwrap());
                    assert_eq!(a.first_asymmetry(Tolerance::try_new(1e-12).unwrap()).unwrap(), None);
                }

                #[test]
                fn [<is_symmetric_false_for_asymmetric_offdiagonal_ $d d>]() {
                    // Perturb a single off-diagonal entry so symmetry fails.
                    let mut rows = [[0.0f64; $d]; $d];
                    for i in 0..$d {
                        rows[i][i] = 1.0;
                    }
                    rows[0][$d - 1] = 1.0;
                    rows[$d - 1][0] = -1.0; // breaks symmetry
                    let a = Matrix::<$d>::try_from_rows(rows).unwrap();
                    assert!(!a.is_symmetric(Tolerance::try_new(1e-12).unwrap()).unwrap());
                    assert_eq!(
                        a.first_asymmetry(Tolerance::try_new(1e-12).unwrap()).unwrap(),
                        Some((0, $d - 1))
                    );
                }

            }
        };
    }

    gen_is_symmetric_tests!(2);
    gen_is_symmetric_tests!(3);
    gen_is_symmetric_tests!(4);
    gen_is_symmetric_tests!(5);

    macro_rules! gen_ldlt_symmetry_proof_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<matrix_ldlt_accepts_exact_symmetric_spd_ $d d>]() {
                    // This exactly mirrored, strictly diagonally dominant
                    // tridiagonal matrix is positive definite.
                    let mut rows = [[0.0_f64; $d]; $d];
                    for (index, row) in rows.iter_mut().enumerate() {
                        row[index] = 2.0;
                    }
                    for index in 1..$d {
                        rows[index - 1][index] = 0.5;
                        rows[index][index - 1] = 0.5;
                    }

                    let matrix = Matrix::<$d>::try_from_rows(rows).unwrap();
                    let symmetric = SymmetricMatrix::try_new(matrix).unwrap();
                    assert_eq!(symmetric.into_matrix(), matrix);

                    let ldlt = matrix.ldlt(DEFAULT_SINGULAR_TOL).unwrap();
                    assert!(ldlt.det().unwrap() > 0.0);
                }

                #[test]
                fn [<symmetric_matrix_try_new_rejects_finite_asymmetric_ $d d>]() {
                    let mut rows = [[0.0f64; $d]; $d];
                    for (i, row) in rows.iter_mut().enumerate() {
                        row[i] = 1.0;
                    }
                    rows[0][$d - 1] = 1.0;
                    rows[$d - 1][0] = -1.0;

                    assert_eq!(
                        Matrix::<$d>::try_from_rows(rows).and_then(SymmetricMatrix::try_new),
                        Err(LaError::asymmetric(0, $d - 1, $d, 1.0, -1.0))
                    );
                }
            }
        };
    }

    gen_ldlt_symmetry_proof_tests!(2);
    gen_ldlt_symmetry_proof_tests!(3);
    gen_ldlt_symmetry_proof_tests!(4);
    gen_ldlt_symmetry_proof_tests!(5);

    #[test]
    fn symmetric_matrix_into_matrix_roundtrips_storage_internally() {
        let a = Matrix::<2>::try_from_rows([[2.0, 1.0], [1.0, 3.0]]).unwrap();
        let symmetric = SymmetricMatrix::try_new(a).unwrap();

        assert_eq!(symmetric.into_matrix(), a);
    }

    #[test]
    fn matrix_ldlt_accepts_opposite_signed_zero_mirrors() {
        let matrix = Matrix::<2>::try_from_rows([[2.0, 0.0], [-0.0, 2.0]]).unwrap();
        let ldlt = matrix.ldlt(DEFAULT_SINGULAR_TOL).unwrap();

        assert_eq!(ldlt.det(), Ok(4.0));
    }

    #[test]
    fn is_symmetric_tolerance_scales_with_norm_inf() {
        // Off-diagonal entries differ by 1e-6.  With norm_inf ≈ 2e6, the
        // relative tolerance 1e-12 yields eps ≈ 2e-6, which accepts the gap;
        // a stricter tol of 1e-15 rejects it.
        let a = Matrix::<2>::try_from_rows([[1.0e6, 1.0e6 + 1.0e-6], [1.0e6, 1.0e6]]).unwrap();
        assert!(a.is_symmetric(Tolerance::try_new(1e-12).unwrap()).unwrap());
        assert!(!a.is_symmetric(Tolerance::try_new(1e-15).unwrap()).unwrap());
    }

    #[test]
    fn symmetry_epsilon_multiplies_after_row_sum_near_subnormal_boundary() {
        let min_subnormal = f64::from_bits(1);
        let mut rows = [[0.0; 5]; 5];
        let mut col = 0;
        while col < 4 {
            rows[0][col] = 0.4;
            rows[col][0] = 0.4;
            col += 1;
        }
        rows[0][4] = 2.0 * min_subnormal;
        rows[4][0] = 0.0;

        let matrix = Matrix::<5>::try_from_rows(rows).unwrap();
        let tolerance = Tolerance::try_new(min_subnormal).unwrap();
        let expected_epsilon = tolerance.get() * matrix.norm_inf().unwrap().max(1.0);

        assert_eq!(expected_epsilon.to_bits(), 2);
        assert_eq!(matrix.first_asymmetry(tolerance), Ok(None));
        assert_eq!(matrix.is_symmetric(tolerance), Ok(true));
    }

    #[test]
    fn increasing_symmetry_tolerance_preserves_acceptance_at_the_replay_boundary() {
        let high = f64::from_bits(2045_u64 << 52); // 2^1022
        let unit = f64::from_bits(1993_u64 << 52); // 2^970
        let tail = (unit / 2.0).next_up();
        let matrix = Matrix::try_from_rows([
            [0.0, high, tail, tail],
            [-high + unit, 0.0, 0.0, 0.0],
            [0.0; 4],
            [0.0; 4],
        ])
        .unwrap();

        // Each tail rounds the running row sum up by one unit. Together
        // they add just over one unit. The difference is 2 * high - unit.
        // Each step below 2 subtracts one unit from the rounded threshold.
        for steps in [5, 4, 3, 2] {
            let tol = Tolerance::try_new(f64::from_bits(2.0_f64.to_bits() - steps)).unwrap();
            let threshold = f64::from_bits((2.0 * high).to_bits() - (steps - 2));
            let accepted = steps <= 3;
            assert_eq!(matrix.is_symmetric(tol), Ok(accepted));
            assert_eq!(
                matrix.first_asymmetry(tol),
                Ok((!accepted).then_some((0, 1)))
            );
            assert_eq!(matrix.symmetry_epsilon(tol), Ok(threshold));
        }
    }

    #[test]
    fn symmetry_epsilon_scales_before_rounding_a_finite_upper_binade_sum() {
        let high = f64::from_bits(2046_u64 << 52); // 2^1023
        let unit = f64::from_bits(1993_u64 << 52); // 2^970
        let tolerance = Tolerance::try_new(0.75).unwrap();
        // The exact norm high + 3 units rounds to high + 4 units. Scaling the
        // exact sum first leaves 2.25 units above 0.75 * high, rounding to 2.
        let threshold = 2.0_f64.mul_add(unit, 0.75 * high);
        for (difference, expected) in [(threshold, None), (threshold.next_up(), Some((1, 2)))] {
            let matrix = Matrix::try_from_rows([
                [high, unit, 2.0 * unit],
                [unit, 0.0, difference],
                [2.0 * unit, 0.0, 0.0],
            ])
            .unwrap();
            assert_eq!(matrix.norm_inf(), Ok(4.0_f64.mul_add(unit, high)));
            assert_eq!(matrix.symmetry_epsilon(tolerance), Ok(threshold));
            assert_eq!(matrix.first_asymmetry(tolerance), Ok(expected));
            assert_eq!(matrix.is_symmetric(tolerance), Ok(expected.is_none()));
        }
    }

    #[test]
    fn symmetry_epsilon_scales_terms_when_row_sum_overflows() {
        let matrix =
            Matrix::<2>::try_from_rows([[f64::MAX, f64::MAX], [f64::MAX / 2.0, f64::MAX]]).unwrap();

        assert_eq!(
            matrix.norm_inf(),
            Err(LaError::non_finite_computation_matrix(
                ArithmeticOperation::MatrixInfinityNorm,
                0,
                1
            ))
        );
        assert_eq!(
            matrix.first_asymmetry(Tolerance::try_new(0.25).unwrap()),
            Ok(None)
        );
        assert_eq!(
            matrix.first_asymmetry(Tolerance::try_new(0.125).unwrap()),
            Ok(Some((0, 1)))
        );
    }

    #[test]
    fn first_asymmetry_returns_lexicographically_first_pair() {
        // Two asymmetric pairs: (0, 2) and (1, 2).  We must get (0, 2) first.
        let a = Matrix::<3>::try_from_rows([[1.0, 0.0, 2.0], [0.0, 1.0, 3.0], [-2.0, -3.0, 1.0]])
            .unwrap();
        assert_eq!(
            a.first_asymmetry(Tolerance::try_new(1e-12).unwrap())
                .unwrap(),
            Some((0, 2))
        );
    }

    #[test]
    fn first_asymmetry_strict_tol_survives_row_sum_overflow() {
        let a = Matrix::<3>::try_from_rows([
            [1.0, 1.0, 0.0],
            [2.0, f64::MAX, f64::MAX],
            [0.0, 0.0, 1.0],
        ])
        .unwrap();

        assert_eq!(
            a.norm_inf(),
            Err(LaError::non_finite_computation_matrix(
                ArithmeticOperation::MatrixInfinityNorm,
                1,
                2
            ))
        );
        assert_eq!(
            a.first_asymmetry(Tolerance::try_new(0.0).unwrap()).unwrap(),
            Some((0, 1))
        );
        assert!(!a.is_symmetric(Tolerance::try_new(0.0).unwrap()).unwrap());
    }

    #[test]
    fn first_asymmetry_rejects_scaled_epsilon_overflow() {
        let a = Matrix::<2>::try_from_rows([[0.0, 0.0], [2.0, 1.0]]).unwrap();
        let tol = Tolerance::try_new(f64::MAX).unwrap();

        assert_eq!(
            a.first_asymmetry(tol),
            Err(LaError::non_finite_computation_matrix(
                ArithmeticOperation::SymmetryCheck,
                1,
                0
            ))
        );
        assert_eq!(
            a.is_symmetric(tol),
            Err(LaError::non_finite_computation_matrix(
                ArithmeticOperation::SymmetryCheck,
                1,
                0
            ))
        );
    }

    #[test]
    fn first_asymmetry_flags_overflowed_finite_difference() {
        let a = Matrix::<2>::try_from_rows([[1.0, f64::MAX], [-f64::MAX, 1.0]]).unwrap();
        assert_eq!(
            a.first_asymmetry(Tolerance::try_new(1e-12).unwrap())
                .unwrap(),
            Some((0, 1))
        );
        assert!(!a.is_symmetric(Tolerance::try_new(1e-12).unwrap()).unwrap());
    }
}
