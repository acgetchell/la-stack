#![forbid(unsafe_code)]

//! Shared helpers for the `vs_linalg` benchmark and its smoke tests.

use core::array::from_fn;

use faer::Mat;
use faer::linalg::solvers::{Ldlt as FaerLdlt, PartialPivLu};
use faer::perm::PermRef;
use nalgebra::SMatrix;

use la_stack::{Matrix, Tolerance, Vector};

use crate::baseline_matrix::{make_matrix_rows, vector_entry};
use crate::bench_utils::OrAbort;

/// Assert scalar agreement with a tolerance that scales for larger magnitudes.
pub(crate) fn assert_close(label: &str, actual: f64, expected: f64) {
    assert!(
        actual.is_finite() && expected.is_finite(),
        "{label}: comparison requires finite values, actual={actual:?}, expected={expected:?}",
    );
    let scale = actual.abs().max(expected.abs()).max(1.0);
    let diff = (actual - expected).abs();
    assert!(
        diff <= 1.0e-9 * scale,
        "{label}: actual={actual:?}, expected={expected:?}, diff={diff:?}, scale={scale:?}",
    );
}

/// Check each solution against the stored equations as well as the other solvers.
pub(crate) fn assert_baseline_solutions<const D: usize, const N: usize>(
    matrix: &Matrix<D>,
    rhs: &Vector<D>,
    solutions: [(&str, [f64; D]); N],
) {
    // Strict row dominance bounds ||A^-1||∞ by the reciprocal of the
    // smallest diagonal margin. Check that κ∞ ≤ 2 on this corpus before
    // using the scaled residual as evidence of small forward error.
    let mut margin = f64::INFINITY;
    let mut norm = 0.0_f64;
    for (i, row) in matrix.as_rows().iter().enumerate() {
        let off_diagonal: f64 = row[..i].iter().chain(&row[i + 1..]).map(|x| x.abs()).sum();
        margin = margin.min(row[i].abs() - off_diagonal);
        norm = norm.max(row[i].abs() + off_diagonal);
    }
    assert!(margin > 0.0 && norm <= 2.0 * margin);

    let max_abs = |v: &[f64; D]| v.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    for (label, x) in &solutions {
        // Allow for factorization, two substitutions and a separate
        // unfused matrix-vector product measuring the residual.
        let scale = norm.mul_add(max_abs(x), max_abs(rhs.as_array()));
        let dimension = u32::try_from(D).or_abort("baseline solve dimension");
        let budget = 8.0 * f64::from(dimension) * f64::EPSILON * scale;
        assert!(budget.is_finite());
        for (i, row) in matrix.as_rows().iter().enumerate() {
            let observed: f64 = row.iter().zip(x).map(|(a, v)| a * v).sum();
            let residual = (observed - rhs.as_array()[i]).abs();
            assert!(
                residual <= budget,
                "{label}[{i}] residual exceeds budget: {residual:e} > {budget:e}"
            );
        }
    }
    let reference = &solutions[0].1;
    for (label, actual) in &solutions[1..] {
        for (i, (&value, &expected)) in actual.iter().zip(reference).enumerate() {
            assert_close(&format!("{label}[{i}]"), value, expected);
        }
    }
}

/// Return `det(P)` for faer's permutation representation.
///
/// Sign(det(P)) is +1 for even permutations and -1 for odd. Parity is computed
/// from the number of cycles: `sign = (-1)^(n - cycles)`. The benchmark
/// dimensions use an allocation-free bit mask; larger permutations use an
/// allocation-free inversion count so the function remains total.
#[must_use]
pub(crate) fn faer_perm_sign(p: PermRef<'_, usize>) -> f64 {
    let (forward, _inverse) = p.arrays();
    let is_odd = if forward.len() <= u128::BITS as usize {
        permutation_is_odd_by_cycles(forward)
    } else {
        permutation_is_odd_by_inversions(forward)
    };

    if is_odd { -1.0 } else { 1.0 }
}

/// Return whether a permutation of at most 128 elements is odd.
fn permutation_is_odd_by_cycles(forward: &[usize]) -> bool {
    let mut seen = 0u128;
    let mut cycles = 0usize;

    for start in 0..forward.len() {
        if seen & (1u128 << start) != 0 {
            continue;
        }
        cycles += 1;

        let mut index = start;
        while seen & (1u128 << index) == 0 {
            seen |= 1u128 << index;
            index = forward[index];
        }
    }

    !(forward.len() - cycles).is_multiple_of(2)
}

/// Return whether a permutation is odd using an allocation-free fallback.
fn permutation_is_odd_by_inversions(forward: &[usize]) -> bool {
    let mut is_odd = false;

    for (index, &left) in forward.iter().enumerate() {
        for &right in &forward[index + 1..] {
            is_odd ^= left > right;
        }
    }

    is_odd
}

/// Borrow a faer partial-pivot LU factorization together with its precomputed
/// permutation sign.
///
/// The private sign field is derived from the borrowed factorization, so callers
/// cannot accidentally combine one LU decomposition with another permutation.
#[must_use]
pub(crate) struct PreparedFaerLuDet<'a> {
    lu: &'a PartialPivLu<f64>,
    permutation_sign: f64,
}

impl<'a> PreparedFaerLuDet<'a> {
    /// Prepare repeated determinant queries for one borrowed LU factorization.
    pub(crate) fn new(lu: &'a PartialPivLu<f64>) -> Self {
        Self {
            lu,
            permutation_sign: faer_perm_sign(lu.P()),
        }
    }

    /// Compute the determinant from the prepared factorization.
    #[must_use]
    pub(crate) fn det(&self) -> f64 {
        // For PA = LU with unit-lower L, det(A) = det(P) * det(U).
        let u = self.lu.U();
        let mut det = 1.0;
        for i in 0..u.nrows() {
            det *= u[(i, i)];
        }
        det * self.permutation_sign
    }
}

/// Compute a determinant from a faer LDLT factorization.
#[must_use]
pub(crate) fn faer_det_from_ldlt(ldlt: &FaerLdlt<f64>) -> f64 {
    let d = ldlt.D().column_vector();
    let mut det = 1.0;
    for i in 0..d.nrows() {
        det *= d[i];
    }
    det
}

/// Build a well-conditioned matrix whose first LU column requires a row swap.
#[inline]
#[must_use]
pub(crate) fn make_pivoting_matrix_rows<const D: usize>() -> [[f64; D]; D] {
    let mut rows = make_matrix_rows();
    if D > 1 {
        rows.swap(0, 1);
    }
    rows
}

/// Diagnostic solve families, separate from the headline comparison matrix.
#[derive(Clone, Copy, Debug)]
pub(crate) enum LuSolveScenario {
    /// Rotate the well-conditioned rows, requiring repeated LU row swaps.
    Pivoting,
    /// Dense SPD matrix J + 2^-16 I, with condition number 1 + D * 2^16.
    DenseIllConditioned,
}

impl LuSolveScenario {
    /// Stable diagnostic group label.
    #[must_use]
    pub(crate) const fn name(self) -> &'static str {
        match self {
            Self::Pivoting => "pivoting",
            Self::DenseIllConditioned => "dense_ill_conditioned",
        }
    }
}

/// A diagnostic system checked against a known solution and a scaled residual.
#[must_use]
pub(crate) struct ValidatedLuSolveInput<const D: usize> {
    matrix: Matrix<D>,
    rhs: Vector<D>,
    expected: [f64; D],
}

impl<const D: usize> ValidatedLuSolveInput<D> {
    /// Borrow the finite matrix.
    #[must_use]
    pub(crate) const fn matrix(&self) -> &Matrix<D> {
        &self.matrix
    }

    /// Return the finite right-hand side.
    pub(crate) const fn rhs(&self) -> Vector<D> {
        self.rhs
    }

    /// Validate another implementation before timing it on this system.
    ///
    /// # Panics
    /// Panics if a non-finite value, excessive forward error, or excessive
    /// scaled residual is observed.
    pub(crate) fn validate_solution(&self, solution: &[f64; D]) {
        let mut residual = 0.0_f64;
        let mut matrix_norm = 0.0_f64;
        let mut solution_norm = 0.0_f64;
        let mut rhs_norm = 0.0_f64;
        for (&actual, &expected) in solution.iter().zip(&self.expected) {
            assert!(actual.is_finite());
            assert!((actual - expected).abs() <= 1e-7 * expected.abs().max(1.0));
            solution_norm = solution_norm.max(actual.abs());
        }
        for (row, &rhs) in self.matrix.as_rows().iter().zip(self.rhs.as_array()) {
            // Deliberately use an ordinary product/sum residual, independently
            // of the timed triangular FMA recurrence.
            let observed: f64 = row.iter().zip(solution).map(|(&a, &x)| a * x).sum();
            residual = residual.max((observed - rhs).abs());
            matrix_norm = matrix_norm.max(row.iter().map(|value| value.abs()).sum());
            rhs_norm = rhs_norm.max(rhs.abs());
        }
        assert!(residual <= 1e-12 * matrix_norm.mul_add(solution_norm, rhs_norm));
    }
}

/// Construct a diagnostic system and validate its complete LU solve.
///
/// The dense family uses an exactly representable RHS for x[i] = i+1;
/// it exercises cancellation without diagonal or sparse shortcuts.
///
/// # Panics
/// Panics for dimensions outside the diagnostic domain or a failed oracle check.
pub(crate) fn validated_lu_solve_input<const D: usize>(
    scenario: LuSolveScenario,
) -> ValidatedLuSolveInput<D> {
    assert!((2..=64).contains(&D));
    let expected = from_fn(|i| f64::from(u32::try_from(i + 1).or_abort("solution index")));
    let (rows, rhs) = match scenario {
        LuSolveScenario::Pivoting => {
            let mut rows = make_matrix_rows::<D>();
            rows.rotate_left(1);
            let rhs = rows.map(|row| row.iter().zip(&expected).map(|(&a, &x)| a * x).sum());
            (rows, rhs)
        }
        LuSolveScenario::DenseIllConditioned => {
            const DELTA: f64 = 1.0 / 65_536.0;
            let rows = from_fn(|i| from_fn(|j| if i == j { 1.0 + DELTA } else { 1.0 }));
            let total = f64::from(u32::try_from(D * (D + 1) / 2).or_abort("solution sum"));
            let rhs = expected.map(|value| DELTA.mul_add(value, total));
            (rows, rhs)
        }
    };
    let input = ValidatedLuSolveInput {
        matrix: Matrix::try_from_rows(rows).or_abort("diagnostic matrix"),
        rhs: Vector::try_new(rhs).or_abort("diagnostic RHS"),
        expected,
    };
    let solution = input
        .matrix
        .lu(Tolerance::try_new(0.0).or_abort("diagnostic tolerance"))
        .or_abort("diagnostic LU")
        .solve(input.rhs)
        .or_abort("diagnostic solve");
    input.validate_solution(solution.as_array());
    input
}

/// Build a positive-definite diagonal matrix spanning 112 binary exponents at D=8.
///
/// Each successive pivot is `2^-16` times the previous one. Benchmarks use a
/// zero tolerance so the complete, finite factorization remains in scope. The
/// fixed return dimension prevents extending the progression until a diagonal
/// entry underflows to zero and destroys positive-definiteness.
#[inline]
#[must_use]
pub(crate) fn make_ill_conditioned_matrix_rows() -> [[f64; 8]; 8] {
    let mut rows = [[0.0; 8]; 8];
    let mut diagonal = 1.0;
    for (index, row) in rows.iter_mut().enumerate() {
        row[index] = diagonal;
        diagonal *= 1.0 / 65_536.0;
    }
    rows
}

/// Build a positive diagonal matrix whose factors underflow in sequential order
/// but whose balanced exact product is one when `D` is a multiple of four.
#[inline]
#[must_use]
pub(crate) fn make_balanced_dynamic_range_rows<const D: usize>() -> [[f64; D]; D] {
    const TWO_NEG_800: f64 = f64::from_bits(223_u64 << 52);
    const TWO_POS_800: f64 = f64::from_bits(1823_u64 << 52);

    let mut rows = [[0.0; D]; D];
    for (index, row) in rows.iter_mut().enumerate() {
        row[index] = if index % 4 < 2 {
            TWO_NEG_800
        } else {
            TWO_POS_800
        };
    }
    rows
}

/// Build a norm input whose non-zero magnitudes decrease after the first entry.
#[inline]
#[must_use]
pub(crate) fn make_norm_descending_array<const D: usize>() -> [f64; D] {
    from_fn(|index| {
        let magnitude = vector_entry(D - index - 1, 0.0);
        if index % 2 == 0 {
            magnitude
        } else {
            -magnitude
        }
    })
}

/// Build a norm input whose entries repeatedly have the same non-zero magnitude.
#[inline]
#[must_use]
pub(crate) fn make_norm_repeated_scale_array<const D: usize>() -> [f64; D] {
    from_fn(|index| if index % 2 == 0 { 3.0 } else { -3.0 })
}

/// Build a norm input with one non-zero entry and otherwise skipped zeros.
#[inline]
#[must_use]
pub(crate) fn make_norm_sparse_array<const D: usize>() -> [f64; D] {
    let mut data = [0.0; D];
    if D > 0 {
        data[D / 2] = -3.0;
    }
    data
}

/// Build a finite norm input spanning normal, subnormal, and zero magnitudes.
#[inline]
#[must_use]
pub(crate) fn make_norm_wide_dynamic_range_array<const D: usize>() -> [f64; D] {
    const VALUES: [f64; 8] = [
        1.0e200,
        -1.0e-200,
        f64::from_bits(1),
        0.0,
        -1.0e100,
        1.0e-100,
        1.0,
        -1.0e200,
    ];

    from_fn(|index| VALUES[index % VALUES.len()])
}

/// Build the named Euclidean-norm scenario corpus in stable benchmark order.
#[inline]
#[must_use]
pub(crate) fn norm_scenarios<const D: usize>() -> [(&'static str, [f64; D]); 4] {
    [
        ("descending", make_norm_descending_array()),
        ("repeated_scale", make_norm_repeated_scale_array()),
        ("sparse", make_norm_sparse_array()),
        ("wide_dynamic_range", make_norm_wide_dynamic_range_array()),
    ]
}

/// Compute a Euclidean norm by chaining the standard library's binary `hypot`.
///
/// This is an independent overflow- and underflow-safe reference kernel for the
/// focused `norm2` benchmarks.
#[inline]
#[must_use]
pub(crate) fn iterative_hypot<const D: usize>(values: &[f64; D]) -> f64 {
    values.iter().fold(0.0, |norm, &value| norm.hypot(value))
}

/// Reproduce Delaunay's former dimension-specialized scaled norm.
///
/// D=2 delegates to binary `hypot`; larger dimensions make one pass for the
/// maximum magnitude and a second pass for the scaled sum of squares.
#[inline]
#[must_use]
pub(crate) fn delaunay_scaled_norm<const D: usize>(values: &[f64; D]) -> f64 {
    match D {
        0 => 0.0,
        1 => values[0].abs(),
        2 => values[0].hypot(values[1]),
        _ => {
            if values.iter().any(|value| value.is_nan()) {
                return f64::NAN;
            }
            if values.iter().any(|value| value.is_infinite()) {
                return f64::INFINITY;
            }

            let scale = values.iter().map(|value| value.abs()).fold(0.0, f64::max);
            if scale == 0.0 {
                return 0.0;
            }

            let scaled_sum = values.iter().fold(0.0, |sum, &value| {
                let ratio = value / scale;
                ratio.mul_add(ratio, sum)
            });
            scale * scaled_sum.sqrt()
        }
    }
}

/// Compute the matrix infinity norm using nalgebra's fixed-size storage.
/// The shared row-sum kernel provides no absolute error bound.
#[inline]
#[must_use]
pub(crate) fn nalgebra_inf_norm<const D: usize>(m: &SMatrix<f64, D, D>) -> f64 {
    max_absolute_row_sum::<D>(|r, c| m[(r, c)])
}

/// A faer matrix whose dimensions are checked once before timing the norm.
#[must_use]
pub(crate) struct FaerNormInput<const D: usize>(Mat<f64>);

impl<const D: usize> FaerNormInput<D> {
    /// Prepare a matrix for the fixed-size row-sum kernel.
    ///
    /// # Panics
    /// Panics if the matrix is not D×D.
    pub(crate) fn new(matrix: Mat<f64>) -> Self {
        assert_eq!(matrix.shape(), (D, D), "unexpected faer norm input shape");
        Self(matrix)
    }

    /// Compute the maximum absolute row sum using faer's storage.
    /// The shared row-sum kernel provides no absolute error bound.
    #[inline]
    #[must_use]
    pub(crate) fn norm_inf(&self) -> f64 {
        max_absolute_row_sum::<D>(|r, c| self.0[(r, c)])
    }
}

/// Sum absolute entries left to right in `f64` and return the largest row sum.
/// Neither benchmark adapter provides an absolute bound on accumulation error.
#[inline]
fn max_absolute_row_sum<const D: usize>(entry: impl Fn(usize, usize) -> f64) -> f64 {
    let mut max_row_sum = 0.0;

    for r in 0..D {
        let mut row_sum = 0.0;
        for c in 0..D {
            row_sum += entry(r, c).abs();
        }
        if row_sum > max_row_sum {
            max_row_sum = row_sum;
        }
    }

    max_row_sum
}
