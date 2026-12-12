#![forbid(unsafe_code)]

//! Smoke tests for the deterministic inputs used by the `vs_linalg` benchmark.

#![cfg(feature = "bench")]

use core::array::from_fn;

use approx::assert_abs_diff_eq;
use faer::linalg::matmul::dot::inner_prod;
use faer::linalg::solvers::Solve;
use faer::mat::AsMatRef;
use faer::perm::PermRef;
use faer::{Conj, Mat, Side};
use nalgebra::{Const, DimMin, SMatrix, SVector};

#[cfg(feature = "exact")]
use la_stack::ExactF64Conversion;
use la_stack::{DEFAULT_SINGULAR_TOL, Matrix, Tolerance, Vector};

#[path = "../../common/baseline_matrix.rs"]
mod baseline_matrix;
#[path = "../../common/bench_utils.rs"]
mod bench_utils;
#[path = "../../common/vs_linalg.rs"]
mod vs_linalg_common;

use baseline_matrix::{make_matrix_rows, make_vector_array, matrix_entry, vector_entry};
use vs_linalg_common::{
    FaerNormInput, LuSolveScenario, PreparedFaerLuDet, delaunay_scaled_norm, faer_det_from_ldlt,
    faer_perm_sign, iterative_hypot, make_balanced_dynamic_range_rows,
    make_ill_conditioned_matrix_rows, make_norm_descending_array, make_norm_repeated_scale_array,
    make_norm_sparse_array, make_norm_wide_dynamic_range_array, make_pivoting_matrix_rows,
    nalgebra_inf_norm, norm_scenarios, validated_lu_solve_input,
};

/// Assert scalar agreement with a tolerance that scales for larger magnitudes.
fn assert_close(label: &str, actual: f64, expected: f64) {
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
fn assert_baseline_solutions<const D: usize>(
    matrix: &Matrix<D>,
    rhs: &Vector<D>,
    solutions: [(&str, [f64; D]); 3],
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
        let budget = 8.0 * f64::from(u32::try_from(D).unwrap()) * f64::EPSILON * scale;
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
    let [(_, reference), peers @ ..] = &solutions;
    for (label, actual) in peers {
        for (i, (&value, &expected)) in actual.iter().zip(reference).enumerate() {
            assert_close(&format!("{label}[{i}]"), value, expected);
        }
    }
}

#[test]
#[should_panic(expected = "residual exceeds budget")]
fn agreeing_solvers_must_still_satisfy_the_equations() {
    let matrix = Matrix::try_from_rows(make_matrix_rows::<2>()).unwrap();
    let rhs = Vector::try_new(make_vector_array(0.0)).unwrap();
    assert_baseline_solutions(&matrix, &rhs, [("wrong", [0.0; 2]); 3]);
}

/// Copy a faer single-column solve result into an array for componentwise checks.
fn faer_column_to_array<const D: usize>(m: &Mat<f64>) -> [f64; D] {
    assert_eq!(m.shape(), (D, 1), "unexpected faer solve result shape");
    from_fn(|i| m[(i, 0)])
}

#[test]
#[should_panic(expected = "unexpected faer solve result shape")]
fn faer_column_to_array_rejects_extra_columns() {
    let _ = faer_column_to_array::<2>(&Mat::zeros(2, 2));
}

/// Copy a nalgebra stack vector into an array for componentwise checks.
fn nalgebra_vector_to_array<const D: usize>(v: &SVector<f64, D>) -> [f64; D] {
    let mut data = [0.0; D];
    data.copy_from_slice(v.as_slice());
    data
}

/// Check LU determinant and solve agreement for one benchmark dimension.
fn assert_lu_agreement<const D: usize>()
where
    Const<D>: DimMin<Const<D>, Output = Const<D>>,
{
    for scenario in [
        LuSolveScenario::Pivoting,
        LuSolveScenario::DenseIllConditioned,
    ] {
        let input = validated_lu_solve_input::<D>(scenario);
        let na = SMatrix::<f64, D, D>::from_fn(|i, j| input.matrix().as_rows()[i][j]);
        let nrhs = SVector::<f64, D>::from_fn(|i, _| input.rhs().as_array()[i]);
        let nx = na.lu().solve(&nrhs).unwrap_or_else(|| {
            panic!(
                "nalgebra diagnostic solve failed for {}, D={D}",
                scenario.name()
            )
        });
        input.validate_solution(&nalgebra_vector_to_array(&nx));

        let fa = Mat::from_fn(D, D, |i, j| input.matrix().as_rows()[i][j]);
        let frhs = Mat::from_fn(D, 1, |i, _| input.rhs().as_array()[i]);
        let fx = fa.partial_piv_lu().solve(&frhs);
        input.validate_solution(&faer_column_to_array(&fx));
    }
    let a = Matrix::<D>::try_from_rows(make_matrix_rows::<D>())
        .unwrap_or_else(|err| panic!("la_stack matrix construction failed: {err}"));
    let rhs = Vector::<D>::try_new(make_vector_array::<D>(0.0))
        .unwrap_or_else(|err| panic!("la_stack RHS vector construction failed: {err}"));
    let na = SMatrix::<f64, D, D>::from_fn(matrix_entry::<D>);
    let nrhs = SVector::<f64, D>::from_fn(|i, _| vector_entry(i, 0.0));
    let fa = Mat::<f64>::from_fn(D, D, matrix_entry::<D>);
    let frhs = Mat::<f64>::from_fn(D, 1, |i, _| vector_entry(i, 0.0));

    let la_lu = a
        .lu(DEFAULT_SINGULAR_TOL)
        .unwrap_or_else(|err| panic!("la_stack LU factorization failed: {err}"));
    let na_lu = na.lu();
    let fa_lu = fa.partial_piv_lu();

    let la_lu_det = la_lu
        .det()
        .unwrap_or_else(|err| panic!("la_stack LU determinant failed: {err}"));
    let la_matrix_det = a
        .det()
        .unwrap_or_else(|err| panic!("la_stack Matrix determinant failed: {err}"));
    assert_close("la_stack_det", la_matrix_det, la_lu_det);
    assert_close("nalgebra_det_from_lu", na_lu.determinant(), la_lu_det);
    assert_close(
        "faer_det_from_lu",
        PreparedFaerLuDet::new(&fa_lu).det(),
        la_lu_det,
    );

    let la_lu_x = la_lu
        .solve(rhs)
        .unwrap_or_else(|err| panic!("la_stack LU solve failed: {err}"));
    let na_lu_x = na_lu
        .solve(&nrhs)
        .unwrap_or_else(|| panic!("nalgebra LU solve returned no result"));
    let fa_lu_x = fa_lu.solve(&frhs);
    assert_baseline_solutions(
        &a,
        &rhs,
        [
            ("la_stack_solve_from_lu", la_lu_x.into_array()),
            ("nalgebra_solve_from_lu", nalgebra_vector_to_array(&na_lu_x)),
            ("faer_solve_from_lu", faer_column_to_array(&fa_lu_x)),
        ],
    );
}

/// Check LDLT/Cholesky determinant and solve agreement for one dimension.
fn assert_ldlt_agreement<const D: usize>() {
    let a = Matrix::<D>::try_from_rows(make_matrix_rows::<D>())
        .unwrap_or_else(|err| panic!("la_stack matrix construction failed: {err}"));
    let rhs = Vector::<D>::try_new(make_vector_array::<D>(0.0))
        .unwrap_or_else(|err| panic!("la_stack RHS vector construction failed: {err}"));
    let na = SMatrix::<f64, D, D>::from_fn(matrix_entry::<D>);
    let nrhs = SVector::<f64, D>::from_fn(|i, _| vector_entry(i, 0.0));
    let fa = Mat::<f64>::from_fn(D, D, matrix_entry::<D>);
    let frhs = Mat::<f64>::from_fn(D, 1, |i, _| vector_entry(i, 0.0));

    let la_ldlt = a
        .ldlt(DEFAULT_SINGULAR_TOL)
        .unwrap_or_else(|err| panic!("la_stack LDLT factorization failed: {err}"));
    let na_cholesky = na
        .cholesky()
        .unwrap_or_else(|| panic!("nalgebra Cholesky factorization returned no result"));
    let fa_ldlt = fa
        .ldlt(Side::Lower)
        .unwrap_or_else(|err| panic!("faer LDLT factorization failed: {err}"));

    let la_ldlt_det = la_ldlt
        .det()
        .unwrap_or_else(|err| panic!("la_stack LDLT determinant failed: {err}"));
    assert_close(
        "nalgebra_det_from_cholesky",
        na_cholesky.determinant(),
        la_ldlt_det,
    );
    assert_close(
        "faer_det_from_ldlt",
        faer_det_from_ldlt(&fa_ldlt),
        la_ldlt_det,
    );

    let la_ldlt_x = la_ldlt
        .solve(rhs)
        .unwrap_or_else(|err| panic!("la_stack LDLT solve failed: {err}"));
    let na_cholesky_x = na_cholesky.solve(&nrhs);
    let fa_ldlt_x = fa_ldlt.solve(&frhs);
    assert_baseline_solutions(
        &a,
        &rhs,
        [
            ("la_stack_solve_from_ldlt", la_ldlt_x.into_array()),
            (
                "nalgebra_solve_from_cholesky",
                nalgebra_vector_to_array(&na_cholesky_x),
            ),
            ("faer_solve_from_ldlt", faer_column_to_array(&fa_ldlt_x)),
        ],
    );
}

/// Check vector dot-product and norm agreement for one benchmark dimension.
fn assert_vector_operation_agreement<const D: usize>() {
    let v1 = Vector::<D>::try_new(make_vector_array::<D>(0.0))
        .unwrap_or_else(|err| panic!("la_stack vector construction failed: {err}"));
    let v2 = Vector::<D>::try_new(make_vector_array::<D>(1.0))
        .unwrap_or_else(|err| panic!("la_stack vector construction failed: {err}"));
    let nv1 = SVector::<f64, D>::from_fn(|i, _| vector_entry(i, 0.0));
    let nv2 = SVector::<f64, D>::from_fn(|i, _| vector_entry(i, 1.0));
    let fv1 = Mat::<f64>::from_fn(D, 1, |i, _| vector_entry(i, 0.0));
    let fv2 = Mat::<f64>::from_fn(D, 1, |i, _| vector_entry(i, 1.0));

    // The fixture is (1, ..., D) dotted with (2, ..., D + 1).
    // Its exact integer value is sum k(k + 1) = D(D + 1)(D + 2)/3.
    // All products and partial sums are exactly representable at D <= 64.
    let dimension = i32::try_from(D).unwrap();
    let expected_dot = f64::from(dimension * (dimension + 1) * (dimension + 2) / 3);
    let la_dot = v1
        .dot(&v2)
        .unwrap_or_else(|err| panic!("la_stack dot failed: {err}"));
    let fa_dot = inner_prod(fv1.col(0).transpose(), Conj::No, fv2.col(0), Conj::No);
    assert_abs_diff_eq!(la_dot, expected_dot, epsilon = 0.0);
    assert_abs_diff_eq!(nv1.dot(&nv2), expected_dot, epsilon = 0.0);
    assert_abs_diff_eq!(fa_dot, expected_dot, epsilon = 0.0);

    let la_norm_squared = v1
        .norm_squared()
        .unwrap_or_else(|err| panic!("la_stack norm_squared failed: {err}"));
    assert_close("nalgebra_norm_squared", nv1.norm_squared(), la_norm_squared);
    let fa_norm_squared = fv1.as_mat_ref().squared_norm_l2();
    assert_close("faer_norm2_sq", fa_norm_squared, la_norm_squared);

    let la_norm = v1
        .norm()
        .unwrap_or_else(|err| panic!("la_stack norm failed: {err}"));
    assert_close(
        "iterative_f64_hypot",
        iterative_hypot(v1.as_array()),
        la_norm,
    );
    assert_close(
        "delaunay_scaled_norm",
        delaunay_scaled_norm(v1.as_array()),
        la_norm,
    );
    assert_close("nalgebra_norm", nv1.norm(), la_norm);
    assert_close("faer_norm_l2", fv1.as_mat_ref().norm_l2(), la_norm);

    for (scenario, values) in norm_scenarios::<D>() {
        let vector = Vector::<D>::try_new(values).unwrap_or_else(|err| {
            panic!("la_stack {scenario} norm scenario construction failed: {err}")
        });
        let expected = vector
            .norm()
            .unwrap_or_else(|err| panic!("la_stack {scenario} norm failed: {err}"));
        assert_close(scenario, iterative_hypot(&values), expected);
        assert_close(scenario, delaunay_scaled_norm(&values), expected);
    }
}

#[test]
fn norm_scenario_inputs_cover_distinct_branch_and_range_profiles() {
    let descending = make_norm_descending_array::<8>();
    assert!(
        descending
            .windows(2)
            .all(|pair| pair[0].abs() > pair[1].abs())
    );

    let repeated = make_norm_repeated_scale_array::<8>();
    assert!(
        repeated
            .iter()
            .all(|entry| entry.abs().to_bits() == 3.0f64.to_bits())
    );

    let sparse = make_norm_sparse_array::<8>();
    assert_eq!(sparse.iter().filter(|entry| **entry != 0.0).count(), 1);

    let wide = make_norm_wide_dynamic_range_array::<8>();
    assert!(wide.iter().any(|entry| entry.abs() >= 1.0e200));
    assert!(wide.iter().any(|entry| entry.is_subnormal()));
    assert!(wide.contains(&0.0));
}

#[test]
fn faer_lu_determinant_includes_odd_row_permutation_sign() {
    let matrix = Mat::<f64>::from_fn(2, 2, |row, col| [[0.0, 2.0], [3.0, 4.0]][row][col]);
    let lu = matrix.partial_piv_lu();

    assert_close(
        "faer odd row-permutation sign",
        faer_perm_sign(lu.P()),
        -1.0,
    );
    assert_close(
        "faer determinant with one pivot swap",
        PreparedFaerLuDet::new(&lu).det(),
        -6.0,
    );
}

#[test]
fn scalar_agreement_rejects_non_finite_values() {
    for (actual, expected) in [
        (f64::INFINITY, f64::INFINITY),
        (f64::NEG_INFINITY, -1.0),
        (f64::NAN, 1.0),
        (1.0, f64::NAN),
    ] {
        assert!(
            std::panic::catch_unwind(|| assert_close("non-finite regression", actual, expected))
                .is_err()
        );
    }
}

#[test]
fn faer_permutation_sign_handles_valid_cycle_parities() {
    let empty = PermRef::new_checked(&[], &[], 0);
    let identity = PermRef::new_checked(&[0, 1, 2], &[0, 1, 2], 3);
    let transposition = PermRef::new_checked(&[1, 0], &[1, 0], 2);
    let three_cycle = PermRef::new_checked(&[1, 2, 0], &[2, 0, 1], 3);

    assert_close("empty permutation sign", faer_perm_sign(empty), 1.0);
    assert_close("identity permutation sign", faer_perm_sign(identity), 1.0);
    assert_close(
        "transposition permutation sign",
        faer_perm_sign(transposition),
        -1.0,
    );
    assert_close(
        "three-cycle permutation sign",
        faer_perm_sign(three_cycle),
        1.0,
    );
}

#[test]
fn faer_permutation_sign_handles_large_transpositions() {
    let mut forward: [usize; 129] = from_fn(|index| index);
    forward.swap(127, 128);
    let permutation = PermRef::new_checked(&forward, &forward, forward.len());

    assert_close(
        "large transposition permutation sign",
        faer_perm_sign(permutation),
        -1.0,
    );
}

#[test]
fn ill_conditioned_fixture_is_fixed_positive_definite_d8() {
    let rows = make_ill_conditioned_matrix_rows();

    for (row_index, row) in rows.iter().enumerate() {
        for (col_index, &value) in row.iter().enumerate() {
            if row_index == col_index {
                assert!(value.is_normal() && value.is_sign_positive());
            } else {
                assert_eq!(value.to_bits(), 0.0f64.to_bits());
            }
        }
    }
    assert_eq!(
        rows[7][7].to_bits(),
        f64::from_bits(911_u64 << 52).to_bits()
    );
}

#[test]
fn stress_inputs_exercise_pivoting_conditioning_and_scaled_products() {
    let zero_tolerance = Tolerance::try_new(0.0).unwrap();

    let pivoting_rows = make_pivoting_matrix_rows::<8>();
    assert!(pivoting_rows[1][0].abs() > pivoting_rows[0][0].abs());
    let pivoting = Matrix::<8>::try_from_rows(pivoting_rows).unwrap();
    let pivoting_lu = pivoting.lu(zero_tolerance).unwrap();
    let pivoting_det = pivoting_lu.det().unwrap();
    assert!(pivoting_det.is_finite());

    #[cfg(feature = "exact")]
    {
        // The fixture is the shared baseline matrix with one row swap, so its
        // exact determinant is the negation of the baseline determinant. This
        // Bareiss-backed oracle is independent of the timed floating LU path.
        let baseline = Matrix::<8>::try_from_rows(make_matrix_rows::<8>()).unwrap();
        let expected = -baseline.det_exact().unwrap();
        let expected_f64 = expected.to_rounded_f64().unwrap();
        assert_close(
            "pivoting LU determinant against exact row-swap oracle",
            pivoting_det,
            expected_f64,
        );
    }

    let ill_conditioned = Matrix::<8>::try_from_rows(make_ill_conditioned_matrix_rows()).unwrap();
    let expected_ill_conditioned_det = f64::from_bits((1023_u64 - 448) << 52);
    assert_eq!(
        ill_conditioned
            .lu(zero_tolerance)
            .unwrap()
            .det()
            .unwrap()
            .to_bits(),
        expected_ill_conditioned_det.to_bits()
    );
    assert_eq!(
        ill_conditioned
            .ldlt(zero_tolerance)
            .unwrap()
            .det()
            .unwrap()
            .to_bits(),
        expected_ill_conditioned_det.to_bits()
    );

    {
        let balanced = Matrix::<8>::try_from_rows(make_balanced_dynamic_range_rows()).unwrap();
        assert_eq!(balanced.lu(zero_tolerance).unwrap().det(), Ok(1.0));
        assert_eq!(balanced.ldlt(zero_tolerance).unwrap().det(), Ok(1.0));
    }
}

/// Check matrix infinity-norm agreement for one benchmark dimension.
fn assert_matrix_norm_inf_agreement<const D: usize>() {
    let a = Matrix::<D>::try_from_rows(make_matrix_rows::<D>())
        .unwrap_or_else(|err| panic!("la_stack matrix construction failed: {err}"));
    let na = SMatrix::<f64, D, D>::from_fn(matrix_entry::<D>);
    let fa = FaerNormInput::<D>::new(Mat::from_fn(D, D, matrix_entry::<D>));

    let la_norm = a
        .norm_inf()
        .unwrap_or_else(|err| panic!("la_stack norm_inf failed: {err}"));
    assert_close("nalgebra_inf_norm", nalgebra_inf_norm(&na), la_norm);
    assert_close("faer_inf_norm", fa.norm_inf(), la_norm);
}

#[test]
#[should_panic(expected = "unexpected faer norm input shape")]
fn faer_norm_input_rejects_extra_rows() {
    let _ = FaerNormInput::<2>::new(Mat::zeros(3, 2));
}

#[test]
fn matrix_norm_inf_distinguishes_absolute_row_sums_from_column_sums() {
    // Absolute row sums are 7 and 3. Column sums peak at 6 and signed rows at 3.
    let rows = [[-3.0, 4.0], [1.0, 2.0]];
    let matrix = Matrix::try_from_rows(rows).unwrap();
    let na = SMatrix::<f64, 2, 2>::from_fn(|i, j| rows[i][j]);
    let fa = FaerNormInput::<2>::new(Mat::from_fn(2, 2, |i, j| rows[i][j]));
    assert_eq!(matrix.norm_inf(), Ok(7.0));
    assert_abs_diff_eq!(nalgebra_inf_norm(&na), 7.0, epsilon = 0.0);
    assert_abs_diff_eq!(fa.norm_inf(), 7.0, epsilon = 0.0);
}

/// Generate focused cross-crate smoke tests for a benchmark dimension.
macro_rules! gen_smoke_tests {
    ($d:literal, $lu:ident, $ldlt:ident, $vector:ident, $norm:ident) => {
        #[test]
        fn $lu() {
            assert_lu_agreement::<$d>();
        }

        #[test]
        fn $ldlt() {
            assert_ldlt_agreement::<$d>();
        }

        #[test]
        fn $vector() {
            assert_vector_operation_agreement::<$d>();
        }

        #[test]
        fn $norm() {
            assert_matrix_norm_inf_agreement::<$d>();
        }
    };
}

gen_smoke_tests!(
    2,
    vs_linalg_lu_agrees_2d,
    vs_linalg_ldlt_agrees_2d,
    vs_linalg_vector_operations_agree_2d,
    vs_linalg_matrix_norm_inf_agrees_2d
);
gen_smoke_tests!(
    3,
    vs_linalg_lu_agrees_3d,
    vs_linalg_ldlt_agrees_3d,
    vs_linalg_vector_operations_agree_3d,
    vs_linalg_matrix_norm_inf_agrees_3d
);
gen_smoke_tests!(
    4,
    vs_linalg_lu_agrees_4d,
    vs_linalg_ldlt_agrees_4d,
    vs_linalg_vector_operations_agree_4d,
    vs_linalg_matrix_norm_inf_agrees_4d
);
gen_smoke_tests!(
    5,
    vs_linalg_lu_agrees_5d,
    vs_linalg_ldlt_agrees_5d,
    vs_linalg_vector_operations_agree_5d,
    vs_linalg_matrix_norm_inf_agrees_5d
);
gen_smoke_tests!(
    8,
    vs_linalg_lu_agrees_8d,
    vs_linalg_ldlt_agrees_8d,
    vs_linalg_vector_operations_agree_8d,
    vs_linalg_matrix_norm_inf_agrees_8d
);
gen_smoke_tests!(
    16,
    vs_linalg_lu_agrees_16d,
    vs_linalg_ldlt_agrees_16d,
    vs_linalg_vector_operations_agree_16d,
    vs_linalg_matrix_norm_inf_agrees_16d
);
gen_smoke_tests!(
    32,
    vs_linalg_lu_agrees_32d,
    vs_linalg_ldlt_agrees_32d,
    vs_linalg_vector_operations_agree_32d,
    vs_linalg_matrix_norm_inf_agrees_32d
);
gen_smoke_tests!(
    64,
    vs_linalg_lu_agrees_64d,
    vs_linalg_ldlt_agrees_64d,
    vs_linalg_vector_operations_agree_64d,
    vs_linalg_matrix_norm_inf_agrees_64d
);
