#![forbid(unsafe_code)]

//! Regression coverage for finite solve results and substitution error order.

use pastey::paste;

use la_stack::{ArithmeticOperation, DEFAULT_SINGULAR_TOL, LaError, Matrix, Vector};

fn unit_vector<const D: usize>(index: usize) -> Vector<D> {
    let mut entries = [0.0; D];
    entries[index] = 1.0;
    Vector::try_new(entries).unwrap()
}

fn assert_diagonal_overflow<const D: usize>() {
    // Exercise every output coordinate, including the last one finalized by LU.
    for index in 0..D {
        let mut rows = Matrix::<D>::identity().into_rows();
        rows[index][index] = 1.0e-11;
        let a = Matrix::try_from_rows(rows).unwrap();
        let mut rhs = [0.0; D];
        rhs[index] = 1.0e300;
        let b = Vector::try_new(rhs).unwrap();
        let lu = a.lu(DEFAULT_SINGULAR_TOL).unwrap();
        let ldlt = a.ldlt(DEFAULT_SINGULAR_TOL).unwrap();
        assert_eq!(
            lu.solve(b),
            Err(LaError::non_finite_computation_step(
                ArithmeticOperation::LuSolve,
                index,
            )),
        );
        assert_eq!(
            ldlt.solve(b),
            Err(LaError::non_finite_computation_step(
                ArithmeticOperation::LdltSolve,
                index,
            )),
        );

        // Reuse the same factors after failure at each substitution step.
        // The diagonal itself is the RHS for the all-ones solution.
        let retry = Vector::try_new(core::array::from_fn(|i| rows[i][i])).unwrap();
        let ones = Vector::try_new([1.0; D]).unwrap();
        assert_eq!(lu.solve(retry), Ok(ones));
        assert_eq!(ldlt.solve(retry), Ok(ones));
        assert_eq!(lu.det(), Ok(rows[index][index]));
        assert_eq!(ldlt.det(), Ok(rows[index][index]));
    }
}

fn assert_forward_overflow<const D: usize>() {
    let mut rows = Matrix::<D>::identity().into_rows();
    rows[D - 1][0] = -1.0;
    let mut rhs = [0.0; D];
    rhs[0] = f64::MAX;
    rhs[D - 1] = f64::MAX;
    let b = Vector::try_new(rhs).unwrap();
    let lu = Matrix::try_from_rows(rows)
        .unwrap()
        .lu(DEFAULT_SINGULAR_TOL)
        .unwrap();
    assert_eq!(
        lu.solve(b),
        Err(LaError::non_finite_computation_step(
            ArithmeticOperation::LuSolve,
            D - 1,
        )),
    );

    // A = L Lᵀ with L[D-1, 0] = -1 and unit diagonal, so the same
    // forward substitution overflows before either solve reaches finalization.
    rows[0][D - 1] = -1.0;
    rows[D - 1][D - 1] = 2.0;
    let ldlt = Matrix::try_from_rows(rows)
        .unwrap()
        .ldlt(DEFAULT_SINGULAR_TOL)
        .unwrap();
    assert_eq!(
        ldlt.solve(b),
        Err(LaError::non_finite_computation_step(
            ArithmeticOperation::LdltSolve,
            D - 1,
        )),
    );

    // Both systems share their first column, so A e₀ is the same RHS.
    let first = Vector::try_new(rows.map(|row| row[0])).unwrap();
    assert_eq!(lu.solve(first), Ok(unit_vector(0)));
    assert_eq!(ldlt.solve(first), Ok(unit_vector(0)));
}

fn assert_back_substitution_overflow<const D: usize>() {
    // Test each possible failing row. In the all-rows case, a final ascending
    // scan would report 0 instead of the required descending solve step D-2.
    let single_rows = (0..D - 1).map(|i| i..i + 1);
    for failing_rows in single_rows.chain(core::iter::once(0..D - 1)) {
        let expected_index = failing_rows.end - 1;
        let mut upper = Matrix::<D>::identity().into_rows();
        let mut spd = upper;
        let mut last_diagonal = 1.0;
        for i in failing_rows {
            upper[i][D - 1] = 2.0;
            spd[i][D - 1] = 2.0;
            spd[D - 1][i] = 2.0;
            last_diagonal += 4.0;
        }
        // A = L Lᵀ, where L's final row contains the selected multipliers.
        spd[D - 1][D - 1] = last_diagonal;
        let mut rhs = [0.0; D];
        rhs[D - 1] = 1.0e308;
        let b = Vector::try_new(rhs).unwrap();
        let lu = Matrix::try_from_rows(upper)
            .unwrap()
            .lu(DEFAULT_SINGULAR_TOL)
            .unwrap();
        assert_eq!(
            lu.solve(b),
            Err(LaError::non_finite_computation_step(
                ArithmeticOperation::LuSolve,
                expected_index,
            )),
        );
        let ldlt = Matrix::try_from_rows(spd)
            .unwrap()
            .ldlt(DEFAULT_SINGULAR_TOL)
            .unwrap();
        assert_eq!(
            ldlt.solve(b),
            Err(LaError::non_finite_computation_step(
                ArithmeticOperation::LdltSolve,
                expected_index,
            )),
        );

        // Retry through every affected row using each system's last column.
        let upper_last = Vector::try_new(upper.map(|row| row[D - 1])).unwrap();
        let spd_last = Vector::try_new(spd.map(|row| row[D - 1])).unwrap();
        assert_eq!(lu.solve(upper_last), Ok(unit_vector(D - 1)));
        assert_eq!(ldlt.solve(spd_last), Ok(unit_vector(D - 1)));
    }
}

macro_rules! gen_tests {
    ($d:literal) => {
        paste! {
            #[test]
            fn [<diagonal_overflow_ $d d>]() {
                assert_diagonal_overflow::<$d>();
            }

            #[test]
            fn [<forward_overflow_ $d d>]() {
                assert_forward_overflow::<$d>();
            }

            #[test]
            fn [<back_substitution_overflow_ $d d>]() {
                assert_back_substitution_overflow::<$d>();
            }
        }
    };
}

gen_tests!(2);
gen_tests!(3);
gen_tests!(4);
gen_tests!(5);
gen_tests!(8);
gen_tests!(16);
gen_tests!(32);
gen_tests!(64);
