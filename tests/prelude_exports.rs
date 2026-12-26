#![forbid(unsafe_code)]

//! Downstream-style contract tests for the public prelude and explicit root exports.

use core::assert_matches;

use approx::assert_abs_diff_eq;

use la_stack::prelude::*;
use la_stack::{ERR_COEFF_2, ERR_COEFF_3, ERR_COEFF_4};

const _: [f64; 3] = [ERR_COEFF_2, ERR_COEFF_3, ERR_COEFF_4];

// No Clone, Copy, or Debug: dispatch must accept an ordinary consuming closure.
struct MoveOnly(usize);

macro_rules! gen_dispatch_capture_tests {
    ($name:ident, $dispatch:ident, $entry:expr, $max:expr) => {
        #[test]
        fn $name() -> Result<(), LaError> {
            // A caller's value named Err must not affect the generated error arm.
            struct Err;
            let _caller_value = Err;

            for dimension in 2..=5 {
                let mut visited = Vec::new();
                let count = $dispatch!(dimension, |matrix| -> Result<usize, LaError> {
                    visited.push(matrix.as_rows().len());
                    Ok(visited.len())
                })?;
                assert_eq!(count, 1);
                assert_eq!(visited, [dimension]);

                let count = $dispatch!(dimension, |mut matrix| -> Result<usize, LaError> {
                    matrix.set(0, 0, $entry)?;
                    visited.push(matrix.as_rows().len());
                    Ok(visited.len())
                })?;
                assert_eq!(count, 2);
                assert_eq!(visited, [dimension, dimension]);

                let captured = MoveOnly(dimension);
                let moved = $dispatch!(dimension, |matrix| -> Result<MoveOnly, LaError> {
                    assert_eq!(matrix.as_rows().len(), dimension);
                    Ok(captured)
                })?;
                assert_eq!(moved.0, dimension);

                let captured = MoveOnly(dimension);
                let moved = $dispatch!(dimension, |mut matrix| -> Result<MoveOnly, LaError> {
                    matrix.set(0, 0, $entry)?;
                    assert_eq!(matrix.as_rows().len(), dimension);
                    Ok(captured)
                })?;
                assert_eq!(moved.0, dimension);
            }

            let mut visited = Vec::new();
            let rejected = $dispatch!(99usize, |matrix| -> Result<(), LaError> {
                visited.push(matrix.as_rows().len());
                Ok(())
            });
            assert_eq!(
                rejected,
                Result::Err(LaError::unsupported_dimension(99, $max))
            );
            assert!(visited.is_empty());
            let rejected = $dispatch!(99usize, |mut matrix| -> Result<(), LaError> {
                matrix.set(0, 0, $entry)?;
                visited.push(matrix.as_rows().len());
                Ok(())
            });
            assert_eq!(
                rejected,
                Result::Err(LaError::unsupported_dimension(99, $max))
            );
            assert!(visited.is_empty());
            Ok(())
        }
    };
}

gen_dispatch_capture_tests!(
    stack_dispatch_accepts_borrowed_and_consuming_captures,
    try_with_stack_matrix,
    1.0,
    MAX_STACK_MATRIX_DISPATCH_DIM
);
gen_dispatch_capture_tests!(
    interval_dispatch_accepts_borrowed_and_consuming_captures,
    try_with_interval_matrix,
    Interval::ONE,
    MAX_INTERVAL_MATRIX_DIM
);
#[cfg(feature = "exact")]
gen_dispatch_capture_tests!(
    rational_dispatch_accepts_borrowed_and_consuming_captures,
    try_with_rational_matrix,
    BigRational::from_integer(1.into()),
    MAX_RATIONAL_MATRIX_DISPATCH_DIM
);

#[test]
fn common_prelude_supports_downstream_composition() -> Result<(), LaError> {
    let matrix = Matrix::<2>::identity();
    let vector = Vector::<2>::try_new([1.0, 2.0])?;
    let tolerance = Tolerance::try_new(0.0)?;
    let Some(estimate): Option<DeterminantWithErrorBound> = matrix.det_direct_with_errbound()?
    else {
        panic!("the 2x2 identity must have a certified direct determinant bound");
    };
    assert_abs_diff_eq!(estimate.determinant(), 1.0, epsilon = 0.0);
    assert!(estimate.absolute_error_bound() >= 0.0);
    let sign: Option<la_stack::DeterminantSign> = estimate.certified_nonzero_sign();
    assert_eq!(sign, Some(DeterminantSign::Positive));

    let lu: Lu<2> = matrix.lu(tolerance)?;
    let ldlt: Ldlt<2> = matrix.ldlt(tolerance)?;
    let lu_solution = lu.solve(vector)?.into_array();
    let ldlt_solution = ldlt.solve(vector)?.into_array();
    for (actual, expected) in lu_solution.into_iter().zip([1.0, 2.0]) {
        assert_abs_diff_eq!(actual, expected, epsilon = 1e-12);
    }
    for (actual, expected) in ldlt_solution.into_iter().zip([1.0, 2.0]) {
        assert_abs_diff_eq!(actual, expected, epsilon = 1e-12);
    }

    assert_abs_diff_eq!(DEFAULT_SINGULAR_TOL.get(), 1e-12, epsilon = 0.0);
    assert_eq!(ArithmeticOperation::LuSolve.to_string(), "LU solve");
    assert_eq!(FactorizationKind::Lu.to_string(), "LU");
    // Error categories stay available even when the producing API is gated.
    assert_eq!(
        PolynomialWork::TermProducts.to_string(),
        "coefficient-pair products"
    );

    assert_matches!(
        Tolerance::try_new(-1.0),
        Err(LaError::InvalidTolerance {
            value: -1.0,
            reason: InvalidToleranceReason::Negative,
            ..
        })
    );
    assert_matches!(
        LaError::non_finite_input_vector(1),
        LaError::NonFinite {
            location: NonFiniteLocation::VectorEntry { index: 1, .. },
            origin: NonFiniteOrigin::Input,
            ..
        }
    );
    assert_matches!(
        LaError::not_positive_semidefinite_negative(0, -1.0),
        LaError::NotPositiveSemidefinite {
            violation: PositiveSemidefiniteViolation::NegativePivot { value: -1.0, .. },
            ..
        }
    );
    assert_matches!(
        LaError::singular_exact(0),
        LaError::Singular {
            reason: SingularityReason::Exact,
            ..
        }
    );
    assert!(
        LaError::unrepresentable(None, UnrepresentableReason::RequiresRounding).requires_rounding()
    );

    let dispatched = try_with_stack_matrix!(2usize, |mut dynamic| -> Result<f64, LaError> {
        dynamic.set(0, 0, 1.0)?;
        dynamic.set(1, 1, 1.0)?;
        dynamic.det()
    })?;
    assert_abs_diff_eq!(dispatched, 1.0, epsilon = 0.0);
    assert_eq!(MAX_STACK_MATRIX_DISPATCH_DIM, 7);

    let interval = Interval::try_from_subtraction(1.0, 0.1)?;
    assert!(interval.lower() <= 1.0 - 0.1);
    assert!(interval.upper() >= 1.0 - 0.1);
    let interval_matrix = IntervalMatrix::<2>::identity();
    assert_eq!(
        interval_matrix.det_sign()?,
        IntervalDeterminantSign::Positive
    );
    let interval_sign =
        try_with_interval_matrix!(MAX_INTERVAL_MATRIX_DIM, |matrix| -> Result<
            IntervalDeterminantSign,
            LaError,
        > { matrix.det_sign() },)?;
    assert_eq!(interval_sign, IntervalDeterminantSign::Zero);
    assert_matches!(
        LaError::inverted_interval(2.0, 1.0),
        LaError::InvertedInterval {
            lower: 2.0,
            upper: 1.0,
            ..
        }
    );
    Ok(())
}

#[test]
fn prelude_supports_certified_threshold_comparisons() -> Result<(), LaError> {
    let vector = Vector::try_new([1.0, 2.0])?;
    let dot: ScalarWithErrorBound = vector
        .dot_with_errbound(&vector)?
        .expect("ordinary vector inputs must have a certified dot bound");
    assert_abs_diff_eq!(dot.estimate(), 5.0, epsilon = 0.0);
    assert!(dot.lower_bound() <= 5.0);
    assert!(dot.upper_bound() >= 5.0);
    assert_eq!(dot.certified_greater_than(Interval::ONE), Some(true));
    assert_eq!(dot.certified_greater_than(Interval::point(5.0)?), None);

    let tiny = Vector::try_new([f64::MIN_POSITIVE])?;
    let positive = tiny
        .dot_with_errbound(&tiny)?
        .and_then(|value| value.certified_greater_than(Interval::ZERO));
    assert_eq!(positive, None);
    Ok(())
}

#[test]
fn determinant_sign_has_a_feature_independent_integer_encoding() {
    assert_eq!(DeterminantSign::Negative.as_i8(), -1);
    assert_eq!(DeterminantSign::Zero.as_i8(), 0);
    assert_eq!(DeterminantSign::Positive.as_i8(), 1);
}

#[test]
fn determinant_filter_is_const_and_feature_independent() {
    const fn identity_sign<const D: usize>() -> Result<Option<DeterminantSign>, LaError> {
        match Matrix::<D>::identity().det_direct_with_errbound() {
            Ok(Some(estimate)) => Ok(estimate.certified_nonzero_sign()),
            Ok(None) => Ok(None),
            Err(error) => Err(error),
        }
    }
    const SIGNS: [Result<Option<DeterminantSign>, LaError>; 6] = [
        identity_sign::<0>(),
        identity_sign::<1>(),
        identity_sign::<2>(),
        identity_sign::<3>(),
        identity_sign::<4>(),
        identity_sign::<5>(),
    ];
    assert_eq!(SIGNS, [Ok(Some(DeterminantSign::Positive)); 6]);
    assert_eq!(const { identity_sign::<6>() }, Ok(None));

    // Equal rows can produce a *nonzero* rounded estimate. Its sign is unusable.
    let e = 2.0_f64.powi(-27);
    let row = [1.0 + e, 1.0 - e, 1.0];
    let matrix = Matrix::try_from_rows([[1.0; 3], row, row]).unwrap();
    let pair = matrix.det_direct_with_errbound().unwrap().unwrap();
    assert_eq!(pair.determinant().to_bits(), (-2.0_f64.powi(-54)).to_bits());
    assert_eq!(pair.certified_nonzero_sign(), None);
    #[cfg(feature = "exact")]
    assert_eq!(matrix.det_sign_exact(), DeterminantSign::Zero);
}

#[test]
fn interval_error_categories_are_available_from_the_prelude() {
    assert_matches!(
        LaError::non_finite_input_interval_bound(IntervalBound::Lower),
        LaError::NonFinite {
            location: NonFiniteLocation::IntervalBound {
                bound: IntervalBound::Lower,
                ..
            },
            ..
        }
    );
    assert_matches!(
        LaError::non_finite_input_interval_operand(Operand::Right),
        LaError::NonFinite {
            location: NonFiniteLocation::IntervalOperand {
                operand: Operand::Right,
                ..
            },
            ..
        }
    );
    assert_matches!(
        LaError::interval_range_exhausted(ArithmeticOperation::IntervalAddition),
        LaError::IntervalRangeExhausted {
            operation: ArithmeticOperation::IntervalAddition,
            ..
        }
    );
}

#[cfg(feature = "exact")]
#[test]
fn rational_constructors_accept_mutably_borrowed_state() -> Result<(), LaError> {
    let integer = |n: usize| BigRational::from_integer(n.into());
    let mut cells = Vec::new();
    let matrix = RationalMatrix::<2>::try_from_fn(|row, col| {
        cells.push((row, col));
        integer(cells.len())
    })?;
    assert_eq!(cells, [(0, 0), (0, 1), (1, 0), (1, 1)]);
    assert_eq!(
        matrix.as_rows(),
        &[[integer(1), integer(2)], [integer(3), integer(4)]]
    );

    let mut indices = Vec::new();
    let vector = RationalVector::<3>::try_from_fn(|index| {
        indices.push(index);
        integer(indices.len())
    })?;
    assert_eq!(indices, [0, 1, 2]);
    assert_eq!(vector.as_array(), &[integer(1), integer(2), integer(3)]);
    Ok(())
}

#[cfg(feature = "exact")]
#[test]
fn polynomial_accepts_a_single_pass_iterator() -> Result<(), LaError> {
    let mut terms = vec![
        (4, BigRational::from_integer(1.into())),
        (4, BigRational::from_integer(2.into())),
    ];
    // The mutable borrow prevents cloning or restarting this iterator.
    let input = core::iter::from_fn(|| terms.pop());
    let polynomial = SparsePolynomial::try_from_terms(input)?;
    assert_eq!(terms, []);
    assert_eq!(polynomial.terms().len(), 1);
    assert_eq!(
        polynomial.leading_term(),
        Some((4, &BigRational::from_integer(3.into())))
    );
    Ok(())
}

#[cfg(feature = "exact")]
#[test]
fn exact_prelude_supports_downstream_composition() -> Result<(), LaError> {
    let half = BigRational::new(BigInt::from(1), BigInt::from(2));
    let two = BigRational::from_integer(BigInt::from(2));

    assert_eq!(BigRational::from_f64(0.5).as_ref(), Some(&half));
    assert!(half.is_positive());
    assert_eq!(half.to_f64(), Some(0.5));
    assert_eq!(two.to_i64(), Some(2));
    let third = BigRational::new(1.into(), 3.into());
    assert_eq!(
        third.try_to_f64(),
        Err(LaError::unrepresentable(
            None,
            UnrepresentableReason::RequiresRounding
        ))
    );
    assert_eq!(third.to_rounded_f64(), Ok(1.0 / 3.0));
    let rational_matrix = RationalMatrix::<1>::try_from_rows([[half]])?;
    let rational_rhs = RationalVector::<1>::try_new([two])?;
    assert_eq!(
        rational_matrix.solve(&rational_rhs)?.into_array(),
        [BigRational::from_integer(BigInt::from(4))]
    );
    let dispatched =
        try_with_rational_matrix!(MAX_RATIONAL_MATRIX_DISPATCH_DIM, |matrix| -> Result<
            DeterminantSign,
            LaError,
        > {
            Ok(matrix.det_sign())
        },)?;
    assert_eq!(dispatched, DeterminantSign::Zero);
    Ok(())
}
