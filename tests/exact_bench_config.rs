//! Tests for exact benchmark input-generation configuration.

#![cfg(all(feature = "bench", feature = "exact"))]
#![forbid(unsafe_code)]

use core::array::from_fn;
use core::hint::black_box;
use std::error::Error;

use pastey::paste;

use la_stack::{ArithmeticOperation, BigRational, DeterminantSign, LaError, Matrix, Vector};

#[path = "../benches/common/bench_utils.rs"]
mod bench_utils;
#[path = "../benches/common/canonical_conversion.rs"]
mod canonical_conversion;
#[path = "../benches/common/exact.rs"]
mod exact_bench;
#[path = "../benches/common/exact_diagnostics.rs"]
mod exact_diagnostics;
#[path = "../benches/common/rational.rs"]
mod rational_bench;
#[path = "../benches/common/rational_oracle.rs"]
mod rational_oracle;
#[path = "../benches/common/rational_solve.rs"]
mod rational_solve;
#[path = "../benches/common/structured_solve.rs"]
mod structured_solve;

use canonical_conversion::{ConversionKind, canonical_conversion_input};
use exact_bench::{
    ExactBenchConfigError, ExactInput, I16Range, SplitMix64, ValidatedExactInput, baseline_input,
    hilbert_input, large_entries_3x3_input, make_random_input_corpus, near_singular_3x3_input,
    validate_exact_fixture, validated_baseline,
};
use exact_diagnostics::{
    Det4Kind, EXPONENT_SPREADS, ExponentAxis, exact_det4_input, exponent_spread_input,
};
use rational_bench::{RationalInputKind, rational_input};

#[test]
fn rational_families_preserve_the_solution_across_component_widths() {
    let solution = [
        BigRational::new(1.into(), 2.into()),
        BigRational::new(2.into(), 3.into()),
    ];
    for kind in RationalInputKind::ALL {
        let input = rational_input::<2>(kind);
        let rows = input.matrix().as_rows();
        assert_eq!(
            &rational_oracle::rational_matvec(rows, &solution),
            input.rhs().as_array(),
            "rational input family {}",
            kind.name()
        );
        // The first diagonal entry is 5 times the first row's scale factor.
        let scale = &rows[0][0] / BigRational::from_integer(5.into());
        match kind {
            RationalInputKind::Small => assert_eq!(scale, BigRational::ONE),
            RationalInputKind::Wide256 => assert_eq!(scale.denom().bits(), 257),
            RationalInputKind::Wide1024 => assert_eq!(scale.denom().bits(), 1025),
        }
    }
}

#[test]
fn structured_rational_solve_fixtures_are_correct() {
    fn check<const D: usize>() {
        for structure in structured_solve::Structure::ALL {
            for dyadic in [false, true] {
                let _ = structured_solve::solve_input::<D>(structure, dyadic);
            }
        }
    }
    check::<0>();
    check::<1>();
    check::<2>();
    check::<3>();
    check::<4>();
    check::<5>();
    check::<6>();
    check::<7>();
    check::<8>();
}

fn validate_baseline_and_random_corpus<const D: usize>() {
    for kind in ConversionKind::ALL {
        let _ = canonical_conversion_input::<D>(kind);
    }
    let _ = validated_baseline::<D>();
    for input in make_random_input_corpus::<D>() {
        let _ = validate_exact_fixture(input);
    }
}

#[test]
fn determinant_diagnostic_fixtures_are_correct() {
    for kind in Det4Kind::ALL {
        let _ = exact_det4_input(kind);
    }
}

#[test]
fn determinant_exponent_spreads_preserve_exact_values() {
    fn check<const D: usize>() {
        for spread in EXPONENT_SPREADS {
            for axis in [ExponentAxis::Row, ExponentAxis::Column] {
                let _ = exponent_spread_input::<D>(spread, axis);
            }
        }
    }
    check::<2>();
    check::<3>();
    check::<4>();
    check::<5>();
}

/// Keep the filter-resolved control and typed non-finite fallback distinct.
#[test]
fn determinant_extreme_diagnostic_filter_paths_are_stable() {
    let mixed = exact_det4_input(Det4Kind::MixedExponents);
    assert_filter_sign(&mixed, Some(DeterminantSign::Positive));

    let large = exact_det4_input(Det4Kind::LargeEntries);
    assert_eq!(
        large.det_direct_with_errbound(),
        Err(LaError::non_finite_computation_scalar(
            ArithmeticOperation::DeterminantErrorBound,
        )),
    );
}

/// These fixtures must publish a finite bound even when it cannot certify a sign.
fn assert_filter_sign<const D: usize>(matrix: &Matrix<D>, expected: Option<DeterminantSign>) {
    let estimate = matrix
        .det_direct_with_errbound()
        .unwrap()
        .expect("missing fixture bound");
    assert_eq!(
        estimate.determinant().abs() > estimate.absolute_error_bound(),
        expected.is_some()
    );
    assert_eq!(estimate.certified_nonzero_sign(), expected);
    if let Some(sign) = expected {
        // At D=5 the direct API can replay an uncertain expansion on the stack.
        // The exact sign path would instead allocate for integer elimination.
        let counts = allocation_counter::measure(|| {
            assert_eq!(black_box(matrix).det_sign_exact(), sign);
        });
        assert_eq!(counts.count_total, 0, "D={D}, expected a filtered sign");
    }
}

#[test]
fn i16_range_rejects_unordered_bounds() {
    let Err(err) = I16Range::try_new(5, 4) else {
        panic!("unordered range should be rejected");
    };
    assert_eq!(
        err,
        ExactBenchConfigError::UnorderedRange { min: 5, max: 4 }
    );
}

#[test]
fn exact_bench_config_error_is_std_error() {
    let err = ExactBenchConfigError::UnorderedRange { min: 5, max: 4 };
    let as_error: &dyn Error = &err;

    assert_eq!(
        as_error.to_string(),
        "random integer range must be ordered: 5..=4"
    );
    assert!(as_error.source().is_none());
}

#[test]
fn i16_range_single_value_always_draws_that_value() {
    let Ok(range) = I16Range::try_new(7, 7) else {
        panic!("single-value range should be valid");
    };
    let mut rng = SplitMix64::new(0);

    for _ in 0..32 {
        assert_eq!(rng.next_i16(range), 7);
    }
}

#[test]
fn i16_range_draws_stay_inside_inclusive_bounds() {
    let Ok(range) = I16Range::try_new(-10, 10) else {
        panic!("ordered range should be valid");
    };
    let mut rng = SplitMix64::new(0xCAFE_F00D);

    for _ in 0..1024 {
        assert!((-10..=10).contains(&rng.next_i16(range)));
    }
}

#[test]
fn i16_range_full_domain_reaches_both_endpoints() {
    let Ok(range) = I16Range::try_new(i16::MIN, i16::MAX) else {
        panic!("the full i16 domain should be a valid range");
    };

    // These seeds make the first modulo offsets 0 and 65,535, respectively.
    let mut minimum_rng = SplitMix64::new(59_587);
    let mut maximum_rng = SplitMix64::new(16_165);

    assert_eq!(minimum_rng.next_i16(range), i16::MIN);
    assert_eq!(maximum_rng.next_i16(range), i16::MAX);
}

#[test]
fn splitmix64_sequence_is_stable_for_benchmark_seed() {
    let Ok(range) = I16Range::try_new(-10, 10) else {
        panic!("ordered range should be valid");
    };
    let mut rng = SplitMix64::new(0xCAFE_F00D);

    let draws = from_fn::<_, 16, _>(|_| rng.next_i16(range));

    assert_eq!(
        draws,
        [-8, 4, -3, -8, 8, -4, 4, -6, -9, -8, 6, 1, 0, 3, -8, -1]
    );
}

macro_rules! gen_exact_benchmark_fixture_tests {
    ($d:literal) => {
        paste! {
            #[test]
            fn [<exact_benchmark_fixtures_are_correct_ $d d>]() {
                validate_baseline_and_random_corpus::<$d>();
            }
        }
    };
}

gen_exact_benchmark_fixture_tests!(2);
gen_exact_benchmark_fixture_tests!(3);
gen_exact_benchmark_fixture_tests!(4);
gen_exact_benchmark_fixture_tests!(5);

macro_rules! gen_det_sign_exact_baseline_filter_path_tests {
    ($d:literal) => {
        paste! {
            #[test]
            fn [<det_sign_exact_baseline_filter_path_is_stable_ $d d>]() {
                assert_filter_sign(&baseline_input::<$d>().matrix, Some(DeterminantSign::Positive));
            }
        }
    };
}

gen_det_sign_exact_baseline_filter_path_tests!(2);
gen_det_sign_exact_baseline_filter_path_tests!(3);
gen_det_sign_exact_baseline_filter_path_tests!(4);
gen_det_sign_exact_baseline_filter_path_tests!(5);

#[test]
fn exact_adversarial_benchmark_fixtures_are_correct() {
    for input in [near_singular_3x3_input(), large_entries_3x3_input()] {
        let _ = validate_exact_fixture(input);
    }
    let _ = validate_exact_fixture(hilbert_input::<4>());
    let _ = validate_exact_fixture(hilbert_input::<5>());
}

#[test]
fn det_sign_exact_adversarial_benchmark_filter_paths_are_stable() {
    assert_filter_sign(&near_singular_3x3_input().matrix, None);
    assert_eq!(
        large_entries_3x3_input().matrix.det_direct_with_errbound(),
        Err(LaError::non_finite_computation_scalar(
            ArithmeticOperation::DeterminantErrorBound,
        )),
    );
    assert_filter_sign(
        &hilbert_input::<4>().matrix,
        Some(DeterminantSign::Positive),
    );
    assert_filter_sign(
        &hilbert_input::<5>().matrix,
        Some(DeterminantSign::Positive),
    );
}

#[test]
fn validated_fixture_exposes_only_checked_inputs() {
    let raw = baseline_input::<3>();
    let expected_matrix = raw.matrix;
    let expected_rhs = raw.rhs;

    let validated: ValidatedExactInput<3> = validate_exact_fixture(raw);

    assert_eq!(validated.matrix(), &expected_matrix);
    assert_eq!(validated.rhs(), expected_rhs);
}

#[test]
fn fixture_validation_covers_independently_scaled_exact_solve_inputs() {
    let large = 2.0_f64.powi(500);
    let tiny = 2.0_f64.powi(-1000);
    let matrix = Matrix::<2>::try_from_rows([[large, 0.0], [0.0, large]])
        .unwrap_or_else(|error| panic!("scaled fixture matrix must be finite: {error}"));
    let rhs = Vector::<2>::try_new([tiny, -2.0 * tiny])
        .unwrap_or_else(|error| panic!("scaled fixture RHS must be finite: {error}"));

    let _ = validate_exact_fixture(ExactInput { matrix, rhs });
}

#[test]
fn fixture_validation_distinguishes_strict_and_rounded_failure_indices() -> Result<(), LaError> {
    // For [1, 1/3, 2 × MAX], strict conversion stops at index 1 and rounding at index 2.
    let matrix = Matrix::try_from_rows([[1.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 0.5]])?;
    let rhs = Vector::try_new([1.0, 1.0, f64::MAX])?;
    let _ = validate_exact_fixture(ExactInput { matrix, rhs });
    Ok(())
}

#[test]
#[should_panic(expected = "exact solve oracle check failed")]
fn fixture_validation_rejects_singular_solve_input() {
    let matrix = Matrix::<2>::try_from_rows([[1.0, 2.0], [2.0, 4.0]])
        .unwrap_or_else(|error| panic!("singular fixture must still be finite: {error}"));
    let rhs = Vector::<2>::try_new([1.0, 2.0])
        .unwrap_or_else(|error| panic!("singular fixture RHS must be finite: {error}"));

    let _ = validate_exact_fixture(ExactInput { matrix, rhs });
}
