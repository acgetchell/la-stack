//! Independent bit-pattern coverage for exact-to-binary64 conversion boundaries.

#![forbid(unsafe_code)]
#![cfg(feature = "exact")]

use core::array::from_fn;
use core::cmp::Ordering;

use pastey::paste;

use la_stack::prelude::*;

const POSITIVE_ZERO_BITS: u64 = 0;
const NEGATIVE_ZERO_BITS: u64 = 1_u64 << 63;
const BELOW_OVERFLOW_MIDPOINT_INCREMENT: f64 = f64::from_bits(1992_u64 << 52); // 2^969
const AT_OVERFLOW_MIDPOINT_INCREMENT: f64 = f64::from_bits(1993_u64 << 52); // 2^970

fn assert_unrepresentable<T>(
    result: &Result<T, LaError>,
    index: Option<usize>,
    reason: UnrepresentableReason,
) {
    assert!(matches!(
        result,
        Err(LaError::Unrepresentable {
            index: actual_index,
            reason: actual_reason,
            ..
        }) if *actual_index == index && *actual_reason == reason
    ));
}

fn diagonal<const D: usize>(values: [f64; D]) -> Matrix<D> {
    let mut rows = [[0.0; D]; D];
    for (index, value) in values.into_iter().enumerate() {
        rows[index][index] = value;
    }
    Matrix::try_from_rows(rows).expect("diagonal fixture is finite")
}

fn determinant_near_overflow(increment: f64, negative: bool) -> Matrix<2> {
    let rows = if negative {
        [[-f64::MAX, increment], [1.0, 1.0]]
    } else {
        [[f64::MAX, -increment], [1.0, 1.0]]
    };
    Matrix::try_from_rows(rows).expect("overflow-boundary fixture is finite")
}

fn raw_rational(numerator: i32, denominator: i32) -> BigRational {
    BigRational::new_raw(BigInt::from(numerator), BigInt::from(denominator))
}

fn canonical_vector_conversions_preserve_raw_contract<const D: usize>() {
    let success = [
        (raw_rational(0, -7), 0.0_f64.to_bits()),
        (raw_rational(3, -6), (-0.5_f64).to_bits()),
        (
            BigRational::new(1.into(), BigInt::from(1_u8) << 1074_u32),
            1,
        ),
        (
            BigRational::from_float(f64::MAX).unwrap(),
            f64::MAX.to_bits(),
        ),
    ];
    for (value, expected) in success {
        let raw = from_fn::<_, D, _>(|_| value.clone());
        let canonical = RationalVector::try_new(raw.clone()).unwrap();
        for actual in [
            canonical.try_to_f64(),
            canonical.to_rounded_f64(),
            raw.try_to_f64(),
            raw.to_rounded_f64(),
        ] {
            assert_eq!(
                actual.unwrap().into_array().map(f64::to_bits),
                [expected; D]
            );
        }
    }

    let failures = [
        (
            raw_rational(2, 6),
            UnrepresentableReason::RequiresRounding,
            Ok(0x3fd5_5555_5555_5555), // nearest binary64 to 1/3
        ),
        (
            BigRational::new((-1).into(), BigInt::from(1_u8) << 1075_u32),
            UnrepresentableReason::RequiresRounding,
            Ok(NEGATIVE_ZERO_BITS),
        ),
        (
            BigRational::from_integer(BigInt::from(1_u8) << 1024_u32),
            UnrepresentableReason::NotFinite,
            Err(UnrepresentableReason::NotFinite),
        ),
    ];
    for (value, reason, rounded) in failures {
        for index in 0..D {
            let raw = from_fn(|i| match i.cmp(&index) {
                Ordering::Equal => value.clone(),
                Ordering::Greater => BigRational::from_integer(BigInt::from(1_u8) << 1024_u32),
                Ordering::Less => raw_rational(3, -6),
            });
            let canonical = RationalVector::<D>::try_new(raw.clone()).unwrap();
            assert_unrepresentable(&canonical.try_to_f64(), Some(index), reason);
            assert_unrepresentable(&raw.try_to_f64(), Some(index), reason);
            // Rounding may recover this component, but must then report the
            // first later overflow rather than retaining the strict error.
            let expected_rounded = match rounded {
                Err(reason) => Err(LaError::unrepresentable(Some(index), reason)),
                Ok(_) if index + 1 < D => Err(LaError::unrepresentable(
                    Some(index + 1),
                    UnrepresentableReason::NotFinite,
                )),
                Ok(bits) => {
                    let mut expected = [(-0.5_f64).to_bits(); D];
                    expected[index] = bits;
                    Ok(expected)
                }
            };
            for (path, actual) in [
                ("canonical", canonical.to_rounded_f64()),
                ("raw", raw.to_rounded_f64()),
            ] {
                assert_eq!(
                    actual.map(|v| v.into_array().map(f64::to_bits)),
                    expected_rounded,
                    "{path}, D={D}, index={index}, value={value}",
                );
            }
        }
    }
}

macro_rules! gen_canonical_conversion_tests {
    ($d:literal) => {
        paste! {
            #[test]
            fn [<canonical_vector_conversion_contract_ $d d>]() {
                canonical_vector_conversions_preserve_raw_contract::<$d>();
            }
        }
    };
}

gen_canonical_conversion_tests!(2);
gen_canonical_conversion_tests!(3);
gen_canonical_conversion_tests!(4);
gen_canonical_conversion_tests!(5);

#[test]
fn raw_rational_conversion_uses_the_mathematical_quotient() {
    let cases = [
        (raw_rational(1, -2), (-0.5_f64).to_bits()),
        (raw_rational(-1, -2), 0.5_f64.to_bits()),
        (raw_rational(3, 6), 0.5_f64.to_bits()),
    ];

    for (exact, expected_bits) in &cases {
        assert_eq!(exact.try_to_f64().unwrap().to_bits(), *expected_bits);
        assert_eq!(exact.to_rounded_f64().unwrap().to_bits(), *expected_bits);
    }

    let exact = cases.map(|(value, _)| value);
    let strict = exact.try_to_f64().unwrap().into_array().map(f64::to_bits);
    let rounded = exact
        .to_rounded_f64()
        .unwrap()
        .into_array()
        .map(f64::to_bits);
    let expected = [(-0.5_f64).to_bits(), 0.5_f64.to_bits(), 0.5_f64.to_bits()];
    assert_eq!(strict, expected);
    assert_eq!(rounded, expected);
}

#[test]
fn raw_zero_denominator_is_not_finite_and_arrays_report_its_first_index() {
    for exact in [raw_rational(0, 0), raw_rational(1, 0)] {
        assert_unrepresentable(&exact.try_to_f64(), None, UnrepresentableReason::NotFinite);
        assert_unrepresentable(
            &exact.to_rounded_f64(),
            None,
            UnrepresentableReason::NotFinite,
        );
    }

    let exact = [
        raw_rational(1, -2),
        raw_rational(-1, -2),
        raw_rational(3, 6),
        raw_rational(0, 0),
        raw_rational(1, 0),
    ];
    assert_unrepresentable(
        &exact.try_to_f64(),
        Some(3),
        UnrepresentableReason::NotFinite,
    );
    assert_unrepresentable(
        &exact.to_rounded_f64(),
        Some(3),
        UnrepresentableReason::NotFinite,
    );
}

#[test]
fn d0_exact_strict_and_rounded_outputs_follow_empty_product_conventions() {
    let matrix = Matrix::<0>::zero();
    let rhs = Vector::<0>::zero();

    let determinant = matrix.det_exact().unwrap();
    assert_eq!(determinant.try_to_f64(), Ok(1.0));
    assert_eq!(determinant.to_rounded_f64(), Ok(1.0));
    assert_eq!(matrix.det_exact_f64(), Ok(1.0));
    assert_eq!(matrix.det_exact_rounded_f64(), Ok(1.0));

    let solution = matrix.solve_exact(rhs).unwrap();
    assert_eq!(solution.try_to_f64().unwrap().as_array().as_slice(), []);
    assert_eq!(solution.to_rounded_f64().unwrap().as_array().as_slice(), []);
}

#[test]
fn exact_cancellation_of_overflowing_products_rounds_to_positive_zero() {
    // Equal rows cancel exactly, although neither MAX² product fits in f64.
    let matrix = Matrix::try_from_rows([[f64::MAX, -f64::MAX]; 2]).unwrap();
    assert_eq!(matrix.det_sign_exact(), DeterminantSign::Zero);
    assert_eq!(
        matrix.det_exact_f64().map(f64::to_bits),
        Ok(POSITIVE_ZERO_BITS)
    );
    assert_eq!(
        matrix.det_exact_rounded_f64().map(f64::to_bits),
        Ok(POSITIVE_ZERO_BITS)
    );
}

#[test]
fn overflow_midpoint_classification_is_symmetric_and_bit_exact() {
    for negative in [false, true] {
        let below = determinant_near_overflow(BELOW_OVERFLOW_MIDPOINT_INCREMENT, negative);
        let exact_below = below.det_exact().unwrap();
        assert_unrepresentable(
            &below.det_exact_f64(),
            None,
            UnrepresentableReason::RequiresRounding,
        );
        assert_unrepresentable(
            &exact_below.try_to_f64(),
            None,
            UnrepresentableReason::RequiresRounding,
        );
        let expected = if negative { -f64::MAX } else { f64::MAX };
        assert_eq!(
            exact_below.to_rounded_f64().unwrap().to_bits(),
            expected.to_bits()
        );
        assert_eq!(
            below.det_exact_rounded_f64().unwrap().to_bits(),
            expected.to_bits()
        );

        let midpoint = determinant_near_overflow(AT_OVERFLOW_MIDPOINT_INCREMENT, negative);
        let exact_midpoint = midpoint.det_exact().unwrap();
        assert_unrepresentable(
            &midpoint.det_exact_f64(),
            None,
            UnrepresentableReason::NotFinite,
        );
        assert_unrepresentable(
            &exact_midpoint.try_to_f64(),
            None,
            UnrepresentableReason::NotFinite,
        );
        assert_unrepresentable(
            &exact_midpoint.to_rounded_f64(),
            None,
            UnrepresentableReason::NotFinite,
        );
        assert_unrepresentable(
            &midpoint.det_exact_rounded_f64(),
            None,
            UnrepresentableReason::NotFinite,
        );
        let values = [raw_rational(1, 2), exact_midpoint];
        assert_unrepresentable(
            &values.try_to_f64(),
            Some(1),
            UnrepresentableReason::NotFinite,
        );
    }
}

#[test]
fn rounded_quotients_do_not_round_components_above_the_integer_limit() {
    let limit = BigInt::ONE << f64::MANTISSA_DIGITS;
    // (2^53 + 1)/3 is an exact integer. Rounding the numerator first
    // changes it by half a unit. Rounding the second denominator gives 1.0.
    // At the limit, 2^53/(2^53 - 1) is just above 1 + 2^-53.
    let values = [
        BigRational::new_raw(&limit + 1_u8, 3.into()),
        BigRational::new_raw(limit.clone(), &limit + 1_u8),
        BigRational::new_raw(limit.clone(), &limit - 1_u8),
    ];
    let expected = [
        3_002_399_751_580_331.0,
        1.0_f64.next_down(),
        1.0_f64.next_up(),
    ]
    .map(f64::to_bits);
    assert_eq!(
        values
            .to_rounded_f64()
            .unwrap()
            .into_array()
            .map(f64::to_bits),
        expected
    );
    let canonical = RationalVector::try_new(values).unwrap();
    assert_eq!(
        canonical
            .to_rounded_f64()
            .unwrap()
            .into_array()
            .map(f64::to_bits),
        expected
    );
}

#[test]
fn wide_quotients_resolve_midpoints_even_when_the_leading_words_agree() {
    // Perturb the exact midpoint by one unit in the low word of an
    // unreduced numerator. Both sides and the tie share 64 leading bits.
    let odd = (BigInt::ONE << 256_u32) + 3_u8;
    for lower in [
        0.0,
        f64::from_bits(1),
        f64::MIN_POSITIVE.next_down(),
        1.0,
        1.0_f64.next_up(),
        2.0_f64.next_down(),
        f64::from_bits((1023_u64 + 1000) << 52),
    ] {
        let upper = lower.next_up();
        let midpoint = (BigRational::from_float(lower).unwrap()
            + BigRational::from_float(upper).unwrap())
            / BigInt::from(2);
        let numerator = midpoint.numer() * &odd;
        let denominator = midpoint.denom() * &odd;
        let even = if lower.to_bits().is_multiple_of(2) {
            lower
        } else {
            upper
        };
        for (delta, expected) in [(-1_i32, lower), (0, even), (1, upper)] {
            for (divisor, result) in [(denominator.clone(), expected), (-&denominator, -expected)] {
                let value = BigRational::new_raw(&numerator + delta, divisor);
                assert_eq!(value.to_rounded_f64().unwrap().to_bits(), result.to_bits());
            }
        }
    }
}

#[test]
fn raw_strict_conversion_requires_every_odd_factor_to_cancel() {
    let odd = (BigInt::ONE << 4096_u32) + 3_u8;
    for shift in [0_u32, 1, 64, 1074] {
        let denominator = -(&odd << shift);
        let numerator = &odd * 3_u8;
        let raw = BigRational::new_raw(numerator.clone(), denominator.clone());
        let expected = BigRational::new((-3).into(), BigInt::ONE << shift);
        assert_eq!(
            raw.try_to_f64().unwrap().to_bits(),
            expected.try_to_f64().unwrap().to_bits()
        );
        for offset in [-1_i32, 1] {
            let inexact = BigRational::new_raw(&numerator + offset, denominator.clone());
            assert_unrepresentable(
                &[raw.clone(), inexact].try_to_f64(),
                Some(1),
                UnrepresentableReason::RequiresRounding,
            );
        }
    }
}

#[test]
fn non_dyadic_overflow_is_decided_on_the_correct_side_of_the_midpoint() {
    // The two reduced fractions differ from the exact midpoint by ±1/3.
    let midpoint = (BigInt::ONE << 1024_u32) - (BigInt::ONE << 970_u32);
    for sign in [-1_i32, 1] {
        let below = BigRational::new((&midpoint * 3_i32 - 1_i32) * sign, 3.into());
        let above = BigRational::new((&midpoint * 3_i32 + 1_i32) * sign, 3.into());
        let factor = -((BigInt::ONE << 257_u32) + 3_u8) << 64_u32;
        for (value, reason) in [
            (&below, UnrepresentableReason::RequiresRounding),
            (&above, UnrepresentableReason::NotFinite),
        ] {
            let raw = BigRational::new_raw(value.numer() * &factor, value.denom() * &factor);
            assert_unrepresentable(&raw.try_to_f64(), None, reason);
        }
        let values = RationalVector::try_new([BigRational::ONE, below, above.clone()]).unwrap();
        assert_unrepresentable(
            &values.try_to_f64(),
            Some(1),
            UnrepresentableReason::RequiresRounding,
        );
        assert_unrepresentable(
            &values.to_rounded_f64(),
            Some(2),
            UnrepresentableReason::NotFinite,
        );
        assert_unrepresentable(&above.try_to_f64(), None, UnrepresentableReason::NotFinite);
        assert_eq!(
            values.as_array()[1].to_rounded_f64().unwrap().to_bits(),
            (f64::from(sign) * f64::MAX).to_bits()
        );
    }
}

#[test]
fn strict_dyadics_distinguish_one_low_bit_at_the_overflow_midpoint() {
    // Keep a raw common power of two at the tie. On either side, the
    // deciding bit is more than a thousand places below the binary point.
    let denominator = BigInt::ONE << 1075_u32;
    let midpoint = ((BigInt::ONE << 1024_u32) - (BigInt::ONE << 970_u32)) * &denominator;
    for (delta, reason) in [
        (-1, UnrepresentableReason::RequiresRounding),
        (0, UnrepresentableReason::NotFinite),
        (1, UnrepresentableReason::NotFinite),
    ] {
        let numerator = &midpoint + BigInt::from(delta);
        for signed in [-&numerator, numerator] {
            let value = BigRational::new_raw(signed, denominator.clone());
            let raw = [BigRational::ONE, value];
            assert_unrepresentable(&raw.try_to_f64(), Some(1), reason);
            if delta < 0 {
                let expected = if raw[1].numer() < &BigInt::ZERO {
                    -f64::MAX
                } else {
                    f64::MAX
                };
                assert_eq!(
                    raw.to_rounded_f64().unwrap().as_array()[1].to_bits(),
                    expected.to_bits()
                );
            } else {
                assert_unrepresentable(
                    &raw.to_rounded_f64(),
                    Some(1),
                    UnrepresentableReason::NotFinite,
                );
            }
            let canonical = RationalVector::try_new(raw).unwrap();
            assert_unrepresentable(&canonical.try_to_f64(), Some(1), reason);
        }
    }
}

#[test]
fn subnormal_halfway_cases_round_to_even_with_signed_zero() {
    let tiny = f64::from_bits(1);
    let cases = [
        ([tiny, 0.5], POSITIVE_ZERO_BITS),
        ([-tiny, 0.5], NEGATIVE_ZERO_BITS),
        ([f64::from_bits(3), 0.5], 2),
        ([-f64::from_bits(3), 0.5], NEGATIVE_ZERO_BITS | 2),
    ];

    for (diagonal_values, expected_bits) in cases {
        let matrix = diagonal(diagonal_values);
        let exact = matrix.det_exact().unwrap();
        assert_unrepresentable(
            &exact.try_to_f64(),
            None,
            UnrepresentableReason::RequiresRounding,
        );
        assert_eq!(exact.to_rounded_f64().unwrap().to_bits(), expected_bits);
        assert_eq!(
            matrix.det_exact_rounded_f64().unwrap().to_bits(),
            expected_bits
        );
    }
}

#[test]
fn solution_conversion_preserves_first_index_and_negative_underflow_zero() {
    let tiny = f64::from_bits(1);
    let matrix = diagonal([1.0, 2.0]);
    let rhs = Vector::<2>::try_new([0.0, -tiny]).unwrap();
    let exact = matrix.solve_exact(rhs).unwrap();

    assert_unrepresentable(
        &exact.try_to_f64(),
        Some(1),
        UnrepresentableReason::RequiresRounding,
    );
    let rounded = exact.to_rounded_f64().unwrap().into_array();
    assert_eq!(rounded[0].to_bits(), POSITIVE_ZERO_BITS);
    assert_eq!(rounded[1].to_bits(), NEGATIVE_ZERO_BITS);
}

#[test]
fn rounded_solution_reports_overflow_after_inexact_entry() {
    // The exact solution is [1/3, 2 * MAX]. Rounding recovers only the first entry.
    let matrix = diagonal([3.0, 0.5]);
    let rhs = Vector::try_new([1.0, f64::MAX]).unwrap();
    let solution = matrix.solve_exact(rhs).unwrap();

    assert_unrepresentable(
        &solution.try_to_f64(),
        Some(0),
        UnrepresentableReason::RequiresRounding,
    );
    assert_unrepresentable(
        &solution.to_rounded_f64(),
        Some(1),
        UnrepresentableReason::NotFinite,
    );
}

#[test]
fn d5_exact_sign_and_conversions_handle_final_underflow() {
    let tiny = f64::from_bits(1);
    let matrix = diagonal([tiny, tiny, 1.0, 1.0, 1.0]);

    assert_eq!(matrix.det_sign_exact(), DeterminantSign::Positive);
    let exact = matrix.det_exact().unwrap();
    assert_unrepresentable(
        &exact.try_to_f64(),
        None,
        UnrepresentableReason::RequiresRounding,
    );
    assert_eq!(
        exact.to_rounded_f64().unwrap().to_bits(),
        POSITIVE_ZERO_BITS
    );
}
