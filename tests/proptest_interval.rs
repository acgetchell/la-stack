#![forbid(unsafe_code)]

//! Property tests for outward-rounded interval arithmetic and determinant signs.
//!
//! The oracle converts binary64 inputs independently to `BigRational` and uses
//! rational Gaussian elimination. Production interval determinants instead use
//! division-free subset dynamic programming.

#![cfg(feature = "exact")]

use std::array::from_fn;

use pastey::paste;
use proptest::prelude::*;

use la_stack::prelude::*;

#[path = "common/proptest_config.rs"]
mod proptest_config;
use proptest_config::with_default_cases;

fn exact_f64(value: f64) -> BigRational {
    BigRational::from_f64(value).expect("the generated binary64 value is finite")
}

fn interval_contains_exact(interval: Interval, value: &BigRational) -> bool {
    exact_f64(interval.lower()) <= *value && *value <= exact_f64(interval.upper())
}

fn finite_f64() -> impl Strategy<Value = f64> {
    any::<u64>()
        .prop_map(f64::from_bits)
        .prop_filter("binary64 value must be finite", |value| value.is_finite())
}

fn exact_fits_finite_interval(value: &BigRational) -> bool {
    let maximum = exact_f64(f64::MAX);
    -&maximum <= *value && *value <= maximum
}

fn assert_outward_result(
    result: Result<Interval, LaError>,
    exact: &BigRational,
    expected_operation: ArithmeticOperation,
) -> Result<(), TestCaseError> {
    match result {
        Ok(interval) => {
            prop_assert!(interval_contains_exact(interval, exact));
            prop_assert!(exact_fits_finite_interval(exact));
            // A scalar operation needs only the exact point or the two adjacent
            // floats bracketing it. An unnecessarily wide interval loses proofs.
            if interval.lower() < interval.upper() {
                prop_assert_eq!(
                    exact_f64(interval.lower().next_up()),
                    exact_f64(interval.upper()),
                );
                prop_assert!(exact_f64(interval.lower()) < *exact);
                prop_assert!(*exact < exact_f64(interval.upper()));
            }
        }
        Err(LaError::IntervalRangeExhausted { operation, .. }) => {
            prop_assert_eq!(operation, expected_operation);
            prop_assert!(!exact_fits_finite_interval(exact));
        }
        Err(error) => {
            return Err(TestCaseError::fail(format!(
                "unexpected interval error: {error}"
            )));
        }
    }
    Ok(())
}

fn assert_determinant_evidence(
    determinant: Interval,
    sign: IntervalDeterminantSign,
    exact: &BigRational,
) -> Result<(), TestCaseError> {
    prop_assert!(interval_contains_exact(determinant, exact));
    match sign {
        IntervalDeterminantSign::Positive => {
            prop_assert!(determinant.lower() > 0.0);
            prop_assert!(exact.is_positive());
        }
        IntervalDeterminantSign::Negative => {
            prop_assert!(determinant.upper() < 0.0);
            prop_assert!(exact.is_negative());
        }
        IntervalDeterminantSign::Zero => {
            prop_assert_eq!(determinant, Interval::ZERO);
            prop_assert_eq!(exact, &BigRational::from_integer(0.into()));
        }
        IntervalDeterminantSign::Inconclusive => {
            prop_assert!(determinant.lower() <= 0.0 && determinant.upper() >= 0.0);
            prop_assert!(determinant.lower() < determinant.upper());
        }
        _ => prop_assert!(false, "unknown interval determinant sign"),
    }
    Ok(())
}

#[test]
fn product_enclosures_at_residual_underflow_boundary() -> Result<(), TestCaseError> {
    // A rounded product can be normal while its nonzero FMA residual rounds
    // to zero. Sweep the fast-path threshold as well as the normal/subnormal
    // boundary and check tightness against independently lifted rationals.
    for exponent in [-1022, -1000, -970, -969, -968, -967, -500, 0, 500] {
        let scale = 2.0_f64.powi(exponent);
        for left in [scale.next_down(), scale, scale.next_up(), scale * 1.5] {
            for right in [0.5, 1.0_f64.next_down(), 1.0, 1.0_f64.next_up(), 2.0] {
                for sign in [-1.0, 1.0] {
                    let left = sign * left;
                    assert_outward_result(
                        Interval::point(left)?.try_mul(&Interval::point(right)?),
                        &(exact_f64(left) * exact_f64(right)),
                        ArithmeticOperation::IntervalMultiplication,
                    )?;
                }
            }
        }
    }
    for (left, right) in [
        (f64::from_bits(3), f64::MAX),
        (f64::MIN_POSITIVE.next_down(), f64::MAX),
        (f64::MAX, 1.0_f64.next_up()),
        (f64::MAX, 1.0_f64.next_down()),
    ] {
        for sign in [-1.0, 1.0] {
            assert_outward_result(
                Interval::point(sign * left)?.try_mul(&Interval::point(right)?),
                &(exact_f64(sign * left) * exact_f64(right)),
                ArithmeticOperation::IntervalMultiplication,
            )?;
        }
    }
    Ok(())
}

/// Independent determinant oracle using rational Gaussian elimination.
fn rational_det<const D: usize>(rows: &[[f64; D]; D]) -> BigRational {
    let mut work: [[BigRational; D]; D] =
        from_fn(|row| from_fn(|column| exact_f64(rows[row][column])));
    let zero = BigRational::from_integer(0.into());
    let mut negative = false;

    for column in 0..D {
        let Some(pivot_row) = (column..D).find(|&row| work[row][column] != zero) else {
            return zero;
        };
        if pivot_row != column {
            work.swap(pivot_row, column);
            negative = !negative;
        }

        let (pivot_rows, rows_below) = work.split_at_mut(column + 1);
        let pivot_row = &pivot_rows[column];
        let pivot = &pivot_row[column];
        for row in rows_below {
            let factor = &row[column] / pivot;
            for (entry, pivot_entry) in row.iter_mut().zip(pivot_row.iter()).skip(column) {
                let reduction = &factor * pivot_entry;
                *entry -= reduction;
            }
        }
    }

    let mut determinant = BigRational::from_integer(1.into());
    for (index, row) in work.iter().enumerate() {
        determinant *= &row[index];
    }
    if negative { -determinant } else { determinant }
}

fn f64_rows<const D: usize>(rows: [[i8; D]; D]) -> [[f64; D]; D] {
    rows.map(|row| row.map(f64::from))
}

proptest! {
    #![proptest_config(with_default_cases(128))]

    #[test]
    fn scalar_interval_operations_contain_exact_rational_results(
        left in -10_000i16..=10_000,
        right in -10_000i16..=10_000,
    ) {
        let left = f64::from(left) / 10.0;
        let right = f64::from(right) / 10.0;
        let exact_left = exact_f64(left);
        let exact_right = exact_f64(right);
        let left_interval = Interval::point(left)?;
        let right_interval = Interval::point(right)?;

        let subtraction = Interval::try_from_subtraction(left, right)?;
        prop_assert!(interval_contains_exact(
            subtraction,
            &(&exact_left - &exact_right),
        ));

        let addition = left_interval.try_add(&right_interval)?;
        prop_assert!(interval_contains_exact(
            addition,
            &(&exact_left + &exact_right),
        ));

        let product = left_interval.try_mul(&right_interval)?;
        prop_assert!(interval_contains_exact(
            product,
            &(&exact_left * &exact_right),
        ));

        let square = left_interval.try_square()?;
        prop_assert!(interval_contains_exact(
            square,
            &(&exact_left * &exact_left),
        ));
    }

    #[test]
    fn wide_interval_operations_enclose_all_endpoint_extrema(
        left_center in -100i16..=100,
        left_radius in 0u8..=10,
        right_center in -100i16..=100,
        right_radius in 0u8..=10,
    ) {
        let left_lower = f64::from(left_center - i16::from(left_radius));
        let left_upper = f64::from(left_center + i16::from(left_radius));
        let right_lower = f64::from(right_center - i16::from(right_radius));
        let right_upper = f64::from(right_center + i16::from(right_radius));
        let left = Interval::try_new(left_lower, left_upper)?;
        let right = Interval::try_new(right_lower, right_upper)?;

        let sum = left.try_add(&right)?;
        prop_assert!(interval_contains_exact(
            sum,
            &(exact_f64(left_lower) + exact_f64(right_lower)),
        ));
        prop_assert!(interval_contains_exact(
            sum,
            &(exact_f64(left_upper) + exact_f64(right_upper)),
        ));

        let product = left.try_mul(&right)?;
        for (left_endpoint, right_endpoint) in [
            (left_lower, right_lower),
            (left_lower, right_upper),
            (left_upper, right_lower),
            (left_upper, right_upper),
        ] {
            prop_assert!(interval_contains_exact(
                product,
                &(exact_f64(left_endpoint) * exact_f64(right_endpoint)),
            ));
        }

        if right_lower > 0.0 || right_upper < 0.0 {
            let quotient = left.try_div(&right)?;
            let reciprocal = right.try_recip()?;
            for denominator in [right_lower, right_upper] {
                prop_assert!(interval_contains_exact(
                    reciprocal, &(exact_f64(1.0) / exact_f64(denominator)),
                ));
                for numerator in [left_lower, left_upper] {
                    prop_assert!(interval_contains_exact(
                        quotient, &(exact_f64(numerator) / exact_f64(denominator)),
                    ));
                }
            }
        } else {
            for (result, expected_operation) in [
                (left.try_div(&right), ArithmeticOperation::IntervalDivision),
                (right.try_recip(), ArithmeticOperation::IntervalReciprocal),
            ] {
                match result {
                    Err(LaError::IntervalZeroDivisor { operation, lower, upper, .. }) => {
                        prop_assert_eq!(operation, expected_operation);
                        prop_assert_eq!(lower.to_bits(), right_lower.to_bits());
                        prop_assert_eq!(upper.to_bits(), right_upper.to_bits());
                    }
                    other => prop_assert!(false, "expected zero-divisor error, got {other:?}"),
                }
            }
        }

        let square = left.try_square()?;
        prop_assert!(interval_contains_exact(
            square,
            &(exact_f64(left_lower) * exact_f64(left_lower)),
        ));
        prop_assert!(interval_contains_exact(
            square,
            &(exact_f64(left_upper) * exact_f64(left_upper)),
        ));
        if left_lower <= 0.0 && left_upper >= 0.0 {
            prop_assert_eq!(square.lower().to_bits(), 0);
        }
    }
}

proptest! {
    #![proptest_config(with_default_cases(512))]

    #[test]
    fn opposite_sign_extreme_sums_enclose_exact_rational_results(
        half_ulps in 1_u16..=1024,
        maximum_offset in prop_oneof![Just(0_u16), 1_u16..=1024],
        negate in any::<bool>(),
    ) {
        let small = -f64::from(half_ulps) * f64::from_bits(1993_u64 << 52);
        let large = f64::from_bits(f64::MAX.to_bits() - u64::from(maximum_offset));
        let (small, large) = if negate { (-small, -large) } else { (small, large) };
        let exact = exact_f64(small) + exact_f64(large);

        for (left, right) in [(small, large), (large, small)] {
            assert_outward_result(
                Interval::point(left)?.try_add(&Interval::point(right)?),
                &exact,
                ArithmeticOperation::IntervalAddition,
            )?;
            assert_outward_result(
                Interval::try_from_subtraction(left, -right),
                &exact,
                ArithmeticOperation::IntervalSubtraction,
            )?;
        }
    }

    #[test]
    fn arbitrary_finite_point_operations_are_outward_or_report_true_range_loss(
        left in finite_f64(),
        right in finite_f64(),
    ) {
        let exact_left = exact_f64(left);
        let exact_right = exact_f64(right);
        let left_interval = Interval::point(left)?;
        let right_interval = Interval::point(right)?;

        assert_outward_result(
            Interval::try_from_subtraction(left, right),
            &(&exact_left - &exact_right),
            ArithmeticOperation::IntervalSubtraction,
        )?;
        assert_outward_result(
            left_interval.try_add(&right_interval),
            &(&exact_left + &exact_right),
            ArithmeticOperation::IntervalAddition,
        )?;
        assert_outward_result(
            left_interval.try_mul(&right_interval),
            &(&exact_left * &exact_right),
            ArithmeticOperation::IntervalMultiplication,
        )?;
        assert_outward_result(
            left_interval.try_square(),
            &(&exact_left * &exact_left),
            ArithmeticOperation::IntervalSquare,
        )?;
        if right != 0.0 {
            assert_outward_result(
                left_interval.try_div(&right_interval),
                &(&exact_left / &exact_right),
                ArithmeticOperation::IntervalDivision,
            )?;
            assert_outward_result(
                right_interval.try_recip(),
                &(exact_f64(1.0) / &exact_right),
                ArithmeticOperation::IntervalReciprocal,
            )?;
        }
    }
}

#[test]
fn quotient_enclosures_cover_extreme_scales_and_rounding_boundaries() -> Result<(), TestCaseError> {
    let values = [
        0.0,
        f64::from_bits(1),
        f64::from_bits(3),
        f64::MIN_POSITIVE.next_down(),
        f64::MIN_POSITIVE,
        2.0_f64.powi(-1000).next_up(),
        0.1,
        1.0_f64.next_down(),
        1.0,
        1.0_f64.next_up(),
        3.0,
        f64::MAX,
    ];
    for numerator in values {
        for denominator in values.into_iter().filter(|value| *value != 0.0) {
            for (ns, ds) in [(1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
                let n = ns * numerator;
                let d = ds * denominator;
                assert_outward_result(
                    Interval::point(n)?.try_div(&Interval::point(d)?),
                    &(exact_f64(n) / exact_f64(d)),
                    ArithmeticOperation::IntervalDivision,
                )?;
            }
        }
    }
    Ok(())
}

/// Recursive last-row Laplace expansion, independent of subset workspace
/// traversal. This preserves the specified arithmetic tree so endpoint-bit
/// comparisons detect changes in rounding order as well as enclosure width.
fn interval_det_expansion<const D: usize>(
    rows: &[[Interval; D]; D],
    columns: &[usize],
) -> Interval {
    if columns.is_empty() {
        return Interval::ONE;
    }
    // Removing one column must preserve the order of both remaining slices.
    let mut scratch = [0; D];
    let minor_columns = &mut scratch[..columns.len() - 1];
    let mut sum = Interval::ZERO;
    for (position, &column) in columns.iter().enumerate() {
        minor_columns[..position].copy_from_slice(&columns[..position]);
        minor_columns[position..].copy_from_slice(&columns[position + 1..]);
        let minor = interval_det_expansion(rows, minor_columns);
        let mut term = minor
            .try_mul(&rows[columns.len() - 1][column])
            .expect("small fixture products have finite enclosures");
        if !(columns.len() - position - 1).is_multiple_of(2) {
            term = term.negate();
        }
        sum = sum
            .try_add(&term)
            .expect("small fixture sums have finite enclosures");
    }
    sum
}

macro_rules! gen_interval_determinant_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(24))]

                #[test]
                fn [<interval_determinant_preserves_expansion_endpoints_ $d d>](
                    centers in any::<[[i8; $d]; $d]>(),
                    radii in any::<[[u8; $d]; $d]>(),
                ) {
                    let rows = from_fn(|i| from_fn(|j| {
                        let center = f64::from(centers[i][j]) / 7.0;
                        let radius = f64::from(radii[i][j]) / 17.0;
                        Interval::try_new(center - radius, center + radius).unwrap()
                    }));
                    let columns = from_fn::<_, $d, _>(|i| i);
                    let expected = interval_det_expansion(&rows, &columns);
                    let actual = IntervalMatrix::<$d>::from_rows(rows).det()?;
                    prop_assert_eq!(actual.lower().to_bits(), expected.lower().to_bits());
                    prop_assert_eq!(actual.upper().to_bits(), expected.upper().to_bits());
                }

                #[test]
                fn [<point_interval_determinant_matches_rational_oracle_ $d d>](
                    raw_rows in any::<[[i8; $d]; $d]>(),
                ) {
                    let rows = f64_rows(raw_rows);
                    let matrix = IntervalMatrix::<$d>::try_from_point_rows(rows)?;
                    let determinant = matrix.det()?;
                    let exact = rational_det(&rows);
                    assert_determinant_evidence(determinant, matrix.det_sign()?, &exact)?;
                }

                #[test]
                fn [<wide_interval_determinant_contains_selected_oracles_ $d d>](
                    raw_rows in any::<[[i8; $d]; $d]>(),
                    raw_radii in any::<[[u8; $d]; $d]>(),
                ) {
                    let center_rows = f64_rows(raw_rows);
                    let lower_rows = from_fn(|row| from_fn(|column| {
                        let center = i16::from(raw_rows[row][column]);
                        let radius = i16::from(raw_radii[row][column] % 3);
                        f64::from(center - radius)
                    }));
                    let upper_rows = from_fn(|row| from_fn(|column| {
                        let center = i16::from(raw_rows[row][column]);
                        let radius = i16::from(raw_radii[row][column] % 3);
                        f64::from(center + radius)
                    }));
                    let interval_rows = from_fn(|row| from_fn(|column| {
                        Interval::try_new(lower_rows[row][column], upper_rows[row][column])
                            .expect("integer endpoints are finite and ordered")
                    }));
                    let matrix = IntervalMatrix::<$d>::from_rows(interval_rows);
                    let determinant = matrix.det()?;
                    let sign = matrix.det_sign()?;

                    for selected_rows in [&lower_rows, &center_rows, &upper_rows] {
                        let exact = rational_det(selected_rows);
                        assert_determinant_evidence(determinant, sign, &exact)?;
                    }
                }
            }
        }
    };
}

gen_interval_determinant_proptests!(2);
gen_interval_determinant_proptests!(3);
gen_interval_determinant_proptests!(4);
gen_interval_determinant_proptests!(5);
gen_interval_determinant_proptests!(6);
gen_interval_determinant_proptests!(7);

proptest! {
    #![proptest_config(with_default_cases(48))]

    #[test]
    fn wide_2d_determinant_contains_every_endpoint_matrix(
        raw_rows in any::<[[i8; 2]; 2]>(),
        raw_radii in any::<[[u8; 2]; 2]>(),
    ) {
        let lower_rows: [[f64; 2]; 2] = from_fn(|row| from_fn(|column| {
            let center = i16::from(raw_rows[row][column]);
            let radius = i16::from(raw_radii[row][column] % 3);
            f64::from(center - radius)
        }));
        let upper_rows: [[f64; 2]; 2] = from_fn(|row| from_fn(|column| {
            let center = i16::from(raw_rows[row][column]);
            let radius = i16::from(raw_radii[row][column] % 3);
            f64::from(center + radius)
        }));
        let matrix = IntervalMatrix::<2>::from_rows(from_fn(|row| from_fn(|column| {
            Interval::try_new(lower_rows[row][column], upper_rows[row][column])
                .expect("integer endpoints are finite and ordered")
        })));
        let determinant = matrix.det()?;
        let sign = matrix.det_sign()?;

        for endpoint_mask in 0_u8..16 {
            let selected_rows: [[f64; 2]; 2] = from_fn(|row| from_fn(|column| {
                let bit = 1_u8 << (row * 2 + column);
                if endpoint_mask & bit == 0 {
                    lower_rows[row][column]
                } else {
                    upper_rows[row][column]
                }
            }));
            let exact = rational_det(&selected_rows);
            assert_determinant_evidence(determinant, sign, &exact)?;
        }
    }
}
