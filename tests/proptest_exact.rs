#![forbid(unsafe_code)]

//! Property-based tests for the exact-arithmetic APIs
//! (requires `exact` feature).
//!
//! Covers:
//! - `det_sign_exact` on diagonal and full small-integer matrices
//! - `det_exact` on full small-integer matrices against an independent
//!   `BigRational` Leibniz-expansion oracle
//! - determinant sign and error-bound filtering across independently mixed
//!   binary64 exponent regimes
//! - `solve_exact` round-trip with integer inputs (`A · x0` in f64 is
//!   exact for small integers, so `solve(A, A · x0) == x0`)
//! - `solve_exact` residual property (`A · solve(A, b) == b` in
//!   `BigRational` arithmetic) on random integer and mixed-exponent inputs

#![cfg(feature = "exact")]

use std::array::from_fn;

use pastey::paste;
use proptest::{array, prelude::*};

use la_stack::prelude::*;

#[path = "common/proptest_config.rs"]
mod proptest_config;
use proptest_config::with_default_cases;

#[path = "../benches/common/leibniz.rs"]
mod leibniz;
use leibniz::{determinant_leibniz, expected_strict_bits, rational_from_f64};

fn small_nonzero_f64() -> impl Strategy<Value = f64> {
    prop_oneof![(-1000i16..=-1i16), (1i16..=1000i16)].prop_map(|x| f64::from(x) / 10.0)
}

/// Small non-zero integers in `[-5, 5] \ {0}`, returned as `f64`.
///
/// Used to populate the off-diagonal of diagonally-dominant integer
/// matrices in the `solve_exact` proptests.  Every value is an exact
/// `f64` integer, so `A · x` never loses precision for small `x`.
fn small_nonzero_int_f64() -> impl Strategy<Value = f64> {
    prop_oneof![(-5i32..=-1i32), (1i32..=5i32)].prop_map(f64::from)
}

/// Small signed integers in `[-10, 10]` as `f64` (may be zero).
fn small_int_f64() -> impl Strategy<Value = f64> {
    (-10i32..=10i32).prop_map(f64::from)
}

/// Construct the exactly representable finite binary64 value `2^exponent`.
///
/// Building subnormal powers from their bit representation avoids the
/// intermediate underflow that `f64::powi` can incur for exponents below
/// -1023 on some targets.
fn exact_power_of_two(exponent: i32) -> f64 {
    assert!(
        (-1074..=1023).contains(&exponent),
        "binary64 power-of-two exponent must be finite"
    );
    if exponent < -1022 {
        f64::from_bits(1_u64 << (exponent + 1074).cast_unsigned())
    } else {
        let biased_exponent =
            u64::try_from(exponent + 1023).expect("normal exponent bias is non-negative");
        f64::from_bits(biased_exponent << 52)
    }
}

fn mixed_scale_finite_f64() -> impl Strategy<Value = f64> {
    prop_oneof![
        Just(0.0),
        Just(-0.0),
        Just(f64::from_bits(1)),
        Just(-f64::from_bits(1)),
        Just(f64::MIN_POSITIVE),
        Just(-f64::MIN_POSITIVE),
        Just(1.0),
        Just(-1.0),
        Just(3.5),
        Just(-7.25),
        Just(f64::MAX / 4.0),
        Just(-f64::MAX / 4.0),
    ]
}

/// Finite binary64 values whose exponent regime is selected independently for
/// each generated entry.
///
/// Non-zero values are a small integer coefficient times an exact power of
/// two. The ranges deliberately cover subnormal, tiny normal, ordinary, and
/// large finite values without approaching overflow during value generation.
fn mixed_exponent_finite_f64() -> impl Strategy<Value = f64> {
    prop_oneof![
        1 => Just(0.0),
        1 => Just(-0.0),
        3 => (small_nonzero_int_f64(), -1074i32..=-1023i32)
            .prop_map(|(coefficient, exponent)| coefficient * exact_power_of_two(exponent)),
        3 => (small_nonzero_int_f64(), -1022i32..=-900i32)
            .prop_map(|(coefficient, exponent)| coefficient * exact_power_of_two(exponent)),
        4 => (small_nonzero_int_f64(), -20i32..=20i32)
            .prop_map(|(coefficient, exponent)| coefficient * exact_power_of_two(exponent)),
        3 => (small_nonzero_int_f64(), 900i32..=1018i32)
            .prop_map(|(coefficient, exponent)| coefficient * exact_power_of_two(exponent)),
    ]
}

/// Independent exact power-of-two row scales used by the dense solve corpus.
///
/// Exponents leave ample upper-range headroom for the small integer diagonal
/// while spanning subnormal, tiny normal, ordinary, and large finite rows.
fn solve_row_exponent() -> impl Strategy<Value = i32> {
    prop_oneof![
        2 => -1074i32..=-1022i32,
        3 => -900i32..=-300i32,
        3 => -20i32..=20i32,
        3 => 300i32..=900i32,
    ]
}

proptest! {
    #![proptest_config(with_default_cases(64))]

    #[test]
    fn solve_exact_independent_exponents_match_cramer(
        rows in array::uniform3(array::uniform3(mixed_exponent_finite_f64())),
        rhs in array::uniform3(mixed_exponent_finite_f64()),
    ) {
        let det = determinant_leibniz(&rows);
        prop_assume!(det != BigRational::ZERO);
        let matrix = Matrix::try_from_rows(rows).unwrap();
        let solution = matrix.solve_exact(Vector::try_new(rhs).unwrap()).unwrap();
        for (col, actual) in solution.as_array().iter().enumerate() {
            let mut replaced = rows;
            for (row, b) in replaced.iter_mut().zip(rhs) {
                row[col] = b;
            }
            let expected = determinant_leibniz(&replaced) / &det;
            prop_assert_eq!(actual.numer(), expected.numer());
            prop_assert_eq!(actual.denom(), expected.denom());
        }
    }
}

/// Multiply `A · x` entirely in `BigRational`, lifting each f64 matrix
/// entry via `BigRational::from_f64`.  Used by residual assertions.
///
/// Every accepted finite f64 has an exact rational reconstruction, including
/// subnormal values and values with large binary exponents.
fn big_rational_matvec<const D: usize>(
    a: &[[f64; D]; D],
    x: &[BigRational; D],
) -> [BigRational; D] {
    from_fn(|i| {
        let mut sum = BigRational::from_integer(BigInt::from(0));
        for (aij, xj) in a[i].iter().zip(x.iter()) {
            let entry = BigRational::from_f64(*aij).expect("finite f64 converts exactly");
            sum += entry * xj;
        }
        sum
    })
}

/// Evaluate a dot product over the exact rational values of binary64 inputs.
fn big_rational_dot<const D: usize>(left: &[f64; D], right: &[f64; D]) -> BigRational {
    let mut sum = BigRational::from_integer(BigInt::from(0));
    for (&left, &right) in left.iter().zip(right) {
        let left = BigRational::from_f64(left).expect("finite f64 converts exactly");
        let right = BigRational::from_f64(right).expect("finite f64 converts exactly");
        sum += left * right;
    }
    sum
}

/// Check an approximate norm against the exact rational squared norm.
///
/// Squaring nearby binary64 values avoids using a floating-point square root in
/// the oracle. Two steps of latitude account for the exact norm lying on either
/// side of its nearest binary64 value while still tightly constraining the
/// production result in the subnormal and normal regimes.
fn norm_nearby_values_bracket_exact_square<const D: usize>(values: &[f64; D]) -> bool {
    let Ok(norm) = Vector::<D>::try_new(*values).and_then(|vector| vector.norm()) else {
        return false;
    };
    let exact_square = big_rational_dot(values, values);
    let lower = if norm == 0.0 {
        0.0
    } else {
        norm.next_down().next_down()
    };
    let upper = norm.next_up().next_up();
    if !upper.is_finite() {
        return false;
    }
    let lower = BigRational::from_f64(lower).expect("finite lower norm neighbor");
    let upper = BigRational::from_f64(upper).expect("finite upper norm neighbor");

    &lower * &lower <= exact_square && exact_square <= &upper * &upper
}

#[test]
fn norm_exact_square_oracle_preserves_mixed_scale_rounding_regression() {
    let values = [1.0, 0.0, 1.0, 1.0, 0.0, 3.5, 1.0, 1.0];

    assert!(norm_nearby_values_bracket_exact_square(&values));
}

/// Evaluate `axis · (left - right)` without rounding coordinate differences.
fn big_rational_dot_difference<const D: usize>(
    axis: &[f64; D],
    left: &[f64; D],
    right: &[f64; D],
) -> BigRational {
    let mut sum = BigRational::from_integer(BigInt::from(0));
    for ((&axis, &left), &right) in axis.iter().zip(left).zip(right) {
        let axis = BigRational::from_f64(axis).expect("finite f64 converts exactly");
        let left = BigRational::from_f64(left).expect("finite f64 converts exactly");
        let right = BigRational::from_f64(right).expect("finite f64 converts exactly");
        sum += axis * (left - right);
    }
    sum
}

/// Check the error bound, endpoints and any strict comparison against an exact oracle.
fn scalar_certificate_contains_exact(
    certificate: ScalarWithErrorBound,
    exact: &BigRational,
) -> bool {
    let estimate = BigRational::from_f64(certificate.estimate())
        .expect("a scalar certificate has a finite estimate");
    let error_bound = BigRational::from_f64(certificate.absolute_error_bound())
        .expect("a scalar certificate has a finite error bound");
    let lower = BigRational::from_f64(certificate.lower_bound())
        .expect("a scalar certificate has a finite lower bound");
    let upper = BigRational::from_f64(certificate.upper_bound())
        .expect("a scalar certificate has a finite upper bound");

    let threshold = Interval::try_new(-1.0, 1.0).unwrap();
    let comparison_holds = match certificate.certified_greater_than(threshold) {
        Some(true) => *exact > BigRational::ONE,
        Some(false) => *exact <= -BigRational::ONE,
        None => true,
    };
    (estimate - exact).abs() <= error_bound
        && lower <= *exact
        && *exact <= upper
        && comparison_holds
}

fn determinant_sign(value: &BigRational) -> DeterminantSign {
    if value.is_positive() {
        DeterminantSign::Positive
    } else if value.is_negative() {
        DeterminantSign::Negative
    } else {
        DeterminantSign::Zero
    }
}

/// Build a strictly diagonally-dominant f64 matrix from:
/// - an off-diagonal matrix of small integers (entries in `[-10, 10]`
///   per `small_int_f64`), and
/// - diagonal entries shifted by `D · 10 + 1` so every row satisfies
///   `|A[i][i]| > Σ_{j≠i} |A[i][j]|`, which guarantees invertibility
///   (Levy–Desplanques).
///
/// The shift must match the off-diagonal strategy's maximum magnitude
/// (`max_off_diag = 10`): with `D - 1` off-diagonals of magnitude ≤ 10
/// the row sum is at most `10 (D - 1) < 10 D + 1`, so the shifted
/// diagonal strictly dominates.  The shift keeps every entry a small
/// exact `f64` integer, so matrix × small-integer-vector products are
/// exact in f64.
fn make_diagonally_dominant<const D: usize>(
    offdiag: [[f64; D]; D],
    diag: [f64; D],
) -> [[f64; D]; D] {
    let mut rows = offdiag;
    // Must track `small_int_f64`'s `max_off_diag = 10`: `D · 10 + 1`
    // strictly dominates the worst-case row sum of `10 (D - 1)`.
    let dimension = u32::try_from(D).expect("proptest matrix dimension must fit in u32");
    let shift = f64::from(dimension).mul_add(10.0, 1.0);
    for i in 0..D {
        rows[i][i] = if diag[i] >= 0.0 {
            diag[i] + shift
        } else {
            diag[i] - shift
        };
    }
    rows
}

/// Build a dense, strictly diagonally-dominant matrix, then scale each row by
/// an independently generated exact power of two.
///
/// Every off-diagonal entry is a non-zero small integer. Before scaling, the
/// diagonal is one greater than the row's off-diagonal absolute sum, so
/// `|A[i][i]| > Σ_{j≠i} |A[i][j]|`. Positive row scaling preserves that
/// inequality and therefore invertibility (Levy–Desplanques). The selected
/// exponent ranges keep every scaled entry finite and exactly representable,
/// including at the subnormal boundary.
fn make_dense_mixed_exponent_matrix<const D: usize>(
    offdiag: [[f64; D]; D],
    row_exponents: [i32; D],
) -> [[f64; D]; D] {
    let mut rows = offdiag;
    for i in 0..D {
        let offdiag_abs_sum = rows[i]
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != i)
            .map(|(_, value)| value.abs())
            .sum::<f64>();
        rows[i][i] = offdiag_abs_sum + 1.0;

        let row_scale = exact_power_of_two(row_exponents[i]);
        for value in &mut rows[i] {
            *value *= row_scale;
        }
    }
    rows
}

#[test]
fn solve_exact_handles_bit_exact_subnormal_row_scales() {
    let row_0_scale = exact_power_of_two(-1023);
    let row_1_scale = exact_power_of_two(-1024);
    assert_eq!(exact_power_of_two(-1074).to_bits(), 1);
    assert_eq!(row_1_scale.to_bits(), 1_u64 << 50);
    assert_eq!(row_0_scale.to_bits(), 1_u64 << 51);

    let rows = [
        [3.0 * row_0_scale, -2.0 * row_0_scale],
        [-2.0 * row_1_scale, 3.0 * row_1_scale],
    ];
    let determinant = determinant_leibniz(&rows);
    let expected_determinant = BigRational::new(BigInt::from(5), BigInt::from(1_u8) << 2047_u32);
    assert_eq!(determinant, expected_determinant);
    assert!(determinant.is_positive());

    let matrix = Matrix::<2>::try_from_rows(rows).unwrap();
    let rhs = Vector::<2>::try_new([row_0_scale, row_1_scale]).unwrap();
    let solution = matrix.solve_exact(rhs).unwrap();
    let one = BigRational::from_integer(BigInt::from(1));
    assert_eq!(solution.as_array(), &[one.clone(), one]);

    let residual = big_rational_matvec(&rows, solution.as_array());
    assert_eq!(
        residual,
        [
            BigRational::from_f64(row_0_scale).unwrap(),
            BigRational::from_f64(row_1_scale).unwrap(),
        ]
    );
}

macro_rules! gen_det_sign_exact_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(64))]

                #[test]
                fn [<det_sign_exact_agrees_with_diagonal_product_and_det_ $d d>](
                    diag in array::[<uniform $d>](small_nonzero_f64()),
                ) {
                    // Diagonal matrix: determinant sign = product of diagonal signs.
                    let mut rows = [[0.0f64; $d]; $d];
                    for i in 0..$d {
                        rows[i][i] = diag[i];
                    }
                    let m = Matrix::<$d>::try_from_rows(rows).unwrap();

                    let exact_sign = m.det_sign_exact();

                    // Expected sign from the product of diagonal entries.
                    let neg_count = diag.iter().filter(|&&x| x < 0.0).count();
                    let expected_sign = if neg_count % 2 == 0 {
                        DeterminantSign::Positive
                    } else {
                        DeterminantSign::Negative
                    };

                    prop_assert_eq!(exact_sign, expected_sign);
                    let fp_det = m.det().unwrap();
                    let fp_sign = if fp_det > 0.0 {
                        DeterminantSign::Positive
                    } else if fp_det < 0.0 {
                        DeterminantSign::Negative
                    } else {
                        DeterminantSign::Zero
                    };

                    prop_assert_eq!(fp_sign, expected_sign);
                }
            }
        }
    };
}

gen_det_sign_exact_proptests!(2);
gen_det_sign_exact_proptests!(3);
gen_det_sign_exact_proptests!(4);
gen_det_sign_exact_proptests!(5);

/// Round-trip property: for random small-integer `x0` and a random
/// diagonally-dominant integer matrix `A`, `A · x0` is exactly
/// representable in `f64` (small integer products stay well under the
/// 53-bit mantissa) and `solve_exact(A, A · x0)` must return `x0`
/// exactly as `BigRational`.  This exercises the full Bareiss forward
/// elimination + shared-denominator back-substitution pipeline on a different
/// input for every case.
macro_rules! gen_solve_exact_roundtrip_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(64))]

                #[test]
                fn [<solve_exact_integer_roundtrip_ $d d>](
                    offdiag in array::[<uniform $d>](
                        array::[<uniform $d>](small_int_f64()),
                    ),
                    diag in array::[<uniform $d>](small_nonzero_int_f64()),
                    x0 in array::[<uniform $d>](small_int_f64()),
                ) {
                    let rows = make_diagonally_dominant::<$d>(offdiag, diag);
                    let a = Matrix::<$d>::try_from_rows(rows).unwrap();

                    // b = A · x0, computed in f64.  Small integers keep
                    // every partial sum exact.
                    let mut b_arr = [0.0f64; $d];
                    for i in 0..$d {
                        let mut sum = 0.0f64;
                        for j in 0..$d {
                            sum = rows[i][j].mul_add(x0[j], sum);
                        }
                        b_arr[i] = sum;
                    }
                    let b = Vector::<$d>::try_new(b_arr).unwrap();
                    let x = a.solve_exact(b).expect("diagonally-dominant A is non-singular");

                    let expected: [BigRational; $d] = from_fn(|i| {
                        BigRational::from_f64(x0[i]).expect("small int fits in BigRational")
                    });
                    for i in 0..$d {
                        prop_assert_eq!(&x.as_array()[i], &expected[i]);
                    }
                }
            }
        }
    };
}

gen_solve_exact_roundtrip_proptests!(2);
gen_solve_exact_roundtrip_proptests!(3);
gen_solve_exact_roundtrip_proptests!(4);
gen_solve_exact_roundtrip_proptests!(5);

/// Residual property: for a random diagonally-dominant integer matrix
/// `A` and a random integer RHS `b`, `solve_exact` must return an `x`
/// such that `A · x` equals `b` *exactly* in `BigRational`
/// arithmetic.  Unlike the round-trip test above, the exact solution
/// is generally fractional — this catches back-substitution bugs that
/// preserve integer inputs but mishandle denominators.
macro_rules! gen_solve_exact_residual_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(32))]

                #[test]
                fn [<solve_exact_residual_ $d d>](
                    offdiag in array::[<uniform $d>](
                        array::[<uniform $d>](small_int_f64()),
                    ),
                    diag in array::[<uniform $d>](small_nonzero_int_f64()),
                    b_arr in array::[<uniform $d>](small_int_f64()),
                ) {
                    let rows = make_diagonally_dominant::<$d>(offdiag, diag);
                    let a = Matrix::<$d>::try_from_rows(rows).unwrap();
                    let b = Vector::<$d>::try_new(b_arr).unwrap();
                    let x = a.solve_exact(b).expect("diagonally-dominant A is non-singular");

                    let ax = big_rational_matvec::<$d>(&rows, x.as_array());
                    for i in 0..$d {
                        let b_rat = BigRational::from_f64(b_arr[i])
                            .expect("small int fits in BigRational");
                        prop_assert_eq!(&ax[i], &b_rat);
                    }
                }
            }
        }
    };
}

gen_solve_exact_residual_proptests!(2);
gen_solve_exact_residual_proptests!(3);
gen_solve_exact_residual_proptests!(4);
gen_solve_exact_residual_proptests!(5);

/// Mixed-exponent residual property: dense matrices remain exactly solvable
/// when every row has an independent power-of-two scale and every RHS entry
/// independently ranges from zero/subnormal through large finite values.
///
/// The matrix constructor guarantees strict diagonal dominance. The residual
/// oracle independently reconstructs the original f64 inputs as rationals and
/// verifies `A · solve_exact(A, b) == b` without reusing the Bareiss core.
macro_rules! gen_solve_exact_mixed_exponent_residual_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(24))]

                #[test]
                fn [<solve_exact_mixed_exponent_residual_ $d d>](
                    offdiag in array::[<uniform $d>](
                        array::[<uniform $d>](small_nonzero_int_f64()),
                    ),
                    row_exponents in array::[<uniform $d>](solve_row_exponent()),
                    b_arr in array::[<uniform $d>](mixed_exponent_finite_f64()),
                ) {
                    let rows = make_dense_mixed_exponent_matrix::<$d>(offdiag, row_exponents);
                    let a = Matrix::<$d>::try_from_rows(rows).unwrap();
                    let b = Vector::<$d>::try_new(b_arr).unwrap();
                    let x = a
                        .solve_exact(b)
                        .expect("strict diagonal dominance guarantees invertibility");

                    let bits = |v: Vector<$d>| v.into_array().map(f64::to_bits);
                    prop_assert_eq!(
                        a.solve_direct(b).map(|v| v.map(bits)),
                        x.to_rounded_f64().map(|v| Some(bits(v))),
                    );
                    let ax = big_rational_matvec::<$d>(&rows, x.as_array());
                    for i in 0..$d {
                        let b_rat = BigRational::from_f64(b_arr[i])
                            .expect("finite f64 converts exactly");
                        prop_assert_eq!(&ax[i], &b_rat);
                    }
                }
            }
        }
    };
}

gen_solve_exact_mixed_exponent_residual_proptests!(2);
gen_solve_exact_mixed_exponent_residual_proptests!(3);
gen_solve_exact_mixed_exponent_residual_proptests!(4);
gen_solve_exact_mixed_exponent_residual_proptests!(5);

/// Dense determinant oracle: both the exact value and adaptive sign must match
/// one independent `BigRational` Leibniz expansion.
macro_rules! gen_det_exact_and_sign_leibniz_oracle_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(64))]

                #[test]
                fn [<det_exact_and_sign_agree_with_leibniz_oracle_ $d d>](
                    entries in array::[<uniform $d>](
                        array::[<uniform $d>](small_int_f64()),
                    ),
                ) {
                    let m = Matrix::<$d>::try_from_rows(entries).unwrap();
                    let expected = determinant_leibniz::<$d>(&entries);
                    let expected_sign = determinant_sign(&expected);

                    prop_assert_eq!(m.det_exact().unwrap(), expected);
                    prop_assert_eq!(m.det_sign_exact(), expected_sign);
                }

                #[test]
                fn [<row_scaled_det_agrees_with_leibniz_oracle_ $d d>](
                    coefficients in array::[<uniform $d>](
                        array::[<uniform $d>](small_int_f64()),
                    ),
                    exponents in array::[<uniform $d>](-1074_i32..=1018),
                    zero_row in proptest::option::of(0_usize..$d),
                ) {
                    // Integer coefficients times these powers of two remain
                    // exactly representable, including subnormal entries.
                    let entries = from_fn(|row| from_fn(|column| {
                        if zero_row == Some(row) {
                            -0.0
                        } else {
                            coefficients[row][column] * exact_power_of_two(exponents[row])
                        }
                    }));
                    let matrix = Matrix::<$d>::try_from_rows(entries).unwrap();
                    let expected = determinant_leibniz(&entries);
                    let actual = matrix.det_exact().unwrap();
                    prop_assert_eq!(actual.numer(), expected.numer());
                    prop_assert_eq!(actual.denom(), expected.denom());
                    prop_assert_eq!(matrix.det_sign_exact(), determinant_sign(&expected));
                    prop_assert_eq!(matrix.det_exact_f64(), expected.try_to_f64());
                    prop_assert_eq!(matrix.det_exact_rounded_f64(), expected.to_rounded_f64());
                }
            }
        }
    };
}

gen_det_exact_and_sign_leibniz_oracle_proptests!(2);
gen_det_exact_and_sign_leibniz_oracle_proptests!(3);
gen_det_exact_and_sign_leibniz_oracle_proptests!(4);
gen_det_exact_and_sign_leibniz_oracle_proptests!(5);

/// A small-integer matrix in D=2..=5 always admits a direct bound.
/// Check the strict threshold against the standalone determinant and every
/// certified sign against an independent `BigRational` Leibniz expansion.
macro_rules! gen_det_sign_fast_filter_boundary_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(64))]

                #[test]
                fn [<det_direct_sign_agrees_with_leibniz_when_filter_conclusive_ $d d>](
                    entries in array::[<uniform $d>](
                        array::[<uniform $d>](small_int_f64()),
                    ),
                ) {
                    let m = Matrix::<$d>::try_from_rows(entries).unwrap();
                    let det = m
                        .det_direct()
                        .unwrap()
                        .expect("D<=5 has closed-form det_direct");
                    let exact = determinant_leibniz::<$d>(&entries);
                    let exact_sign = determinant_sign(&exact);

                    let pair = m.det_direct_with_errbound().unwrap();
                    prop_assert!(pair.is_some(), "small integer matrix must admit a bound");
                    let pair = pair.unwrap();
                    prop_assert_eq!(pair.determinant().to_bits(), det.to_bits());
                    let expected = if det.abs() > pair.absolute_error_bound() {
                        let direct_sign = if det > 0.0 {
                            DeterminantSign::Positive
                        } else {
                            DeterminantSign::Negative
                        };
                        prop_assert_eq!(direct_sign, exact_sign);
                        Some(direct_sign)
                    } else {
                        None
                    };
                    prop_assert_eq!(pair.certified_nonzero_sign(), expected);
                }
            }
        }
    };
}

gen_det_sign_fast_filter_boundary_proptests!(2);
gen_det_sign_fast_filter_boundary_proptests!(3);
gen_det_sign_fast_filter_boundary_proptests!(4);
gen_det_sign_fast_filter_boundary_proptests!(5);

fn check_det_pair<const D: usize>(
    matrix: &Matrix<D>,
    pair: DeterminantWithErrorBound,
    exact: BigRational,
) -> Result<(), TestCaseError> {
    let direct = matrix
        .det_direct()?
        .expect("D<=5 has a closed-form determinant");
    prop_assert_eq!(pair.determinant().to_bits(), direct.to_bits());
    if D <= 4 {
        // D=5 det() has a stricter guard and can use pivoted LU.
        prop_assert_eq!(matrix.det()?.to_bits(), direct.to_bits());
    }
    let error = (rational_from_f64(direct) - exact).abs();
    let bound = rational_from_f64(pair.absolute_error_bound());
    prop_assert!(
        error <= bound,
        "det_direct error exceeded the certified bound for D={D}: error={error}, bound={bound}"
    );
    Ok(())
}

/// The paired bound must cover the error of `det_direct()` against an
/// independent exact Leibniz expansion. The entries include decimal fractions
/// that are not generally exactly representable in binary64, so this exercises
/// non-trivial rounding in the closed-form determinant path while keeping the
/// magnitudes far from overflow.
macro_rules! gen_det_pair_leibniz_oracle_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(64))]

                #[test]
                fn [<det_pair_covers_direct_error_ $d d>](
                    entries in array::[<uniform $d>](
                        array::[<uniform $d>](
                            (-50i16..=50i16).prop_map(|x| f64::from(x) / 10.0)
                        ),
                    ),
                ) {
                    let m = Matrix::<$d>::try_from_rows(entries).unwrap();
                    let exact = determinant_leibniz::<$d>(&entries);
                    let pair = m.det_direct_with_errbound().unwrap();
                    prop_assert!(
                        pair.is_some(),
                        "bounded dense corpus unexpectedly produced no determinant bound for D={}",
                        $d,
                    );
                    check_det_pair(&m, pair.unwrap(), exact)?;
                }
            }
        }
    };
}

gen_det_pair_leibniz_oracle_proptests!(2);
gen_det_pair_leibniz_oracle_proptests!(3);
gen_det_pair_leibniz_oracle_proptests!(4);
gen_det_pair_leibniz_oracle_proptests!(5);

/// Certified dot products must enclose an independent exact-rational sum of
/// products over the stored binary64 values.
macro_rules! gen_dot_errbound_oracle_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(64))]

                #[test]
                fn [<dot_errbound_contains_exact_binary64_dot_ $d d>](
                    left in array::[<uniform $d>](
                        (-50i16..=50i16).prop_map(|value| f64::from(value) / 10.0)
                    ),
                    right in array::[<uniform $d>](
                        (-50i16..=50i16).prop_map(|value| f64::from(value) / 10.0)
                    ),
                ) {
                    let left_vector = Vector::<$d>::try_new(left).unwrap();
                    let right_vector = Vector::<$d>::try_new(right).unwrap();
                    let certificate = left_vector
                        .dot_with_errbound(&right_vector)
                        .unwrap()
                        .expect("moderate inputs stay in the certified range");
                    let exact = big_rational_dot(&left, &right);

                    prop_assert!(
                        scalar_certificate_contains_exact(certificate, &exact),
                        "D={} dot certificate {certificate:?} did not contain {exact}",
                        $d,
                    );
                }
            }
        }
    };
}

gen_dot_errbound_oracle_proptests!(2);
gen_dot_errbound_oracle_proptests!(3);
gen_dot_errbound_oracle_proptests!(4);
gen_dot_errbound_oracle_proptests!(5);
gen_dot_errbound_oracle_proptests!(6);

/// The scaled Euclidean norm must tightly track an independently assembled
/// exact-rational sum of squares. The generator spans signed zero, subnormals,
/// ordinary values, and large finite magnitudes; its `f64::MAX / 4` ceiling
/// keeps the norm finite through D=8.
macro_rules! gen_norm_exact_square_oracle_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(32))]

                #[test]
                fn [<norm_tracks_exact_rational_square_ $d d>](
                    values in array::[<uniform $d>](mixed_scale_finite_f64()),
                ) {
                    prop_assert!(
                        norm_nearby_values_bracket_exact_square(&values),
                        "D={} norm did not bracket the exact rational squared norm for {values:?}",
                        $d,
                    );
                }
            }
        }
    };
}

gen_norm_exact_square_oracle_proptests!(1);
gen_norm_exact_square_oracle_proptests!(2);
gen_norm_exact_square_oracle_proptests!(3);
gen_norm_exact_square_oracle_proptests!(4);
gen_norm_exact_square_oracle_proptests!(5);
gen_norm_exact_square_oracle_proptests!(6);
gen_norm_exact_square_oracle_proptests!(7);
gen_norm_exact_square_oracle_proptests!(8);

#[test]
fn norm_exact_square_oracle_covers_zero_dimension() {
    assert!(norm_nearby_values_bracket_exact_square(&[]));
}

/// The affine-difference certificate is checked against the exact expression
/// over the original coordinates, never an already-rounded `left - right`.
macro_rules! gen_dot_difference_errbound_oracle_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(64))]

                #[test]
                fn [<dot_difference_errbound_contains_exact_expression_ $d d>](
                    axis in array::[<uniform $d>](
                        (-20i16..=20i16).prop_map(|value| f64::from(value) / 10.0)
                    ),
                    left in array::[<uniform $d>](
                        (-50i16..=50i16).prop_map(|value| f64::from(value) / 10.0)
                    ),
                    right in array::[<uniform $d>](
                        (-50i16..=50i16).prop_map(|value| f64::from(value) / 10.0)
                    ),
                ) {
                    let axis_vector = Vector::<$d>::try_new(axis).unwrap();
                    let left_vector = Vector::<$d>::try_new(left).unwrap();
                    let right_vector = Vector::<$d>::try_new(right).unwrap();
                    let certificate = axis_vector
                        .dot_difference_with_errbound(&left_vector, &right_vector)
                        .unwrap()
                        .expect("moderate inputs stay in the certified range");
                    let exact = big_rational_dot_difference(&axis, &left, &right);

                    prop_assert!(
                        scalar_certificate_contains_exact(certificate, &exact),
                        "D={} affine certificate {certificate:?} did not contain {exact}",
                        $d,
                    );
                }
            }
        }
    };
}

gen_dot_difference_errbound_oracle_proptests!(2);
gen_dot_difference_errbound_oracle_proptests!(3);
gen_dot_difference_errbound_oracle_proptests!(4);
gen_dot_difference_errbound_oracle_proptests!(5);
gen_dot_difference_errbound_oracle_proptests!(6);

/// Exercise the determinant certificate with independently mixed per-entry
/// exponents spanning zero, subnormal, tiny normal, ordinary, and large finite
/// regimes. `det_sign_exact` must always match the independent Leibniz oracle;
/// whenever the filter publishes a bound, the same oracle must confirm it.
/// Inconclusive or overflowed scalar filter arithmetic defers to the integer core.
macro_rules! gen_extreme_exponent_det_filter_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(32))]

                #[test]
                fn [<det_filter_certifies_balanced_exponents_ $d d>](
                    exponent in prop_oneof![-1000_i32..=-32, 32_i32..=1000],
                    swap in any::<bool>(),
                ) {
                    // Reciprocal row scales preserve det([[2, 1], [1, 3]]) = 5.
                    // All active products are normal and the remaining block is I.
                    let a = exact_power_of_two(exponent);
                    let b = exact_power_of_two(-exponent);
                    let mut rows = Matrix::<$d>::identity().into_rows();
                    rows[0][..2].copy_from_slice(&[2.0 * a, a]);
                    rows[1][..2].copy_from_slice(&[b, 3.0 * b]);
                    if swap {
                        rows.swap(0, 1);
                    }
                    let expected = if swap { -5.0_f64 } else { 5.0_f64 };
                    let sign = if swap { DeterminantSign::Negative } else { DeterminantSign::Positive };
                    let matrix = Matrix::try_from_rows(rows)?;
                    let pair = matrix.det_direct_with_errbound()?
                        .expect("balanced row scales must admit a certificate");
                    prop_assert_eq!(pair.determinant().to_bits(), expected.to_bits());
                    prop_assert_eq!(pair.certified_nonzero_sign(), Some(sign));
                    prop_assert_eq!(matrix.det_sign_exact(), sign);
                }

                #[test]
                fn [<det_filter_is_conservative_across_mixed_exponents_ $d d>](
                    entries in array::[<uniform $d>](
                        // Box the large choice tree once per row to keep the
                        // 5×5 debug test inside the default thread stack.
                        array::[<uniform $d>](mixed_exponent_finite_f64()).boxed(),
                    ),
                ) {
                    let matrix = Matrix::<$d>::try_from_rows(entries).unwrap();
                    let exact = determinant_leibniz::<$d>(&entries);
                    let expected_sign = determinant_sign(&exact);

                    prop_assert_eq!(matrix.det_sign_exact(), expected_sign);
                    if $d <= 4 {
                        // Preserve signed zero and typed overflow even without a certificate.
                        prop_assert_eq!(
                            matrix.det().map(|value| Some(value.to_bits())),
                            matrix.det_direct().map(|value| value.map(f64::to_bits)),
                        );
                    } else if entries.iter().flatten().any(|x| x.abs() > exact_power_of_two(192)) {
                        // Out-of-window D=5 products are rounded only after exact summation.
                        let expected = exact.to_rounded_f64().map(|v| Some(v.to_bits())).map_err(|_| {
                            LaError::non_finite_computation_scalar(ArithmeticOperation::Determinant)
                        });
                        prop_assert_eq!(matrix.det_direct().map(|v| v.map(f64::to_bits)), expected);
                    }
                    match matrix.det_direct_with_errbound() {
                        Ok(Some(pair)) => {
                            if let Some(sign) = pair.certified_nonzero_sign() {
                                prop_assert_eq!(sign, expected_sign);
                            }
                            check_det_pair(&matrix, pair, exact)?;
                        }
                        Ok(None) => {
                            // Underflow can withhold a bound but cannot mask overflow.
                            prop_assert!($d <= 4, "D=5 replay always supplies a finite bound");
                            let direct = matrix.det_direct()?.expect("D<=5 has a closed form");
                            prop_assert!(direct.is_finite());
                        }
                        Err(error) => {
                            // Allow for at most D! signed products and rounding.
                            let factor = if $d == 5 { 128.0 } else { 32.0 };
                            let ceiling = entries.iter().fold(factor, |scale, row| {
                                scale * row.iter().map(|x| x.abs()).fold(1.0, f64::max)
                            });
                            prop_assert!(ceiling.is_infinite(), "spurious overflow: {error:?}");
                            if $d == 2 {
                                // Row maxima can share a column. Bound both actual
                                // products independently, leaving room for rounding.
                                let entry = |i: usize, j: usize| rational_from_f64(entries[i][j]).abs();
                                let permanent = entry(0, 0) * entry(1, 1) + entry(0, 1) * entry(1, 0);
                                prop_assert!(permanent > rational_from_f64(f64::MAX / 2.0),
                                    "spurious 2D overflow: {error:?}");
                            }
                            if error == LaError::non_finite_computation_scalar(ArithmeticOperation::Determinant) {
                                prop_assert_eq!(matrix.det_direct(), Err(error));
                            } else {
                                // The absolute sum can overflow despite cancellation in the determinant.
                                prop_assert_eq!(error, LaError::non_finite_computation_scalar(
                                    ArithmeticOperation::DeterminantErrorBound,
                                ));
                            }
                        }
                    }
                }
            }
        }
    };
}

gen_extreme_exponent_det_filter_proptests!(2);
gen_extreme_exponent_det_filter_proptests!(3);
gen_extreme_exponent_det_filter_proptests!(4);
gen_extreme_exponent_det_filter_proptests!(5);

proptest! {
    #![proptest_config(with_default_cases(32))]

    #[test]
    fn det5_replay_rounds_full_width_products_after_cancellation(
        fractions in array::uniform5(array::uniform5(0_u64..(1_u64 << 52))),
        reverse in any::<bool>(),
    ) {
        // Each row has its own exact power-of-two scale. Their product is
        // one, but multiplying the first or last two rows loses range.
        let mut scales = [800, 600, 0, -600, -800];
        if reverse {
            scales.reverse();
        }
        let entries = from_fn(|i| {
            fractions[i].map(|bits| {
                f64::from_bits(1.0_f64.to_bits() | bits) * exact_power_of_two(scales[i])
            })
        });
        let matrix = Matrix::<5>::try_from_rows(entries)?;
        let exact = determinant_leibniz(&entries);
        let pair = matrix.det_direct_with_errbound()?.expect("the row scales cancel");
        prop_assert_eq!(pair.determinant().to_bits(), exact.to_rounded_f64()?.to_bits());
        prop_assert_eq!(matrix.det_sign_exact(), determinant_sign(&exact));
        check_det_pair(&matrix, pair, exact)?;
    }
}

#[test]
fn determinant_bound_does_not_multiply_same_column_maxima() {
    let h = 2.0_f64.powi(900);
    let matrix = Matrix::try_from_rows([[h, 1.0], [h, 2.0]]).unwrap();
    let pair = matrix
        .det_direct_with_errbound()
        .unwrap()
        .expect("3h is finite");
    assert_eq!(pair.determinant().to_bits(), h.to_bits());
    assert_eq!(
        pair.certified_nonzero_sign(),
        Some(DeterminantSign::Positive)
    );
}

/// Mixed-scale diagonal matrices stress per-row scaling and exponent summation:
/// zeros, subnormals, tiny normal values, ordinary values, and very large
/// finite values can all appear in the same determinant.  The independent
/// expectation uses `BigRational::from_f64` on each diagonal value.
macro_rules! gen_mixed_scale_diagonal_exact_det_proptests {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(32))]

                #[test]
                fn [<det_exact_handles_mixed_scale_diagonal_ $d d>](
                    diag in array::[<uniform $d>](mixed_scale_finite_f64()),
                ) {
                    let mut rows = [[0.0f64; $d]; $d];
                    let mut expected = BigRational::from_integer(BigInt::from(1));
                    for i in 0..$d {
                        rows[i][i] = diag[i];
                        expected *= BigRational::from_f64(diag[i])
                            .expect("strategy only emits finite f64 values");
                    }
                    let m = Matrix::<$d>::try_from_rows(rows).unwrap();

                    prop_assert_eq!(m.det_sign_exact(), determinant_sign(&expected));
                    prop_assert_eq!(
                        m.det_exact_f64().map(f64::to_bits),
                        expected_strict_bits(&expected, None)
                    );
                    prop_assert_eq!(m.det_exact().unwrap(), expected);
                }
            }
        }
    };
}

gen_mixed_scale_diagonal_exact_det_proptests!(2);
gen_mixed_scale_diagonal_exact_det_proptests!(3);
gen_mixed_scale_diagonal_exact_det_proptests!(4);
gen_mixed_scale_diagonal_exact_det_proptests!(5);
