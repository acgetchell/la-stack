#![forbid(unsafe_code)]

//! Independent property checks for exact rational matrices and vectors through D=8.

#![cfg(feature = "exact")]

use std::array::from_fn;

use pastey::paste;
use proptest::{array, prelude::*};

use la_stack::prelude::*;

#[path = "common/proptest_config.rs"]
mod proptest_config;
use proptest_config::with_default_cases;

#[path = "../benches/common/rational_oracle.rs"]
mod rational_oracle;
use rational_oracle::{determinant_sign, rational_determinant_gaussian, rational_matvec};

fn rational(numerator: i16, denominator: u8) -> BigRational {
    BigRational::new(
        BigInt::from(numerator),
        BigInt::from(u32::from(denominator)),
    )
}

fn rational_row<const D: usize>(limit: i16) -> impl Strategy<Value = [BigRational; D]> {
    array::uniform((-limit..=limit, 1_u8..=9).prop_map(|(n, d)| rational(n, d)))
}

fn rational_rows<const D: usize>() -> impl Strategy<Value = [[BigRational; D]; D]> {
    array::uniform(rational_row(5))
}

/// Cramer's rule with rational Gaussian determinants shares neither integer
/// row clearing nor Bareiss elimination/back-substitution with production.
fn check_cramer_solution<const D: usize>(
    rows: &[[BigRational; D]; D],
    b: &[BigRational; D],
) -> Result<(), TestCaseError> {
    let determinant = rational_determinant_gaussian(rows.clone());
    prop_assume!(determinant != BigRational::ZERO);
    let expected: [BigRational; D] = from_fn(|col| {
        let replaced = from_fn(|r| {
            from_fn(|c| {
                if c == col {
                    b[r].clone()
                } else {
                    rows[r][c].clone()
                }
            })
        });
        rational_determinant_gaussian::<D>(replaced) / &determinant
    });
    let matrix = RationalMatrix::try_from_rows(rows.clone()).unwrap();
    let rhs = RationalVector::try_new(b.clone()).unwrap();
    let actual = matrix.solve(&rhs).unwrap();
    prop_assert_eq!(&rational_matvec(rows, actual.as_array()), b);
    // Inspect the representation as well as the value: canonical zeros are
    // 0/1 and denominators are positive.
    for (actual, expected) in actual.as_array().iter().zip(&expected) {
        prop_assert_eq!(actual.numer(), expected.numer());
        prop_assert_eq!(actual.denom(), expected.denom());
    }
    Ok(())
}

fn check_dot_by_final_reduction<const D: usize>(
    left: [BigRational; D],
    right: [BigRational; D],
) -> Result<(), TestCaseError> {
    // Keep the entire common denominator, including signs and repeated factors.
    let mut numerator = BigInt::ZERO;
    let mut denominator = BigInt::ONE;
    for (x, y) in left.iter().zip(&right) {
        let scale = x.denom() * y.denom();
        numerator = numerator * &scale + &denominator * x.numer() * y.numer();
        denominator *= scale;
    }
    let expected = BigRational::new(numerator, denominator).into_raw();
    let raw = rational_dot(&left, &right).unwrap().into_raw();
    prop_assert_eq!(&raw, &expected);
    let left = RationalVector::try_new(left).unwrap();
    let right = RationalVector::try_new(right).unwrap();
    prop_assert_eq!(left.dot(&right).into_raw(), expected);
    Ok(())
}

proptest! {
    #![proptest_config(with_default_cases(64))]

    #[test]
    fn wide_solve_matches_cramer(
        mut rows in rational_rows::<2>(),
        values in rational_row::<2>(15),
        bits in 129_u32..=512,
        shared in any::<bool>(),
        independent_rhs in any::<bool>(),
    ) {
        let high = BigInt::ONE << bits;
        for (i, row) in rows.iter_mut().enumerate() {
            for (j, entry) in row.iter_mut().enumerate() {
                let k = 2 * i + if shared { 0 } else { j };
                *entry *= BigRational::new(&high + 2 * k + 1, &high - (2 * k + 3));
            }
        }
        let rhs = if independent_rhs { values } else { rational_matvec(&rows, &values) };
        check_cramer_solution(&rows, &rhs)?;
    }

    #[test]
    fn rational_dot_matches_single_final_reduction(
        terms in array::uniform::<_, 5>((-32_i16..=32, -32_i16..=32, -32_i16..=32, -32_i16..=32, 0_u32..=256)),
    ) {
        let left = terms.map(|(a, b, _, _, bits)| {
            BigRational::new_raw(a.into(), ((BigInt::from(b) << bits) * 2_u8) + 1_u8)
        });
        let right = terms.map(|(_, _, c, d, bits)| {
            BigRational::new_raw((BigInt::from(c) << bits) + 1_u8, (2 * d + 1).into())
        });
        check_dot_by_final_reduction(left, right)?;
    }

    #[test]
    fn rational_dot_with_shared_denominator_factors(
        terms in array::uniform::<_, 5>((-32_i16..=32, -32_i16..=32, -32_i16..=32, -32_i16..=32)),
        bits in 65_u32..=256,
        shift in 0_u32..=100,
    ) {
        let base = BigInt::ONE << bits;
        let p = (&base + 1_u8) << shift;
        let q = &base * 3_u8 + 5_u8;
        let left = terms.map(|(a, b, _, _)| {
            BigRational::new_raw((&base + 7_u8) * a, &p * (2 * b + 1))
        });
        let right = terms.map(|(_, _, c, d)| {
            BigRational::new_raw(c.into(), &q * (2 * d + 1))
        });
        check_dot_by_final_reduction(left, right)?;
    }
}

macro_rules! gen_rational_properties {
    ($d:literal) => {
        paste! {
            proptest! {
                #![proptest_config(with_default_cases(12))]

                #[test]
                fn [<rational_dot_linearity_and_symmetry_ $d d>](
                    entries in array::uniform::<_, $d>((-50_i16..=50, 1_u8..=23)),
                    other in array::uniform::<_, $d>(-50_i16..=50),
                    shift in -50_i16..=50,
                ) {
                    let left = RationalVector::<$d>::try_from_fn(|i| {
                        rational(entries[i].0, entries[i].1)
                    }).unwrap();
                    let right = RationalVector::<$d>::try_from_fn(|i| rational(other[i], 1)).unwrap();
                    let shifted = RationalVector::<$d>::try_from_fn(|i| rational(other[i] + shift, 1)).unwrap();
                    let shift_value = rational(shift, 1);
                    let expected_delta: BigRational = left.as_array().iter().map(|x| x * &shift_value).sum();
                    let dot = left.dot(&right);
                    prop_assert_eq!(left.dot(&shifted) - &dot, expected_delta);
                    prop_assert_eq!(&dot, &right.dot(&left));
                    prop_assert_eq!(rational_dot(left.as_array(), right.as_array()).unwrap(), dot);
                }

                #[test]
                fn [<rational_det_sign_value_and_solve_agree_with_reference_ $d d>](
                    rows in rational_rows::<$d>(),
                    expected_solution in rational_row::<$d>(5),
                ) {
                    let expected_determinant = rational_determinant_gaussian(rows.clone());
                    let rhs = (expected_determinant != BigRational::ZERO)
                        .then(|| rational_matvec(&rows, &expected_solution));
                    let matrix = RationalMatrix::try_from_rows(rows).unwrap();

                    prop_assert_eq!(&matrix.det(), &expected_determinant);
                    prop_assert_eq!(matrix.det_sign(), determinant_sign(&expected_determinant));

                    if let Some(values) = rhs {
                        let rhs = RationalVector::try_new(values).unwrap();
                        let actual_solution = matrix.solve(&rhs).unwrap();

                        prop_assert_eq!(actual_solution.as_array(), &expected_solution);
                    }
                }

                #[test]
                fn [<rational_solve_arbitrary_rhs_matches_cramer_ $d d>](
                    rows in rational_rows::<$d>(),
                    rhs in rational_row::<$d>(7),
                ) {
                    check_cramer_solution(&rows, &rhs)?;
                }

                #[test]
                fn [<rational_duplicate_row_is_singular_ $d d>](
                    rows in rational_rows::<$d>(),
                ) {
                    let mut rows = rows;
                    rows[$d - 1] = rows[0].clone();
                    let matrix = RationalMatrix::try_from_rows(rows).unwrap();

                    prop_assert_eq!(matrix.det_sign(), DeterminantSign::Zero);
                    prop_assert_eq!(matrix.det(), BigRational::ZERO);
                    prop_assert!(matches!(
                        matrix.solve(&RationalVector::zero()),
                        Err(LaError::Singular {
                            reason: SingularityReason::Exact,
                            ..
                        })
                    ), "duplicate rows must produce exact singularity");
                }
            }
        }
    };
}

gen_rational_properties!(2);
gen_rational_properties!(3);
gen_rational_properties!(4);
gen_rational_properties!(5);
gen_rational_properties!(6);
gen_rational_properties!(7);
gen_rational_properties!(8);
