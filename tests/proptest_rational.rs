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
