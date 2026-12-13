//! Allocation evidence for rational storage extraction, row clearing and dot products.
//!
//! The counting allocator is linked only into this test executable; Criterion
//! timing executables retain their normal allocator. All fixture construction,
//! row scales, and exact oracle checks precede the measured closures.

#![cfg(all(feature = "bench", feature = "exact"))]
#![forbid(unsafe_code)]

use std::{array::from_fn, hint::black_box};

use allocation_counter::{AllocationInfo, measure};
use pastey::paste;

use la_stack::{BigInt, BigRational, RationalVector, rational_dot};

#[path = "../benches/common/bench_utils.rs"]
mod bench_utils;
#[path = "../benches/common/rational.rs"]
mod rational_bench;
#[path = "../benches/common/rational_oracle.rs"]
mod rational_oracle;
#[path = "../benches/common/rational_solve.rs"]
mod rational_solve;

use rational_bench::{RationalInputKind, rational_input};

/// Reproduce the positive-canonical branch before a62e72a removed its clones.
fn scaled_cloned(value: &BigRational, scale: &BigInt) -> BigInt {
    let denominator = value.denom().clone();
    let multiplier = scale / denominator;
    let numerator = value.numer().clone();
    numerator * multiplier
}

/// Keep the general borrowed expression as a control for row scaling.
fn scaled_borrowed(value: &BigRational, scale: &BigInt) -> BigInt {
    value.numer() * (scale / value.denom())
}

/// Compute the row scale via rational reduction for the allocation controls.
fn row_scale<'a>(values: impl Iterator<Item = &'a BigRational>) -> BigInt {
    values.fold(BigInt::from(1), |scale, value| {
        let reduced = BigRational::new(scale, value.denom().clone());
        reduced.numer() * value.denom()
    })
}

fn record<const D: usize>(kind: RationalInputKind, operation: &str, run: impl Fn()) {
    let counts = measure(&run);
    // Counts must be repeatable, and each complete call drops its outputs.
    assert_eq!(counts.count_current, 0);
    assert_eq!(counts.bytes_current, 0);
    for _ in 0..2 {
        assert_eq!(measure(&run), counts);
    }
    let AllocationInfo {
        count_total,
        bytes_total,
        ..
    } = counts;
    println!(
        "allocation,{},{D},{operation},{count_total},{bytes_total}",
        kind.name()
    );
}

/// Only the move is measured. Keep the returned storage alive for the value check.
fn assert_storage_transfer<T: Eq + std::fmt::Debug>(expected: &T, extract: impl FnOnce() -> T) {
    let mut storage = None;
    let counts = measure(|| storage = Some(black_box(extract())));
    assert_eq!(counts, AllocationInfo::default());
    assert_eq!(storage.as_ref(), Some(expected));
}

fn rational_allocation_evidence<const D: usize>() {
    for kind in RationalInputKind::ALL {
        let input = rational_input::<D>(kind);
        let matrix = input.matrix();
        let rhs = input.rhs();
        let owned_matrix = matrix.clone();
        let owned_rhs = rhs.clone();
        assert_storage_transfer(matrix.as_rows(), || black_box(owned_matrix).into_rows());
        assert_storage_transfer(rhs.as_array(), || black_box(owned_rhs).into_array());

        // Complement Criterion's reciprocal pairs with unrelated fractions.
        let row = RationalVector::try_new(matrix.as_rows()[0].clone()).unwrap();
        let expected: BigRational = row
            .as_array()
            .iter()
            .zip(rhs.as_array())
            .map(|(a, b)| a * b)
            .sum();
        assert_eq!(row.dot(rhs), expected);
        assert_eq!(
            rational_dot(row.as_array(), rhs.as_array()).unwrap(),
            expected
        );
        record::<D>(kind, "dot", || {
            black_box(black_box(&row).dot(black_box(rhs)));
        });
        record::<D>(kind, "slice_dot", || {
            black_box(rational_dot(black_box(row.as_array()), black_box(rhs.as_array())).unwrap());
        });
        record::<D>(kind, "det", || {
            black_box(black_box(matrix).det());
        });
        record::<D>(kind, "det_sign", || {
            let _ = black_box(black_box(matrix).det_sign());
        });
        record::<D>(kind, "solve", || {
            drop(black_box(black_box(matrix).solve(black_box(rhs)).unwrap()));
        });

        for augmented in [false, true] {
            let values_in_row = |row: usize| {
                matrix.as_rows()[row]
                    .iter()
                    .chain(augmented.then_some(&rhs.as_array()[row]))
            };
            let scales: [BigInt; D] = from_fn(|row| row_scale(values_in_row(row)));
            let entries: Vec<_> = scales
                .iter()
                .enumerate()
                .flat_map(|(row, scale)| values_in_row(row).map(move |value| (value, scale)))
                .collect();
            for &(value, scale) in &entries {
                let expected = value * BigRational::from_integer(scale.clone());
                assert_eq!(
                    BigRational::from_integer(scaled_cloned(value, scale)),
                    expected
                );
                assert_eq!(
                    BigRational::from_integer(scaled_borrowed(value, scale)),
                    expected
                );
            }

            let prefix = if augmented { "augmented" } else { "matrix" };
            record::<D>(kind, &format!("{prefix}_component_clones"), || {
                for &(value, _) in black_box(&entries) {
                    black_box((value.numer().clone(), value.denom().clone()));
                }
            });
            record::<D>(kind, &format!("{prefix}_scaled_cloned"), || {
                for &(value, scale) in black_box(&entries) {
                    black_box(scaled_cloned(value, scale));
                }
            });
            record::<D>(kind, &format!("{prefix}_scaled_borrowed"), || {
                for &(value, scale) in black_box(&entries) {
                    black_box(scaled_borrowed(value, scale));
                }
            });
        }
    }
}

macro_rules! gen_rational_allocation_tests {
    ($d:literal) => {
        paste! {
            #[test]
            fn [<rational_allocation_evidence_ $d d>]() {
                rational_allocation_evidence::<$d>();
            }
        }
    };
}

gen_rational_allocation_tests!(2);
gen_rational_allocation_tests!(3);
gen_rational_allocation_tests!(4);
gen_rational_allocation_tests!(5);
gen_rational_allocation_tests!(6);
gen_rational_allocation_tests!(7);
gen_rational_allocation_tests!(8);
