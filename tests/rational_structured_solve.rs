//! Exact solve regressions for triangular recognition and the general fallback.

#![cfg(feature = "exact")]
#![forbid(unsafe_code)]

use std::array::from_fn;

use pastey::paste;
use proptest::{array, prelude::*};

use la_stack::{BigInt, BigRational, LaError, RationalMatrix, RationalVector};

#[path = "common/proptest_config.rs"]
mod proptest_config;
#[path = "../benches/common/rational_solve.rs"]
mod rational_solve;

use proptest_config::with_default_cases;
use rational_solve::rational_solve_gaussian;

fn matvec<const D: usize>(rows: &[[BigRational; D]; D], x: &[BigRational; D]) -> [BigRational; D] {
    from_fn(|row| rows[row].iter().zip(x).map(|(a, x)| a * x).sum())
}

fn check_solution<const D: usize>(rows: &[[BigRational; D]; D], expected: &[BigRational; D]) {
    let matrix = RationalMatrix::try_from_rows(rows.clone()).unwrap();
    for x in [expected, &from_fn(|_| BigRational::ZERO)] {
        let b = matvec(rows, x);
        let reference = rational_solve_gaussian(rows.clone(), b.clone()).unwrap();
        assert_eq!(&reference, x);
        let rhs = RationalVector::try_new(b.clone()).unwrap();
        let solution = matrix.solve(&rhs).unwrap();
        assert_eq!(solution.as_array(), x);
        assert_eq!(solution.as_array(), &reference);
        assert_eq!(matvec(rows, solution.as_array()), b);
        // Both inputs remain borrowed, including across repeated solves.
        assert_eq!(matrix.as_rows(), rows);
        assert_eq!(rhs.as_array(), &b);
    }
}

fn check_wide_and_fallback<const D: usize>() {
    let expected: [BigRational; D] =
        from_fn(|col| BigRational::new(BigInt::from(col + 1), (BigInt::from(1) << 257) - 1));
    for lower in [false, true] {
        let mut rows = from_fn(|row| {
            from_fn(|col| {
                if (lower && col > row) || (!lower && col < row) {
                    return BigRational::ZERO;
                }
                let sign = if (row + col).is_multiple_of(2) { 1 } else { -1 };
                BigRational::new(
                    ((BigInt::from(1) << (256 + row)) + BigInt::from(col + 1)) * sign,
                    (BigInt::from(1) << (300 + col)) - BigInt::from(2 * row + 1),
                )
            })
        });
        for _ in 0..D.max(1) {
            check_solution(&rows, &expected);
            if D > 0 {
                rows.rotate_left(1);
            }
        }
        rows.reverse();
        check_solution(&rows, &expected);
    }
    // Every row has two edge coefficients for D>=2, so neither triangular
    // recognition can succeed. Strict diagonal dominance proves invertibility.
    let rows = from_fn(|row| {
        from_fn(|col| {
            let numerator = if row == col { 2 * D + 1 } else { 1 };
            BigRational::new(BigInt::from(numerator), BigInt::from(2 * row + 3))
        })
    });
    check_solution(&rows, &expected);
}

fn check_singular<const D: usize>() {
    if D == 0 {
        assert_eq!(
            RationalMatrix::<D>::zero().solve(&RationalVector::zero()),
            Ok(RationalVector::zero())
        );
    }
    for pivot in 0..D {
        let mut rows: [[BigRational; D]; D] = from_fn(|row| {
            from_fn(|col| {
                if row == col && row != pivot {
                    BigRational::ONE
                } else {
                    BigRational::ZERO
                }
            })
        });
        for rotation in 0..D {
            let mut matrix = RationalMatrix::try_from_rows(rows.clone()).unwrap();
            assert_eq!(
                matrix.solve(&RationalVector::zero()),
                Err(LaError::singular_exact(pivot))
            );
            assert_eq!(matrix.as_rows(), &rows);

            // Repair the rotated zero row, then reject a replacement at
            // the same cell. Check the stored fraction as well as the solve.
            let row = (pivot + D - rotation) % D;
            matrix
                .set(row, pivot, BigRational::new_raw((-2).into(), (-4).into()))
                .unwrap();
            assert_eq!(
                matrix.set(row, pivot, BigRational::new_raw(1.into(), 0.into())),
                Err(LaError::non_finite_input_matrix(row, pivot))
            );
            assert_eq!(
                matrix.as_rows()[row][pivot].clone().into_raw(),
                (1.into(), 2.into())
            );
            let rhs = RationalVector::try_from_fn(|_| BigRational::ONE).unwrap();
            let mut expected = from_fn(|_| BigRational::ONE);
            expected[pivot] = BigRational::from_integer(2.into());
            assert_eq!(matrix.solve(&rhs).unwrap().as_array(), &expected);

            matrix.set(row, pivot, BigRational::ZERO).unwrap();
            assert_eq!(matrix.as_rows(), &rows);
            rows.rotate_left(1);
        }
    }
    if D >= 2 {
        let mut rows: [[BigRational; D]; D] = from_fn(|row| {
            from_fn(|col| BigRational::from_integer(BigInt::from(usize::from(row == col))))
        });
        let (first, remaining) = rows.split_at_mut(1);
        remaining[D - 2].clone_from(&first[0]);
        for _ in 0..D {
            let matrix = RationalMatrix::try_from_rows(rows.clone()).unwrap();
            assert_eq!(
                matrix.solve(&RationalVector::zero()),
                Err(LaError::singular_exact(D - 1))
            );
            rows.rotate_left(1);
        }
    }
}

fn check_random_triangular<const D: usize>(
    entries: &[[(i16, u8); D]; D],
    components: &[(i16, u8); D],
    permutation_keys: &[u64; D],
    lower: bool,
) {
    let expected = components.map(|(n, d)| BigRational::new(BigInt::from(n), BigInt::from(d)));
    let mut order: [usize; D] = from_fn(|row| row);
    order.sort_by_key(|&row| permutation_keys[row]);
    let rows = from_fn(|index| {
        let row = order[index];
        from_fn(|col| {
            if (lower && col > row) || (!lower && col < row) {
                return BigRational::ZERO;
            }
            let (mut numerator, denominator) = entries[row][col];
            if row == col && numerator == 0 {
                numerator = 1;
            }
            BigRational::new(BigInt::from(numerator), BigInt::from(denominator))
        })
    });
    check_solution::<D>(&rows, &expected);
}

macro_rules! dimension_tests {
    ($d:literal) => {
        paste! {
            #[test]
            fn [<wide_structured_and_fallback_ $d d>]() { check_wide_and_fallback::<$d>(); }

            #[test]
            fn [<singular_metadata_ $d d>]() { check_singular::<$d>(); }

            proptest! {
                #![proptest_config(with_default_cases(24))]
                #[test]
                fn [<permuted_triangular_ $d d>](
                    entries in array::uniform(array::uniform((-9_i16..=9, 1_u8..=17))),
                    components in array::uniform((-9_i16..=9, 1_u8..=17)),
                    permutation_keys in any::<[u64; $d]>(),
                    lower in any::<bool>(),
                ) {
                    check_random_triangular::<$d>(&entries, &components, &permutation_keys, lower);
                }
            }
        }
    };
}

dimension_tests!(0);
dimension_tests!(1);
dimension_tests!(2);
dimension_tests!(3);
dimension_tests!(4);
dimension_tests!(5);
dimension_tests!(6);
dimension_tests!(7);
dimension_tests!(8);

#[test]
fn bareiss_preserves_wide_pivots_across_consecutive_swaps() {
    // The first row moves down one position at every pivot. Repeated
    // leftmost and rightmost nonzeros rule out both triangular shortcuts.
    let integer = |value: i32| BigRational::from_integer(value.into());
    let mut rows = [
        [0, 0, 0, 0, 11],
        [1, 0, 0, 0, 1],
        [2, -3, 0, 0, 0],
        [0, 2, 5, 0, 0],
        [0, 0, 3, 7, 0],
    ]
    .map(|row| row.map(integer));
    rows[1][0] = BigRational::from_integer((BigInt::ONE << 256) + 1);
    check_solution(&rows, &[1, -2, 3, -4, 5].map(integer));
    // An out-of-range component forces the full Bareiss path as well.
    check_solution(&rows, &[32_768, -2, 3, -4, 5].map(integer));

    // Expanding along the first row leaves a lower triangular minor.
    let expected = &rows[1][0] * integer(11 * -3 * 5 * 7);
    assert_eq!(RationalMatrix::try_from_rows(rows).unwrap().det(), expected);
}

#[test]
fn wide_solve_preserves_exact_rank_and_rejects_modular_aliases() {
    let prime = (1_i64 << 31) - 1;
    let wide = BigInt::ONE << 257_u32;
    let int = BigRational::from_integer;
    let first = [int(&wide * prime), BigRational::ONE];
    // Both rows lose their first pivot modulo the prime. Over the
    // rationals, the second entry still distinguishes the two rows.
    check_solution(
        &[first.clone(), [first[0].clone(), int(2.into())]],
        &[BigRational::new(1.into(), 3.into()), int((-7).into())],
    );
    let singular = RationalMatrix::try_from_rows([first.clone(), first]).unwrap();
    assert_eq!(
        singular.solve(&RationalVector::zero()),
        Err(LaError::singular_exact(1))
    );

    // The modular candidate (1, 0) solves the first row exactly but
    // differs from the true solution by a multiple of the modulus.
    let rows = [
        [int(wide.clone()), BigRational::ONE],
        [BigRational::ONE, int(wide.clone())],
    ];
    let expected = [int((prime + 1).into()), int(-wide * prime)];
    check_solution(&rows, &expected);
    // D=2 uses direct determinants. Embed the same equations in D=3
    // so modular verification must reject the alias and fall back.
    let [[a00, a01], [a10, a11]] = rows;
    let [x, y] = expected;
    check_solution(
        &[
            [a00, a01, BigRational::ZERO],
            [a10, a11, BigRational::ZERO],
            [BigRational::ZERO, BigRational::ZERO, BigRational::ONE],
        ],
        &[x, y, BigRational::ZERO],
    );
}

#[test]
fn rank_deficiency_with_nonzero_rows_preserves_pivot_metadata() {
    for (entries, pivot) in [
        ([[1, 2, 3], [0, 0, 4], [0, 0, 5]], 1),
        ([[1, 0, 0], [2, 0, 0], [3, 4, 5]], 2),
        ([[1, 2, 3], [2, 4, 6], [4, 5, 6]], 2),
    ] {
        let mut rows = entries.map(|row| row.map(|value| BigRational::from_integer(value.into())));
        for _ in 0..3 {
            let matrix = RationalMatrix::try_from_rows(rows.clone()).unwrap();
            assert_eq!(
                matrix.solve(&RationalVector::zero()),
                Err(LaError::singular_exact(pivot))
            );
            rows.rotate_left(1);
        }
    }
}
