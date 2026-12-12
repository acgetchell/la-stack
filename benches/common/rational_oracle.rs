#![forbid(unsafe_code)]

//! Independent rational references for property tests and benchmark validation.

use core::array::from_fn;
use core::cmp::Ordering;

use la_stack::{BigInt, BigRational, DeterminantSign};

/// Multiply exact rational rows by a column vector.
pub(crate) fn rational_matvec<const D: usize>(
    rows: &[[BigRational; D]; D],
    vector: &[BigRational; D],
) -> [BigRational; D] {
    from_fn(|row| {
        rows[row]
            .iter()
            .zip(vector.iter())
            .map(|(coefficient, component)| coefficient * component)
            .sum()
    })
}

/// Straightforward cubic rational Gaussian determinant reference.
#[must_use]
pub(crate) fn rational_determinant_gaussian<const D: usize>(
    mut rows: [[BigRational; D]; D],
) -> BigRational {
    let zero = BigRational::from_integer(BigInt::from(0));
    let mut determinant = BigRational::from_integer(BigInt::from(1));
    let mut odd_swaps = false;

    for pivot_col in 0..D {
        let Some(pivot_row) = (pivot_col..D).find(|&row| rows[row][pivot_col] != zero) else {
            return zero;
        };
        if pivot_row != pivot_col {
            rows.swap(pivot_col, pivot_row);
            odd_swaps = !odd_swaps;
        }

        let (pivot_rows, rows_below) = rows.split_at_mut(pivot_col + 1);
        let pivot_entries = &pivot_rows[pivot_col];
        let pivot = &pivot_entries[pivot_col];
        determinant *= pivot;
        for row_entries in rows_below {
            let factor = &row_entries[pivot_col] / pivot;
            for (entry, pivot_entry) in row_entries
                .iter_mut()
                .zip(pivot_entries.iter())
                .skip(pivot_col + 1)
            {
                *entry -= &factor * pivot_entry;
            }
            row_entries[pivot_col] = zero.clone();
        }
    }

    if odd_swaps { -determinant } else { determinant }
}

pub(crate) fn determinant_sign(value: &BigRational) -> DeterminantSign {
    let zero = BigRational::from_integer(BigInt::from(0));
    match value.cmp(&zero) {
        Ordering::Less => DeterminantSign::Negative,
        Ordering::Equal => DeterminantSign::Zero,
        Ordering::Greater => DeterminantSign::Positive,
    }
}
