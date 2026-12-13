#![forbid(unsafe_code)]

//! Independent elimination for exact solve checks and algorithm diagnostics.

use core::array::from_fn;

use la_stack::{BigInt, BigRational};

/// Straightforward cubic rational Gaussian solve reference.
#[must_use]
pub(crate) fn rational_solve_gaussian<const D: usize>(
    mut rows: [[BigRational; D]; D],
    mut rhs: [BigRational; D],
) -> Option<[BigRational; D]> {
    let zero = BigRational::from_integer(BigInt::from(0));
    for pivot_col in 0..D {
        let pivot_row = (pivot_col..D).find(|&row| rows[row][pivot_col] != zero)?;
        if pivot_row != pivot_col {
            rows.swap(pivot_col, pivot_row);
            rhs.swap(pivot_col, pivot_row);
        }

        let (pivot_rows, rows_below) = rows.split_at_mut(pivot_col + 1);
        let pivot_entries = &pivot_rows[pivot_col];
        let pivot = &pivot_entries[pivot_col];
        let (pivot_rhs_entries, rhs_below) = rhs.split_at_mut(pivot_col + 1);
        let pivot_rhs = &pivot_rhs_entries[pivot_col];
        for (row_entries, rhs_entry) in rows_below.iter_mut().zip(rhs_below) {
            let factor = &row_entries[pivot_col] / pivot;
            for (entry, pivot_entry) in row_entries
                .iter_mut()
                .zip(pivot_entries.iter())
                .skip(pivot_col + 1)
            {
                *entry -= &factor * pivot_entry;
            }
            let rhs_update = &factor * pivot_rhs;
            *rhs_entry -= rhs_update;
            row_entries[pivot_col] = zero.clone();
        }
    }

    let mut solution = from_fn(|_| zero.clone());
    for row in (0..D).rev() {
        let mut value = rhs[row].clone();
        for (coefficient, component) in rows[row].iter().zip(solution.iter()).skip(row + 1) {
            value -= coefficient * component;
        }
        solution[row] = value / &rows[row][row];
    }
    Some(solution)
}
