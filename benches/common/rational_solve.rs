#![forbid(unsafe_code)]

//! Captured Delaunay solve shared by structured benchmarks and exact regressions.

use num_traits::Zero;

use la_stack::BigRational;

/// Captured Delaunay Gaussian solver with zero-coefficient skips.
///
/// From commit 2b7017bb3981babed2aab64826282bb06ac0e312,
/// `src/geometry/matrix.rs`, lines 215–256. Arithmetic, cloning, and zero skips
/// are retained; only the function name and visibility differ.
#[must_use]
pub(crate) fn legacy_solve(
    mut matrix: Vec<Vec<BigRational>>,
    mut rhs: Vec<BigRational>,
) -> Option<Vec<BigRational>> {
    let dimension = rhs.len();
    if matrix.len() != dimension || matrix.iter().any(|row| row.len() != dimension) {
        return None;
    }
    for pivot_col in 0..dimension {
        let pivot_row = (pivot_col..dimension).find(|&row| !matrix[row][pivot_col].is_zero())?;
        if pivot_row != pivot_col {
            matrix.swap(pivot_col, pivot_row);
            rhs.swap(pivot_col, pivot_row);
        }
        let pivot = matrix[pivot_col][pivot_col].clone();
        for row in pivot_col + 1..dimension {
            if matrix[row][pivot_col].is_zero() {
                continue;
            }
            let factor = matrix[row][pivot_col].clone() / pivot.clone();
            matrix[row][pivot_col] = BigRational::from_integer(0.into());
            for column in pivot_col + 1..dimension {
                matrix[row][column] = matrix[row][column].clone()
                    - factor.clone() * matrix[pivot_col][column].clone();
            }
            rhs[row] = rhs[row].clone() - factor * rhs[pivot_col].clone();
        }
    }
    let zero = BigRational::from_integer(0.into());
    let mut solution = vec![zero; dimension];
    for row in (0..dimension).rev() {
        let mut value = rhs[row].clone();
        for column in row + 1..dimension {
            value -= matrix[row][column].clone() * solution[column].clone();
        }
        solution[row] = value / matrix[row][row].clone();
    }
    Some(solution)
}
