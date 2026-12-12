#![forbid(unsafe_code)]

//! Solve a symmetric positive-definite 3×3 system with [`Matrix::ldlt`].
//!
//! Reuse the same factors for [`Ldlt::solve`] and [`Ldlt::det`]. The matrix
//! must be exactly symmetric and each computed pivot must exceed the tolerance.
//!
//! Run `cargo run --locked --example ldlt_solve_3x3`.

use approx::assert_abs_diff_eq;

use la_stack::prelude::*;

fn main() -> Result<(), LaError> {
    // Symmetric positive definite 3×3 matrix (classic SPD tridiagonal).
    let a = Matrix::<3>::try_from_rows([[4.0, -1.0, 0.0], [-1.0, 4.0, -1.0], [0.0, -1.0, 4.0]])?;

    // Choose x = [1, 2, 3].  Then b = A x = [2, 4, 10].
    let b = Vector::<3>::try_new([2.0, 4.0, 10.0])?;

    let ldlt = a.ldlt(DEFAULT_SINGULAR_TOL)?;
    let x = ldlt.solve(b)?.into_array();
    let det = ldlt.det()?;
    for (actual, expected) in x.into_iter().zip([1.0, 2.0, 3.0]) {
        assert_abs_diff_eq!(actual, expected, epsilon = 1.0e-12);
    }
    // Tridiagonal determinant recurrence: d3 = 4*(4*4 - 1) - 4.
    assert_abs_diff_eq!(det, 56.0, epsilon = 1.0e-12);

    println!("A (3×3 SPD tridiagonal):");
    for row in a.as_rows() {
        print!("  [");
        for (col, value) in row.iter().enumerate() {
            if col > 0 {
                print!(", ");
            }
            print!("{value:5.1}");
        }
        println!("]");
    }
    println!(
        "b = [{}, {}, {}]",
        b.as_array()[0],
        b.as_array()[1],
        b.as_array()[2]
    );
    println!();
    println!("x   = [{:.6}, {:.6}, {:.6}]", x[0], x[1], x[2]);
    println!("det = {det}");

    Ok(())
}
