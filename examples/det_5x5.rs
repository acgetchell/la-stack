#![forbid(unsafe_code)]

//! Compute a 5×5 determinant with [`Matrix::lu`] and [`Lu::det`].
//!
//! Run `cargo run --locked --example det_5x5`.

use approx::assert_abs_diff_eq;

use la_stack::prelude::*;

fn main() -> Result<(), LaError> {
    // 5×5 matrix with zeros on diagonal and ones elsewhere (J - I).
    // det(J - I) = (D - 1) * (-1)^(D-1) = 4 for D=5.
    let a = Matrix::<5>::try_from_rows([
        [0.0, 1.0, 1.0, 1.0, 1.0],
        [1.0, 0.0, 1.0, 1.0, 1.0],
        [1.0, 1.0, 0.0, 1.0, 1.0],
        [1.0, 1.0, 1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0, 1.0, 0.0],
    ])?;

    let det = a.lu(DEFAULT_SINGULAR_TOL)?.det()?;
    assert_abs_diff_eq!(det, 4.0, epsilon = 1.0e-12);

    println!("det = {det}");
    Ok(())
}
