#![forbid(unsafe_code)]

//! Evaluate a 4×4 determinant at compile time with [`Matrix::det_direct`].
//!
//! The `DET` constant preserves both construction and arithmetic errors.
//! The program checks the result against an integer cofactor expansion.
//!
//! Run `cargo run --locked --example const_det_4x4`.

use la_stack::prelude::*;

/// An example 4×4 matrix with small integer entries.
const MAT: Result<Matrix<4>, LaError> = Matrix::<4>::try_from_rows([
    [1.0, 2.0, 3.0, 4.0],
    [5.0, 6.0, 7.0, 8.0],
    [2.0, 6.0, 1.0, 5.0],
    [3.0, 8.0, 2.0, 9.0],
]);

/// Determinant computed at compile time.
const DET: Result<Option<f64>, LaError> = match MAT {
    Ok(matrix) => matrix.det_direct(),
    Err(err) => Err(err),
};

#[derive(Debug, PartialEq)]
enum ExampleError {
    LinearAlgebra(LaError),
    MissingDirectDeterminant,
    DeterminantMismatch { expected: f64, actual: f64 },
}

impl From<LaError> for ExampleError {
    fn from(error: LaError) -> Self {
        Self::LinearAlgebra(error)
    }
}

fn checked_determinant(result: Result<Option<f64>, LaError>) -> Result<f64, ExampleError> {
    // Integer cofactor expansion gives 72. All intermediates are exactly representable.
    const EXPECTED: f64 = 72.0;
    let actual = result?.ok_or(ExampleError::MissingDirectDeterminant)?;
    if actual.to_bits() != EXPECTED.to_bits() {
        return Err(ExampleError::DeterminantMismatch {
            expected: EXPECTED,
            actual,
        });
    }
    Ok(actual)
}

fn main() -> Result<(), ExampleError> {
    let mat = MAT?;
    let det = checked_determinant(DET)?;

    println!("4×4 matrix:");
    for row in mat.as_rows() {
        print!("  [");
        for (col, value) in row.iter().enumerate() {
            if col > 0 {
                print!(", ");
            }
            print!("{value:5.1}");
        }
        println!("]");
    }
    println!();
    println!("det (computed at compile time) = {det}");

    Ok(())
}

#[test]
fn determinant_failures_remain_distinct() {
    let overflow = LaError::non_finite_computation_scalar(ArithmeticOperation::Determinant);
    assert_eq!(
        checked_determinant(Err(overflow)),
        Err(ExampleError::LinearAlgebra(overflow))
    );
    assert_eq!(
        checked_determinant(Ok(None)),
        Err(ExampleError::MissingDirectDeterminant)
    );
    let actual = 72.0_f64.next_up();
    assert_eq!(
        checked_determinant(Ok(Some(actual))),
        Err(ExampleError::DeterminantMismatch {
            expected: 72.0,
            actual,
        })
    );
}
