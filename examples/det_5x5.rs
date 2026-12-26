#![forbid(unsafe_code)]

//! Certify a 5×5 determinant sign at compile time and compare with pivoted LU.
//!
//! Run `cargo run --locked --example det_5x5`.

use approx::assert_abs_diff_eq;

use la_stack::prelude::*;

// J - I has eigenvalues 4, -1, -1, -1, -1, so its determinant is 4.
const MATRIX: Result<Matrix<5>, LaError> = Matrix::try_from_rows([
    [0.0, 1.0, 1.0, 1.0, 1.0],
    [1.0, 0.0, 1.0, 1.0, 1.0],
    [1.0, 1.0, 0.0, 1.0, 1.0],
    [1.0, 1.0, 1.0, 0.0, 1.0],
    [1.0, 1.0, 1.0, 1.0, 0.0],
]);

const ESTIMATE: Result<Option<DeterminantWithErrorBound>, LaError> = match MATRIX {
    Ok(matrix) => matrix.det_direct_with_errbound(),
    Err(error) => Err(error),
};
const SIGN: Result<Option<DeterminantSign>, LaError> = match ESTIMATE {
    Ok(Some(pair)) => Ok(pair.certified_nonzero_sign()),
    Ok(None) => Ok(None),
    Err(error) => Err(error),
};

fn main() -> Result<(), LaError> {
    let a = MATRIX?;
    assert_eq!(SIGN?, Some(DeterminantSign::Positive));
    assert_eq!(
        ESTIMATE?.map(DeterminantWithErrorBound::determinant),
        Some(4.0)
    );
    #[cfg(feature = "exact")]
    assert_eq!(a.det_sign_exact(), DeterminantSign::Positive);

    let det = a.lu(DEFAULT_SINGULAR_TOL)?.det()?;
    assert_abs_diff_eq!(det, 4.0, epsilon = 1.0e-12);

    println!("det = {det}, compile-time sign = {:?}", SIGN?);
    Ok(())
}
