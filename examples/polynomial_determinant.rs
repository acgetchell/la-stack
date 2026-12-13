#![forbid(unsafe_code)]

//! Compute a sparse [`polynomial_determinant`] under an explicit work budget.
//!
//! Compare exact cancellation with a failed evaluation that exhausted its budget.
//!
//! Run `cargo run --locked --features exact --example polynomial_determinant`.

use la_stack::prelude::*;

#[derive(Debug, PartialEq)]
enum ExampleError {
    LinearAlgebra(LaError),
    UnexpectedDeterminant(SparsePolynomial),
}

impl From<LaError> for ExampleError {
    fn from(error: LaError) -> Self {
        Self::LinearAlgebra(error)
    }
}

fn main() -> Result<(), ExampleError> {
    let one = SparsePolynomial::try_from_terms([(0, BigRational::from_integer(1.into()))])?;
    let perturbed = SparsePolynomial::try_from_terms([
        (0, BigRational::from_integer(1.into())),
        (3, BigRational::new(1.into(), 2.into())),
    ])?;
    let matrix = [[one.clone(), one.clone()], [one, perturbed]];
    let budget = PolynomialDeterminantBudget {
        max_subset_transitions: 4,
        max_term_products: 5,
    };
    let determinant = polynomial_determinant(&matrix, budget)?;
    assert_eq!(
        determinant.leading_term(),
        Some((3, &BigRational::new(1.into(), 2.into())))
    );
    println!("Exact determinant terms: {:?}", determinant.terms());

    let exhausted = polynomial_determinant(
        &matrix,
        PolynomialDeterminantBudget {
            max_term_products: 4,
            ..budget
        },
    );
    match exhausted {
        Err(LaError::PolynomialBudgetExceeded {
            work: PolynomialWork::TermProducts,
            limit: 4,
            completed: 4,
            requested: 1,
            ..
        }) => {}
        Err(error) => return Err(error.into()),
        Ok(value) => return Err(ExampleError::UnexpectedDeterminant(value)),
    }
    Ok(())
}
