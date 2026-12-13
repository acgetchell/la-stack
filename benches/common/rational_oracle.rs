#![forbid(unsafe_code)]

//! Independent rational references for property tests and benchmark validation.

use core::array::from_fn;
use core::cmp::Ordering;

use la_stack::{BigInt, BigRational, DeterminantSign};

#[path = "gaussian.rs"]
mod gaussian;
pub(crate) use gaussian::rational_determinant_gaussian;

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

pub(crate) fn determinant_sign(value: &BigRational) -> DeterminantSign {
    let zero = BigRational::from_integer(BigInt::from(0));
    match value.cmp(&zero) {
        Ordering::Less => DeterminantSign::Negative,
        Ordering::Equal => DeterminantSign::Zero,
        Ordering::Greater => DeterminantSign::Positive,
    }
}
