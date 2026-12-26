#![forbid(unsafe_code)]

//! Independent test oracles and shared fixtures for exact arithmetic.

use crate::{LaError, Matrix, UnrepresentableReason};
use num_rational::BigRational;
use num_traits::FromPrimitive;
use std::array::from_fn;

/// Lift binary64 inputs independently of production decomposition and scaling.
///
/// Expected solutions and residuals must not inherit a decomposition bug
/// from the implementation they check.
///
/// # Panics
/// Panics if `x` is NaN or infinite.
pub(super) fn f64_to_big_rational(x: f64) -> BigRational {
    BigRational::from_f64(x).expect("test oracle requires finite f64 input")
}

pub(super) fn assert_unrepresentable<T>(
    result: &Result<T, LaError>,
    expected_index: Option<usize>,
    expected_reason: UnrepresentableReason,
) {
    let Err(error) = result else {
        panic!("expected an exact-to-f64 conversion error");
    };
    assert!(matches!(
        *error,
        LaError::Unrepresentable { index, reason, .. }
            if index == expected_index && reason == expected_reason
    ));
}

pub(super) fn hilbert<const D: usize>() -> Matrix<D> {
    let rows = from_fn(|r| from_fn(|c| 1.0 / f64::from(u32::try_from(r + c + 1).unwrap())));
    Matrix::<D>::try_from_rows(rows).unwrap()
}
