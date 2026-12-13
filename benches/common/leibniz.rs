#![forbid(unsafe_code)]

//! Independent binary64 conversion checks and a Leibniz determinant oracle through D=5.

use core::array::from_fn;

use la_stack::{BigRational, FromPrimitive, LaError, ToPrimitive, UnrepresentableReason};

/// Convert one finite binary64 value to its exact rational value independently.
pub(crate) fn rational_from_f64(value: f64) -> BigRational {
    let Some(exact) = BigRational::from_f64(value) else {
        panic!("finite binary64 fixture {value:?} must convert exactly");
    };
    exact
}

/// A strict conversion succeeds only when the finite binary64 value round-trips exactly.
pub(crate) fn expected_strict_bits(
    exact: &BigRational,
    index: Option<usize>,
) -> Result<u64, LaError> {
    let Some(rounded) = exact.to_f64().filter(|value| value.is_finite()) else {
        return Err(LaError::unrepresentable(
            index,
            UnrepresentableReason::NotFinite,
        ));
    };
    if rational_from_f64(rounded) != *exact {
        return Err(LaError::unrepresentable(
            index,
            UnrepresentableReason::RequiresRounding,
        ));
    }
    Ok(rounded.to_bits())
}

/// Return whether one permutation has even parity.
fn permutation_is_even(perm: &[usize]) -> bool {
    let mut inversions = 0usize;
    for i in 0..perm.len() {
        for j in (i + 1)..perm.len() {
            if perm[i] > perm[j] {
                inversions += 1;
            }
        }
    }
    inversions.is_multiple_of(2)
}

/// Advance a slice to its next lexicographic permutation.
fn next_permutation(values: &mut [usize]) -> bool {
    if values.len() < 2 {
        return false;
    }

    let mut pivot = values.len() - 2;
    loop {
        if values[pivot] < values[pivot + 1] {
            break;
        }
        if pivot == 0 {
            return false;
        }
        pivot -= 1;
    }

    let mut successor = values.len() - 1;
    while values[successor] <= values[pivot] {
        successor -= 1;
    }
    values.swap(pivot, successor);
    values[(pivot + 1)..].reverse();
    true
}

/// Compute a determinant with the independent factorial-time Leibniz formula.
pub(crate) fn determinant_leibniz<const D: usize>(rows: &[[f64; D]; D]) -> BigRational {
    let exact = rows.map(|row| row.map(rational_from_f64));
    let mut determinant = BigRational::ZERO;
    let mut permutation: [usize; D] = from_fn(|index| index);

    loop {
        let mut term = BigRational::ONE;
        for (row, &col) in permutation.iter().enumerate() {
            term *= &exact[row][col];
        }
        if permutation_is_even(&permutation) {
            determinant += term;
        } else {
            determinant -= term;
        }
        if !next_permutation(&mut permutation) {
            break;
        }
    }

    determinant
}
