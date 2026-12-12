#![forbid(unsafe_code)]

//! Shared baseline matrix and vector inputs for exact arithmetic and cross-library comparisons.

/// Return a deterministic, strictly diagonally dominant matrix entry.
#[inline]
#[expect(
    clippy::cast_precision_loss,
    reason = "benchmark dimensions and indices are small enough to be represented exactly as f64"
)]
#[must_use]
pub(crate) const fn matrix_entry<const D: usize>(r: usize, c: usize) -> f64 {
    if r == c {
        (r as f64).mul_add(1.0e-3, (D as f64) + 1.0)
    } else {
        0.1 / ((r + c + 1) as f64)
    }
}

/// Build the deterministic baseline matrix rows for dimension `D`.
#[inline]
#[must_use]
pub(crate) const fn make_matrix_rows<const D: usize>() -> [[f64; D]; D] {
    let mut rows = [[0.0; D]; D];
    let mut r = 0;
    while r < D {
        let mut c = 0;
        while c < D {
            rows[r][c] = matrix_entry::<D>(r, c);
            c += 1;
        }
        r += 1;
    }
    rows
}

/// Return a deterministic benchmark vector entry.
#[inline]
#[expect(
    clippy::cast_precision_loss,
    reason = "benchmark vector indices are small enough to be represented exactly as f64"
)]
#[must_use]
pub(crate) const fn vector_entry(i: usize, offset: f64) -> f64 {
    (i as f64) + 1.0 + offset
}

/// Build the shared vector input used by all crates for a dimension.
#[inline]
#[must_use]
pub(crate) fn make_vector_array<const D: usize>(offset: f64) -> [f64; D] {
    core::array::from_fn(|i| vector_entry(i, offset))
}
