#![forbid(unsafe_code)]

//! Structure-sensitive exact solve fixtures checked against the captured Delaunay control.

use std::array::from_fn;

use la_stack::{BigInt, BigRational, LaError, RationalMatrix, RationalVector};

use crate::bench_utils::OrAbort;

#[path = "rational_solve.rs"]
mod rational_solve;
use rational_solve::legacy_solve;

/// Matrix structures covered by the solve benchmark.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Structure {
    /// Non-zero diagonal only.
    Diagonal,
    /// Dense upper triangle.
    Upper,
    /// Dense lower triangle.
    Lower,
    /// Upper triangle with rows rotated left once (issue #246).
    PermutedUpper,
    /// Lower triangle with rows rotated left once.
    PermutedLower,
    /// Strictly diagonally dominant tridiagonal matrix.
    Sparse,
    /// Row-permuted Hilbert matrix, or a row permutation of a strictly
    /// diagonally dominant dense dyadic control.
    Dense,
}

impl Structure {
    /// Stable registration order.
    pub(crate) const ALL: [Self; 7] = [
        Self::Diagonal,
        Self::Upper,
        Self::Lower,
        Self::PermutedUpper,
        Self::PermutedLower,
        Self::Sparse,
        Self::Dense,
    ];

    /// Stable benchmark name.
    #[must_use]
    pub(crate) const fn name(self) -> &'static str {
        match self {
            Self::Diagonal => "diagonal",
            Self::Upper => "upper",
            Self::Lower => "lower",
            Self::PermutedUpper => "permuted_upper",
            Self::PermutedLower => "permuted_lower",
            Self::Sparse => "sparse",
            Self::Dense => "dense",
        }
    }
}

/// Inputs validated against a manufactured solution and independent elimination.
#[must_use]
pub(crate) struct ValidatedSolveInput<const D: usize> {
    matrix: RationalMatrix<D>,
    rhs: RationalVector<D>,
    rows: Vec<Vec<BigRational>>,
    values: Vec<BigRational>,
}

impl<const D: usize> ValidatedSolveInput<D> {
    /// Borrow the accepted matrix.
    #[must_use]
    pub(crate) const fn matrix(&self) -> &RationalMatrix<D> {
        &self.matrix
    }

    /// Borrow the accepted right-hand side.
    #[must_use]
    pub(crate) const fn rhs(&self) -> &RationalVector<D> {
        &self.rhs
    }

    /// Run the captured consuming solver, including its required input copies.
    #[must_use]
    pub(crate) fn legacy(&self) -> Option<Vec<BigRational>> {
        legacy_solve(self.rows.clone(), self.values.clone())
    }

    /// Construct fixed-size inputs using the downstream setter-based adapter.
    ///
    /// # Errors
    /// Propagates public rational construction errors.
    pub(crate) fn construct(&self) -> Result<(RationalMatrix<D>, RationalVector<D>), LaError> {
        let mut matrix = RationalMatrix::zero();
        let rhs = self.populate(&mut matrix)?;
        Ok((matrix, rhs))
    }

    /// Fill the fixed-size or runtime-dispatched matrix and build its matching RHS.
    fn populate<const N: usize>(
        &self,
        matrix: &mut RationalMatrix<N>,
    ) -> Result<RationalVector<N>, LaError> {
        for (row, entries) in self.rows.iter().enumerate() {
            for (col, value) in entries.iter().enumerate() {
                matrix.set(row, col, value.clone())?;
            }
        }
        RationalVector::try_from_fn(|index| self.values[index].clone())
    }

    /// Full downstream runtime-dispatch adapter, including output collection.
    ///
    /// # Errors
    /// Propagates construction, dimension, and exact singularity errors.
    pub(crate) fn adapter(&self) -> Result<Vec<BigRational>, LaError> {
        la_stack::try_with_rational_matrix!(self.values.len(), |mut matrix| -> Result<_, LaError> {
            let rhs = self.populate(&mut matrix)?;
            Ok(matrix.solve(&rhs)?.into_array().into_iter().collect())
        })
    }
}

/// Generate exact coefficients, with no intermediate binary64 reconstruction.
///
/// # Panics
/// Panics if any independent fixture check or public construction fails.
pub(crate) fn solve_input<const D: usize>(
    structure: Structure,
    dyadic: bool,
) -> ValidatedSolveInput<D> {
    let mut rows = from_fn(|row| {
        from_fn(|col| {
            let present = match structure {
                Structure::Diagonal => row == col,
                Structure::Upper | Structure::PermutedUpper => col >= row,
                Structure::Lower | Structure::PermutedLower => col <= row,
                Structure::Sparse => row.abs_diff(col) <= 1,
                Structure::Dense => true,
            };
            if !present {
                return BigRational::ZERO;
            }
            if matches!(structure, Structure::Dense) && !dyadic {
                return BigRational::new(BigInt::from(1), BigInt::from(row + col + 1));
            }
            let numerator =
                if row == col && matches!(structure, Structure::Sparse | Structure::Dense) {
                    4 * D * D + 1
                } else {
                    row + col + 1
                };
            let denominator = if dyadic {
                1_usize << (row % 4 + 1)
            } else {
                3 + 2 * row
            };
            BigRational::new(BigInt::from(numerator), BigInt::from(denominator))
        })
    });
    if D > 0
        && matches!(
            structure,
            Structure::PermutedUpper | Structure::PermutedLower | Structure::Dense
        )
    {
        rows.rotate_left(1);
    }
    let expected: [BigRational; D] = from_fn(|col| {
        BigRational::new(
            BigInt::from(col + 1),
            BigInt::from(if dyadic { 8 } else { 11 }),
        )
    });
    let rhs = from_fn(|row| rows[row].iter().zip(&expected).map(|(a, x)| a * x).sum());
    let rhs = RationalVector::try_new(rhs).or_abort("solve fixture RHS");
    let input = ValidatedSolveInput {
        matrix: RationalMatrix::try_from_rows(rows.clone()).or_abort("solve fixture matrix"),
        rows: rows.into_iter().map(Vec::from).collect(),
        values: rhs.as_array().to_vec(),
        rhs,
    };
    assert_eq!(
        input.legacy().or_abort("legacy fixture solve"),
        expected,
        "legacy solve for {}, dyadic={dyadic}, D={D}",
        structure.name()
    );
    assert_eq!(
        input
            .matrix()
            .solve(input.rhs())
            .or_abort("prepared fixture solve")
            .as_array(),
        &expected
    );
    assert_eq!(input.adapter().or_abort("adapter fixture solve"), expected);
    let (matrix, rhs) = input.construct().or_abort("construction fixture check");
    assert_eq!(matrix, input.matrix);
    assert_eq!(rhs, input.rhs);
    input
}
