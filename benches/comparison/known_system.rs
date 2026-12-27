#![forbid(unsafe_code)]

//! Shared source for the runtime and compiler diagnostics. Each leading
//! block of the README matrix has the exact solution x[i] = i + 1.

use la_stack::{Matrix, Vector};

pub(crate) struct System<const D: usize> {
    pub(crate) matrix: Matrix<D>,
    pub(crate) rhs: Vector<D>,
    pub(crate) literal: [f64; D],
}

impl<const D: usize> System<D> {
    pub(crate) const INPUT: Self = {
        let rows = [
            [0.0, 2.0, -1.0, 1.0, 3.0],
            [4.0, -1.0, 2.0, 0.0, 1.0],
            [1.0, 3.0, 5.0, -2.0, 0.0],
            [2.0, 0.0, -1.0, 4.0, 1.0],
            [-1.0, 2.0, 0.0, 1.0, 6.0],
        ];
        let expected = [1.0, 2.0, 3.0, 4.0, 5.0];
        let mut block = [[0.0_f64; D]; D];
        let mut b = [0.0; D];
        let mut literal = [0.0; D];
        let mut i = 0;
        while i < D {
            literal[i] = expected[i];
            let mut j = 0;
            while j < D {
                block[i][j] = rows[i][j];
                // All products and partial sums are small exact integers.
                b[i] = block[i][j].mul_add(expected[j], b[i]);
                j += 1;
            }
            i += 1;
        }
        let Ok(matrix) = Matrix::try_from_rows(block) else {
            panic!("invalid benchmark matrix")
        };
        let Ok(rhs) = Vector::try_new(b) else {
            panic!("invalid benchmark right-hand side")
        };
        Self {
            matrix,
            rhs,
            literal,
        }
    };

    // Omit the associated constant entirely in the standalone literal build.
    #[cfg(feature = "bench")]
    pub(crate) const SOLUTION: [f64; D] = {
        let Self { matrix, rhs, .. } = Self::INPUT;
        let Ok(Some(x)) = matrix.solve_direct(rhs) else {
            panic!("const solve failed")
        };
        x.into_array()
    };
}
