#![forbid(unsafe_code)]

//! Deterministic systems with manufactured exact solutions, shared by the
//! timing harness and independent rational fixture tests. D is in 1..=6.

use std::array::from_fn;

use la_stack::{ArithmeticOperation, Interval, IntervalMatrix, LaError};

use super::bench_utils::OrAbort;

pub(crate) const CASES: usize = 32;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Outcome {
    Enclosed,
    Inconclusive,
    RangeExhausted,
}

/// A system checked against its expected solve outcome before timing.
pub(crate) struct ValidatedInput<const D: usize> {
    matrix: IntervalMatrix<D>,
    rhs: [Interval; D],
    outcome: Outcome,
}

impl<const D: usize> ValidatedInput<D> {
    pub(crate) const fn matrix(&self) -> &IntervalMatrix<D> {
        &self.matrix
    }

    pub(crate) const fn rhs(&self) -> &[Interval; D] {
        &self.rhs
    }

    pub(crate) const fn outcome(&self) -> Outcome {
        self.outcome
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Family {
    Dense,
    UncertainDense,
    NearSingular,
    Singular,
    RangeExhausted,
}

impl Family {
    pub(crate) const ALL: [Self; 5] = [
        Self::Dense,
        Self::UncertainDense,
        Self::NearSingular,
        Self::Singular,
        Self::RangeExhausted,
    ];

    pub(crate) const fn name(self) -> &'static str {
        match self {
            Self::Dense => "dense",
            Self::UncertainDense => "uncertain_dense",
            Self::NearSingular => "near_singular",
            Self::Singular => "singular",
            Self::RangeExhausted => "range_exhausted",
        }
    }
}

fn point(value: f64) -> Interval {
    Interval::point(value).or_abort("finite benchmark coefficient")
}

pub(crate) fn validated_input<const D: usize>(family: Family, index: usize) -> ValidatedInput<D> {
    assert!(
        (1..=6).contains(&D) && index < CASES,
        "{} requires dimension 1..=6 and a corpus index below {CASES}",
        family.name(),
    );
    let known_solution: [f64; D] = from_fn(|i| if i.is_multiple_of(2) { 1.0 } else { -1.0 });
    let mut centers = [[0.0; D]; D];
    let mut radii = [[0.0; D]; D];
    let expected = match family {
        Family::Dense | Family::UncertainDense => {
            for (i, row) in centers.iter_mut().enumerate() {
                for (j, value) in row.iter_mut().enumerate() {
                    *value = if (i + 1) % D == j {
                        f64::from(u32::try_from(8 * D).or_abort("small dimension"))
                            + f64::from(u32::try_from(index).or_abort("corpus index")) / 32.0
                    } else {
                        f64::from(
                            i32::try_from((i * D + j + index) % 9).or_abort("bounded coefficient")
                                - 4,
                        ) / 8.0
                    };
                    if family == Family::UncertainDense {
                        radii[i][j] = 2.0_f64.powi(-30);
                    }
                }
            }
            Outcome::Enclosed
        }
        Family::NearSingular => {
            for (i, row) in centers.iter_mut().enumerate() {
                row[i] = 1.0;
            }
            let delta = 2.0_f64.powi(-20 - i32::try_from(index).or_abort("corpus exponent"));
            let radius = 2.0_f64.powi(-48);
            if D == 1 {
                centers[0][0] = delta;
            } else {
                centers[D - 2][D - 1] = 1.0;
                centers[D - 1][D - 2] = 1.0;
                centers[D - 1][D - 1] = 1.0 + delta;
            }
            radii[D - 1][D - 1] = radius;
            if delta > radius {
                Outcome::Enclosed
            } else {
                Outcome::Inconclusive
            }
        }
        Family::Singular | Family::RangeExhausted => {
            for (i, row) in centers.iter_mut().enumerate().take(D - 1) {
                row[i] = 1.0;
            }
            if family == Family::Singular {
                Outcome::Inconclusive
            } else {
                centers[D - 1][D - 1] = f64::from_bits(1);
                Outcome::RangeExhausted
            }
        }
    };
    // These small dyadic sums are exact in binary64; the range fixture replaces
    // its last RHS and deliberately has no finite enclosure.
    let mut rhs =
        centers.map(|row| point(row.iter().zip(known_solution).map(|(a, x)| a * x).sum()));
    if expected == Outcome::RangeExhausted {
        rhs[D - 1] = point(f64::MAX);
    }
    let rows = from_fn(|i| {
        from_fn(|j| {
            Interval::try_new(centers[i][j] - radii[i][j], centers[i][j] + radii[i][j])
                .or_abort("finite coefficient bounds")
        })
    });
    let input = ValidatedInput {
        matrix: IntervalMatrix::from_rows(rows),
        rhs,
        outcome: expected,
    };
    match (expected, input.matrix().solve(input.rhs())) {
        (Outcome::Enclosed, Ok(bounds)) => {
            for (bound, value) in bounds.into_iter().zip(known_solution) {
                assert!(bound.contains(value));
            }
        }
        (Outcome::Inconclusive, Err(LaError::IntervalSolveInconclusive { pivot_col, .. })) => {
            assert_eq!(pivot_col, D - 1);
        }
        (
            Outcome::RangeExhausted,
            Err(LaError::IntervalRangeExhausted {
                operation: ArithmeticOperation::IntervalSolve,
                ..
            }),
        ) => {}
        (expected, actual) => panic!("expected {expected:?}, got {actual:?}"),
    }
    input
}
