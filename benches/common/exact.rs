#![forbid(unsafe_code)]

//! Shared helpers for exact-arithmetic benchmark input generation and tests.

use core::array::from_fn;
use std::fmt::{self, Display};
use std::num::NonZeroU64;

use la_stack::{
    BigInt, BigRational, ExactF64Conversion, FromPrimitive, LaError, Matrix, Signed, ToPrimitive,
    UnrepresentableReason, Vector,
};

use crate::bench_utils::OrAbort;
use crate::rational_oracle::determinant_sign;

#[path = "baseline_matrix.rs"]
mod baseline_matrix;
use baseline_matrix::{make_matrix_rows, make_vector_array};
#[path = "leibniz.rs"]
mod leibniz;
use leibniz::{determinant_leibniz, rational_from_f64};

/// Number of matrices in each deterministic random benchmark corpus.
pub(crate) const RANDOM_INPUT_ARRAY_LEN: usize = 50;
/// Stable global seed used to derive one random corpus per dimension.
const RANDOM_SEED: [u8; 32] = [0; 32];

/// Configuration errors for exact-arithmetic benchmark input generation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ExactBenchConfigError {
    /// The inclusive lower bound was greater than the inclusive upper bound.
    UnorderedRange {
        /// Inclusive lower bound.
        min: i16,
        /// Inclusive upper bound.
        max: i16,
    },
}

impl Display for ExactBenchConfigError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::UnorderedRange { min, max } => {
                write!(f, "random integer range must be ordered: {min}..={max}")
            }
        }
    }
}

impl std::error::Error for ExactBenchConfigError {}

/// Inclusive integer range used by the fixed-seed exact benchmark generator.
#[derive(Clone, Copy)]
#[must_use]
pub(crate) struct I16Range {
    min: i16,
    width: NonZeroU64,
}

impl I16Range {
    /// Validate an inclusive `i16` range and cache its sampling width.
    ///
    /// # Errors
    ///
    /// Returns [`ExactBenchConfigError::UnorderedRange`] when `min > max`.
    pub(crate) fn try_new(min: i16, max: i16) -> Result<Self, ExactBenchConfigError> {
        if min > max {
            return Err(ExactBenchConfigError::UnorderedRange { min, max });
        }

        let raw_width = u64::from(max.abs_diff(min)) + 1;
        // For ordered i16 bounds, the inclusive width is always 1..=65,536.
        // The `None` arm is therefore an internal invariant violation, not a
        // caller-reachable configuration error.
        let Some(width) = NonZeroU64::new(raw_width) else {
            unreachable!("an ordered inclusive i16 range has positive width");
        };
        Ok(Self { min, width })
    }
}

/// Deterministic `SplitMix64` generator for reproducible benchmark corpora.
#[must_use]
pub(crate) struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    /// Initialize the generator with a fixed state.
    pub(crate) const fn new(state: u64) -> Self {
        Self { state }
    }

    /// Advance the generator and return the next 64 random bits.
    const fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Draw a random `i16` inside a validated inclusive range.
    #[must_use]
    pub(crate) fn next_i16(&mut self, range: I16Range) -> i16 {
        #[expect(
            clippy::cast_possible_truncation,
            reason = "an inclusive i16 range has width at most 65,536, so its modulo offset fits i32"
        )]
        let offset = (self.next_u64() % range.width) as i32;
        let value_i32 = i32::from(range.min) + offset;
        #[expect(
            clippy::cast_possible_truncation,
            reason = "the validated inclusive range guarantees min plus its modulo offset stays within i16"
        )]
        let value = value_i32 as i16;
        value
    }
}

/// Matrix/RHS pair used by exact-arithmetic benchmarks and smoke tests.
#[derive(Clone, Copy)]
#[must_use]
pub(crate) struct ExactInput<const D: usize> {
    /// Finite matrix under test.
    pub(crate) matrix: Matrix<D>,
    /// Finite right-hand side under test.
    pub(crate) rhs: Vector<D>,
}

/// Exact-arithmetic benchmark input whose results have been checked against
/// independent mathematical oracles.
///
/// Both [`validate_exact_fixture`] and [`validated_baseline`] check the exact results.
/// Keeping its fields private prevents Criterion helpers from accidentally
/// accepting a raw fixture whose preconditions have not been checked.
#[derive(Clone, Copy)]
#[must_use]
pub(crate) struct ValidatedExactInput<const D: usize> {
    matrix: Matrix<D>,
    rhs: Vector<D>,
}

impl<const D: usize> ValidatedExactInput<D> {
    /// Borrow the independently validated benchmark matrix.
    #[must_use]
    pub(crate) const fn matrix(&self) -> &Matrix<D> {
        &self.matrix
    }

    /// Return the independently validated benchmark right-hand side.
    pub(crate) const fn rhs(&self) -> Vector<D> {
        self.rhs
    }
}

/// Build the headline matrix and right-hand side for dimension `D`.
pub(crate) fn baseline_input<const D: usize>() -> ExactInput<D> {
    ExactInput {
        matrix: Matrix::try_from_rows(make_matrix_rows()).or_abort("benchmark matrix construction"),
        rhs: Vector::try_new(make_vector_array(0.0)).or_abort("benchmark RHS vector construction"),
    }
}

/// Derive a stable per-dimension seed from the global random benchmark seed.
fn random_seed_for_dim<const D: usize>() -> u64 {
    let mut seed =
        0xC0DE_CAFE_D15C_A11Au64 ^ u64::try_from(D).or_abort("dimension seed conversion");
    for (i, byte) in RANDOM_SEED.iter().copied().enumerate() {
        let shift = u32::try_from((i % 8) * 8).or_abort("seed shift conversion");
        seed ^= u64::from(byte) << shift;
        seed = seed.rotate_left(7) ^ u64::try_from(i).or_abort("seed index conversion");
    }
    seed
}

/// Build a fixed random corpus of finite, strictly diagonally-dominant inputs.
#[must_use]
pub(crate) fn make_random_input_corpus<const D: usize>() -> [ExactInput<D>; RANDOM_INPUT_ARRAY_LEN]
{
    let mut rng = SplitMix64::new(random_seed_for_dim::<D>());
    let entry_range = I16Range::try_new(-10, 10).or_abort("random integer range");
    from_fn(|_| {
        let mut rows = [[0.0; D]; D];
        let mut diag = [0_i16; D];

        for (r, row) in rows.iter_mut().enumerate() {
            for (c, entry) in row.iter_mut().enumerate() {
                if r == c {
                    diag[r] = rng.next_i16(entry_range);
                } else {
                    *entry = f64::from(rng.next_i16(entry_range));
                }
            }
        }

        let shift =
            f64::from(u8::try_from(D).or_abort("dimension shift conversion")).mul_add(10.0, 1.0);
        for (i, row) in rows.iter_mut().enumerate() {
            row[i] = if diag[i] >= 0 {
                f64::from(diag[i]) + shift
            } else {
                f64::from(diag[i]) - shift
            };
        }

        let rhs = from_fn(|_| f64::from(rng.next_i16(entry_range)));

        ExactInput {
            matrix: Matrix::<D>::try_from_rows(rows).or_abort("random matrix construction"),
            rhs: Vector::<D>::try_new(rhs).or_abort("random RHS vector construction"),
        }
    })
}

/// Build the fixed near-singular 3×3 benchmark input.
pub(crate) fn near_singular_3x3_input() -> ExactInput<3> {
    let perturbation = f64::from_bits(0x3CD0_0000_0000_0000); // 2^-50
    ExactInput {
        matrix: Matrix::<3>::try_from_rows([
            [1.0 + perturbation, 2.0, 3.0],
            [4.0, 5.0, 6.0],
            [7.0, 8.0, 9.0],
        ])
        .or_abort("near-singular matrix construction"),
        rhs: Vector::<3>::try_new([1.0, 2.0, 3.0])
            .or_abort("near-singular RHS vector construction"),
    }
}

/// Build the fixed extreme-magnitude 3×3 benchmark input.
pub(crate) fn large_entries_3x3_input() -> ExactInput<3> {
    let big = f64::MAX / 2.0;
    ExactInput {
        matrix: Matrix::<3>::try_from_rows([[big, 1.0, 1.0], [1.0, big, 1.0], [1.0, 1.0, big]])
            .or_abort("large-entry matrix construction"),
        rhs: Vector::<3>::try_new([1.0, 1.0, 1.0]).or_abort("large-entry RHS vector construction"),
    }
}

/// Build a Hilbert-matrix benchmark input with an all-ones RHS.
#[expect(
    clippy::cast_precision_loss,
    reason = "Hilbert benchmark dimensions and indices are small enough to be represented exactly as f64"
)]
pub(crate) fn hilbert_input<const D: usize>() -> ExactInput<D> {
    let rows = from_fn(|r| from_fn(|c| 1.0 / ((r + c + 1) as f64)));
    ExactInput {
        matrix: Matrix::<D>::try_from_rows(rows).or_abort("Hilbert matrix construction"),
        rhs: Vector::<D>::try_new([1.0; D]).or_abort("Hilbert RHS vector construction"),
    }
}

/// Derive the strict finite-binary64 outcome from an independently checked rational.
fn expected_strict_f64(exact: &BigRational) -> Result<f64, UnrepresentableReason> {
    let Some(rounded) = exact.to_f64() else {
        return Err(UnrepresentableReason::NotFinite);
    };
    if !rounded.is_finite() {
        return Err(UnrepresentableReason::NotFinite);
    }
    if BigRational::from_f64(rounded).as_ref() == Some(exact) {
        Ok(rounded)
    } else {
        Err(UnrepresentableReason::RequiresRounding)
    }
}

/// Return the exact overflow midpoint for binary64 round-to-nearest.
///
/// Magnitudes strictly below this value round to a finite binary64 value. The
/// midpoint itself rounds to infinity because `f64::MAX` has an odd least
/// significand bit while the hypothetical `2^1024` endpoint is even.
fn finite_rounding_limit() -> BigRational {
    let half_max_ulp = BigRational::from_integer(BigInt::from(1) << 970usize);
    rational_from_f64(f64::MAX) + half_max_ulp
}

/// Verify directly that a finite binary64 result is the nearest-even value.
fn assert_nearest_even_f64(actual: f64, exact: &BigRational) {
    assert!(actual.is_finite());
    if actual == 0.0 {
        assert_eq!(actual.is_sign_negative(), exact.is_negative());
    }

    let actual_exact = rational_from_f64(actual);
    let actual_distance = (&actual_exact - exact).abs();
    for neighbor in [actual.next_down(), actual.next_up()] {
        if !neighbor.is_finite() {
            continue;
        }
        let neighbor_distance = (rational_from_f64(neighbor) - exact).abs();
        assert!(
            actual_distance <= neighbor_distance,
            "rounded value {actual:?} is farther from {exact} than adjacent value {neighbor:?}",
        );
        if actual_distance == neighbor_distance {
            assert_eq!(
                actual.to_bits() & 1,
                0,
                "halfway value must select the even binary64 significand"
            );
        }
    }
}

/// Check one rounded scalar conversion against the exact rational oracle.
fn assert_rounded_scalar(actual: Result<f64, LaError>, exact: &BigRational) {
    if exact.abs() < finite_rounding_limit() {
        match actual {
            Ok(actual) => assert_nearest_even_f64(actual, exact),
            Err(error) => panic!("finite nearest-even conversion failed: {error}"),
        }
    } else {
        assert_eq!(
            actual,
            Err(LaError::unrepresentable(
                None,
                UnrepresentableReason::NotFinite
            ))
        );
    }
}

/// Check a floating-point determinant against an independent exact oracle.
fn assert_approximate_determinant(actual: f64, exact: &BigRational, operation: &str) {
    assert!(
        actual.is_finite(),
        "{operation} produced a non-finite result"
    );
    let Some(expected) = exact.to_f64() else {
        panic!("{operation} oracle does not round to binary64");
    };
    assert!(
        expected.is_finite(),
        "{operation} oracle rounds outside finite binary64"
    );

    let scale = expected.abs().max(1.0);
    let tolerance = 1024.0 * f64::EPSILON * scale;
    assert!(
        (actual - expected).abs() <= tolerance,
        "{operation} result {actual:?} differs from exact-oracle rounding {expected:?} by more than {tolerance:?}",
    );
}

/// Validate the exact and floating-point operations on the headline fixture.
///
/// This runs during setup, outside timed closures. The deterministic `det` and
/// `det_direct` results are compared with the independent Leibniz oracle.
/// The paired estimate must agree bit for bit with `det_direct`, and its
/// certified bound must cover the observed error.
///
/// # Panics
///
/// Panics if either floating-point operation fails, falls outside its documented
/// dimension, or disagrees with the independent exact oracle.
pub(crate) fn validated_baseline<const D: usize>() -> ValidatedExactInput<D> {
    let (input, exact) = validate_with_determinant(baseline_input::<D>());
    let determinant = input
        .matrix()
        .det()
        .or_abort("f64 determinant oracle check");
    assert_approximate_determinant(determinant, &exact, "f64 determinant");

    let direct = input
        .matrix()
        .det_direct()
        .or_abort("direct f64 determinant oracle check");
    let pair = input
        .matrix()
        .det_direct_with_errbound()
        .or_abort("paired determinant oracle check");
    if D <= 4 {
        let Some(direct) = direct else {
            panic!("det_direct must support benchmark dimension {D}");
        };
        let Some(pair) = pair else {
            panic!("the baseline fixture must have a certified D={D} determinant bound");
        };
        assert_eq!(pair.determinant().to_bits(), direct.to_bits());
        assert_approximate_determinant(direct, &exact, "direct f64 determinant");
        let observed_error = (rational_from_f64(direct) - &exact).abs();
        let certified_bound = rational_from_f64(pair.absolute_error_bound());
        assert!(
            observed_error <= certified_bound,
            "direct determinant error {observed_error} exceeds certified bound {certified_bound}",
        );
        assert!(
            direct.abs() > pair.absolute_error_bound(),
            "the headline D={D} det_sign_exact benchmark must exercise the fast filter",
        );
    } else {
        assert!(direct.is_none(), "det_direct unexpectedly supports D={D}");
        assert!(
            pair.is_none(),
            "paired determinant unexpectedly supports D={D}"
        );
    }
    input
}

/// Verify `A · x = b` exactly using independently reconstructed binary64 inputs.
fn assert_exact_residual<const D: usize>(input: &ExactInput<D>, solution: &[BigRational; D]) {
    for row in 0..D {
        let mut observed = BigRational::ZERO;
        for (col, value) in solution.iter().enumerate() {
            observed += rational_from_f64(input.matrix.as_rows()[row][col]) * value;
        }
        assert_eq!(observed, rational_from_f64(input.rhs.as_array()[row]));
    }
}

/// Validate every exact benchmark operation against independent mathematical evidence.
///
/// The returned proof-bearing fixture is the only input accepted by Criterion
/// registration and timed-operation helpers.
///
/// This runs only during benchmark setup and smoke tests, never inside a timed
/// Criterion closure.
///
/// # Panics
///
/// Panics when any benchmark operation disagrees with the independent exact
/// oracle or when a fixture unexpectedly violates an operation precondition.
pub(crate) fn validate_exact_fixture<const D: usize>(
    input: ExactInput<D>,
) -> ValidatedExactInput<D> {
    validate_with_determinant(input).0
}

/// Keep the oracle determinant available for the additional baseline checks.
fn validate_with_determinant<const D: usize>(
    input: ExactInput<D>,
) -> (ValidatedExactInput<D>, BigRational) {
    let determinant = determinant_leibniz(input.matrix.as_rows());
    assert_eq!(
        input
            .matrix
            .det_exact()
            .or_abort("exact determinant oracle check"),
        determinant
    );
    assert_eq!(
        input.matrix.det_sign_exact(),
        determinant_sign(&determinant)
    );
    assert_eq!(
        input.matrix.det_exact_f64().map(f64::to_bits),
        expected_strict_f64(&determinant)
            .map(f64::to_bits)
            .map_err(|reason| LaError::unrepresentable(None, reason))
    );
    assert_rounded_scalar(input.matrix.det_exact_rounded_f64(), &determinant);

    let solution = input
        .matrix
        .solve_exact(input.rhs)
        .or_abort("exact solve oracle check");
    let components = solution.as_array();
    assert_exact_residual(&input, components);

    let first_failure = components.iter().enumerate().find_map(|(index, value)| {
        expected_strict_f64(value)
            .err()
            .map(|reason| (index, reason))
    });
    match (solution.try_to_f64(), first_failure) {
        (Ok(actual), None) => {
            for (index, exact) in components.iter().enumerate() {
                let Ok(expected) = expected_strict_f64(exact) else {
                    panic!("strict solution component {index} unexpectedly requires rounding");
                };
                assert_eq!(actual.as_array()[index].to_bits(), expected.to_bits());
            }
        }
        (
            Err(LaError::Unrepresentable {
                index: Some(index),
                reason,
                ..
            }),
            Some((expected_index, expected_reason)),
        ) => {
            assert_eq!(index, expected_index);
            assert_eq!(reason, expected_reason);
        }
        (actual, expected) => {
            panic!(
                "strict exact-solve conversion mismatch: actual={actual:?}, expected={expected:?}"
            )
        }
    }

    let rounding_limit = finite_rounding_limit();
    let first_rounded_failure = components
        .iter()
        .position(|exact| exact.abs() >= rounding_limit);
    match (solution.to_rounded_f64(), first_rounded_failure) {
        (Ok(rounded), None) => {
            for (actual, exact) in rounded.as_array().iter().copied().zip(components) {
                assert_nearest_even_f64(actual, exact);
            }
        }
        (
            Err(LaError::Unrepresentable {
                index: Some(index),
                reason: UnrepresentableReason::NotFinite,
                ..
            }),
            Some(expected_index),
        ) => assert_eq!(index, expected_index),
        (actual, expected) => {
            panic!(
                "rounded exact-solve conversion mismatch: actual={actual:?}, expected failing index={expected:?}"
            )
        }
    }

    let validated = ValidatedExactInput {
        matrix: input.matrix,
        rhs: input.rhs,
    };
    (validated, determinant)
}
