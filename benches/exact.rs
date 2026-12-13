#![forbid(unsafe_code)]

//! Benchmarks for exact arithmetic operations.
//!
//! These benchmarks measure the performance of the `exact` feature's
//! arbitrary-precision methods.  They are organised into four classes:
//!
//! 1. **General-case benches** (`exact_d{2..5}`) — a single
//!    well-conditioned diagonally-dominant matrix per dimension.  These
//!    measure typical-case performance and track regressions against a
//!    reproducible input. D=2..=4 measure the direct `f64` determinant
//!    both alone and paired with its certified bound.
//! 2. **Adversarial / extreme-input benches** — matrices chosen to
//!    stress specific corners of the exact-arithmetic pipeline:
//!    near-singularity (forces the exact integer fallback), large f64 entries
//!    (stresses intermediate `BigInt` growth), and Hilbert-style
//!    ill-conditioning (wide range of `(mantissa, exponent)` pairs in
//!    the `decompose_f64 → BigInt` path).  These measure tail behaviour
//!    that fixed well-conditioned inputs miss and provide stronger
//!    empirical evidence for `docs/performance.md`.
//! 3. **Random corpus benches** (`exact_random_corpus_d{2..5}`) — a
//!    fixed-seed corpus of diagonally-dominant random matrices per dimension.
//!    Every measured iteration executes the full corpus in its stable order,
//!    so current and baseline revisions receive identical workloads.
//! 4. **Exact-input rational benches** (`rational_input_d{2..8}`) — compare
//!    row-denominator clearing plus integer Bareiss elimination with
//!    straightforward cubic `BigRational` Gaussian elimination on identical
//!    rational matrices and right-hand sides.
//!
//! Fallible exact-to-f64 conversions use a `_result` suffix. Those rows measure
//! the full `Result` path, including valid `Err(Unrepresentable)` outcomes for
//! inputs whose exact answer cannot be represented as finite binary64.
//! The solve-and-convert IDs stay stable across revisions. Each timed
//! iteration includes `solve_exact` followed by the selected conversion.

use std::hint::black_box;

use criterion::{BenchmarkGroup, Criterion, Throughput, measurement::WallTime};

use la_stack::ExactF64Conversion;

#[path = "common/bench_utils.rs"]
mod bench_utils;
#[path = "common/canonical_conversion.rs"]
mod canonical_conversion;
#[path = "common/exact.rs"]
mod exact_bench;
#[path = "common/exact_diagnostics.rs"]
mod exact_diagnostics;
#[path = "common/rational.rs"]
mod rational_bench;
#[path = "common/rational_oracle.rs"]
mod rational_oracle;
#[path = "common/rational_solve.rs"]
mod rational_solve;

use bench_utils::OrAbort;
use canonical_conversion::{ConversionKind, canonical_conversion_input};
use exact_bench::{
    RANDOM_INPUT_ARRAY_LEN, ValidatedExactInput, hilbert_input, large_entries_3x3_input,
    make_random_input_corpus, near_singular_3x3_input, validate_exact_fixture, validated_baseline,
};
use exact_diagnostics::{
    Det4Kind, EXPONENT_SPREADS, ExponentAxis, exact_det4_input, exponent_spread_input,
};
use rational_bench::{RationalInputKind, rational_input};
use rational_oracle::rational_determinant_gaussian;
use rational_solve::rational_solve_gaussian;

/// Exact operation measured by a benchmark group.
#[derive(Clone, Copy)]
enum ExactOperation {
    DetSignExact,
    DetExact,
    DetExactF64Result,
    DetExactRoundedF64,
    SolveExact,
    SolveThenConvertStrict,
    SolveThenRound,
}

impl ExactOperation {
    /// Return the benchmark-name stem for this exact operation.
    const fn name(self) -> &'static str {
        match self {
            Self::DetSignExact => "det_sign_exact",
            Self::DetExact => "det_exact",
            Self::DetExactF64Result => "det_exact_f64_result",
            Self::DetExactRoundedF64 => "det_exact_rounded_f64",
            Self::SolveExact => "solve_exact",
            Self::SolveThenConvertStrict => "solve_exact_f64_result",
            Self::SolveThenRound => "solve_exact_rounded_f64",
        }
    }
}

const GENERAL_OPERATIONS: &[ExactOperation] = &[
    ExactOperation::DetExact,
    ExactOperation::DetExactF64Result,
    ExactOperation::DetExactRoundedF64,
    ExactOperation::DetSignExact,
    ExactOperation::SolveExact,
    ExactOperation::SolveThenConvertStrict,
    ExactOperation::SolveThenRound,
];

const CORPUS_AND_EXTREME_OPERATIONS: &[ExactOperation] = &[
    ExactOperation::DetSignExact,
    ExactOperation::DetExact,
    ExactOperation::SolveExact,
    ExactOperation::SolveThenConvertStrict,
    ExactOperation::SolveThenRound,
];

/// Compare row-cleared integer arithmetic with `BigRational` Gaussian elimination.
/// The historical `bareiss` IDs include direct determinant and sign expansions
/// through D=4. Larger determinants and general solves use Bareiss elimination.
///
/// Both algorithms measure a complete operation on borrowed, accepted input.
/// The consuming Gaussian references therefore make their required working
/// copies inside the timed closure, just as row clearing builds its workspace.
fn bench_rational_input<const D: usize>(criterion: &mut Criterion, kind: RationalInputKind) {
    let input = rational_input::<D>(kind);
    let group_name = match kind {
        RationalInputKind::Small => format!("rational_input_d{D}"),
        RationalInputKind::Wide256 | RationalInputKind::Wide1024 => {
            format!("rational_input_{}_d{D}", kind.name())
        }
    };
    let mut group = criterion.benchmark_group(group_name);

    group.bench_function("det_sign_row_cleared_bareiss", |bencher| {
        bencher.iter(|| {
            let sign = black_box(input.matrix()).det_sign();
            let _ = black_box(sign);
        });
    });
    group.bench_function("det_row_cleared_bareiss", |bencher| {
        bencher.iter(|| {
            let determinant = black_box(input.matrix()).det();
            black_box(determinant);
        });
    });
    group.bench_function("det_big_rational_gaussian", |bencher| {
        bencher.iter(|| {
            let rows = black_box(input.matrix().as_rows()).clone();
            let determinant = rational_determinant_gaussian(rows);
            black_box(determinant);
        });
    });
    group.bench_function("solve_row_cleared_bareiss", |bencher| {
        bencher.iter(|| {
            let solution = black_box(input.matrix())
                .solve(black_box(input.rhs()))
                .or_abort("row-cleared Bareiss rational benchmark solve");
            let _ = black_box(solution);
        });
    });
    group.bench_function("solve_big_rational_gaussian", |bencher| {
        bencher.iter(|| {
            let rows = black_box(input.matrix().as_rows()).clone();
            let rhs = black_box(input.rhs().as_array()).clone();
            let solution =
                rational_solve_gaussian(rows, rhs).or_abort("BigRational Gaussian benchmark solve");
            black_box(solution);
        });
    });

    group.finish();
}

/// Execute one exact operation on a borrowed, independently validated input.
fn run_exact_operation<const D: usize>(operation: ExactOperation, input: &ValidatedExactInput<D>) {
    match operation {
        ExactOperation::DetSignExact => {
            let sign = black_box(input.matrix()).det_sign_exact();
            let _ = black_box(sign);
        }
        ExactOperation::DetExact => {
            let det = black_box(input.matrix())
                .det_exact()
                .or_abort("exact determinant");
            black_box(det);
        }
        ExactOperation::DetExactF64Result => {
            let det = black_box(input.matrix()).det_exact_f64();
            let _ = black_box(det);
        }
        ExactOperation::DetExactRoundedF64 => {
            let det = black_box(input.matrix())
                .det_exact_rounded_f64()
                .or_abort("exact determinant rounded to f64");
            let _ = black_box(det);
        }
        ExactOperation::SolveExact => {
            let x = black_box(input.matrix())
                .solve_exact(black_box(input.rhs()))
                .or_abort("exact linear solve");
            let _ = black_box(x);
        }
        ExactOperation::SolveThenConvertStrict => {
            let x = black_box(input.matrix())
                .solve_exact(black_box(input.rhs()))
                .and_then(|solution| solution.try_to_f64());
            let _ = black_box(x);
        }
        ExactOperation::SolveThenRound => {
            let x = black_box(input.matrix())
                .solve_exact(black_box(input.rhs()))
                .and_then(|solution| solution.to_rounded_f64())
                .or_abort("exact linear solve rounded to f64");
            let _ = black_box(x);
        }
    }
}

/// Add one exact-arithmetic operation benchmark over a validated fixed input pair.
fn bench_exact_operation<const D: usize>(
    group: &mut BenchmarkGroup<'_, WallTime>,
    operation: ExactOperation,
    input: &ValidatedExactInput<D>,
) {
    group.bench_function(operation.name(), |bencher| {
        bencher.iter(|| {
            run_exact_operation(operation, input);
        });
    });
}

/// Add one Criterion benchmark that executes the complete validated random corpus.
fn bench_random_corpus_operation<const D: usize>(
    group: &mut BenchmarkGroup<'_, WallTime>,
    corpus: &[ValidatedExactInput<D>; RANDOM_INPUT_ARRAY_LEN],
    operation: ExactOperation,
) {
    group.bench_function(operation.name(), |bencher| {
        bencher.iter(|| {
            for input in corpus {
                run_exact_operation(operation, input);
            }
        });
    });
}

/// Populate a Criterion group with the five headline exact-arithmetic
/// benches on a single `(matrix, rhs)` pair: `det_sign_exact`,
/// `det_exact`, `solve_exact`, `solve_exact_f64_result`, and
/// `solve_exact_rounded_f64`.
///
/// Used by every adversarial-input group so each one measures the same
/// operations, making the resulting tables directly comparable.
fn bench_extreme_group<const D: usize>(
    group: &mut BenchmarkGroup<'_, WallTime>,
    input: &ValidatedExactInput<D>,
) {
    for &operation in CORPUS_AND_EXTREME_OPERATIONS {
        bench_exact_operation(group, operation, input);
    }
}

/// Add the direct-determinant baseline for a dimension that supports it.
fn bench_det_direct<const D: usize>(
    group: &mut BenchmarkGroup<'_, WallTime>,
    input: &ValidatedExactInput<D>,
) {
    group.bench_function("det_direct", |bencher| {
        bencher.iter(|| {
            let det = black_box(input.matrix())
                .det_direct()
                .or_abort("direct f64 determinant");
            let Some(det) = det else {
                panic!("det_direct support changed after benchmark setup");
            };
            black_box(det);
        });
    });
}

/// Add the paired direct-determinant and certified-bound baseline.
fn bench_det_direct_with_errbound<const D: usize>(
    group: &mut BenchmarkGroup<'_, WallTime>,
    input: &ValidatedExactInput<D>,
) {
    group.bench_function("det_direct_with_errbound", |bencher| {
        bencher.iter(|| {
            let estimate = black_box(input.matrix())
                .det_direct_with_errbound()
                .or_abort("paired f64 determinant and error bound")
                .or_abort("paired f64 determinant and error bound");
            black_box((estimate.determinant(), estimate.absolute_error_bound()));
        });
    });
}

fn bench_exact_dimension<const D: usize>(c: &mut Criterion) {
    let input = validated_baseline::<D>();
    let mut group = c.benchmark_group(format!("exact_d{D}"));
    group.bench_function("det", |bencher| {
        bencher.iter(|| {
            let det = black_box(input.matrix()).det().or_abort("f64 determinant");
            black_box(det);
        });
    });

    if D <= 4 {
        bench_det_direct(&mut group, &input);
        bench_det_direct_with_errbound(&mut group, &input);
    }
    for &operation in GENERAL_OPERATIONS {
        bench_exact_operation(&mut group, operation, &input);
    }
    group.finish();
}

fn bench_random_corpus_dimension<const D: usize>(c: &mut Criterion) {
    let corpus = make_random_input_corpus::<D>().map(validate_exact_fixture);
    let mut group = c.benchmark_group(format!("exact_random_corpus_d{D}"));
    let input_count = u64::try_from(corpus.len()).or_abort("random corpus throughput conversion");
    group.throughput(Throughput::Elements(input_count));
    for &operation in CORPUS_AND_EXTREME_OPERATIONS {
        bench_random_corpus_operation(&mut group, &corpus, operation);
    }
    group.finish();
}

fn bench_canonical_conversion<const D: usize>(c: &mut Criterion) {
    for kind in ConversionKind::ALL {
        let input = canonical_conversion_input::<D>(kind);
        let mut group = c.benchmark_group(format!("canonical_conversion_{}_d{D}", kind.name()));
        group.bench_function("strict_result", |b| {
            b.iter(|| black_box(black_box(&input).try_to_f64()));
        });
        group.bench_function("rounded_result", |b| {
            b.iter(|| black_box(black_box(&input).to_rounded_f64()));
        });
        group.bench_function("strict_array", |b| {
            b.iter(|| black_box(black_box(input.as_array()).try_to_f64()));
        });
        group.bench_function("rounded_array", |b| {
            b.iter(|| black_box(black_box(input.as_array()).to_rounded_f64()));
        });
        group.finish();
    }
}

fn bench_det4_diagnostics(c: &mut Criterion) {
    for kind in Det4Kind::ALL {
        let input = exact_det4_input(kind);
        let mut group = c.benchmark_group(format!("det4_diagnostic_{}", kind.name()));
        group.bench_function("det_exact", |b| {
            b.iter(|| {
                black_box(
                    black_box(&input)
                        .det_exact()
                        .or_abort("determinant diagnostic"),
                )
            });
        });
        group.bench_function("det_sign_exact", |b| {
            b.iter(|| black_box(black_box(&input).det_sign_exact()));
        });
        group.finish();
    }
}

fn bench_exponent_spreads<const D: usize>(c: &mut Criterion, axis: ExponentAxis) {
    for spread in EXPONENT_SPREADS {
        let input = exponent_spread_input::<D>(spread, axis);
        let mut group = c.benchmark_group(format!(
            "exact_exponent_spread_{}_d{D}/bits_{spread}",
            axis.name(),
        ));
        group.bench_function("det_exact", |b| {
            b.iter(|| black_box(black_box(&input).det_exact().or_abort("scaled determinant")));
        });
        group.bench_function("det_sign_exact", |b| {
            b.iter(|| black_box(black_box(&input).det_sign_exact()));
        });
        group.finish();
    }
}

fn main() {
    let mut c = Criterion::default().configure_from_args();

    {
        bench_exact_dimension::<2>(&mut c);
        bench_exact_dimension::<3>(&mut c);
        bench_exact_dimension::<4>(&mut c);
        bench_exact_dimension::<5>(&mut c);
    }

    // === Fixed random-corpus groups ===
    //
    // Each measured iteration executes all 50 strictly diagonally-dominant
    // integer inputs in their fixed-seed order. Baseline and current revisions
    // therefore receive exactly the same workload.
    {
        bench_random_corpus_dimension::<2>(&mut c);
        bench_random_corpus_dimension::<3>(&mut c);
        bench_random_corpus_dimension::<4>(&mut c);
        bench_random_corpus_dimension::<5>(&mut c);
    }

    {
        bench_canonical_conversion::<2>(&mut c);
        bench_canonical_conversion::<3>(&mut c);
        bench_canonical_conversion::<4>(&mut c);
        bench_canonical_conversion::<5>(&mut c);
        bench_det4_diagnostics(&mut c);
        bench_exponent_spreads::<2>(&mut c, ExponentAxis::Row);
        bench_exponent_spreads::<3>(&mut c, ExponentAxis::Row);
        bench_exponent_spreads::<4>(&mut c, ExponentAxis::Row);
        bench_exponent_spreads::<5>(&mut c, ExponentAxis::Row);
        bench_exponent_spreads::<4>(&mut c, ExponentAxis::Column);
        // === Already-exact rational-input comparisons ===
        //
        // These compare the production row-cleared integer Bareiss backend with
        // straightforward BigRational Gaussian elimination on dimensions needed
        // by downstream geometric predicates and runtime-selected basis systems.
        for kind in RationalInputKind::ALL {
            bench_rational_input::<2>(&mut c, kind);
            bench_rational_input::<3>(&mut c, kind);
            bench_rational_input::<4>(&mut c, kind);
            bench_rational_input::<5>(&mut c, kind);
            bench_rational_input::<6>(&mut c, kind);
            bench_rational_input::<7>(&mut c, kind);
            bench_rational_input::<8>(&mut c, kind);
        }
    }

    // === Adversarial / extreme-input groups ===
    //
    // Each group runs the same five exact-arithmetic benches
    // (`det_sign_exact`, `det_exact`, `solve_exact`, `solve_exact_f64_result`,
    // `solve_exact_rounded_f64`)
    // via `bench_extreme_group`, so the resulting tables are directly
    // comparable across input classes.

    // Near-singular 3×3: forces the direct BigInt fallback in det_sign_exact
    // and exercises an ill-conditioned exact solve.
    {
        let input = validate_exact_fixture(near_singular_3x3_input());
        let mut group = c.benchmark_group("exact_near_singular_3x3");
        bench_extreme_group(&mut group, &input);
        group.finish();
    }

    // Large-entry 3×3: diagonal entries near `f64::MAX / 2` stress
    // BigInt growth during Bareiss forward elimination.
    {
        let input = validate_exact_fixture(large_entries_3x3_input());
        let mut group = c.benchmark_group("exact_large_entries_3x3");
        bench_extreme_group(&mut group, &input);
        group.finish();
    }

    // Hilbert 4×4 and 5×5: classically ill-conditioned matrices whose
    // entries have varied binary mantissas and exponents, exercising the
    // f64 → BigInt scaling path.
    {
        let input = validate_exact_fixture(hilbert_input::<4>());
        let mut group = c.benchmark_group("exact_hilbert_4x4");
        bench_extreme_group(&mut group, &input);
        group.finish();
    }

    {
        let input = validate_exact_fixture(hilbert_input::<5>());
        let mut group = c.benchmark_group("exact_hilbert_5x5");
        bench_extreme_group(&mut group, &input);
        group.finish();
    }

    c.final_summary();
}
