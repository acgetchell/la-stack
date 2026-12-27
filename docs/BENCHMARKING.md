# Benchmarking

Use the [suite index](#benchmark-suites) to find timings for an operation or
[choose a workflow](#start-here) to collect and publish measurements.

## Contents

- [Start Here](#start-here)
- [CI validation and manual timings](#ci-validation-and-manual-timings)
- [Benchmark Suites](#benchmark-suites)
  - [Release acquisition policy](#release-acquisition-policy)
- [Common Workflows](#common-workflows)
  - [Compare Current Code With The Latest Release](#compare-current-code-with-the-latest-release)
  - [Compare Current Code With A Specific Release](#compare-current-code-with-a-specific-release)
  - [Iterate Against A Local Saved Baseline](#iterate-against-a-local-saved-baseline)
  - [Update The README nalgebra/faer Table](#update-the-readme-nalgebrafaer-table)
  - [Create The Release Performance Report](#create-the-release-performance-report)
- [Output Locations](#output-locations)
- [`vs_linalg` Methodology](#vs_linalg-methodology)
  - [Compile-time solves](#compile-time-solves)
- [Exact-Arithmetic Notes](#exact-arithmetic-notes)
- [Release Notes](#release-notes)
  - [Starting an approved benchmark series](#starting-an-approved-benchmark-series)
  - [Hosted Release Verification](#hosted-release-verification)
  - [Validate The Release Workflow](#validate-the-release-workflow)

## Start Here

The v0.6.0 release starts the [public benchmark series](../benchmark-series/public.toml).
Measure the current implementation once, including nalgebra and faer in the
same linear solve suite. Earlier releases have incompatible APIs. Their archived
measurements stay available under their original policies.

During [release preparation](RELEASING.md#110-acquire-release-benchmarks),
`just performance-release` fetches tags and saves the reviewed source identity in
`target/bench-reports/public/release-inputs.json` before measurement.
For preparation alone, `just performance-prepare` uses local tags. Add
`--fetch-tags --allow-git-mutations` to authorize fetching. Measurement uses
temporary source exports and leaves Git refs and the index unchanged.

| Goal | Recipe |
| --- | --- |
| Working tree versus a compatible latest release | `just performance-local` |
| Eight peer metrics versus a compatible latest release | `just performance-local-non-exact` |
| Two compatible existing tags, full or non-exact | `just performance-measure "$CURRENT_TAG" "$PREVIOUS_TAG" full` |
| Fast saved-baseline loop | `just bench-save-baseline <name> <suite>`, then `just bench-compare <name>` |
| Native comparison suite | `just bench-vs-linalg` |
| Interval determinant filter | `just bench-interval` |
| Certified dot/linear-form filter | `just bench-linear-form` |
| Measure and promote a release report | `just performance-release` |
| Resume the original interrupted campaign | `just performance-resume` |
| Recover a completed measurement and its report | `just performance-capture --promote` |
| Promote an explicit release series run | `just performance-promote` |
| Render the retained release report offline | `just performance-doc` |

The local and explicit-tag comparisons are optional diagnostics with separate
scratch files. `performance-promote` requires the release series payload and
envelope. `performance-doc` selects archived evidence explicitly. A missing
scratch file stops promotion. Retry README publication separately with
`performance-readme`. Keep the original preparation, checkpoint and external
owner directory for recovery. Resume reuses completed work.

For README and plot publication, supply the release tag and full commit for
each measured source from the reviewed checkout or preparation record.
Keep these assertions independent of the evidence being validated.

## CI validation and manual timings

The `native-rust` jobs run `just ci-rust` on Linux, macOS, and Windows for PRs
and pushes to `main`. They cover the correctness checks previously exercised
by the automatic benchmark job.

| Former automatic action | Validator or current owner |
| --- | --- |
| Install and verify the locked tools | The same `setup-tools` action runs in every native CI job. |
| Run `just test-bench-inputs` on Linux | `test-rust-ci` runs the ordinary all-feature workspace suite, including `angle_bench_inputs`, `bench_utils`, `vs_linalg_inputs`, `exact_bench_config`, `column_basis`, `rational_dot`, `interval_solve`, and `polynomial_bench_inputs`. |
| Build the exact harness for timing | `bench-compile` builds the workspace benchmark targets and exact-feature targets with warnings denied. |
| Execute the full exact harness and its fixture checks | `test-bench-exact` runs every exact case in Criterion's `--test` mode without timing samples. |
| Save or download a main baseline, sample a PR, and report cross-runner regressions | The manual workflow collects one exploratory run. Accepted release evidence is attached through [Releasing](RELEASING.md#step-2-publish-after-the-pr-is-merged). |

The three `build` aggregate status checks require these native jobs to pass.
On a release candidate, `just test-slow` runs the dimension-parameterized exact-arithmetic and factorization properties separately.
The optional [Benchmarks workflow](https://github.com/acgetchell/la-stack/actions/workflows/benchmarks.yml)
runs only when a maintainer selects a reviewed branch or tag:

```bash
gh workflow run benchmarks.yml --ref "$REVIEWED_REF"
```

It runs `just test-bench-inputs` followed by `just bench-exact --noplot` on one
hosted Linux runner. This samples the entire exact target, including diagnostic
cases. At eight seconds per case, the default warm-up and measurement for 415
cases total about 55 minutes, before build and analysis. The job has a 90-minute
limit. Successful runs keep
`target/criterion/` in the `exploratory-exact-<run-id>-<attempt>` Actions artifact
for 14 days. The Actions job log identifies the checked-out revision.

Use these single-revision timings to investigate cases. Hosted runner
variability limits comparisons across runs. For a performance decision, use
the paired workflows below to measure both revisions under equivalent inputs,
harness, and toolchain in a compatible measurement environment. See
[Criterion's CI guidance](https://bheisler.github.io/criterion.rs/book/faq.html#how-should-i-run-criterionrs-benchmarks-in-a-ci-pipeline).

## Benchmark Suites

Find a workload in the [latest published report](performance.md). Each section lists means and medians in nanoseconds.
The counts below describe the current harness. The published v0.6.0 report
retains its original inventory of 1,089 measurements.

| Report section | Current cases | Operations |
| --- | ---: | --- |
| [Core, default features](performance.md#core-default) | 540 | Floating-point matrix and vector operations, filters and public API costs |
| [Core, exact feature](performance.md#core-exact) | 379 | Exact determinants, solves, rational inputs and conversions |
| [Linear solve](performance.md) | 24 | One call to la-stack's `Matrix::solve` and one pivoted LU solve per peer at eight dimensions |
| [Column basis](performance.md#column-basis) | 55 | Column selection and rank |
| [Interval solve](performance.md#interval-solve) | 35 | Division, certification and fallback |
| [Sparse polynomials](performance.md#polynomial) | 6 | Construction and exact determinants |
| [Rational dot product](performance.md#rational-dot) | 54 | Prepared vectors and checked slices |

Read each bracketed interval as uncertainty in that timing estimate. For a batch workload,
the time covers the whole batch. Check the workload definition before comparing rows.

`la-stack` has twelve Criterion benchmark targets. Routine release acquisition
selects public workloads from these targets; unfiltered targets remain available
for diagnostics.

### Release acquisition policy

The seven suites measure **1,093 current cases**. They cover 638
default-feature and 439 exact-feature la-stack cases, plus 16 peer cases.
At D=2, 3, 4, 5, 8, 16, 32 and 64, the `solve` suite measures
`la_stack_solve`, `nalgebra_lu_solve` and `faer_lu_solve` on the same system
with one right-hand side. The release report and README use the same 24
measurements and show absolute timings with 95% confidence intervals.

The public series uses `history-policy = "current-only"`. RRT checks published
history in version order and records the preceding series tag and commit when
one exists. Both phase definitions are required. Only the current revision
is built and measured, so release reports omit cross-release speedup ratios.
Native discovery must match every suite's declared workload IDs exactly.
A failed gate, missing case or compilation error stops acquisition.
An incompatible historical revision never justifies skipping current cases.

Hosted release jobs reuse the original accepted local acquisition without
measuring. The optional `bench-save-baseline` diagnostic defaults to the
la-stack cases. Selecting `vs_linalg` explicitly also measures peers.
Discovery, saved-byte verification and local measurement declarations have
separate completeness requirements. `tooling/performance-policy.toml`
contains the independent required case catalog; native `--list` discovery
retains the observed inventory and rejects missing required cases.
The installed engine rejects duplicate semantic IDs and incomplete raw samples.

The full paired diagnostic requires v0.6.1 or later on both sides for
the D=5 direct determinant APIs and `Matrix::solve`. The eight-metric
diagnostic supports v0.6.0 and runs `vs_linalg_inputs` with the comparison package's `peers`
feature on both revisions. The full and release gates also run
`exact_bench_config`, which requires D=5 determinant bounds.
The diagnostics use the same source patterns, commands and correctness checks on each
revision. Native gates verify that debug and release builds exclude README
before timing. Only rustdoc includes it. Finalize all source and harness
inputs before release acquisition. Only the declared outputs may change afterward.

| Public operation family | Measurement owner and feature configuration |
| --- | --- |
| Angles: vector, checked slice, construction followed by angle | `angle`, default, vetted dense/sparse/endpoint fixtures at D=3–6; excludes the control kernel |
| Certified dot products, affine differences, certificate endpoints and threshold decisions | `linear_form`, default, prepared and projection-batch regimes at D=2–6 |
| Column bases | `column_basis`, default, 55 square/rectangular, rank-deficient, rescaled and affine cases |
| Construction, storage access, mutation, symmetry and tolerances | `public_api`, default, D=2–5. Accessors combine trivial queries. Mutations reset a local copy. On the identity, `is_symmetric` uses zero tolerance and `first_asymmetry` uses a relative tolerance of 1e-12. |
| Exact determinant/sign/solve and strict/rounded binary64 APIs | `exact`, exact, fixed/corpus/adversarial inputs at D=2–5 |
| Exact scalar, array and canonical-vector conversions | `public_api` scalar and `exact` conversions, exact, D=2–5 where applicable, with strict rejection and range boundaries |
| Gram construction | `gram`, default, square and embedded inputs through coordinate dimension 8; excludes hand-written controls |
| Interval arithmetic, assembly, determinant and sign | `interval` and `public_api`, default; scalar edge regimes, storage at D=2–5, sign filters at D=3–7 |
| Interval division, reciprocal and solve enclosures | `interval_solve`, default, 5 scalar cases and 30 batches at D=1–6, including typed fallback outcomes |
| LU/LDLT, factorization-inclusive and prepared solves/determinants, norms and dot products | `vs_linalg` la-stack rows, default, D=2–64, with norm scenarios and D=8 stress inputs |
| Direct determinant alone and paired with its absolute error bound | `public_api` times the identity and `exact` times a dense diagonally dominant matrix. Both cover D=2–5. |
| Rational construction, storage, mutation, determinant/sign/solve and dispatch | `public_api`, `exact`, `rational_solve`, exact; small/wide inputs and structured dyadic/non-dyadic systems through D=8 |
| Rational dot products | `rational_dot`, exact, 54 prepared/slice cases at lengths 2–8, 14 and 22 |
| Sparse polynomial construction and determinants | `polynomial`, exact, combining and cancelling terms, plus 5 lifted fixtures at orders 4–8 with borrowed leading-term extraction |

Select release timings by caller cost and numerical regime. Keep a separate
row when a distinct algorithm, fallback or input representation can change
the cost. Sample repeated calling styles at representative dimensions.
Use the full targets below for investigations. Independent oracles and
regression tests still cover the wider input space. Timings quantify cost
and provide no evidence of a mathematical guarantee.

Default implementations share their constructor's workload. Correctness tests
and surrounding workflows cover error factories, formatting, enum queries,
indexing/dispatch macros and re-exported third-party traits. Rational constructors
include the cost of copying entries from a retained input. For consuming storage
accessors, `tests/rational_allocations.rs` checks that extraction preserves the
entries and allocates nothing. Cloning a fresh matrix or vector per iteration
would obscure that guarantee. Fixture generation and independent oracles remain
outside timing.

Broad peer operations, Gaussian and hand-written reference timings, determinant
implementation diagnostics and exponent-spread studies remain opt-in. Use
`bench-vs-linalg`, `bench-exact`, or the non-exact diagnostic workflow explicitly.
Routine release acquisition excludes them. The README shows the one-shot
solve comparison across eight dimensions. The optional non-exact diagnostic
retains the explicit LU comparison.

The [archived workload review](archive/development/benchmark-workload-review.md) maps required,
optional and excluded measurements to caller costs, numerical regimes and
oracles for the earlier inventory. Historical acquisitions retain their
original policy and bytes.

The v0.6.0 public series retired eleven redundant rows. Eight rational storage
extractions and two then-unsupported determinant queries were checked directly.
`interval_d4/sparse_sign` owns the prepared conclusive 4×4 lift previously
also timed as `interval_det_sign/d4_conclusive_lifted`. The surviving case retains its independent correctness checks.

The shared reporter prints the discovered case count and nominal timing budget
before sampling. At eight seconds per case, the budget for 1,093 cases is
145 minutes and 44 seconds of warmup and sampling, excluding compilation, gates and analysis.
`performance-release` records preparation, measurement and promotion elapsed seconds and exit
status in ignored `target/bench-reports/public/runtime.txt`, including failures.
The timer starts after Just's prerequisite checks. Use `time just performance-release`
to include those checks in an end-to-end command measurement. Keep these records and
the terminal log with the exact command, revisions, toolchain, dependencies and
host when comparing actual before/after runtime. Nominal budgets are not observed
elapsed times; changing the selection alone establishes no measured speedup.

`performance-release` uses the installed shared progress reporter. Its optional
arguments select output mode and heartbeat seconds:

```bash
just performance-release human 300
just performance-release json 60
```

These are alternative acquisition commands, not report retries. The default is
human output with five-minute heartbeats; `none` disables shared status. Stage
transitions are immediate. JSON records on stderr use schema
`research-repo-tools/acquisition-progress/v1` and may be interleaved with native
diagnostics. Captured logs need no TTY. Counts advance only after phase validation;
partial output files do not count. ETA stays unknown for unseen work, and neither
an estimate nor the nominal budget is a timeout. Scheduled progress reports
trial, suite and phase state, with eight nominal seconds per case.
Preserve the command's nonzero exit, captured logs, and runtime record when
diagnosing failure.

Retry a failed report promotion with `just performance-promote`, or README
publication with `just performance-readme`. Neither reacquires samples.

**`public_api`** (`benches/public_api.rs`) owns construction, access, mutation,
symmetry, direct determinant certificates, interval determinant queries, and
exact scalar conversion workloads missing from the kernel suites. The release
selection measures its default rows once and its `public_exact_*` rows once
with `exact`; it never repeats default rows in the exact phase. Dimensionless
interval and tolerance operations have one shared scalar owner.

For D=5 use `d5/la_stack_det` to measure the guarded public determinant.
The standard dense input takes the expansion. Use `d5/la_stack_det_via_lu`
to measure factorization and the LU determinant explicitly. Use
`exact_d5/det_sign_exact` for the adaptive sign on the same dense input.
The dense D=5 direct timings are `exact_d5/det_direct` and
`exact_d5/det_direct_with_errbound`. The corresponding identity timings
are `public_d5/det_direct` and `public_d5/det_with_bound`.
Before v0.6.1, historical D=5 direct and bounded rows, including those ending in
`_unsupported`, measured dispatch alone. Exclude them from determinant timings.

**`angle`** (`benches/angle.rs`) measures unsigned angles in ambient dimensions
3–6 using dense, nearly parallel, nearly antipodal, mixed-scale, and subnormal
inputs. Structured sparse fixtures vary support size and position; dense and
sparse endpoint cases cover identical and opposite directions. Each fixture
checks independent analytical or integer Gram/exterior-product
references before timing. Run it with
`cargo bench --locked --features bench --bench angle`.
The ordinary max-scaled Kahan control computes the same angles on these vetted
fixtures, but lacks the public API's general input and underflow handling.
Its timings describe kernel cost only. Prepared `Vector::angle`, checked slices
through `VectorAngle::angle`, and construction followed by the method have separate
rows so validation and adapter costs remain visible. Every row uses `iter`
with borrowed, preconstructed inputs; only `construct_then_angle` includes
construction. Release acquisition keeps all 56 prepared angles. Dense and
subnormal inputs at each dimension also exercise both caller paths, giving
72 rows in total.

The same target has an opt-in diagnostic for `norm_factors` on borrowed dense
and subnormal slices of length 3–6. It verifies both factors analytically
before timing validation and reduction. Run
`cargo bench --locked --features bench --bench angle -- '^norm_factors_d'`.
These rows are excluded from release measurements.

Complete-run reports use a table for each statistic, with columns for the
selected series. Benchmark identifiers retain the suite, dimension, and input
case. Saved-baseline comparisons and historical reports retain their separate
layouts.

**`vs_linalg`** (`benches/vs_linalg.rs`) compares `la-stack` against
`nalgebra` and `faer` across D=2-64 for LU, solve, determinant, dot, norm, and
SPD factorization operations. Use this suite to answer "why choose la-stack over
other crates?"

The SPD rows compare la-stack LDLT, faer LDLT, and nalgebra Cholesky. They are
labelled by algorithm because nalgebra does not expose a dense LDLT
factorization in the dependency version used here.

**`exact`** (`benches/exact.rs`) measures exact-arithmetic methods over lifted
binary64 inputs (`det_exact`, `solve_exact`, `det_sign_exact`, strict `*_result`
conversions, and lossy `*_rounded_f64` conversions) alongside the f64 `det`
baseline across D=2–5. At each dimension it also measures `det_direct` and
`det_direct_with_errbound`. Criterion passes the matrix through `black_box`
to measure runtime evaluation. [Compile-time tests](../tests/prelude_exports.rs)
check the certified sign through D=5 and the unsupported D=6 boundary.
The same suite compares row-cleared integer
operations with direct `BigRational` Gaussian elimination over already-exact
rational inputs across D=2–8. Use it to understand exact-arithmetic cost and
track optimization progress.

The `exact_exponent_spread_row_d{2..5}` diagnostics vary row scales over
0–2,000 binary exponent bits while preserving the exact determinant. The
`exact_exponent_spread_column_d4` control varies column scales, retaining
exponent differences within each row. Both measure exact values and signs;
all four determinant APIs are checked against rational Gaussian elimination
outside timing. Compare `exact_d5/det_sign_exact` for a certified sign with
`exact_exponent_spread_row_d5/bits_2000/det_sign_exact` for the Bareiss
fallback beyond the expansion's scale range. These focused diagnostics are
separate from release metrics.

**`polynomial`** (`benches/polynomial.rs`) measures complete exact determinant
polynomials and borrowed leading-term extraction for coincident lifted points
at matrix orders 4–8 (geometric dimensions 2–6). Independent permutation
enumeration checks every coefficient before timing. Inputs and their construction
are outside timing; output allocation and destruction are included. The
order-eight fixture has 241,920 output terms, so expect substantially more work
than scalar determinant benchmarks. Release acquisition keeps all five orders.
A sixth row measures `SparsePolynomial::try_from_terms`, including copying
four retained coefficients. It checks that the linear terms cancel and the
cubic terms combine to 2/3 before timing. For a shorter standalone diagnostic run:

```bash
cargo bench --locked --features bench,exact --bench polynomial -- \
  --sample-size 10 --warm-up-time 1 --measurement-time 3 --noplot
```

**`rational_solve`** (`benches/rational_solve.rs`) measures diagonal,
upper/lower triangular, row-permuted triangular, general sparse, and dense
rational systems through D=8, with both dyadic and non-dyadic coefficients.
The target times setter-based construction, prepared solves and the full
runtime dispatch adapter for each of 98 systems. Before timing, an independent
fixed-size Gaussian solver and the library must both reproduce the manufactured
exact solution. Run all 294 cases with

```bash
cargo bench --locked --features bench,exact --bench rational_solve -- \
  --sample-size 30 --warm-up-time 1 --measurement-time 3 --noplot
```

The non-dyadic `permuted_upper` family and row-permuted Hilbert control
reproduce #246. The dyadic dense control is a row permutation of a strictly
diagonally dominant matrix; the sparse control is tridiagonal.
`tests/exact_bench_config.rs` validates every family through D=8 (including
empty and scalar cases). Release acquisition keeps all 98 prepared solves.
Diagonal and dense systems bracket the structural range for construction and
dispatch. Both coefficient types at D=2, 4 and 8 add 24 rows for these paths.
The separate `exact` target retains the optional comparison of Gaussian
elimination with row-cleared arithmetic.

**`gram`** (`benches/gram.rs`) compares `gram_matrix` with checked hand-written
assembly for square and embedded vector sets with coordinate dimensions 2-8.
The orthogonal, dependent, near-dependent, and mixed-scale fixtures are checked
against an independent integer matrix-product oracle before timing. For one vector
in two coordinates, `dependent` and `near_dependent` identify the input families
`[1, 1]` and `[257, 256]`. Both Gram matrices have rank one and condition number
one. Run it with
`cargo bench --locked --features bench --bench gram`. Release acquisition includes the public `gram_matrix` row.

**`interval`** (`benches/interval.rs`) measures the default-feature,
division-free interval determinant sign filter. It separates scalar addition,
multiplication, and squaring from lifted-matrix assembly and prepared determinant
evaluation. Matrices cover 3×3 through 7×7, with sparse lifted, dense conclusive,
and dense inconclusive inputs. Scalar cases include exact values, cancellation,
zero, and underflow. Only explicitly named assembly measurements include matrix
construction; expected-result validation stays outside timing.
Release acquisition includes these public interval operations.

**`interval_solve`** (`benches/interval_solve.rs`) adds positive/negative and
subnormal quotient cases plus five deterministic 32-system corpora at D=1–6:
dense, uncertain dense, near-singular, singular, and finite-range exhaustion.
Each solve timing is a complete 32-system batch, including successful and
fallback outcomes. Certification counts are checked and printed before timing;
they describe this corpus, not a probability for arbitrary systems. Analytical
manufactured solutions gate timing, and `tests/interval_solve.rs` independently
checks the corpus with exact rational Gauss-Jordan elimination under `exact`.
Run the gate before measurements:

```bash
cargo test --locked --features exact --test interval_solve
cargo bench --locked --features bench --bench interval_solve -- \
  --sample-size 30 --warm-up-time 1 --measurement-time 2 --noplot
```

All 35 rows belong to the default-feature release selection. They establish
current cost and corpus certification counts; revisions predating this API
cannot provide a speedup comparison.

**`linear_form`** (`benches/linear_form.rs`) measures the default-feature
certified dot-product and affine-difference filters through D=2–6. Prepared
operands cover dense, sparse, cancellation, underflow, and overflow cases.
Separate `*_endpoints` cases request both outward endpoints, accounting for
certificate construction and endpoint derivation together. At D=4 the three
`decision_*` rows compute a bounded dot product and call `certified_greater_than`.
They check both decisive outcomes and an overlapping interval before timing.
Projection batches share a vertex at the origin or at an exact translation.
`construction` times only `Vector::try_new` for that vertex. `prepared` times
the projections with all inputs ready. `with_construction` builds all
`2D + 2` vectors (the axis, shared vertex and two sets of D vertices) and
runs the projections. The original D=4 plain-dot control remains.
Fixture expectations are validated outside the timed closures.
Release acquisition includes these public certified reduction operations.

The `column_basis` and `rational_dot` targets cover the APIs added for #305/#306.
Their 55 default-feature and 54 exact-feature rows belong to release acquisition;
they do not imply before/after speedups for previously unavailable APIs.
Column selection covers square, tall, wide, deficient, nearly dependent,
severely rescaled, and shared-face affine inputs through `8 × 14` and `6 × 7`.
Exact dot products cover lengths 2–8, 14, and 22, with non-dyadic, cancelling,
and large-integer inputs generated with 512-bit shifts;
prepared-vector and checked-slice costs are separate. Analytical ranks, pivot
sets, and reciprocal-product sums are checked outside timed closures.

```bash
cargo bench --locked --features bench --bench column_basis
cargo bench --locked --features bench,exact --bench rational_dot
```

## Common Workflows

### Compare Current Code With The Latest Release

```bash
just performance-local
```

Use a paired diagnostic once the latest stable GitHub release
[supports its harness](#release-acquisition-policy). Until then, use native Criterion
reports for a current snapshot or the release workflow for publication.
The shared snapshot includes tracked changes and nonignored untracked regular
files, and rechecks them before publishing measurement outputs. Keep generated
files under ignored `target/`. The snapshot excludes symlinks, junctions and submodules.

Both sources use the captured current harness, dependency lock and toolchain.
The declarations in `tooling/measurements/full.toml` and
`tooling/performance.just` select the native host target and recorded Rust
code-generation settings. Inherited Rust flag, compiler-wrapper or target
overrides do not customize these recipes. Edit and review the declarations for
a different measurement environment.

The shared engine discovers complete native inventories on both sources, checks
independent required scientific IDs, and runs both correctness gates before any
timing. The full gate covers `vs_linalg_inputs`, `exact_bench_config`,
`column_basis`, `rational_dot`, `interval_solve` (including its rational oracle),
and `polynomial_bench_inputs`. The non-exact diagnostic runs only
`vs_linalg_inputs`. Each diagnostic measures identical cases on both
revisions, including nalgebra and faer. Peer plots use the current revision
for all three libraries. Both sets of samples remain available in the evidence.

Every case requires 100 samples, mean and median estimates, 95% confidence
intervals and nanoseconds. Host, CPU, architecture, tool versions, dependencies,
source/harness membership and hashes, commands, environments, discovery and
acquisition declarations are retained with the run. Every suite and the non-exact
diagnostic also require a matching RRT `cargo-fingerprint`. It records digests of
Cargo features, profiles, compiler settings, build tools and relevant environment
overrides. Start a fresh acquisition when those inputs change. Historical evidence
keeps its original probe set.

Outputs are `target/bench-reports/full/{run.json,evidence.json,report.md}`.
They survive source export cleanup. Diagnostic outputs are separate from release
promotion. Same-version local comparisons require distinct source identities.

For a shorter comparison of the eight peer metrics, run

```bash
just performance-local-non-exact
```

The non-exact plan measures eight operations across eight dimensions for
la-stack, nalgebra and faer. It covers LU factorization, solve and determinant
with and without factorization, vector dot product, squared 2-norm and matrix
infinity norm. Each revision contributes 192 cases. The pair budgets 51.2
minutes of warmup and sampling at eight seconds per case, excluding compilation,
validation and analysis. The plan lives in `tooling/measurements/non-exact.toml`
and writes a separate `target/bench-reports/non-exact/` bundle.

### Compare Current Code With A Specific Release

The installed explicit-tag mode measures two existing immutable tags:

```bash
just performance-measure "$CURRENT_TAG" "$PREVIOUS_TAG" full
just performance-measure "$CURRENT_TAG" "$PREVIOUS_TAG" non-exact
```

Use `performance-local*` for working-tree changes against the latest release.
Full and non-exact selection uses named declarations. To include an open-ended
report selection, maintain a named declaration using the shared `series.select` contract;
selection never weakens complete sampling or the independent required inventory.

### Iterate Against A Local Saved Baseline

```bash
just bench-save-baseline before vs_linalg
# Make the change, then measure again.
just bench-vs-linalg
just bench-compare before
```

This is exploratory saved-Criterion comparison. It includes added and omitted
rows. Use the release workflow for publishable evidence. Native Criterion
reports remain useful for individual benchmarks.

Discovery uses a private Criterion directory for each suite. RRT leaves any
existing samples untouched and refuses to overwrite
`target/release-benchmark-inventory.json`. For the measurement step, start with
a fresh Criterion directory. Verify the raw samples before running other
benchmarks in that directory.

```bash
just bench-release-inventory
just bench-save-baseline last
just bench-release-check last target/criterion
```

The second argument explicitly selects the root-relative Criterion home.
`tooling/criterion-saved.toml` independently declares required scientific IDs
and their canonical storage paths. Fresh and saved samples must contain the
same exact `benchmark.json`, `estimates.json`, `sample.json` and
`tukey.json` bytes. A shortened discovery inventory or matching samples at
the wrong path are errors.

### Update The README nalgebra/faer Table

After promotion, use the source identity saved during release preparation.

```bash
just performance-readme
```

For current-only releases, the explicit form takes one reviewed tag and commit.

```bash
just performance-readme "$CURRENT_TAG" "$CURRENT_COMMIT"
```

If the preparation record is missing or invalid, publication stops with guidance.
Restore the original owner-held preparation or supply the reviewed assertions.
Both paths reuse the promoted report without repeating measurements.

The canonical README view in `tooling/performance-readme.toml` selects
24 medians for `la_stack_solve`, `nalgebra_lu_solve` and `faer_lu_solve` from
one run. It writes `vs_linalg_solve_median_log.csv` and the corresponding SVG
under `docs/assets/bench/`, preserving the archived LU plots. Missing
dispatcher measurements stop publication. The publisher checks
release eligibility, current source/harness membership and hashes, package and
report release references, and existing-tag artifact identity. The current
release may be prospective; tag-pinned links become available when its reviewed
tag is pushed.

The installed publisher formats and checks the candidate README before replacing
the document and CSV/SVG together. The complete-run payload and evidence envelope
supply provenance links; new publication does not create a redundant plot JSON
sidecar. Original sidecars remain frozen. The table retains recorded intervals,
a confidence legend and the measured library versions.

For plot/CSV-only output, select a named view and input source:

```bash
just plot-vs-linalg "$CURRENT_TAG" "$CURRENT_COMMIT" solve-mean-log retained
just plot-vs-linalg "$CURRENT_TAG" "$CURRENT_COMMIT" solve-median-linear scratch
just plot-vs-linalg "$CURRENT_TAG" "$CURRENT_COMMIT" "$PREVIOUS_TAG" "$PREVIOUS_COMMIT" lu_solve-median-log non-exact
```

View names combine a metric, `mean` or `median`, and `linear` or `log`.
Release scratch and retained evidence support the four `solve` views.
The optional non-exact diagnostic supports 32 views: `det_from_lu`,
`det_via_lu`, `dot`, `inf_norm`, `lu`, `lu_solve`, `norm2_sq` and
`solve_from_lu`, declared under `tooling/plots/non-exact/`. Scratch views consume
the release series run. Retained views work after scratch cleanup. Non-exact
views consume the non-exact scratch pair and use separate
`vs_linalg_non_exact_*` output paths.
There is no implicit input fallback.

Plots preserve scientific coordinates, nanoseconds, the selected statistic
and each series' originating phase. All peer plots use current observations.
Rendering uses existing evidence without measuring or probing the current
host. Independent identity and measurement-policy checks still apply.
README publication additionally requires live source freshness.

### Create The Release Performance Report

After updating the package version:

```bash
just performance-release
```

The recipe fetches tags and prepares independent source assertions before
measurement and report promotion. Preparation checks published tags in version
order and selects the current working tree for measurement. Verify the
printed source identity. Failed preparation stops the recipe before timing. For preparation alone,
`just performance-prepare` uses local tags without measuring. After the report
is promoted, run `just performance-readme` separately to use those saved assertions. No
parent-shell variables are required. README publication never repeats measurements.

Promotion requires the matching series declaration and independent release
eligibility. Diagnostic runs retain their local reports. Successful promotion writes the immutable complete
run, evidence envelope and report under `docs/performance-runs/runs/<id>/`,
and updates the indexes, latest pointer and `docs/performance.md` in a single
publication transaction. Repeated measurements coexist.

Use the first command to promote an existing series run and the second to
render matching retained history.

```bash
just performance-promote
just performance-doc
```

Those commands deliberately select different inputs. An incomplete run
fails `performance-promote`; it never triggers a retained-history fallback.

The completed v0.5.1/v0.5.0 run used the former broad-peer declaration. It stays
frozen under that identity and needs no rerun. Current renderers reject it as
input to the current acquisition policy; rendering requires a matching complete
run after acquisition and promotion. Removing scratch evidence never
selects or relabels a historical run automatically.

Historical reports, plots, CSV/JSON, indexes and immutable complete runs keep
their original bytes and links. The v0.5.0/v0.4.6 comparison lacks the newer
acquisition declaration and is a
frozen record, with no regeneration requirement. Current publication checks
must not be relaxed and missing provenance must not be invented to replay it.
Runs acquired with the current declarations support offline rendering.
Published release assets remain downloadable as original records.

## Output Locations

| Path | Commit? | Owner |
| --- | --- | --- |
| `target/bench-reports/public/` | No | Release preparation, payload, envelope, checkpoint and runtime log |
| `target/bench-reports/full/` | No | Optional paired diagnostic run, envelope and report |
| `target/bench-reports/non-exact/` | No | Separate non-exact scratch run, envelope and report |
| `target/bench-reports/performance.md` | No | Exploratory `bench-compare` report |
| `docs/performance.md` | Yes | Current promoted release report |
| `docs/performance-runs/` | Yes | Immutable complete runs, reports and retained-history indexes |
| `docs/performance/` | Yes | Frozen historical CSV/JSON evidence |
| `docs/archive/performance/` | Yes | Frozen historical reports and maintained study records |
| `docs/assets/bench/` | Yes | Named-view CSV/SVG outputs and frozen original sidecars |
| `target/criterion/` | No | Native raw Criterion output and saved baselines |

The Markdown recipes exclude immutable performance history and the generated
current report from formatting. Keep those exclusions aligned with
`tooling/performance-report.toml`. No historical file is normalized to the
current formatter or regenerated by an adoption check.

## `vs_linalg` Methodology

`vs_linalg` is a per-kernel comparison, not a single aggregate score. Each row
compares one operation for one dimension `D`. Exploratory Criterion reports use
the selected statistic from `target/criterion/d{D}/{benchmark}/{sample}/estimates.json`.
The README table reads median estimates and intervals in nanoseconds from validated
complete-run evidence. Lower is better,
but point-estimate ratios alone are descriptive and do not establish a
statistically supported performance difference. Individual Criterion intervals
describe uncertainty in each timing. For a stronger claim, repeat controlled
trials on compatible workloads and estimate a confidence interval for the
difference or ratio, accounting for any pairing between trials.
For experimental-design background on controlled repetitions and uncertainty,
see [REFERENCES.md](../REFERENCES.md) \[13\]; these workflows do not claim to
implement every recommendation in that study.

The harness calls native crate APIs where they expose the same operation. Where
a peer crate does not expose a matching convenience method, repository-owned
adapter code computes the agreed mathematical kernel inside the timed closure:

| Metric family | la-stack implementation | nalgebra implementation | faer implementation |
|---------------|-------------------------|-------------------------|---------------------|
| One-shot linear solve | `Matrix::solve` | `lu().solve()` | `partial_piv_lu().solve()` |
| Explicit LU factorization and solve rows | Native `Lu` APIs | Native `LU` APIs | Native partial-pivoting LU APIs |
| LDLT/Cholesky factorization and solve rows | Native `Ldlt` APIs | Native `Cholesky` APIs | Native LDLT APIs |
| `det_via_lu`, `det_from_lu` | Native `Lu::det` | Native `LU::determinant` | Harness adapter: product of the U diagonal and permutation sign |
| `det_from_ldlt` / `det_from_cholesky` | Native `Ldlt::det` | Native `Cholesky::determinant` | Harness adapter: product of the D diagonal |
| `dot` | Native `Vector::dot` | Native `dot` | Native `linalg::matmul::dot::inner_prod` |
| `norm2_sq` | Native `Vector::norm_squared` | Native `norm_squared` | Native `squared_norm_l2` |
| `norm2` | Native `Vector::norm` | Native `norm` | Native `norm_l2` |
| `inf_norm` | Native `Matrix::norm_inf` | Harness adapter: maximum absolute row sum | Harness adapter: maximum absolute row sum |

Native faer dot products use the `faer_dot_native` benchmark ID. Historical
`faer_dot` samples measured a repository-owned scalar fused multiply-add loop;
report readers never substitute those samples for the native operation. A saved
baseline without `faer_dot_native` has no native faer dot context.

For v0.6.1, README Table 1 compares la-stack's public `Matrix::solve`
with pivoted LU in nalgebra and faer. All three include factorization and
one solve. The dispatcher uses zero-tolerance LU at every dimension. Its
median runtime was lower than `solve_direct` on all 12 systems in the
[D=2–5 cutoff study](archive/performance/studies/solve-cutoff.md).
[Table 2](#compile-time-solves) measures a different workload
where the compiler knows both inputs.

The optional eight-metric diagnostic uses `la_stack_lu_solve` with
`DEFAULT_SINGULAR_TOL` on both revisions so it can compare releases that
predate `Matrix::solve`. Each `d{D}` group registers one la-stack benchmark
for the complete solve. Keep the two benchmark IDs distinct when reading saved results.

The `norm2`, `norm2_sq`, and `inf_norm` benchmark IDs, including scenario suffixes, are
retained for continuity with saved baselines. The current public methods are
`Vector::norm()`, `Vector::norm_squared()`, and `Matrix::norm_inf()`, which the
benchmark harness calls directly.

The `norm2` family also measures iterative `f64::hypot` and a local copy of
[Delaunay's former scaled norm](https://github.com/acgetchell/delaunay/blob/f7b2182ec93ae4d20237316805aebd271771e5f6/src/geometry/util/norms.rs#L88-L125)
as labeled reference kernels. These
adapter timings are benchmark-kernel comparisons, not claims about the speed of
an identically named public convenience method in every crate. Adapter
implementations are versioned with the benchmark harness, included in the
benchmark-contract digest, and covered by the cross-crate input smoke tests.

The ordinary cross-crate norm row uses positive magnitudes in increasing order,
which changes the running scale at every entry in la-stack's one-pass recurrence.
Additional `norm2` rows cover decreasing magnitudes, repeated scales, sparse
vectors, and finite values spanning normal, subnormal, and zero magnitudes. Those
scenario rows compare only la-stack with the two overflow- and underflow-safe
reference kernels; peer methods whose behavior is not contract-equivalent on the
wide-range input are deliberately excluded. Fixture construction and agreement
checks occur before Criterion's measured closures. Run the focused corpus with
`just bench-vs-linalg-quick norm2_scenario`.

All three crates receive equivalent deterministic inputs for a given dimension:

- matrix entries come from the same strictly diagonally-dominant generator
  (`matrix_entry::<D>`)
- right-hand sides and vector inputs come from the same deterministic vector
  generator
- each benchmark uses `black_box` around inputs and outputs to keep the
  measured operation visible to the optimizer
- the one-shot solve comparison uses direct Criterion
  `bencher.iter` measurement; batching overhead is large enough at D=2 to
  distort both the absolute timing and cross-crate ratio
- precomputed-factor benchmarks pass the factor itself through `black_box`
  before each solve or determinant query, preventing invariant captured factors
  from being hoisted out of the measured closure
- the one-shot solve receives owned fixed-size `black_box` inputs inside the measured
  closure, applying the same complete-operation protocol to la-stack and
  nalgebra
- borrowed operations receive references through `black_box`; in particular,
  `Matrix::norm_inf()` does not copy the matrix inside the measured closure

Use `iter_batched` only when fixture construction is explicitly outside the
scientific quantity being measured. The exclusion must be symmetric across the
compared implementations, documented beside the benchmark, and checked against
direct `iter` in the same binary to show that batching does not materially alter
the reported kernel time or cross-crate ratio.

The integration smoke test `benches/comparison/tests/vs_linalg_inputs.rs` reuses the benchmark
input helpers and verifies that la-stack, nalgebra, and faer agree on the
determinant, solve, dot, Euclidean-norm, squared-norm, and infinity-norm results for every
measured dimension: D=2, 3, 4, 5, 8, 16, 32, and 64. The same focused recipe
also tests exact-benchmark range and deterministic-generator configuration,
column bases, rational dot products, interval solve corpora against a rational
oracle, and polynomial coefficients against independent permutation enumeration:

```bash
just test-bench-inputs
```

Run that test when changing benchmark input construction, adding comparable
kernels, or updating the `faer` or `nalgebra` benchmark dependencies.

The D=8 group also includes la-stack stress rows for a forced LU row swap, a
successful diagonal factorization spanning 112 binary exponents, and a balanced
dynamic-range determinant whose sequential factor product leaves the binary64
range even though the final result is one. These rows keep pivoting,
ill-conditioning, and scaled-product cold paths visible alongside the shared
well-conditioned peer fixture.

Local `lu_solve_{pivoting,dense_ill_conditioned}_d{D}` groups cover the same
eight README dimensions. They measure both complete LU solves and solves from
precomputed factors for all three libraries. The pivoting input cyclically
rotates the baseline matrix rows; the dense input is `J + 2^-16 I`, where `J`
is the all-ones matrix, with 2-norm condition number `1 + D * 2^16`. Both use
manufactured solution references and scaled-residual checks before timing.
The pivoting RHS uses rounded dot products; the dense RHS is exactly
representable. These diagnostic calculations provide no rigorous absolute
rounding-error bound. The groups are
separate from the release-signal registry and README plots.

Run both diagnostic families across all eight dimensions with:

```bash
just bench-vs-linalg '^lu_solve_'
```

To check the runtime cutoff, compare the explicit direct method, pivoted LU
with zero tolerance and the public dispatcher in a single binary.

```bash
cargo bench --locked -p la-stack-comparison --features bench,exact --bench vs_linalg -- \
  '^solve_cutoff_' --noplot --warm-up-time 1 --measurement-time 2 --sample-size 100
```

The diagnostic covers all three input families at D=2–5. Before timing it
checks direct results bitwise against the rounded rational solution and checks
LU and dispatcher results against reference solutions and scaled residuals.
The `exact` feature supplies the reference outside the measured closures.
Reuse of factors remains a separate measurement. Retain LU unless a direct
advantage holds consistently across the input families.

The main comparable metrics are:

- `det_via_lu` — factor the matrix and compute determinant from the LU factor
- `lu` — LU factorization only
- `solve` — solve one right-hand side through the public API, including any factorization
- `lu_solve` — explicitly factor and solve in the optional eight-metric diagnostic
- `solve_from_lu` — solve one right-hand side using a precomputed LU factor
- `det_from_lu` — compute determinant using a precomputed LU factor
- `dot` — vector dot product
- `norm2` — overflow- and underflow-safe Euclidean vector norm
- `norm2_sq` — squared Euclidean vector norm
- `inf_norm` — matrix infinity norm, implemented as maximum absolute row sum

Additional SPD metrics compare la-stack LDLT against faer LDLT and nalgebra
Cholesky:

- `ldlt` / `cholesky` — SPD factorization only
- `ldlt_solve` / `cholesky_solve` — factor and solve one right-hand side
- `solve_from_ldlt` / `solve_from_cholesky` — solve using a precomputed factor
- `det_from_ldlt` / `det_from_cholesky` — determinant from a precomputed factor

Read these as SPD factorization/solve/determinant comparisons, not as identical
algorithm comparisons across all three crates.

The [solve finalization decision](archive/performance/studies/solve-finalization.md) records
why #234 retained the existing result construction after testing all eight
README dimensions. It links the regression tests and current benchmark command.

Optional saved-baseline reports compare local la-stack measurements against
saved samples and can show saved peer timings as context. They do not satisfy
release acquisition. README plots and comparison tables consume the complete
release plan's `solve` suite, using current-phase nalgebra/faer observations.

### Compile-time solves

README Table 2 measures a fixed system known to the compiler. The
[fixture](../benches/comparison/known_system.rs) uses the leading D×D block
of the Quickstart matrix for D=2–5. Multiplying by `[1, …, D]` gives an
exact integer right-hand side. The input tests check the stored equations
and solution bits, including a rational reference with `exact` enabled.
Run the following commands separately on an idle machine.

```bash
cargo test --locked -p la-stack-comparison --features bench,exact --test vs_linalg_inputs
cargo bench --locked -p la-stack-comparison --features bench --bench vs_linalg -- \
  '^const_solve_d[2-5]/' --noplot --save-baseline const382
```

**Runtime use.** Criterion passes the complete array through `black_box` in
both `la_stack_const_solve` and `literal_solution`. These rows measure the
cost of making the values available to a caller, including the benchmark
barrier. A compiler can eliminate this work in other contexts. Three more
rows time la-stack, nalgebra and faer solving the same equations from opaque
runtime inputs. Each includes factorization. All five results are checked
against the known solution before timing. The separate `const_solve_d*`
groups stay outside the release measurements and chart.

**Compilation.** Build la-stack once with default features. The following
command assumes Cargo's default target directory.

```bash
cargo build --locked --release --lib
cargo run --locked -p la-stack-comparison --example compile_solve -- \
  "$(rustup which rustc)" target/release/libla_stack.rlib
```

The [driver](../benches/comparison/examples/compile_solve.rs) runs fresh
compiler processes against the same [consumer](../benches/comparison/compile_probe.rs).
Both variants construct the same inputs, check the result bits and emit
an optimized object. One evaluates `solve_direct` and the other uses the
literal answer. Wall time includes compiler startup and object generation.
It excludes the library build and linking. After one warm-up per variant,
the driver records 40 pairs per dimension, alternating execution order.
Subtract `literal_ns` from `solve_ns` within each pair, then take the median.
The difference estimates the extra cost of one constant in this consumer.

**Table 2 evidence.** The [recorded samples and build identities](archive/performance/studies/const-solve.measurements.json)
come from an Apple M4 Max running macOS 27.3.1 and Rust 1.101.0 on
December 26, 2026. Each Criterion row uses 100 samples and a 95% confidence
interval for its median. The compiler pairs give the following median
differences in milliseconds. Brackets show the 14th and 27th ordered
differences out of 40, a descriptive measure of uncertainty.

- D=2 — 3.91 [3.53, 4.59]
- D=3 — 7.21 [6.02, 8.18]
- D=4 — 22.64 [22.02, 23.16]
- D=5 — 131.73 [131.27, 132.70]

The literal build excludes the solver constant with `#[cfg]`. An earlier
control used `if cfg!(...)` and evaluated the solver in both builds. Those
compiler measurements were discarded. The separate runtime executable had
the same SHA-256 digest before and after the change.

## Exact-Arithmetic Notes

The exact suite includes fixed per-dimension groups (`exact_d{2..5}`), fixed
random-corpus groups, and adversarial-input groups:

- `exact_random_corpus_d{2..5}` — fixed-seed corpora of 50 strictly
  diagonally-dominant random matrices per dimension. Every Criterion iteration
  executes the full corpus in its stable order, so baseline and current
  revisions receive identical workloads. Criterion reports time per complete
  50-input corpus and records throughput in elements.
- `exact_near_singular_3x3` — a 2^-50 perturbation of a singular base matrix;
  forces the direct `BigInt` fallback in `det_sign_exact` and exercises an
  ill-conditioned exact solve.
- `exact_large_entries_3x3` — diagonal entries near `f64::MAX / 2` stress
  `BigInt` growth during Bareiss forward elimination.
- `exact_hilbert_4x4` / `exact_hilbert_5x5` — classically ill-conditioned
  matrices. Both determinant signs clear the floating-point filter. Exact
  values and solves exercise integer scaling across varied exponents.
- `rational_input_d{2..8}` — already-exact, diagonally-dominant rational
  systems. These compare public `RationalMatrix::det_sign`, `det`, and `solve`
  calls with cubic `BigRational` Gaussian references on identical matrices
  and right-hand sides \[7, 11-12\]. After row clearing, determinant and sign
  use direct integer expansions through D=4. Larger determinants use Bareiss
  elimination. The historical `bareiss` IDs measure the public methods,
  including any shortcuts selected by the solver.
- `rational_input_wide{256,1024}_d{2..8}` — wide-component rational groups with
  large positive rational row factors. These retain exact solutions and strict
  diagonal dominance. The solver can cancel these factors across each augmented
  row. These fixtures do not measure unrelated wide fractions or arbitrary
  right-hand sides. See the [row-clearing study](archive/performance/studies/rational-row-clearing.md)
  for fixtures, allocation evidence, focused timing commands, and limitations.

Rational Gaussian determinant and solve references use direct `bencher.iter`,
including their required working copies inside the timed operation. Both
implementations therefore start from borrowed, accepted input and include
workspace preparation and result destruction. Earlier Gaussian measurements
used `iter_batched` and excluded input cloning; do not compare those timings
directly with the current complete-operation measurements. Remeasure both
revisions using the same current harness.

Canonical conversion is a public release workload; determinant implementation
diagnostics remain optional:

- `canonical_conversion_*_d{2..5}` isolates strict and rounded conversion of
  already-canonical vectors. The dyadic, non-dyadic, and wide-component inputs
  are joined by the smallest subnormal, negative half-subnormal, and integers
  immediately below and exactly at the overflow midpoint. Before timing, both
  canonical and raw-array conversions must return the known output bits
  (including negative zero) or the exact typed reason and component index.
  Release acquisition retains all eight input families at D=3 and 5, plus
  dyadic and non-dyadic inputs at D=2 and 4. All four conversion paths run
  for each selected input. The full target exercises every dimension.
- `det4_diagnostic_*` checks determinant values and signs against rational
  Gaussian elimination. Dense, sparse, and singular controls are joined by
  positive/negative nonzero near-singular determinants, mixed row exponents,
  and extreme diagonal entries. The singular and near-singular inputs must
  leave the floating-point sign filter inconclusive. Near-singular determinants
  are independently checked against ±2^-50. Mixed-exponent rows are scaled by
  `2^[900, -1074, 700, -526]`; these exact scales preserve the dense determinant
  while including subnormal entries. Large entries use `f64::MAX / 2` on the
  diagonal and one elsewhere, producing an exact result beyond binary64 range.

These complement the existing LU pivoting and dense ill-conditioned solve
groups at D=2, 3, 4, 5, 8, 16, 32, and 64, plus the exact near-singular,
large-entry, and Hilbert families described above. The local adversarial
diagnostics can be smoke-tested without collecting timing estimates:

```bash
cargo bench --locked --features bench,exact --bench exact -- \
  '^canonical_conversion_|^det4_diagnostic_' --test
```

Allocation evidence for canonical conversion uses a separate test executable:

```bash
cargo test --locked --release --features bench,exact \
  --test canonical_conversion_allocations -- --nocapture --test-threads=1
```

The counting allocator is not linked into Criterion timing executables.

The fixed, random-corpus and adversarial groups share five workloads.
`det_sign_exact`, `det_exact` and `solve_exact` time the corresponding
operations. The other two keep their benchmark IDs across revisions and
include the full solve in each timed iteration.

- `solve_exact_f64_result` calls `solve_exact` followed by `try_to_f64`
  and measures the complete `Result`, including expected conversion errors.
- `solve_exact_rounded_f64` calls `solve_exact` followed by `to_rounded_f64`
  and requires a finite rounded solution.

During setup, the oracle checks both conversions on one exact solution.
The `canonical_conversion_*` groups isolate conversion costs.

Before timing begins, every fixed, adversarial, and corpus input is consumed into
a private-field `ValidatedExactInput` after checks by an independent exact
oracle. Timed and registration helpers accept only that proof-bearing wrapper. A
factorial-time Leibniz determinant over exact rational reconstructions verifies
determinant values and signs, including each direct determinant's certified
absolute bound; exact residuals verify `A x = b`; and
strict/rounded binary64 results are checked for their exact bits, typed reason,
and first failing component. These checks run outside timed Criterion closures.
Any disagreement or unexpected error fails setup instead of becoming an
artificially fast measurement.

The `rational_input_d{2..8}` groups and their wide-component counterparts
are part of the canonical exact release signal for la-stack's public rational
APIs. Their Gaussian reference timings remain optional diagnostics.
New exact comparisons require these groups, with Criterion point estimates and
confidence intervals, in both baseline and current phases. Frozen historical
reports may retain current-only rows with a coverage note and no cross-release
ratio when their baseline predates the rational-input API. Historical reports
whose shared harness predates these groups omit them on both sides; these
historical omissions do not qualify a run for current complete-run publication.

The proof-bearing fixture is therefore a prerequisite correctness gate, not a
claim that every timed sample is revalidated. Criterion closures remain free of
oracle work so their measurements cover only the named operation; the operation
is deterministic for the already-validated input.

The original v0.4.2-to-v0.4.3 report is not library-only evidence for its
headline `det_sign_exact` rows. The v0.4.3 harness routed those calls through an
operation enum and constructed a complete matrix/RHS input inside each timed
iteration, while the saved v0.4.2 samples used direct closures. The current
shared harness borrows a prevalidated input for each measured revision. It also verifies
that the D=2–5 headline fixtures admit a floating-point certificate. Before
v0.6.1, D=5 always used the integer core for the sign. Use a current
shared-harness comparison between supported releases before attributing timing
changes to the library implementation. See the
[paired diagnostic requirements](#release-acquisition-policy).

Archived reports may show rows such as `det_exact_rounded_f64 (vs det_exact_f64)`
or `det_exact_f64_result (vs det_exact_f64)`. Those used the historical lossy
`*_exact_f64` baseline. New comparisons require matching benchmark identifiers;
the pre-v0.4.3 name substitutions have been removed.

The `public` series includes canonical exact-arithmetic
groups because their inputs and execution order are fixed across revisions. Historical
baselines created before the `exact_random_corpus_d*` names were introduced do
not have comparable full-corpus rows, so those rows appear once both sides of a
comparison provide the stable group.

For a current snapshot without a saved baseline, use Criterion’s native reports
under `target/criterion/`.

## Release Notes

Local Criterion baselines are optional during release. For follow-up development
on the same machine, save a baseline under the tag or use the default comparison
name `last`.

```bash
just bench-save-baseline last
```

The durable baseline is derived from the accepted Step 1 local acquisition.
The promoted report is `docs/performance.md`. Follow
[Releasing](RELEASING.md#step-2-publish-after-the-pr-is-merged) to verify the
final clean commit, wait for the tag-triggered draft and stage the original archive.

### Starting an approved benchmark series

Choose a stable, descriptive ID for the series and use `benchmark-series/<id>.toml`.
Keep versions out of filenames, suite names, contract labels and Criterion IDs.
Record the benchmark revision once in `tooling/performance-policy.toml` under
`release.benchmark-version`. Each suite records its own `contract-version` in
the measurement context. RRT checks the series ID and first release across tags.
Paired history requires matching workload IDs and contract labels.
The current-only policy records each tag's contract and permits the inventory
to evolve. For example, v0.6.1 replaces `lu-solve` with `solve` while preserving
the v0.6.0 results under their original IDs.

Use schema 5 for the first participating tag, retain every native scientific gate,
and declare the complete per-suite case IDs in `benchmark-series.workloads`.
Select this declaration in the release, report and README configurations. Set the release order to `version`.
Use current-only README series and provenance for the baseline. Report absolute timings and their uncertainty.
Keep the old archive and use fresh scratch and a distinct owner. Run the normal preparation, acquisition, README and preflight steps.

For successors, keep schema 5, the original series ID and first tag, and the
[current-only policy](https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/docs/REUSING_BENCHMARKS.md#choosing-a-history-policy-for-a-successor).
Use the archived report and its recorded compiler, dependencies and host to
understand the original release. To isolate a code change, use a paired
diagnostic with the same compiler, inputs, harness and host for both revisions.
Changing the compiler between runs can also change the generated code and timings.

### Hosted Release Verification

Staging attaches the exact crate, policy, frozen acceptance and canonical benchmark archive.
The checkout-free retrieval job in `release-benchmarks.yml` receives those assets by their original IDs and digests.
The read-only verification job checks the original acquisition and native acceptance at the exact tag.
The final checkout-free job confirms that the live draft still contains the reviewed inventory.
The dispatch receipt supports recovery after a lost response. The published-event workflow then freezes
the immutable release identity. Crates.io approval checks the original acceptance and the reproduced crate on each side of deployment approval.

There is no hosted measurement budget. Local sampling remains 100 samples,
100,000 resamples, 95% confidence, 3-second warmup and 5-second measurement.
See the [release acquisition policy](#release-acquisition-policy) for the
current workload counts and nominal timing budget. Resume uses the original
checkpoint and preserves the provenance of completed suites.

The candidate archive retains `evidence/run.json`, its evidence envelope,
current Criterion files and `reuse.json`. Final acceptance distinguishes the
original measured source from the final release commit. Original local host,
session and timestamps remain authoritative.

Previously published suite archives remain readable through shared extraction
and saved-sample verification. Run `bench-release-inventory` to discover
cases and write a local inventory. Use
`bench-release-check` to verify the raw files in an existing saved baseline.

### Validate The Release Workflow

For workflow changes, run the applicable gates:

```bash
just lint-config
just python-ci
just markdown-ci
just doc-check
```

Consumer fixtures exercise actual trusted workflow blocks, native Just argument
transport, exact asset/attempt selection, capture and staging retries, full
candidate verification and unchanged raw bytes. Synthetic samples establish
workflow behavior, not performance. Native platform CI and a real maintainer
dispatch remain separate operational evidence.

Every dispatch uses a real release and authenticated owner assertions. No test
uploads artifacts or obtains registry credentials. Preserve local checkpoints and owner records.
For **Verify published GitHub release**, preserve the original attempt and
[reconcile a failure before upload](RECOVERING_RELEASES.md#recover-github-publication).
For a registry dispatch, follow the [crates.io recovery procedure](RECOVERING_RELEASES.md#recover-cratesio-publication)
to determine whether the original dispatch can be retried.
