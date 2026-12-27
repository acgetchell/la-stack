# Code Organization

Module, feature, and file-placement guidance for the published Rust library and
its unpublished comparison-benchmark package.
Read [AGENTS.md](../AGENTS.md) for agent rules and use the
[contributor workflow](../CONTRIBUTING.md) for setup and validation commands.

## Contents

- [Library modules](#library-modules)
- [Feature boundaries](#feature-boundaries)
- [Tests and examples](#tests-and-examples)
- [Benchmarks and support tooling](#benchmarks-and-support-tooling)
- [Documentation owners](#documentation-owners)

## Library modules

`src/lib.rs` wires private implementation modules and public re-exports. It
also owns the documentation-only `guide` module, the private README doctest
mirrors, and the public prelude. Import common workflows with
`la_stack::prelude::*` or select individual items from `la_stack`.
The custom filter coefficients `ERR_COEFF_2`, `ERR_COEFF_3`, and `ERR_COEFF_4`
require explicit crate-root imports. There is no `src/main.rs`.

Declare multi-file modules inline in [`src/lib.rs`](../src/lib.rs) and group
their implementations by responsibility. For example, `src/matrix.rs` owns
finite storage, while `src/determinant/` implements determinant methods on
`Matrix` and supplies the diagonal product shared by LU and LDLT.
The direct solver in `src/solve/` uses exact determinant sums to round each
solution component once. The `determinant`, `exact`, `rational`, and `solve`
modules are private. Their public types, traits, and functions remain
available at the crate root.

| Module | Owns |
|--------|------|
| [`src/angle.rs`](../src/angle.rs) | `VectorAngle` slice extension trait, direction scaling, and the shared unsigned-angle kernel |
| [`src/column_basis.rs`](../src/column_basis.rs) | `column_basis` and `ColumnBasis<R, C>`, provisional rectangular column selection with explicit absolute tolerance |
| [`src/determinant/certificate.rs`](../src/determinant/certificate.rs) | `DeterminantSign`, `DeterminantWithErrorBound`, and the certified nonzero sign test |
| [`src/determinant/det5.rs`](../src/determinant/det5.rs) | 5×5 shared-minor expansion, absolute error bound, and guards for direct evaluation, sign filtering, and LU dispatch |
| [`src/determinant/direct.rs`](../src/determinant/direct.rs) | `Matrix` determinant methods, closed forms and bounds through 4×4, 5×5 dispatch, adaptive sign filtering, and LU fallback |
| [`src/determinant/replay.rs`](../src/determinant/replay.rs) | Fixed-size signed Leibniz sums for order-five determinant fallback, Cramer solves and singularity checks |
| [`src/determinant/scaled_product.rs`](../src/determinant/scaled_product.rs) | Diagonal products for triangular matrices and factorizations, and the exact product shared with 5×5 replay |
| [`src/error.rs`](../src/error.rs) | `LaError` and typed singularity, non-finite, positive-semidefinite, tolerance, factorization, arithmetic-operation, and exact-conversion categories |
| [`src/exact/bareiss.rs`](../src/exact/bareiss.rs) | Fraction-free elimination for determinants and augmented systems |
| [`src/exact/conversion.rs`](../src/exact/conversion.rs) | `ExactF64Conversion`, strict representability, and nearest-even rounding |
| [`src/exact/decomposition.rs`](../src/exact/decomposition.rs) | Lossless binary64 decomposition, row content, and integer scaling |
| [`src/exact/determinant.rs`](../src/exact/determinant.rs) | Exact determinants, direct integer expansions, and the integer fallback for determinant signs |
| [`src/exact/modular.rs`](../src/exact/modular.rs) | Modular elimination, bounded rational reconstruction, and exact residual checks shared by both exact solve APIs |
| [`src/exact/solve.rs`](../src/exact/solve.rs) | `Matrix::solve_exact`, the shared integer solver, back-substitution, and solution rescaling |
| [`src/exact/test_support.rs`](../src/exact/test_support.rs) | Shared test fixtures, independent binary64 lifting, and error assertions |
| [`src/gram.rs`](../src/gram.rs) | Fixed-size Gram construction from vector dot products |
| [`src/interval.rs`](../src/interval.rs) | Interval scalars including direct division, matrices, determinant-sign certification, and linear solution enclosures |
| [`src/ldlt.rs`](../src/ldlt.rs) | Unpivoted `Ldlt<D>` factorization for exactly symmetric positive-definite matrices, solves, and determinants |
| [`src/lu.rs`](../src/lu.rs) | Partially pivoted `Lu<D>` factorization, solves, and determinants |
| [`src/matrix.rs`](../src/matrix.rs) | `Matrix<D>`, finite storage, accessors, infinity norm, symmetry checks, and LU and LDLT entry points |
| [`src/norm.rs`](../src/norm.rs) | Borrowed-slice `norm_factors`, shared coordinate validation, and exact range checks for vector norms, matrix row sums and scaled symmetry tolerances |
| [`src/polynomial.rs`](../src/polynomial.rs) | Canonical `SparsePolynomial` coefficients, explicit determinant budgets, and the exact column-subset kernel through order eight |
| [`src/rational/fraction.rs`](../src/rational/fraction.rs) | Canonical rational inputs, fraction arithmetic, and verified ratios of wide integers |
| [`src/rational/gcd.rs`](../src/rational/gcd.rs) | Shared integer GCD for rational arithmetic, with stack storage for up to 64 words per operand and heap storage for larger operands |
| [`src/rational/matrix.rs`](../src/rational/matrix.rs) | `RationalMatrix<D>`, denominator clearing, determinants, and triangular and general solves |
| [`src/rational/vector.rs`](../src/rational/vector.rs) | `RationalVector<D>`, exact dot products, and the checked `rational_dot` slice adapter |
| [`src/rounding.rs`](../src/rounding.rs) | Shared binary64 rounding primitives for certificates, exact products and sums |
| [`src/solve/direct.rs`](../src/solve/direct.rs) | One-shot runtime `Matrix::solve`, compile-time `Matrix::solve_direct` and first missing exact pivot |
| [`src/solve/quotient.rs`](../src/solve/quotient.rs) | Nearest-even rounding of a ratio of exact determinant sums |
| [`src/tolerance.rs`](../src/tolerance.rs) | Validated singular-tolerance policy |
| [`src/vector.rs`](../src/vector.rs) | `Vector<D>`, finite storage, reductions, norms, and certified scalar results |

Keep shared arithmetic invariants in the lowest owning module and expose public
items through `src/lib.rs`. Mathematical derivations and algorithm references
belong in [Mathematical basis](mathematical_basis.md) and
[REFERENCES.md](../REFERENCES.md).

## Feature boundaries

The [Cargo manifest](../Cargo.toml) owns feature and dependency declarations.

- **`exact`** gates `src/exact/`, `src/polynomial.rs`, `src/rational/`, their additional tests,
  exact guides, and exact-arithmetic examples. It enables `det_exact()`,
  strict `det_exact_f64()`, rounded `det_exact_rounded_f64()`,
  `det_sign_exact()`, and `solve_exact()` for finite binary64 inputs, plus
  the rational-input types.
- The default prelude exports `DeterminantSign` and `DeterminantWithErrorBound`.
  The `DeterminantWithErrorBound::certified_nonzero_sign()` method is a `const fn` with no
  optional dependencies.
- `det_sign_exact()` is infallible for finite-by-construction `Matrix` values.
  Exact-value, conversion, and solve APIs retain their genuine scale,
  representation, and singularity failures.
- `Matrix::solve_exact()` and `RationalMatrix::solve()` both return a
  `RationalVector`. `ExactF64Conversion` provides strict `try_to_f64()` and
  rounded `to_rounded_f64()` on the solution or an existing exact determinant.
  Feature-gated re-exports include `ExactF64Conversion`,
  `RationalMatrix`, `RationalVector`, `BigInt`, `BigRational`, `FromPrimitive`,
  `ToPrimitive`, and `Signed`.
- Typed error categories, including `UnrepresentableReason`, remain available
  without `exact`; matching errors must not require optional arithmetic
  dependencies.
- The scaled `BigInt` determinant core uses direct expansions for D≤4 and
  fraction-free Bareiss elimination for D≥5. For D≤5, `Matrix::det_sign_exact()`
  tries the default sign filter first. `RationalMatrix::det_sign()` uses the
  integer core directly.
- `RationalMatrix::solve()` uses direct substitution for triangular systems,
  including row permutations. Otherwise it clears row denominators and uses
  the same [integer solver](../src/exact/solve.rs) as `Matrix::solve_exact()`.
  The solver uses Cramer's rule for D=2. For other dimensions with wide
  coefficients it can return a modular reconstruction after verifying full
  rank and a zero residual. The fallback uses fraction-free Bareiss elimination
  with first-nonzero pivoting and integer back-substitution.
- **`bench`** gates benchmark targets and selected fixture tests. It adds no
  library dependencies. Cargo can build Criterion and its native `alloca`
  dependency for test and example targets even when `bench` is disabled.
  Nalgebra and faer belong only to the unpublished
  `la-stack-comparison` package under `benches/comparison`, so exact benchmark
  builds do not compile either peer library. Its `bench` feature includes
  `peers`, which can run the original peer metrics alone on earlier revisions.

## Tests and examples

- Rust unit tests live in inline `#[cfg(test)]` modules alongside their implementations under `src/`.
- `tests/direct_solve.rs` checks const solves, runtime dispatch, allocation counts,
  exact singularity and rounding boundaries against analytical and rational references.
- `tests/interval_solve.rs` owns D=1–6 solution and consumer-equation enclosures,
  typed fallback regressions, allocation evidence, and benchmark fixture gates.
  `tests/common/interval_solve_oracle.rs` owns its independent rational
  Gauss-Jordan oracle. `tests/proptest_interval.rs` checks scalar rounding
  and determinant enclosures against exact rational values.
- `tests/bench_utils.rs` checks the shared benchmark helpers' success and panic
  behavior once across the workspace.
- `tests/norm_factors.rs` checks spherical directions and ratios, zero length,
  indexed errors and allocation-free reduction beyond matrix dispatch.
- `tests/proptest_*.rs` covers angles, matrix, vector, factorization, exact, rational,
  interval, and Gram properties. Exact and rational suites require `exact`.
- `tests/scaled_product_determinants.rs` checks triangular, LU and LDLT determinants
  for overflow, balanced extreme factors, signed underflow and subnormal rounding.
- Other `tests/*.rs` suites cover regressions, API contracts, allocation
  behavior, conversion boundaries, and benchmark inputs. Shared property-test
  configuration lives in `tests/common/`.
- `tests/vector_angles.rs` owns independent analytical angle regressions,
  typed operand/shape errors, and allocation evidence. `tests/angle_bench_inputs.rs`
  runs the independent fixture gates shared with the angle benchmark.
- `tests/rational_allocations.rs` checks allocation-free storage extraction,
  verifies that rejecting a shared denominator adds no allocations, and records
  allocation evidence for row clearing and dot products.
- `tests/rational_structured_solve.rs` checks triangular solves against the
  independent Gaussian reference, exact residuals, and typed singularity metadata
  through D=8, including arbitrary row permutations and wide rational inputs.
- `tests/rational_dot.rs` checks exact dot identities, shape and denominator
  rejection, and basis/objective vector sizes through 22 and beyond.
- `tests/polynomial_determinant.rs` checks canonical terms, independent dense
  permutation expansions, cancellation, row swaps, budgets and exponent limits.
  `tests/polynomial_bench_inputs.rs` verifies lifted coincident-point fixtures
  and repeated rows through order eight against a sparse permutation oracle.
  `tests/proptest_polynomial.rs` checks exact determinant row scaling.
- `tests/column_basis.rs` checks rectangular numerical rank, scaling, pivot
  ordering, typed failures, and shared-face affine constraints through 6D;
  exact-feature checks independently certify the selected square minors.
- `benches/comparison/tests/vs_linalg_inputs.rs` checks the shared comparison
  fixtures. `just test-bench-inputs` and the full CI test pass include both
  workspace packages.
- `tests/semgrep/` contains deliberate static-analysis fixtures, not ordinary
  runnable API examples.
- Python tests live under `tests/tooling/` and run with pytest through
  `just test-python` or the aggregate validation workflows.
  `conftest.py` isolates Git settings once per pytest worker session.
  Child processes inherit those settings.
  `support_checkout.py` copies selected inputs and builds disposable Git histories.
  `support_evidence.py` owns shared provider fixtures and the subprocess verifier
  bootstrap. The toolchain integration tests verify the installed supplier against the manifest and lockfile.
- `examples/` contains complete runnable workflows. README mirrors and public
  guide doctests live in `src/lib.rs`.
- `tooling/examples.toml` owns the Cargo example package, feature overrides and
  time budgets. The shared runner discovers every binary example from metadata;
  executable numerical assertions stay in `examples/`.
- `examples/column_basis.rs` demonstrates full and partial rectangular column
  selections with explicit absolute tolerances and a rank check before extracting a minor.
- `examples/interval_solve.rs` demonstrates zero-free division and reciprocals,
  an analytical solution enclosure, and the two typed solve fallback cases.
- `examples/polynomial_determinant.rs` demonstrates exact cancellation, borrowed
  leading coefficients and typed work-budget exhaustion.
- `examples/rational_input_5x5.rs` demonstrates an exact rational solve and exact
  objective evaluation with prepared vectors and checked borrowed slices.
- `examples/vector_angles.rs` demonstrates fixed-vector and borrowed-slice angles,
  independent magnitude scaling, and subnormal separations.

Use [Testing guidance](dev/testing.md) for dimension coverage and test design,
and [Documentation guidance](dev/docs.md) for executable-example ownership.
Standalone integration and support-tool tests belong under the owning package's
`tests/` directory; inline Rust unit tests and doctests stay with their code.
`tests/__init__.py` lets the Python consumer tests import shared fixtures from `tests.tooling`.
`tooling/` contains configuration consumed by the installed tooling.

## Benchmarks and support tooling

`benches/public_api.rs` owns public construction, storage, mutation, symmetry,
direct determinant certificates, interval determinant and exact scalar conversion
workloads at D=2–5 where applicable. Kernel operations keep their existing owners.
`benches/` contains Criterion suites for angles, exact arithmetic, Gram construction,
intervals, linear forms, structured rational solves, and nalgebra/faer comparisons. Helpers under
`benches/common/` own fixture and oracle validation. Each benchmark or test
imports the private modules it uses. Shared helpers have crate-level visibility.
`benches/exact.rs` times the direct determinant, its bounded estimate and the
adaptive exact sign for D=2–5. It shares `benches/common/exact.rs` with
`tests/exact_bench_config.rs` so both use the same validated inputs.
`benches/common/gaussian.rs` provides the rational Gaussian determinant shared
by interval properties and the rational checks in `benches/common/rational_oracle.rs`.
`benches/common/leibniz.rs` shares the independent Leibniz determinant and
strict binary64 conversion checks between exact properties and benchmark fixtures.
`benches/common/baseline_matrix.rs` supplies the same diagonally dominant
matrices and right-hand sides to `exact` and `vs_linalg`. Exact benchmark helpers
accept only `ValidatedExactInput` after independent validation outside timing.
Adversarial groups include near-singular, large-entry, and Hilbert inputs.
`benches/common/angle.rs` owns the independently checked angle and norm fixtures
and the stable angle comparison kernel. `benches/angle.rs` separates prepared
vectors, borrowed slices and construction costs, and times `norm_factors`.
`benches/common/canonical_conversion.rs` supplies conversion fixtures to the
exact benchmark and allocation tests. `benches/common/exact_diagnostics.rs`
owns the determinant diagnostics.
`benches/common/structured_solve.rs` owns the structured rational fixtures.
The fixtures, exact solve regressions and optional algorithm diagnostics share
the independent Gaussian solver in `benches/common/rational_solve.rs`. `benches/rational_solve.rs` separates
construction, prepared solves, and full runtime-dispatch adapter costs;
`tests/exact_bench_config.rs` includes its independent fixture gates.
`benches/common/interval_solve.rs` owns the deterministic D=1–6 solve corpora.
`benches/interval_solve.rs` measures 32-system batches and reports certification counts
outside timing. Division and solve rows belong to default-feature release
acquisition, with `tests/interval_solve.rs` providing the independent rational gate.
`benches/column_basis.rs` and `benches/rational_dot.rs` own the rectangular
selection and exact reduction benchmarks, with analytical fixture checks before
timing. Both targets belong to release acquisition in their respective feature selections.
`benches/polynomial.rs` measures exact sparse determinants for coincident lifted
points through order eight. `benches/common/polynomial.rs` owns the independently
validated fixtures. These rows belong to exact-feature release acquisition,
with `tests/polynomial_bench_inputs.rs` checking every coefficient independently.

The root package is the default workspace member. `benches/comparison/Cargo.toml`
owns the `vs_linalg` target at `benches/vs_linalg.rs` and its input test. Select
it with `just bench-vs-linalg` or Cargo's `-p la-stack-comparison`. Both packages
inherit the root workspace lints and share the lockfile and target directory.

`benches/comparison/known_system.rs` supplies the Quickstart matrix and its
leading blocks to the `const_solve_d*` diagnostics and input tests.
`benches/comparison/examples/compile_solve.rs` runs paired compilations of
`benches/comparison/compile_probe.rs` against a prebuilt library. These
measurements stay separate from the release chart.

The [Benchmarking guide](BENCHMARKING.md) owns benchmark commands, methodology,
baselines, output locations, and report promotion. The [Tooling guide](../tooling/README.md)
owns the performance declaration inventory, consumer-test scope, and recipe ownership.
The pinned `research-repo-tools` dependency
owns changelog generation, normalization, minor-series archiving, note lookup,
and tag preparation through its CLI. Consumer identity and dependency-body policy
stay in `[tool.research-repo-tools.changelog]` in `pyproject.toml`, with
formatting in `changelog-rumdl.toml`; no common template is copied locally.
Focused integration checks live in `tests/tooling/test_changelog_integration.py`.
The installed CLI resolves omitted prospective dates from `CITATION.cff`, as
declared by `changelog.date-source`. Generation and preview do not update
citation metadata or use a clock.
The same dependency owns CodeRabbit review orchestration through thin Just
wrappers. `tests/tooling/test_review_integration.py` owns consumer wiring checks
with local stubs; the [contributor review workflow](../CONTRIBUTING.md#coderabbit-review)
owns prerequisites and invocation policy.
The [justfile](../justfile) owns executable development workflows.
Shared complete-inventory Python and file runners own discovery and bounded
execution; repository lint policy and archive exclusions stay in the recipes
and native tool configuration. The [capability inventory](../tooling/README.md#shared-capability-adoption)
records the shared package's development and release responsibilities. The installed
CLI verifies the Semgrep scanner in the locked Python 3.15 environment.

`osv-scanner.toml` owns temporary advisory-specific dependency exceptions, and
`.gitleaks.toml` owns the historical identifier exception. RRT verifies retained
Criterion statistics against the scanned run and evidence envelope. Their rationale
and review policy belong in [Security Checks](../SECURITY.md#security-checks).

The shared package also owns managed tool installation, verification, and update
implementation. `pyproject.toml` opts into the shared Python and Rust versions.
`.python-version`, `rust-toolchain.toml` and the root Cargo workspace MSRV
mirror those versions. `tests/tooling/test_toolchain_integration.py` checks
the exact supplier source, lock and installed identity,
alongside actual recipe sequencing and native managed execution. The
`.github/actions/setup-tools/action.yml` composite synchronizes the locked
package and exports verified paths for CI. Release callers disable its caches.

`.github/actions-allowlist.json` owns approved action identities for local
validation. `.github/action-updates.toml` separately owns coupled update targets
and offline pin consistency across workflows and composites. RRT's
`toolchain.supplier-workflows` in `pyproject.toml` couples the Dependabot
approval job to the published Python release.
Historical payloads under `.github/settings/` describe
live GitHub settings separately; consult the
[configuration guide](dev/MANAGING_CHANGES.md#dependabot-approval-configuration) before applying them.

Release metadata, version checks, Markdown line checks and Semgrep scans
also belong to the shared CLI. Consumer policy stays in
`pyproject.toml`; `tests/tooling/test_maintenance_integration.py` verifies the
actual release selectors and preservation of scientific evidence.
`tests/tooling/test_cargo_update_integration.py` exercises native dependency
upgrades and coupled exclusions against a disposable local registry.

The shared package also owns process discovery, captured/live execution, exact
byte transport, CPU metadata, diagnostics, and zizmor authentication. Consumers
call its public process API directly. Shared Criterion estimates replace local
timing wrappers. Tests use shared Just inspection and retain scientific
selection and consumer policy checks.

Performance consumers use shared Criterion parsing and estimate/comparison
validation, digest verification, archive extraction, byte-preserving document
sections, and multi-file transactions. Shared rendering produces complete-run
reports, coordinate SVG, timing CSV and document tables. Historical artifact
bytes and fingerprint framing remain frozen and readable directly. The shared package
owns common-harness orchestration, completeness, worktrees, complete run retention,
validated latest selection, and transactional report publication.
Its `RunTableStyle` API owns compact README table formatting; the consumer selects
dimension headings, intervals below timings and a common confidence legend.
The public series reports absolute timings for each release.
Generic parsing, staging, and rollback tests belong upstream; local
tests verify the scientific and retained-artifact integration boundaries.

Hosted Dependabot approvals use the pinned shared
GitHub workflow; the [configuration guide](dev/MANAGING_CHANGES.md#dependabot-approval-configuration)
owns settings and deployment verification.

`tooling/criterion-inventory.toml` declares optional saved-baseline list commands and
independent public API coverage. `tooling/criterion-saved.toml` declares
complete saved-sample requirements. Shared discovery and saved-sample APIs own
inventory parsing and exact raw-file verification. The shared package also owns
suite-scoped verification, provenance, packaging and complete archive assembly.
RRT tests legacy archive compatibility. The consumer tests in
`tests/tooling/test_release_baseline.py` cover la-stack's independent inventory,
saved samples, and attachment workflow. Release archives reuse accepted local evidence.

`tooling/performance.just` declares native Cargo discovery, correctness gates
and measurements. [The public benchmark declaration](../benchmark-series/public.toml)
owns the v0.6.0 series, seven suite contracts, workload IDs, source and harness
inputs, probes, environment and sampling. Each release verifies the series history and measures only the current
revision, including all 16 LU peer cases. `tooling/performance-policy.toml`
is the independent scientific catalog used by consumer acceptance tests.
`tooling/measurements/{full,non-exact}.toml` owns optional paired diagnostics.
Each uses identical cases on both revisions. The full diagnostic follows
the release inventory and produces a local report. The shorter diagnostic
selects eight shared operations and plots peers from the current revision.
The root `dependency-sources.toml` declares Python/Cargo release ownership for
shared dependency validation and is included in benchmark harness inputs.
The [archived workload review](archive/development/benchmark-workload-review.md) records the scientific
selection argument and historical supplier contract findings;
it does not replace the independent case catalog.
The [archived candidate review](archive/development/benchmark-candidate-review.md) records the independent
release-ordering and trust review for resume and acquisition reuse. The
release guide owns the implemented operational procedure.

`tooling/performance-report.toml` binds release eligibility to
`benchmark-series/public.toml` and owns the current report and immutable history.
`tooling/performance-readme.toml` declares the canonical README view, formatter,
freshness checks and tagged evidence links. Static named configurations under
`tooling/plots/{retained,scratch}/` use that public series for `Matrix::solve` with
mean/median and linear/log choices. `tooling/plots/non-exact/` retains eight diagnostic metrics.
All views require explicit input ownership.

`tooling/performance-release.toml` declares independent preparation storage and
the measurement, report and README policies. Installed `performance prepare`,
`release` and `readme` commands own those separately retriable phases.
RRT's `performance release --owner` and `performance capture` commands own acquisition,
checkpoint recovery and pre-promotion capture. RRT also owns final acceptance, archive derivation and staging.
The hosted benchmark workflow uses RRT to verify the staged archive and crate against the original dispatch and signed CI artifact.
`tests/tooling/test_candidate_transfer.py` exercises the deployed benchmark fetch step with the original dispatch and selected asset IDs.
`tests/tooling/test_release_flow.py` exercises canonical dispatch and automated
draft preparation through the installed shared API. `tests/tooling/support_workflow.py`
reads workflow declarations and walks Just recipe prerequisites. `tests/tooling/test_validation_graph.py`
checks parallel/serial validator ownership, shared setup, failure propagation
and the managed compilation-cache boundary.
`tests/tooling/test_release_context.py` checks that acquisition selects the same external directory as the release workflow.
Working-tree measurements include nonignored untracked regular files.
`tests/tooling/test_performance_workflow.py` exercises actual recipes and
scientific policy. Shared failure matrices remain upstream.

Original artifacts, including the v0.5.0/v0.4.6 complete run, remain frozen
without regeneration or invented acquisition records. New complete runs
support offline rendering through the declared eligibility policy.

The Python 3.15 `dev` group owns Semgrep alongside the other development
tools. The shared package declares the supported scanner range. The native-wheel
requirement and compatibility overrides live in `pyproject.toml`. Local scans,
shared fixture validation and hosted SARIF use the same scanner from `uv.lock`.
The `semgrep` recipe selects production inputs including ordinary Rust and Python
tests. The root `.semgrepignore` keeps those tests visible to native scans.
RRT supplies shared workflow rules and fixtures. `just semgrep-test` checks them
alongside the project rules in `semgrep.yaml` and cases under `tests/semgrep/`.
`tests/tooling/test_semgrep_integration.py` exercises the
locked fixture command and its failure statuses. Git-ignored dependencies, environments, caches, and build
outputs remain outside production scans.

`.github/workflows/ci.yml` owns native checks, default, exact and all-feature Cargo dry-runs and
signed main-push validation evidence. `tooling/release-evidence.toml` supplies
native/Cargo and signer policy to the installed verifier;
`tests/tooling/test_release_evidence.py` owns its provider-boundary regressions.
`tooling/release-assets.toml` declares the draft-target identity for the installed
`release-assets` recipe. Privileged benchmark jobs continue to use installed
asset commands from `RUNNER_TEMP`, without executing checkout code.
`.github/workflows/release-benchmarks.yml` retrieves the draft assets without a checkout,
verifies the original archive in a read-only job and confirms the live draft
inventory in a separate checkout-free job.
`.github/workflows/prepare-release.yml` owns tag-triggered read-only native
evidence inspection and isolated draft creation. Its authenticated inert handoff
and durable journal use the installed draft API; no local creation engine exists.
`tooling/draft-receipt.toml` declares the original tag-push workflow and required
receipt-producing jobs/steps for the installed retrieval API.
The [integration reference](dev/release-flow-integration.md) maps command/validation
ownership, cache boundaries, and release handoffs.
`.github/workflows/publish-crates.yml` reproduces the signed crate and checks the immutable event receipt before and after deployment approval.
`.github/workflows/verify-release.yml` records the original published event. The publishing declaration
in `pyproject.toml` selects `la-stack`, native checks, the crate and the Criterion archive;
shared release gates own generic identity, ancestry and registry checks.
`tests/tooling/test_release_publishing.py` owns installed-package consumer checks
and upload-barrier tests. The [release guide](RELEASING.md) covers publication
and registry verification. The [recovery guide](RECOVERING_RELEASES.md) covers
account setup and interrupted releases.

## Documentation owners

Use [Documentation guidance](dev/docs.md) for README, references, mathematical
background, rustdoc, and generated-file ownership. Focused operational rules
live in `docs/dev/`; human setup and validation guidance lives in
[CONTRIBUTING.md](../CONTRIBUTING.md). [Migrating](MIGRATING.md) owns upgrade
instructions by version. [Releasing](RELEASING.md) owns the maintainer procedure.

[Managing changes](dev/MANAGING_CHANGES.md) owns Git and GitHub procedures.
[Measuring coverage](MEASURING_COVERAGE.md) owns local and CI coverage execution.
The generated [performance report](performance.md) records measured results;
[Benchmarking](BENCHMARKING.md) owns the commands that produce and compare them.
The [legacy benchmark index](performance/README.md) lists frozen local
datasets. Historical tooling decisions belong in the
[development review archive](archive/development/README.md). Completed optimization studies belong under
[archived performance studies](archive/performance/studies/README.md).
The [Rust 1.99 study](archive/performance/studies/rust-1.99.md) owns the compiler
migration baseline and its retained measurements; it is separate from generated
release-to-release reports.
The [interval and certified-reduction study](archive/performance/studies/interval-reductions.md)
owns the #247/#248 same-toolchain comparisons and downstream adoption evidence.
The [vector-angle study](archive/performance/studies/vector-angles.md) owns the
#249 formulation decision, comparative timings, and retained source provenance.
The [sparse vector-angle study](archive/performance/studies/sparse-vector-angles.md)
owns the #287 shared-zero optimization, dense controls, and retained evidence.
The [triangular rational solve study](archive/performance/studies/rational-triangular.md)
owns the #246 Rust 1.99 baseline, adapter/kernel comparisons, and retained evidence.
The [exact determinant row scaling study](archive/performance/studies/exact-row-scaling.md)
owns the row-local scaling comparison, exponent-spread diagnostics, and workload tradeoffs.
The [exact solve normalization study](archive/performance/studies/exact-solve-normalization.md)
owns the shared-denominator back-substitution comparison and diagonal controls.
The [solve dispatch study](archive/performance/studies/solve-cutoff.md) records the
runtime comparison of direct solves, pivoted LU and `Matrix::solve` for #382.
The [compile-time solve measurements](archive/performance/studies/const-solve.measurements.json)
record the separate compiler and runtime samples for README Table 2.
The [algebraic floating-point study](archive/performance/studies/algebraic-float.md)
owns the #250 numerical/performance experiment and its raw evidence.

The [validation index](validation/README.md) maps arithmetic contracts
to independent tests and owns dated validation decisions and their limitations.
The [algebraic floating-point decision](validation/algebraic-floating-point.md)
records rejection and the maintainer's closure of unperformed prototype work.
Mathematical guarantees remain in `mathematical_basis.md`; performance archives
retain measurement data and experimental sources.

When adding, removing, renaming, or moving files, update the applicable ownership
rows here. Prefer links to the detailed owner over copying its procedure into
this map or `AGENTS.md`.
