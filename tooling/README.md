# Tooling

The installed `research-repo-tools` package owns common development and
performance tooling. The exact supplier pin lives in `pyproject.toml` and
`uv.lock`. This dependency-only environment has no local
Python distribution or console entry points. Declarative release policies select
the native Cargo gates; shared tooling is not copied into this repository.

## Setup and validation

Use `just setup`, then `uv run --locked` for Python commands. Python 3.15
runs the shared package, Semgrep and the consumer tests in `tests/tooling/`.
The toolchain opts into `inherit-python`, `inherit-rust` and `inherit-rust-msrv`.
RRT supplies the development Python minor, Rust channel and workspace MSRV.
The isolated release bootstrap and citation validator read `.python-version`.
Use `just tools-check` to detect drift and preview adoption with
`uv run --locked --group dev research-repo-tools toolchain adopt --dry-run`.
`just python-check` delegates formatting, lint and strict types to the shared
complete tracked/nonignored Python inventory, including static-analysis fixtures.
The `research-repo-tools[python-tools]` extra owns the pytest, Ruff and Ty
versions. `toolchain.inherit-python-tools` verifies declarations, the locked
development graph and executable versions. Local lint rules remain in this
repository; the `dev` group does not carry competing tool pins.
`just test-python`
runs every installed-package integration test with four isolated pytest workers,
work-stealing scheduling and no worker restarts. Set `LA_STACK_TEST_WORKERS=0`
for serial diagnosis or another fixed count to bound local resource use. The
slowest test durations are reported; assertions and test selection are unchanged.
`just ci` is the final
repository validation. Native Linux, macOS and Windows CI is required for
adoption; local macOS results do not establish the other platforms.

After shared setup and fast policy checks, `just ci` overlaps Python consumer
tests with a single sequential Cargo lane. `just --jobs 1 ci` preserves serial
execution. No measurement recipes join either lane. Ordinary CI caches uv dependencies
and managed Cargo compilation. The Cargo cache key includes the OS, architecture and
exact tool declarations. Release jobs disable both caches. See
[validation integration](../docs/dev/release-flow-integration.md).

For subprocess fixtures, run Bash and Python source from files, and pass paths
and payloads as arguments or environment data. Nested `-c` commands add Windows
argument parsing boundaries that POSIX shell quoting does not protect. Supply an
explicit child environment when testing empty values: Windows `putenv` removes
them from the inherited native environment. Exercise Windows path data and
quoting characters as well as native Windows execution. Negative tests must
prove the received arguments, intended rejection and unchanged output; a nonzero
exit alone also accepts a broken import or shell. When quiet mode hides
diagnostics, retain the verifier's arguments, exit status and diagnostic in a
fixture-owned result file.

`just release-assets` uses the locked RRT CLI with `release --isolated-runtime`.
RRT selects managed tools, excludes checkout paths and restores the environment.
MSYS applies shell-like argument expansion when started by a native Windows
program, which can corrupt JSON passed as Bash positional arguments; see
[MSYS2 #522](https://github.com/msys2/MSYS2-packages/issues/522). The integration
fixture keeps the real Just, uv and Python launch and substitutes only the
entry point's external responses. The asset preflight test checks that paths
with spaces reach the isolated runtime unchanged.

Semgrep scans and fixture checks share the root Python 3.15 environment and lockfile. Preserve its
native-wheel requirement and compatibility overrides in `pyproject.toml`.
The `shared-rules` list selects RRT's six GitHub Actions rules, including SHA pins and
version comments for external actions and reusable workflows. Keep project rules
in `semgrep.yaml`. Run `just semgrep-validate` to validate both sets and
`just semgrep-test` to check the packaged fixtures and local `tests/semgrep/` cases.
`just semgrep` scans the declared production paths, including ordinary tests,
and writes paired JSON and SARIF reports under `target/security/semgrep/`.
The hosted job verifies report freshness before filtering reviewed in-source
suppressions for GitHub. A finding or scan error fails the job.
The shared package's `semgrep` extra declares the compatible scanner range.
Setup and `semgrep check-fixtures` verify the installed executable against
`uv.lock` and the root Python selector.
Only `dev` requests the scanner. The isolated `tooling` group used for bootstrap,
supplier planning and release commands omits it. The scanner's macOS wheel
requires Apple Silicon. Intel Mac contributors can run
the scanner-backed gates on a supported Linux host or in CI.

## Shared capability adoption

The tooling group selects the RRT version used by local recipes and release workflows.
A read-only job records and tests the runtime from the consumer lock, including a verified wheel and build receipt for source-built PyYAML.
The draft writer, benchmark retrieval, verification and confirmation jobs, and protected crates.io publisher authenticate the original artifact
and install its wheels offline using their recorded hashes. The Cargo CI signer verifies the producer artifact without a checkout.

Consumer tests cover the source declaration, lock entry and installed distribution.
An exact Git revision can be used for development rehearsal. Release evidence and publication require a published supplier.
Use `just release-dependencies` to verify the published selection before release work.

The source-built dependencies `actionlint-py` and `pyyaml`
require native preparation with `just release-dependency-builds` before
`just release-dependencies`. The separate locked `build` group supplies their
build tools without adding those tools to `dev`. `dependency-sources.toml`
also pins actionlint's downloaded executable archives for each supported
platform; update those hashes and wheel member paths with `actionlint-py`.
The shared builder verifies the published sources and build tools, builds and
installs native wheels, then verifies the complete installed environment.

Receipts and wheels remain outside the checkout in
`~/.research-repo-tools/source-builds`. Each machine prepares its own receipts;
never copy their signing keys into CI artifacts or caches. Changed manifests,
locks, source policy, interpreter, or builder invalidate them. Rebuild before
the next release check after such changes. These receipts establish observed
source/build provenance, not reproducible builds or publisher-signed wheels.
See the supplier's
[source-build contract](https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/docs/UPDATING_DEPENDENCIES.md#source-built-python-dependencies).

Native CI runs `just ci-dependencies` in each `native-dependencies (OS)`
job after shared policy checks. Signed release evidence requires these jobs and
the Rust, Python, and candidate-acceptance jobs on all supported OSes. A
verified exact development tooling pin skips this release-only preparation.
Invalid pins and failed builds or verification still fail. Hosted release producers prepare receipts before recording the runtime for jobs that consume it.
Local `just ci` retains its ordinary validation scope.

Use `just shared-python-plan` to preview the eligible PyPI release for
`sources.tooling`. Review both groups' extras, the lock and the Dependabot
approval job together. RRT verifies the reusable workflow against the release
tag and commit. Set `PLAN_ID` to the ID printed for that diff.

```bash
just shared-python-update "$PLAN_ID"
just shared-python-workflows-check
uv run --locked --group dev research-repo-tools toolchain adopt --dry-run
```

The reviewed update applies only the supplier transition. The separate
workflow check compares the declared job with the published package online.
The Cargo signer uses the producer artifact and has no independent RRT pin.
Keep the reusable call out of Dependabot and the general Actions updater.

Review inherited Rust settings, including the Cargo profiles. Align an explicit
Clippy MSRV before applying the toolchain plan with `toolchain adopt --apply`.
Update the active benchmark environments and run `just setup-tools`, `just tools-check`
and `just python-ci`. Keep archived measurements on their original compiler.

Both `just update` and `just update-python-dependencies` use the isolated updater
for general maintenance. If a workflow change needs approval, review a fresh
supplier plan before retrying. The hosted release runtime uses the same lock.

With an exact Git pin, the updater checks signed release evidence for a PyPI
distribution containing that commit. Until a release qualifies, it retains the
Git selection and updates other dependencies. The adoption planner streams the
retained benchmark files into its temporary checkout and verifies their hashes.
See the supplier's [promotion procedure][rrt-promotion] for explicit version selection.

[rrt-promotion]:
  https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/docs/UPDATING_DEPENDENCIES.md#promoting-an-exact-development-pin

For a deliberate source transition, edit `[sources.tooling]` in
`dependency-sources.toml`, then run `just dependency-source tooling` to preview
the shared resolver's manifest/lock changes. Add `--apply` only to apply that
selection. A published source uses `version`; a development source uses
`github`, a full `commit`, and `directory` instead. The helper supports both
Python and Cargo selections. After applying, sync the environment and verify
its installed identity and release runtime; the helper does not rewrite workflows
or automatically promote a development pin when a release appears. For a
published selection, recheck `just shared-python-workflows-check` and use
`just shared-python-plan` to reconcile a stale workflow.

The root `dependency-sources.toml` declares both dependency graphs for shared
source-policy validation.
Cargo release ownership includes `la-stack` and its private comparison member;
the Python project is the private tooling environment. Other dependencies must
come from their registries for release. The file is retained in source exports
and both benchmark harness declarations, so policy changes invalidate evidence.

The capability inventory below uses the pinned CLI and
its [documented commands](https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/README.md#common-workflows).
The shared updater installs and verifies candidate Cargo tools before publishing
new pins; no local updater implementation is needed.
Native Rust algorithms, assertions, benchmark selection and release decisions
remain owned here.

| Capability | Consumer use |
| --- | --- |
| Actions | Offline `actions-check` catches partial coupled bumps; `update-actions` uses the same workflow/composite scope and separate update policy |
| Changelog and release | Shared generation, archives, metadata rules, registry gates and verification; the Cargo adapter reuses signed native/package evidence |
| CI environment and toolchain | Shared setup/check/run/export, selected-tool recipes and verified cached installations; `tools-clean` previews obsolete managed tools separately from Cargo `clean` |
| Coverage | `coverage-ci` and `coverage-report` use RRT to parse and summarize Cobertura output from `cargo llvm-cov` |
| Dependencies | Shared uv/tool upgrades and `deps update-python --all-projects`; consumer Python dependencies share the root environment and lock |
| Documentation and files | RRT builds docs from the packaged crate and batches formatting, lint, spelling and syntax checks over tracked and nonignored inputs |
| Performance | Declarative discovery, measurement, suite verification/packaging/assembly, immutable evidence, offline rendering, report/README publication and release assets |
| Python | Shared complete-inventory check/fix/typecheck with repository Ruff exceptions and strict ty diagnostics |
| Review | Shared opt-in CodeRabbit branch and uncommitted review |
| Security and workflow audit | Shared OSV, full-history Gitleaks and zizmor policy; consumer advisory exceptions and workflow permissions remain local |
| Semgrep | Shared and local rule validation, fixture checks, strict inventory scans and current report verification |
| Validation | `tooling/examples.toml` selects the published Cargo package and exact-feature overrides; shared Cargo metadata discovery runs every binary example |

The example runner uses compiler-reported executable paths, including configured
native targets and output directories, with per-build and per-execution budgets.
Ordinary examples run with default features; exact examples opt in individually.
Their numerical assertions remain inside the executables. New examples join
automatically; a new required feature needs a matching configuration entry.

Notebook, paper/PDF and Tectonic capabilities do not apply to this repository.
SARIF splitting is unnecessary for the existing individual scanner uploads;
the native suppression filter retains the repository's specific GitHub policy.
Templates are reference material when changing declarations, not generated copies
to maintain here. Raw `files check-lines` intentionally does not replace
`docs check-lines`: the latter preserves the existing Markdown table exemption.

Use `just --list` for arguments. `just clean` removes local Cargo outputs and the
exported Cobertura report. Preview shared cleanup with `just clean-shared --dry-run`.
Pass `--keep-root PATH` for each other checkout whose managed tools must survive.
Stop active writers before running `just clean-shared` with those same roots.
It removes obsolete managed tools, old coverage runs and stale finished reviews,
then prunes the shared uv cache. `just tools-clean` still previews tools alone.

`.github/actions-allowlist.json` owns exact action identities accepted by local
validation. Workflows retain full commit pins. This source policy
is separate from the historical GitHub settings payloads under `.github/settings/`,
which also constrain the publishing action to a specific commit. Reconcile live
settings before deploying a pin update; the local updater does not change them.
The shared allowlist checker reads both workflows and composite actions from YAML.
Semgrep checks SHA pins and readable version comments in both directories.

`.github/action-updates.toml` separately owns update targets and offline pin
consistency. `actions-check` and `update-actions` share both `.github/workflows`
and `.github/actions`; the check runs in `github-actions-check` and hosted
`ci-policy`. It uses the provisioned environment without syncing or network
lookups. Dependabot excludes `astral-sh/setup-uv` and CodeQL. To advance CodeQL,
set `TAG` and `SHA` to the reviewed Action release tag and its full commit.
Preview the workflow and policy changes, then set `PLAN_ID` to the printed ID
after reviewing the diff.

```bash
just update-actions --dry-run --candidate "github/codeql-action@$TAG=$SHA"
just update-actions --apply-plan "$PLAN_ID" --candidate "github/codeql-action@$TAG=$SHA"
just actions-check
```

RRT checks the tag and updates all three subactions and the reviewed release
together. For setup-uv, use `astral-sh/setup-uv` as the selector. Neither
operation changes the selected-actions allowlist or approval requirements.

`tools-sync`, `tools-check`, `tools-export` and `tools-run` accept RRT's repeatable
`--tool` selection. The crates.io workflow follows the supplying
[publication template](https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/src/research_repo_tools/templates/publish-crates.yml)
by selecting minimal Rust/Cargo. The read-only job records the verified runtime for the protected publisher. Cargo owns upload; the shared
release gates enforce the configured evidence and registry policy.

## Performance ownership

The [benchmark guide](../docs/BENCHMARKING.md) owns command selection,
interpretation and output paths. Measurement and publication use the installed
APIs or native Cargo commands. `performance-release.toml` declares preparation,
release measurement and README publication. RRT retains the original source assertions,
declaration identity and acquisition. Maintainers can retry capture, report promotion and README publication independently.
There is no runtime configuration generator.

| Declaration | Responsibility |
| --- | --- |
| [public](../benchmark-series/public.toml) | First release, workload IDs, suite contracts, sampling, inputs, probes and native gates |
| `measurements/full.toml`, `measurements/non-exact.toml` | Optional paired diagnostics, release floors, required cases, sampling, peer phases and provenance |
| `performance-policy.toml` | Independent scientific catalog used by consumer acceptance tests |
| `performance.just` | Native discovery, correctness gates and measurement commands |
| `criterion-inventory.toml` | Optional saved-baseline discovery and independent required scientific IDs |
| `criterion-saved.toml` | Required IDs, canonical paths, 100 samples and exact saved raw JSON bytes |
| `performance-report.toml` | Independent release eligibility, current report and immutable run history |
| `performance-release.toml` | Version-ordered series selection, preparation and scratch paths |
| `performance-readme.toml` | Canonical README selection, formatter, source freshness and tagged links |
| `plots/{non-exact,retained,scratch}/*.toml` | Named metric/statistic/axis selections with explicit input ownership |

The `public` series starts at v0.6.0 and uses `history-policy = "current-only"`.
RRT verifies published history and measures only the candidate. It requires
both phase definitions in the plan and checks current discovery against
`benchmark-series.workloads`. All seven native gates and the full inventory of
1,077 la-stack and 16 LU peer cases remain required. Every case retains 100
samples, mean and median estimates, 95% intervals and nanosecond units.
The README and the retained and scratch plots use the same 24 observations
from the `solve` suite in `benchmark-series/public.toml`. At each dimension,
`la_stack_solve` measures `Matrix::solve` once alongside the two peer LU solves.
The README has no trial selector, previous-tag reference or historical ratios.
Hosted release jobs reuse the accepted local acquisition.

Each paired diagnostic measures the same cases on both revisions.
The full diagnostic requires v0.6.1 or later on both sides for `Matrix::solve`
and direct D=5 determinant support. It produces a local report for one sequential trial.
The non-exact diagnostic supports v0.6.0 and covers 192 cases per revision.
It plots current peers for eight metrics.
It uses the original `la_stack_lu_solve` on both sides for compatibility
with v0.6.0. No release acquisition measures both one-shot solve IDs.
The shared reporter prints the resolved suite inventory and nominal budget
before measurement. `performance-release` records elapsed seconds and failure
status under ignored scratch outputs. The
[public workflow map](../docs/BENCHMARKING.md#release-acquisition-policy) owns
coverage decisions, feature configurations and runtime estimates.

`performance-release` forwards its `progress` and `cadence` arguments directly
to the installed reporter, defaulting to `human` and `300` seconds. JSON status
and `none` are supported without a local progress engine. Consumer fixtures
exercise validated totals, unknown ETA, captured logs and early failure; report
and README recipes retain their measurement-free retry boundaries.
Missing cases or failed compilation remain errors for every required phase.

Each phase uses the same source patterns. Native gates check that both
debug and release builds exclude README before timing. README remains a
declared publication output. Interrupted-trial recovery retains each
phase's source identity.

Historical design and validation evidence belongs in the
[workload review](../docs/archive/development/benchmark-workload-review.md).

Working-tree measurements include tracked changes and nonignored untracked
regular files. Scratch outputs belong under ignored `target/`.
`just performance-release` fetches tags and saves independent source assertions
before measurement and report promotion. It stops if preparation fails;
`performance-readme` remains a separate publication step. `performance-resume`
reuses the original preparation and checkpoint for interrupted work. A fresh acquisition refuses an existing checkpoint.
Preparation and measurement pass `--release-intent` and the same checkpoint to RRT. RRT checks the selected owner, scratch and checkpoint before fetching tags.
It freezes the original bytes and digests in the external acquisition directory before promotion.
`just performance-capture` uses RRT's release dependency checks and original
acquisition directory. For an explicit scratch owner, use `just performance-capture "$owner"`
or `just performance-capture --owner "$owner"`. With an explicit owner, add
`--release-intent` to request release dependency checks.
Add `--promote` to finish the report in the same retry.
For preparation alone, `just performance-prepare` uses local tags;
`--fetch-tags --allow-git-mutations` explicitly enables fetching.
Measurement recipes use temporary source exports without Git mutations.
Their declared environment fixes the Rust toolchain and
code-generation flags; native recipes select the host target. Change and
review the declarations for a different measurement environment instead of
relying on inherited Cargo flag overrides.

Release scratch lives in `target/bench-reports/public/`. `performance-promote`
consumes that run and envelope. `performance-doc` selects matching retained
history. A missing scratch file is an error. The plot recipe accepts the
current tag and commit for series scratch or retained inputs. The non-exact
diagnostic requires both tag/commit pairs and uses separate asset paths.
README publication requires archived release-eligible evidence, independently
supplied release/commit assertions, matching current source/harness membership
and digests, and a successful formatter before replacing any output.

The completed v0.5.1/v0.5.0 run predates the #301 acquisition policy and remains
frozen. It is not reclassified as a new-policy run or rerun by these commands.
Current offline rendering requires a complete run acquired under the matching
declaration.

Historical CSV/JSON, plots, reports and complete runs remain frozen with their
original bytes and links. This includes the v0.5.0/v0.4.6 comparison: it lacks
the newer acquisition declaration and is no longer a regeneration input.
Do not invent missing provenance or relax publication checks to replay it.
Future complete runs acquired with the declarations above support offline
report and plot rendering after scratch cleanup.

Shared implementation matrices live upstream, including
`tests/performance/public_complete_consumer.py` and
`public_criterion_consumer.py`, exercised from wheel and sdist installations.
The shared package also tests legacy suite archive packaging, extraction,
raw-file digests, and original host retention in `public_suites_consumer.py`.
Releases derive archives from the original candidate through shared APIs.
Consumer tests cover independent scientific selections, actual recipe wiring,
saved-baseline verification, publication boundaries and historical hashes.

The pinned RRT release also tests [citation date parsing][rrt-dates], [release evidence verification][rrt-evidence] and
[staging and registry recovery][rrt-release]. Local tests exercise those commands with la-stack's release policies and deployed workflow steps.

[rrt-dates]: https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/tests/changelog/public_dates_consumer.py
[rrt-evidence]: https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/tests/releases/public_evidence_consumer.py
[rrt-release]: https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/tests/releases/public_workflow_consumer.py

## Changelog and release tooling

Use the shared commands exposed by `just --list`. The
[release guide](../docs/RELEASING.md) owns metadata, changelog generation,
tagging and registry publication. Declarations in `pyproject.toml` retain
the concept DOI, active link policy, declared date policy, formatter and
authored dependency notes.

The shared changelog command uses the recorded `CITATION.cff` date when
`changelog-release` or a tagged preview
omits the date. `changelog.date-source = "citation"` owns that policy;
explicit dates remain supported. Generation never advances citation metadata.

The publishing declaration selects `la-stack`, the exact-commit native checks, the signed crate and the durable Criterion archive.
`tooling/release-workflow.toml` connects RRT's commands to the native policy, original draft receipt, benchmark asset and registry workflow.
`just release-evidence` retains the native artifact ZIP and binds its signed package selection to the original benchmark acquisition.
Staging, draft inspection, approval, immutable publication and dispatch recovery use that same commit-specific handoff in every shell.
The tag-push writer calls RRT's `release assets prepare-authenticated`. The benchmark retrieval job uses `release workflow receive-benchmark`.
Both consume inert artifacts outside the checkout. The read-only job runs `release workflow check-benchmark` against the original dispatch
and compares the staged crate with the independently signed CI bytes.
The checkout-free `confirm-draft` job uses `release workflow confirm-benchmark` to recheck the live inventory.
The registry workflow verifies the original published-event receipt and reproduces the signed crate before and after deployment approval.
The [release checklist](../docs/RELEASING.md) and [recovery guide](../docs/RECOVERING_RELEASES.md) describe those operations.

`tests/tooling/test_toolchain_integration.py` checks that the named source,
manifest, lockfile and installed package agree for both Git and PyPI selections,
including the isolated runtime. Release gates require a published supplier.

Setup, managed execution, dependency updates, Markdown checks, Semgrep,
security scans and opt-in CodeRabbit review also use shared commands.

The citation validator and the release launcher both run on Python 3.15,
including when the launcher needs to bootstrap the pinned uv version.
The release recipes keep the locked controller in a checkout-specific
environment under `../release-handoffs/.controllers/`. A fresh shell reopens
that environment when resuming an interrupted stage. The controller verifies
managed Cargo before starting RRT with `python -I` and `release --isolated-runtime`.
RRT excludes checkout directories from executable lookup.

RRT selects the original acquisition directory for capture and preflight.
CI passes the validated crate to RRT's `release cargo-handoff`.
After all native jobs pass, the signer rechecks the producer, archive and manifest before attesting.
