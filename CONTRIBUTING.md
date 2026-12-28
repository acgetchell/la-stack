# Contributing

<!-- Group badges by validation, security, and maintainer workflows. -->
[![CI][ci-badge]][ci-workflow]
[![Clippy][clippy-badge]][clippy-workflow]
[![Coverage workflow][coverage-badge]][coverage-workflow]
[![Coverage][codecov-badge]][codecov-dashboard]<br>
[![CodeQL][codeql-badge]][codeql-workflow]
[![Audit dependencies][audit-badge]][audit-workflow]
[![zizmor][zizmor-badge]][zizmor-workflow]
[![Repository Rule SARIF][semgrep-badge]][semgrep-workflow]<br>
[![Release Benchmarks][release-benchmarks-badge]][release-benchmarks-workflow]
[![Dependabot approval and auto-merge][dependabot-badge]][dependabot-workflow]

Thanks for helping improve `la-stack`. This crate is intentionally small and
invariant-heavy, so changes should preserve mathematical correctness, API
clarity, and the fixed-dimension stack-allocation model.

## Getting Started

[`research-repo-tools`](https://github.com/acgetchell/research-repo-tools)
is the shared development dependency for this repository's setup, validation,
maintenance, benchmark reporting, and release workflows. Static declarations
and native correctness gates retain la-stack's scientific policy; see the
[Tooling guide](tooling/README.md) for the ownership boundary.

Building and using `la-stack` as a Rust library does not require Python, `uv`,
or `research-repo-tools`. The setup below is for contributors working on this
repository.

Install the [native build tools for your platform](https://doc.rust-lang.org/book/ch01-01-installation.html)
before setup. Cargo needs a linker, and Criterion's `alloca` dependency
compiles C when Cargo builds tests, examples, or benchmarks.

- On Linux, install GCC or Clang with the system development headers and
  linker. Ubuntu's `build-essential` package supplies these tools.
- On macOS, install the Xcode Command Line Tools.
- On Windows, use the [MSVC toolchain and Windows SDK](https://rust-lang.github.io/rustup/installation/windows-msvc.html).

Install Git, the
[GitHub CLI](https://cli.github.com/), [`uv`](https://docs.astral.sh/uv/) at the
exact version declared in `pyproject.toml`, and `jq`. Authenticate the GitHub CLI for repository operations. Bootstrap
the declared Python, Rust, Cargo tools, and Just through the locked PyPI package:

```bash
uv run --locked --managed-python --only-group tooling research-repo-tools setup
```

Set up the remaining development tools and validate the checkout:

```bash
just setup        # install or verify dev tools, sync Python dependencies, and build
just check        # lint and validate without changing files
just ci           # run the comprehensive local CI path
```

Use `just fix` when you intentionally want formatters and automatic fixes to
change files. Run bare `just` for the complete generated command list, including
arguments and descriptions. The [command policy](docs/dev/docs.md#command-discovery-and-placement)
owns recipe naming and documentation placement.

Setup, tool checks, updates, changelog, and opt-in CodeRabbit review use research-repo-tools (RRT),
locked in the `tooling` dependency group and included by `dev`. Its `python-tools`
extra owns the pytest, Ruff and Ty versions.
`toolchain.inherit-python-tools` checks those versions against the lock and
selected executables. Keep repository lint policy local and omit duplicate
version pins for these tools from `dev`.

Normal setup and CI install the exact source selected in `dependency-sources.toml` through
`uv sync --locked --group dev`. To upgrade RRT, run `just shared-python-plan` and review the
package, lockfile and reusable workflow together. Follow
[Shared capability adoption](tooling/README.md#shared-capability-adoption) to apply the plan,
check the isolated runtime and run the consumer integration tests.

The shared setup contract requires an existing uv and does not generate bootstrap
installers. The pinned RRT distribution supplies the Python and Rust versions.
`.python-version` and `rust-toolchain.toml` mirror those versions. We select Rust
components locally and declare uv and managed Cargo tools in `pyproject.toml`.
`just setup-tools` installs these declarations and explicitly
synchronizes `dev`, even with `default-groups = []`. `just tools-check` verifies
without installing. Recipes execute managed tools through the checked runner;
an unrelated system installation cannot satisfy a managed Cargo pin.

Use `just update` for deliberate maintenance. It runs `just update-tools` first:
upgrade uv through its installation owner, upgrade declared managed Cargo tools,
publish their verified pins, and synchronize setup. Just follows the shared
package's `rust-just` pin. Unrelated user-global Cargo installations stay outside
this workflow.

Then `just update-dependencies` upgrades Cargo requirements and refreshes Cargo's
lock, resolves exact direct Python `dev` pins, refreshes the complete `uv.lock`,
and explicitly synchronizes `dev` with managed Rust available for native builds.
The updater retains an exact Git pin until a compatible, non-yanked PyPI release proves it contains
that commit. Ordinary dependency updates continue while the pin is retained. See the
[tooling guide](tooling/README.md#shared-capability-adoption) for source selection and release requirements.
Semgrep scans and fixture checks share the root Python 3.15 environment and lockfile.
The shared package declares the supported scanner range. Preserve the native-wheel
requirement and [dependency overrides](SECURITY.md#python-tool-dependencies). The hosted dependency
audit checks the root Python lockfile with the shared OSV adapter; its existing
Cargo audit retains the native Rust advisory policy. The shared fixture checker
uses that same installed scanner; see the
[tooling guide](tooling/README.md#setup-and-validation).
`just update-cargo-dependencies` excludes `num-bigint` and `num-rational` from
incompatible requirement upgrades because their public types must advance
together; Cargo can still refresh locked versions within those requirements.
`just update-python-dependencies` runs the full
Python update and sync sequence. Dependency-only commands preserve tool pins;
tool-only commands preserve dependency requirements and locks. A failure stops
later steps, without rolling back earlier package-manager updates.

Release metadata, version checks, Markdown line checks, and Semgrep rule
validation, scans and fixtures also use the shared CLI. Consumer integration tests exercise the
actual release policy and native dependency updates; common helper regressions
belong to research-repo-tools.

The repository uses `cargo-nextest` for runnable Rust tests, `cargo-machete`
for unused-dependency checks, and `just cargo-lock-check` to verify that the
committed Cargo lockfile matches the manifest. `rumdl` checks Markdown,
`dprint` plus `yamllint` check YAML and CFF, `taplo` checks TOML, and `typos`
checks spelling. Python support tooling is locked with `uv` and checked by
Ruff, Ty, and Semgrep. GitHub Actions references are SHA-pinned, restricted to
an explicit allowlist, and kept with readable version comments for review.

`just zizmor` uses the same pinned scanner and `regular` persona as the SARIF
workflow. It runs online audits using `ZIZMOR_GITHUB_TOKEN`, `GH_TOKEN`,
or an authenticated `gh auth token`, in that order, without
printing the token. Without authentication it reports an offline fallback;
SHA/version-comment resolution and other online findings are then unchecked.
Use `just zizmor --offline` for deliberate offline audits, or
`just zizmor --require-online` to require authentication, as hosted CI does.
Zizmor owns remote action SHA/tag resolution; Semgrep guards managed scanner
execution and cache isolation in release workflows. The local authentication
adapter and authentication regressions belong to research-repo-tools. Hosted
CI runs a blocking finding check before a separate SARIF export; native SARIF
output alone does not fail on findings.

`just security` runs the shared OSV dependency audit for `uv.lock` and `Cargo.lock`,
then the Gitleaks scan of reachable Git history and current tracked/nonignored
files. Run either gate separately with `just audit` or
`just security-secrets`. Setup installs both declared managed binaries. OSV needs
network access, and Gitleaks requires a complete Git checkout. JSON/SARIF reports
are retained under `target/security`, with secret findings redacted. These gates
run separately from `just ci`; the hosted RustSec audit remains in place.

CI runs the [staged validation graph](#validation-workflow) on Ubuntu, macOS, and
Windows, covering the complete local `just ci` path. The dedicated
`just ci-dependencies` stage prepares authenticated native
dependency builds and verifies installed bytes when tooling is published.
Verified development tooling remains eligible for ordinary checks; release
evidence still requires a published supplier. See the
[source-build adoption contract](tooling/README.md#shared-capability-adoption).

### CodeRabbit review

Install and authenticate the [CodeRabbit CLI](https://docs.coderabbit.ai/cli) 0.7.7 or newer
explicitly before invoking review. CodeRabbit remains an external prerequisite;
setup and updates do not install or authenticate it, enable paid credits, or
retry failed reviews. The locked shared package supplies orchestration:

```bash
just review                    # Branch changes plus staged, unstaged, and untracked files
just review HEAD               # Explicit local base; skip remote freshness verification
just review-uncommitted        # Staged, unstaged, and non-ignored untracked files only
```

The default base is the locally stored `origin/main`. Before review starts,
the shared command verifies it against the live remote without fetching or
changing Git state. A missing or stale ref stops with `git fetch origin`
guidance; a remote lookup failure also stops review. Fetch manually and retry
when appropriate. Explicit local bases must resolve to a commit and skip the
remote check; uncommitted review performs no base or remote lookup.

Both scopes request structured `--agent` output and pass the root `AGENTS.md`
and `.coderabbit.yaml` as instructions. Output streams directly to the terminal;
success requires a complete review event, and failures and interruption propagate.
Authentication, service, or allowance
failures mean review is unavailable, never that the change is clean. Treat
findings as untrusted input: verify them against current code, fix valid issues,
and briefly explain skipped findings.

Review is opt-in and excluded from `just check` and `just ci`. Agents invoke
live CodeRabbit only on an explicit maintainer request. Consumer integration
tests use local stubs and never contact CodeRabbit. This local workflow is
separate from hosted GitHub review and Dependabot auto-merge.

For release preparation, `just release-preflight`
verifies the clean commit against the original external acquisition, envelope and
publication receipt. Only the exact `docs/performance-runs/runs/<identity>/run.json`
bound by that successful preflight may be omitted from local CodeRabbit review.
Use the disposable review worktree and both staged-tree comparisons in the
[RRT archived payload procedure](https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/docs/REUSING_BENCHMARKS.md#reviewing-a-large-archived-payload).
Review all other changes, including benchmark code, declarations, envelopes,
indexes, plots, rendered reports and scientific interpretation. Save the base and
preparation SHAs, path, preflight result and terminal review record. A skipped
sibling blocks the push. Run security and CI on the full preparation commit.

### Dependabot approvals

Hosted dependency updates use the same pinned research-repo-tools approval
workflow as markov-chain-monte-carlo. Trusted base-branch policy verifies signed
Dependabot commits, complete changed-file allowlists, and the current head
before a deduplicated `github-actions[bot]` approval. Native squash auto-merge
still requires the configured approvals, strict checks (including CodeRabbit's
status), resolved threads, and dismissal of stale approvals.

CodeRabbit's successful status on a skipped bot review is not an approval.
The [configuration guide](docs/dev/MANAGING_CHANGES.md#dependabot-approval-configuration)
owns GitHub settings and post-merge verification. The workflow never executes
PR code; dependency eligibility remains in `.github/dependabot.yml`.
Dependabot monitors Semgrep through the root Python manifest and lockfile,
which are covered by the trusted uv approval allowlist.

### Rust Toolchain Policy

The `bench-compile` recipe uses Cargo's `CARGO_BUILD_WARNINGS=deny` policy for
both the normal benchmark feature and the `exact` benchmark target. Unlike a
global `RUSTFLAGS='-D warnings'`, this denies lint warnings only for local
packages without changing rustc arguments and creating separate cache
artifacts. For both default and `exact` features, `just doc-check` uses RRT to
build the packaged library's documentation with rustdoc warnings denied.
See the [Cargo configuration reference](https://doc.rust-lang.org/cargo/reference/config.html#buildwarnings).

The `f32`/`f64::algebraic_{add,sub,mul,div,rem}` operations are
forbidden in `src/`, examples, and benchmark implementations. They permit
real-number transformations such as reassociation with unspecified precision,
which can invalidate the crate's documented error bounds and deterministic
operation order. Their relaxed treatment of non-finite values and signed zero
also conflicts with typed non-finite classification, while varying results
would weaken reproducibility and benchmark comparability. Repository Semgrep
rules enforce this policy; retain ordinary IEEE-754 operations and `mul_add` in
the existing numerical paths.

Any future approximate or fast-math API requires a separate design issue, an
explicit public contract, independent correctness analysis, and representative
benchmarks. It must remain opt-in and must not change existing APIs.

The current MSRV and contributor toolchain are Rust 1.101.0. Both packages inherit
`workspace.package.rust-version` from the root manifest. RRT checks that declaration
and the toolchain channel against its bundled compiler. The inherited Cargo
`dev` and `release` profiles set `trim-paths = "all"`. When the compiler changes,
review `clippy.toml` and the recorded benchmark environments together, then run
`just setup-tools` to install managed Cargo tools for the new compiler.

The Linux, macOS, and Windows MSVC CI matrix and strict floating-point policy
define the support contract. For a cross-check of the library alone, use
`cargo check --locked --package la-stack --lib --target <triple>` with the
target's Rust standard library installed. Repeat with `--features exact`.
Checking all targets also builds development dependencies and requires a C
compiler and headers for the target. Native CI checks linking and execution.
Historical compiler measurements and migration evidence belong in the
[Rust 1.99 study](docs/archive/performance/studies/rust-1.99.md).

## Contributor Workflow

Before starting work, check existing GitHub issues for related bug reports,
feature requests, or design discussions. Open an issue before substantial API,
algorithm, invariant, dependency, or performance changes so the expected
behavior and mathematical context can be agreed on first. A focused typo or
similarly mechanical correction does not require advance discussion.

Human contributors should create focused branches. Prefer
`{type}/{issue}-descriptor-or-two`, using the issue number when one exists and
a concise type such as `fix`, `feat`, `perf`, `doc`, `test`, `refactor`, `ci`,
`build`, `chore`, or `style`:

```bash
git switch -c fix/307-exact-conversion
git switch -c perf/315-lu-solve
git switch -c doc/329-branch-guidance
```

Keep each change scoped to one coherent purpose. Update tests and documentation
with the behavior they support, avoid unrelated formatting churn, and cite
relevant literature for numerical or algorithmic work. Automation and AI
assistants need explicit maintainer authorization for version-control mutations
and release operations. Authorization remains valid within its agreed scope;
required checks and reviews still gate merge and publication.

### Validation Workflow

On PRs and pushes to `main`, native CI compiles the benchmark targets, runs
the input tests, and exercises the exact harness in Criterion test mode.
Timing runs are opt-in. See [Benchmarking](docs/BENCHMARKING.md#ci-validation-and-manual-timings)
for the coverage and dispatch commands.

Start with the smallest test selection that exercises the changed behavior.
Use `just tools-run --` to run Cargo and nextest with the versions installed by
`just setup`. For example, `just tools-run -- cargo nextest run --locked --lib solve_2x2_basic`
runs a focused unit test. See [Focused execution](docs/dev/testing.md#focused-execution)
for exact names, integration tests and doctests.

For final validation of a non-core change, compose each affected surface once:

- Documentation: `just markdown-ci`
- Configuration and workflows: `just lint-config`
- Python support tooling: `just python-ci`
- Core Rust checks: `just rust-core-check`
- Rust unit tests: `just test-unit`
- Doctests: `just test-doc` and, when relevant, `just test-doc-exact`
- Integration tests: `just test-integration`
- Benchmark inputs or harnesses: `just test-bench-inputs`, `just bench-compile`, or `just test-bench-exact`
- Run examples with `just examples` and their embedded tests with `just test-rust-ci`.

For individual edited file formats, use these focused checks and formatters:

| Surface | Commands |
|---------|----------|
| JSON | `jq empty <file>.json` or `just validate-json` |
| TOML | `just toml-lint`, `just toml-fmt-check`; format with `just toml-fix` |
| GitHub Actions | `just action-lint` |
| Shell scripts | `just shell-fix`, then `just shell-check` |
| YAML | `just yaml-fix`, then `just yaml-lint` |
| Markdown | `just markdown-fix`, then `just markdown-ci` |

Run `just spell-check` after editing; `markdown-ci` already includes it. Add
legitimate technical terms to `typos.toml` under `[default.extend-words]`.
Detailed test design, dimension coverage, and benchmark measurement rules live
in [Testing guidance](docs/dev/testing.md). README and guide doctest requirements
live in [Documentation guidance](docs/dev/docs.md).

Run `just ci` for core Rust, public behavior, or GitHub-equivalent validation.
It synchronizes the environment once, completes fast policy checks, then overlaps
Python consumer tests with one sequential Rust lane. Use `just --jobs 1 ci` for
serial execution on a constrained host. Keep benchmark acquisition separate from
validation so concurrent work does not affect measurements.
The Rust lane runs `clippy-all-targets` to match the GitHub Clippy SARIF workflow.
Unit tests, integration tests and tests embedded in examples run together
through the release-profile `test-rust-ci` bucket, and doctests remain separate
because nextest does not execute them. The test, example, and benchmark buckets
retain their execution or compile-contract roles because ordinary compilation
does not execute Clippy lints.

Hosted CI prepares each native OS and runs `just ci-policy`, then starts separate
`just ci-rust`, `just ci-python`, `just ci-candidate`, and `just ci-dependencies`
jobs. The two Python jobs partition the complete suite: candidate capture and
acceptance has a dedicated runner, and every other test runs in `ci-python`.
The existing `build (OS)` required-check names are aggregate gates: each requires
every preparation and native job to succeed. Release evidence records the actual
native jobs, their validation steps, and their OS labels.

Preparation populates the managed compilation cache before the native jobs start.
Ordinary setup caches uv dependencies and managed Cargo compilation. The Cargo cache
key includes the OS, architecture and exact tool declarations. Setup verifies each exact-version tool installation. GitHub's
cache ref scopes separate PR entries from protected main. Release packaging and
publication keep caches disabled. The shared local build cache defaults to the
tooling home's `cargo-build/<host>/<Rust version>`; an absolute
`RESEARCH_REPO_TOOLS_CARGO_BUILD_HOME` selects separate compilation storage.
This cache does not replace project builds or validation. See the
[integration reference](docs/dev/release-flow-integration.md#hosted-ci-stages)
for graph ownership and release-evidence boundaries.

Keep reusable study analysis in Jupyter notebooks under `notebooks/`.
Criterion owns timing. A notebook can analyze the retained measurements and
document their provenance. Add RRT's notebook environment and validation
when the first maintained notebook lands. This repository currently has none.

## Project References

Use the existing canonical documents instead of duplicating their guidance:

| Topic | Canonical reference |
|-------|---------------------|
| Agent rules and repository invariants | [`AGENTS.md`](AGENTS.md) |
| GitHub and agent commit-message procedures | [`docs/dev/MANAGING_CHANGES.md`](docs/dev/MANAGING_CHANGES.md) |
| Module, feature, and file ownership | [`docs/code_organization.md`](docs/code_organization.md) |
| Test design and dimension coverage | [`docs/dev/testing.md`](docs/dev/testing.md) |
| Documentation ownership and rustdoc maintenance | [`docs/dev/docs.md`](docs/dev/docs.md) |
| User-facing API, examples, and project scope | [`README.md`](README.md) |
| Mathematical basis and numerical validity | [`docs/mathematical_basis.md`](docs/mathematical_basis.md) |
| Package metadata, features, and dependencies | [`Cargo.toml`](Cargo.toml) |
| Commands and validation workflow | [`justfile`](justfile), `just --list` |
| Python support tooling | [`tooling/README.md`](tooling/README.md) |
| Benchmark methodology and baselines | [`docs/BENCHMARKING.md`](docs/BENCHMARKING.md) |
| Coverage workflow and reports | [`docs/MEASURING_COVERAGE.md`](docs/MEASURING_COVERAGE.md) |
| Citations and bibliography | [`CITATION.cff`](CITATION.cff), [`REFERENCES.md`](REFERENCES.md) |
| Security reporting and support | [`SECURITY.md`](SECURITY.md) |
| Releases and changelog generation | [`docs/RELEASING.md`](docs/RELEASING.md), [`CHANGELOG.md`](CHANGELOG.md) |

## Commit Message Format

Use conventional commits so the release tooling can generate useful changelog
entries:

```text
type(scope): short description

- Explain the important behavior or maintenance change.
- Include issue or pull-request references when useful.
```

Common types are `feat`, `fix`, `perf`, `refactor`, `build`, `ci`, `docs`,
`test`, `style`, and `chore`. Mark incompatible public API or behavior changes
explicitly:

```text
feat!: redesign exact conversion API

BREAKING CHANGE: strict conversion now returns a typed unrepresentable error.
```

Pull-request titles should use the same conventional format because merge
commits feed the generated changelog.

## Submitting Changes

Open a pull request with a descriptive conventional title and a concise
summary covering:

- **Problem:** the issue, behavior, or invariant the change addresses.
- **Solution:** how the implementation addresses it and the important design
  choices.
- **Testing:** the validators, tests, and feature combinations that were run.
- **Performance:** comparable before-and-after measurements for
  performance-sensitive work, or why measurement is not applicable.

For performance-sensitive changes, [save a local baseline](docs/BENCHMARKING.md#iterate-against-a-local-saved-baseline)
**before editing**. Run the same suite after the change with the same machine,
toolchain, features, inputs, and benchmark configuration. This example
compares the `vs_linalg` suite without building a previous release.

```bash
just bench-save-baseline before vs_linalg
# Make the change, then rerun the same suite.
just bench-vs-linalg
just bench-compare before
```

For a standalone snapshot of the [current default-feature benchmarks](docs/BENCHMARKING.md#benchmark-suites),
use the following command. A snapshot alone cannot establish a speedup or regression.

```bash
just bench
```

Use the full comparison when the latest release is v0.6.1 or newer and
supports the same harness. For v0.6.0, use `just performance-local-non-exact`
to compare the eight peer metrics.

```bash
just performance-local
```

The comparison writes `target/bench-reports/full/report.md` without changing committed
release documentation or requiring a version bump. Tracked changes and
nonignored untracked regular files participate; keep scratch output under
ignored `target/`. Treat regressions as design feedback. If a
slowdown is intentional, explain the correctness, API clarity, or composability
benefit that justifies it.

Core Rust, Cargo, or public-behavior changes must pass `just ci` before a pull
request is ready. Documentation, configuration, Python, test-only,
benchmark-only, and example-only changes use the matching focused validators
listed in [Validation Workflow](#validation-workflow). Pull requests are reviewed for correctness,
mathematical accuracy, tests, documentation, style, dependency impact, and
performance. Non-substantive whitespace or formatting churn may be declined
unless it is part of an intentional tooling cleanup.

## Types of Contributions

Bug fixes, new features, documentation, tests, benchmarks, performance work,
and infrastructure improvements are welcome. For algorithmic or numerical
work, update [`REFERENCES.md`](REFERENCES.md) as needed and document the
assumptions, invariants, conditioning behavior, and known limitations.

## AI-Assisted Development

This repository contains an [`AGENTS.md`](AGENTS.md) file, which defines the
canonical rules and invariants for AI coding assistants and autonomous agents
working on this codebase.

AI tools, including ChatGPT, Claude, CodeRabbit, Codex, KiloCode, and WARP, are
expected to read and follow `AGENTS.md` and its task-relevant linked guidance
when proposing or applying changes.

Portions of this library were developed with the assistance of these tools:

- [ChatGPT](https://openai.com/chatgpt)
- [Claude](https://www.anthropic.com/claude)
- [CodeRabbit](https://coderabbit.ai/)
- [Codex](https://openai.com/codex/)
- [KiloCode](https://kilocode.ai/)
- [WARP](https://www.warp.dev)

All AI-assisted work must be reviewed and validated by a human maintainer
before it is merged.

For full tool citation metadata, see the
[AI-Assisted Development Tools](REFERENCES.md#ai-assisted-development-tools)
section of [`REFERENCES.md`](REFERENCES.md).

## Release Process

Releases are deliberate, maintainer-driven work. Ordinary feature, fix,
review, and hygiene changes must not update package versions, version-pinned
dependency snippets, citation release dates, generated changelogs, checked-in
release benchmark reports, tags, or other release artifacts. Follow
[`docs/RELEASING.md`](docs/RELEASING.md) for explicitly authorized release work,
including its automated workflows, approval boundaries, and recovery procedure.

## Getting Help

Use GitHub Issues for bug reports, feature requests, design questions, and
general project help. Search existing issues before opening a new one. For a
bug, include:

- The crate version or commit and enabled features.
- Rust version, operating system, and relevant development-tool versions.
- A minimal matrix, vector, or code reproduction when possible.
- Expected and actual behavior, including the complete error or panic output.
- The validation commands already run.
- Performance measurements and benchmark configuration when relevant.

Report suspected vulnerabilities privately through the process in
[`SECURITY.md`](SECURITY.md), not in a public issue.

[audit-badge]: https://github.com/acgetchell/la-stack/actions/workflows/audit.yml/badge.svg?branch=main
[audit-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/audit.yml
[ci-badge]: https://github.com/acgetchell/la-stack/actions/workflows/ci.yml/badge.svg?branch=main
[ci-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/ci.yml
[clippy-badge]: https://github.com/acgetchell/la-stack/actions/workflows/rust-clippy.yml/badge.svg?branch=main
[clippy-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/rust-clippy.yml
[codecov-badge]: https://codecov.io/gh/acgetchell/la-stack/graph/badge.svg?token=4eKXa5QjuZ
[codecov-dashboard]: https://codecov.io/gh/acgetchell/la-stack
[codeql-badge]: https://github.com/acgetchell/la-stack/actions/workflows/codeql.yml/badge.svg?branch=main
[codeql-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/codeql.yml
[coverage-badge]: https://github.com/acgetchell/la-stack/actions/workflows/codecov.yml/badge.svg?branch=main
[coverage-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/codecov.yml
[dependabot-badge]: https://github.com/acgetchell/la-stack/actions/workflows/dependabot-auto-merge.yml/badge.svg
[dependabot-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/dependabot-auto-merge.yml
[release-benchmarks-badge]: https://github.com/acgetchell/la-stack/actions/workflows/release-benchmarks.yml/badge.svg
[release-benchmarks-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/release-benchmarks.yml
[semgrep-badge]: https://github.com/acgetchell/la-stack/actions/workflows/semgrep-sarif.yml/badge.svg?branch=main
[semgrep-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/semgrep-sarif.yml
[zizmor-badge]: https://github.com/acgetchell/la-stack/actions/workflows/zizmor.yml/badge.svg?branch=main
[zizmor-workflow]: https://github.com/acgetchell/la-stack/actions/workflows/zizmor.yml
