# shellcheck disable=SC2148
# Justfile for la-stack development workflow
# Install tools: uv run --locked --managed-python --only-group tooling research-repo-tools setup
# Usage: just <command> or just --list

# Use bash with strict error handling for all recipes
set shell := ["bash", "-euo", "pipefail", "-c"]

_run := "uv run --locked --no-sync --no-python-downloads research-repo-tools toolchain run --"
_release_cargo := "uv run --locked --no-sync research-repo-tools toolchain run --tool cargo --"
release_environment := absolute_path("../release-handoffs/.controllers/" + sha256(justfile_directory()))

_pytest_parallel := "-n " + quote(env("LA_STACK_TEST_WORKERS", "4")) + " --dist worksteal --max-worker-restart 0"

# Check and update every workflow and composite through the same explicit scope.
_actions_inputs := quote(".github/workflows") + " " + quote(".github/actions")

# Semgrep misreads Python 3.15's positive RLIM_INFINITY on Linux.
# Keep its inherited stack finite until semgrep/semgrep#11979 is fixed.
semgrep_stack_limit := if os() == "linux" { 'if [[ "$(ulimit -Hs)" == unlimited ]]; then ulimit -s 1048576; fi;' } else { "" }

# One active-document selection for formatting and checks; retain measured history.
_markdown_inputs := "--include '*.md' --exclude CHANGELOG.md --exclude 'docs/archive/**' --exclude 'docs/archives/changelog/**' --exclude docs/performance.md --exclude 'docs/performance-runs/**'"

# Coverage (cargo-llvm-cov)
#
# Common cargo-llvm-cov arguments for all coverage runs.
_coverage_base_args := '''--features exact \
  --workspace --lib --tests \
  --verbose'''

# All parallel work shares the completed policy/setup phase in this invocation.
[parallel]
[private]
_ci-execution: _ci-rust test-python

# Cheap policy failures stop before either execution lane starts.
[private]
_ci-policy: action-lint actions-check workflow-allowlist-check zizmor markdown-check spell-check _version-check changelog-check toml-parse-check toml-fmt-check toml-lint yaml-fmt-check yaml-lint citation-check validate-json justfile-fmt-check python-check cargo-lock-check fmt-check semgrep semgrep-test unused-deps shell-check

# Keep root Cargo outputs and compilation reuse in one sequential lane.
[private]
_ci-rust: clippy-all-targets doc-check test-rust-ci test-doc test-doc-exact bench-compile test-bench-exact examples

# List all public recipes with their arguments and descriptions.
[default]
[private]
_default:
    @just --list

_ensure-actionlint: _ensure-uv
    uv run --locked actionlint -version >/dev/null

# System prerequisites remain consumer-owned.
_ensure-gh:
    @command -v gh >/dev/null || { echo "GitHub CLI is required on PATH." >&2; exit 1; }

_ensure-jq:
    @command -v jq >/dev/null || { echo "jq is required on PATH." >&2; exit 1; }

# Check the release bootstrap before Just starts its isolated Python script.
_ensure-release-uv:
    @uv run --no-config --no-project --isolated --python ">=3.11,<4" --help >/dev/null 2>&1 && \
        uv tool run --no-config --isolated --from uv --help >/dev/null 2>&1 || \
        { echo "release-run requires uv with isolated run and tool run support. Put the uv pinned in pyproject.toml on PATH." >&2; exit 1; }

_ensure-shellcheck: _ensure-uv
    uv run --locked shellcheck --version >/dev/null

_ensure-shfmt: _ensure-uv
    uv run --locked shfmt --version >/dev/null

# uv enforces its exact declaration before running the locked CLI.
# Send prerequisite diagnostics to stderr so generated stdout stays clean.
_ensure-uv:
    uv run --locked --no-sync --no-python-downloads research-repo-tools deps check-uv >&2

_ensure-yamllint: _ensure-uv
    uv run --locked yamllint --version >/dev/null

# Print RRT's acquisition directory for diagnostics and retained-scratch recovery.
[private]
[script("uv", "run", "--locked", "--group", "tooling", "python", "-I")]
_performance-owner:
    from pathlib import Path
    from research_repo_tools.performance_release import load_performance_release
    from research_repo_tools.release_backup import acquisition_directory
    from research_repo_tools.release_metadata import read_package_info

    root = Path.cwd()
    workflow = load_performance_release(root, "tooling/performance-release.toml")
    tag = workflow.current or "v" + read_package_info(root).version
    try:
        print(acquisition_directory(root, workflow.repository, tag), end="")
    except ValueError as error:
        raise SystemExit(str(error)) from error

# Verify the staged bytes against the signed CI artifact in an isolated runtime.
[positional-arguments]
[private]
_release-candidate directory:
    uv run --locked --isolated --managed-python --only-group tooling python -I -m research_repo_tools release --isolated-runtime workflow check-benchmark --directory "$1"

# Run the locked release controller outside the observed checkout, with managed Cargo.
[positional-arguments]
[private]
_release-controller +args:
    just --justfile {{ quote(justfile()) }} release-run --exec-uv {{ quote(release_environment) }} run --locked --active --only-group tooling --no-python-downloads python -I -m research_repo_tools toolchain run --tool cargo -- research-repo-tools "$@"

# Ordinary checks accept unreleased history; final release validation is stricter.
[private]
_version-check: python-sync
    uv run --locked --group dev research-repo-tools release check

# GitHub Actions workflow validation
action-lint: _ensure-actionlint
    uv run --locked research-repo-tools files run --include '.github/workflows/*.yml' --include '.github/workflows/*.yaml' -- actionlint

# Check coupled Actions pins offline in the provisioned environment without syncing.
actions-check:
    uv run --locked --no-sync --no-python-downloads --offline research-repo-tools actions check --policy .github/action-updates.toml {{ _actions_inputs }}

# Audit the repository's Python and Rust lockfiles with the managed OSV scanner.
audit:
    uv run --locked --group dev research-repo-tools security osv uv.lock Cargo.lock

# Run the fixed-dimension benchmark suites.
bench:
    {{ _run }} cargo bench --locked --workspace --features bench

# Compare every available Criterion row with a saved baseline; exploratory only.
bench-compare baseline="last": python-sync
    {{ _run }} uv run --locked research-repo-tools performance compare target/criterion target/criterion --baseline-sample {{ quote(baseline) }} --format markdown --output target/bench-reports/performance.md

# Compile benchmark targets with warnings denied; do not measure timings.
bench-compile:
    CARGO_BUILD_WARNINGS=deny {{ _run }} cargo bench --locked --workspace --no-run --features bench
    CARGO_BUILD_WARNINGS=deny {{ _run }} cargo bench --locked --no-run --features bench,exact --bench exact
    CARGO_BUILD_WARNINGS=deny {{ _run }} cargo bench --locked --no-run --features bench,exact --bench rational_solve
    CARGO_BUILD_WARNINGS=deny {{ _run }} cargo bench --locked --no-run --features bench,exact --bench rational_dot
    CARGO_BUILD_WARNINGS=deny {{ _run }} cargo bench --locked --no-run --features bench,exact --bench polynomial
    CARGO_BUILD_WARNINGS=deny {{ _run }} cargo bench --locked --no-run --features bench,exact --bench public_api

# Run the exact-arithmetic benchmark suite.
[positional-arguments]
bench-exact *args:
    {{ _run }} cargo bench --locked --features bench,exact --bench exact -- "$@"

# Run the outward-rounded interval determinant benchmark suite.
bench-interval:
    {{ _run }} cargo bench --locked --features bench --bench interval

# Run the cheaper latest measurements used for latest-vs-last reports.
bench-latest: bench-vs-linalg-la-stack bench-exact

# Run latest measurements and render the latest-vs-last performance report.
bench-latest-vs-last baseline="last": bench-latest
    just bench-compare {{ quote(baseline) }}

# Run the certified dot-product and affine-difference benchmark suite.
bench-linear-form:
    {{ _run }} cargo bench --locked --features bench --bench linear_form

# Verify all raw files in a local saved Criterion baseline.
bench-release-check tag criterion_dir="target/criterion": _ensure-uv
    {{ _run }} uv run --locked research-repo-tools performance verify-saved tooling/criterion-saved.toml --saved-sample {{ quote(tag) }} --criterion-dir {{ quote(criterion_dir) }}

# Discover benchmarks with a fresh Criterion directory and write a local inventory.
bench-release-inventory: _ensure-uv
    #!/usr/bin/env bash
    set -euo pipefail
    [[ ! -e "${CRITERION_HOME:-target/criterion}" ]] || { echo "Release discovery requires a fresh Criterion directory" >&2; exit 1; }
    {{ _run }} uv run --locked research-repo-tools performance discover tooling/criterion-inventory.toml --output target/release-benchmark-inventory.json
    jq -r '.suites | to_entries[] | "[release-baseline] \(.key): \(.value | length) benchmarks; nominal warmup + measurement \((.value | length) * 8 / 60) min; planning estimate at 12 s/benchmark \((.value | length) * 12 / 60) min (not an upper bound)"' target/release-benchmark-inventory.json

# Save a local Criterion baseline. Defaults to all public la-stack cases.
bench-save-baseline tag suite="all":
    #!/usr/bin/env bash
    set -euo pipefail
    suite={{ quote(suite) }}
    case "$suite" in
        all)
            {{ _run }} just --justfile tooling/performance.just --working-directory . la-stack measure {{ quote(tag) }}
            ;;
        public-default|public-exact)
            {{ _run }} just --justfile tooling/performance.just --working-directory . "$suite" measure {{ quote(tag) }}
            ;;
        exact)
            {{ _run }} cargo bench --locked --features bench,exact --bench exact -- --noplot --save-baseline {{ quote(tag) }}
            ;;
        vs_linalg)
            {{ _run }} cargo bench --locked -p la-stack-comparison --features bench --bench vs_linalg -- --noplot --save-baseline {{ quote(tag) }}
            ;;
        *)
            echo "unknown benchmark suite: $suite" >&2
            exit 2
            ;;
    esac

# Save the public la-stack cases under the local Criterion baseline name last.
bench-save-last:
    just bench-save-baseline last

# Bench the la-stack vs nalgebra/faer comparison suite.
bench-vs-linalg filter="":
    #!/usr/bin/env bash
    set -euo pipefail
    filter={{ quote(filter) }}
    if [ -n "$filter" ]; then
        {{ _run }} cargo bench --locked -p la-stack-comparison --features bench --bench vs_linalg -- "$filter"
    else
        {{ _run }} cargo bench --locked -p la-stack-comparison --features bench --bench vs_linalg
    fi

# Measure only la-stack rows without generating incomplete peer HTML reports.
bench-vs-linalg-la-stack:
    {{ _run }} cargo bench --locked -p la-stack-comparison --features bench --bench vs_linalg -- la_stack --noplot

# Run only la-stack vs_linalg measurements, then compare available Criterion rows.
bench-vs-linalg-latest-vs baseline="last": bench-vs-linalg-la-stack
    just bench-compare {{ quote(baseline) }}

# Quick iteration (reduced runtime, no Criterion HTML).
bench-vs-linalg-quick filter="":
    #!/usr/bin/env bash
    set -euo pipefail
    filter={{ quote(filter) }}
    if [ -n "$filter" ]; then
        {{ _run }} cargo bench --locked -p la-stack-comparison --features bench --bench vs_linalg -- "$filter" --quick --noplot
    else
        {{ _run }} cargo bench --locked -p la-stack-comparison --features bench --bench vs_linalg -- --quick --noplot
    fi

# Build the library in the debug profile.
build:
    {{ _run }} cargo build

# Build the library in the release profile.
build-release:
    {{ _run }} cargo build --release

# Verify Cargo.toml and the committed Cargo.lock are synchronized.
cargo-lock-check:
    {{ _run }} cargo metadata --locked --format-version 1 --no-deps > /dev/null

# Generate, normalize, and rotate completed minor series with the pinned shared CLI.
changelog: tools-check python-sync
    {{ _run }} research-repo-tools changelog generate

# Rotate existing history without regenerating release notes.
changelog-archive: python-sync
    uv run --locked --group dev research-repo-tools changelog archive

# Check release headings and all archives without writing files.
changelog-check: tools-check python-sync
    #!/usr/bin/env bash
    set -euo pipefail
    shopt -s nullglob
    uv run --locked --group dev research-repo-tools changelog check
    {{ _run }} rumdl check --no-cache --config pyproject.toml CHANGELOG.md docs/archives/changelog/*.md

# Preview changelog generation; tagged previews default to the prepared citation date.
[positional-arguments]
changelog-preview *args: tools-check python-sync
    #!/usr/bin/env bash
    set -euo pipefail
    {{ _run }} uv run --locked --no-sync research-repo-tools changelog generate --dry-run "$@"

# Generate a prospective release using the citation date unless an ISO date is supplied.
changelog-release tag date="": tools-check python-sync
    {{ _run }} uv run --locked --no-sync research-repo-tools changelog generate --tag {{ quote(tag) }} {{ if date == "" { "" } else { "--date " + quote(date) } }}

# Check (non-mutating): run all linters/validators
check: lint
    @echo "✅ Checks complete!"

# Fast compile check (no binary produced)
check-fast:
    {{ _run }} cargo check

# Run the complete local CI validation, tests, examples, and benchmark compilation.
ci: python-sync tools-check _ci-policy _ci-execution
    @echo "🎯 CI checks complete!"

# Exercise candidate acceptance separately on a dedicated native CI runner.
ci-candidate: (test-python "-m" "release_candidate")

# Prepare native release provenance in CI; verified development tooling keeps ordinary checks available.
[script("uv", "run", "--locked", "--no-sync", "--no-python-downloads", "research-repo-tools", "toolchain", "run", "--tool", "cargo", "--", "python", "-I")]
ci-dependencies: python-sync
    import sys
    from pathlib import Path
    from research_repo_tools.cli import main
    from research_repo_tools.dependency_provenance import check_development_dependency
    if check_development_dependency(Path.cwd()) is not None:
        print("Verified development tooling pin; release provenance requires a published supplier.")
    else:
        from research_repo_tools.process import run_safe_command
        run_safe_command("cargo", ["fetch", "--locked"], cwd=Path.cwd(), timeout=600)
        for action in ("dependency-builds", "dependencies"):
            status = main(["release", action])
            if status:
                sys.exit(status)

# Complete shared policy checks before hosted CI starts independent native jobs.
ci-policy: python-sync tools-check _ci-policy

# Run every Python consumer test outside the separate candidate-acceptance job.
ci-python: (test-python "-m" "not release_candidate")

# Keep Cargo compilation, tests, docs, examples, and benchmark checks on one runner.
ci-rust: python-sync tools-check _ci-rust

# Validate CITATION.cff against the Citation File Format schema.
citation-check: _ensure-uv
    uvx --from cffconvert==2.0.0 cffconvert --validate -i CITATION.cff

# Clean build artifacts
clean:
    {{ _run }} cargo clean
    rm -rf target/llvm-cov
    rm -rf coverage

# Check every workspace target with default and all features.
clippy-all-targets:
    {{ _run }} cargo clippy --workspace --all-targets
    {{ _run }} cargo clippy --workspace --all-targets --all-features

# Core library Clippy checks used by the orthogonal CI graph.
clippy-core:
    {{ _run }} cargo clippy --workspace --lib
    {{ _run }} cargo clippy --workspace --lib --all-features

# Clippy for the "exact" feature (catches feature-gated lint issues)
clippy-exact:
    {{ _run }} cargo clippy --features exact --all-targets

# Coverage analysis for local development (HTML output)
coverage: tools-check
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p target/llvm-cov
    {{ _run }} cargo llvm-cov nextest {{ _coverage_base_args }} --open --output-dir target/llvm-cov -P coverage
    echo "Coverage report generated: target/llvm-cov/html/index.html"

# Coverage analysis for CI (XML output for Codecov)
coverage-ci: tools-check
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p coverage
    {{ _run }} cargo llvm-cov nextest {{ _coverage_base_args }} --cobertura --output-path coverage/cobertura.xml -P coverage

# Summarize an existing Cobertura report without rerunning coverage.
coverage-report report="coverage/cobertura.xml": python-sync
    uv run --locked research-repo-tools coverage report --report {{ quote(report) }}

# Preview a configured Python/Cargo source transition; pass --apply to publish manifests and locks.
[positional-arguments]
dependency-source name *args:
    {{ _run }} uv run --locked --no-sync research-repo-tools deps source "$@"

# Documentation build checks for the default and exact-feature public APIs.
doc-check:
    RUSTDOCFLAGS='-D warnings' {{ _run }} cargo doc --no-deps
    RUSTDOCFLAGS='-D warnings' {{ _run }} cargo doc --no-deps --features exact

# Build and run all library examples, including exact arithmetic.
examples:
    {{ _run }} research-repo-tools validation cargo-examples tooling/examples.toml

# Fix (mutating): apply formatters/auto-fixes
fix: toml-fix fmt python-fix shell-fix markdown-fix yaml-fix
    @echo "✅ Fixes applied!"

# Rust formatting
fmt:
    {{ _run }} cargo fmt --all

# Check Rust formatting without changing files.
fmt-check:
    {{ _run }} cargo fmt --all -- --check

# Check workflow syntax and security findings.
github-actions-check: action-lint actions-check workflow-allowlist-check zizmor
    @echo "✅ GitHub Actions checks complete!"

# File validation
# Keep the command-memory layer itself canonically formatted.
justfile-fmt-check:
    just --fmt --check
    just --justfile tooling/performance.just --fmt --check

# Check code, documentation, and configuration without changing sources.
lint: lint-code lint-docs lint-config

# Check Rust, Python, and shell code without changing sources.
lint-code: rust-core-check python-check shell-check

# Check JSON, TOML, YAML, workflow security, and Just formatting.
lint-config: validate-json toml-check yaml-check github-actions-check justfile-fmt-check

# Check Markdown, spelling, release metadata, and generated changelogs.
lint-docs: markdown-ci _version-check changelog-check

# Check active Markdown formatting, local links, and line lengths.
markdown-check: tools-check _ensure-uv
    {{ _run }} research-repo-tools files run {{ _markdown_inputs }} -- rumdl check
    uv run --locked research-repo-tools files run {{ _markdown_inputs }} --exclude README.md -- research-repo-tools docs check-lines

# Check active Markdown and spelling without changing files.
markdown-ci: markdown-check spell-check
    @echo "✅ Markdown checks complete!"

# Format active Markdown files; preserve generated and archived records.
markdown-fix: tools-check
    {{ _run }} research-repo-tools files run {{ _markdown_inputs }} -- rumdl check --fix

# Capture retained scratch evidence. Pass --promote to publish its report in the same operation.
[positional-arguments]
performance-capture *args:
    #!/usr/bin/env bash
    set -euo pipefail
    if [[ $# -gt 0 && $1 != --* ]]; then
        owner=$1
        shift
    else
        owner=$(just _performance-owner)
    fi
    {{ _run }} uv run --locked --no-sync research-repo-tools performance capture tooling/performance-release.toml --owner "$owner" "$@"

# Render the retained release report offline, with independent eligibility checks.
performance-doc: python-sync
    {{ _run }} uv run --locked research-repo-tools performance promote tooling/performance-report.toml

# Measure tracked and nonignored untracked current inputs against the latest release.
performance-local: _ensure-gh python-sync
    {{ _run }} uv run --locked research-repo-tools performance measure tooling/measurements/full.toml --mode current-vs-latest --repository acgetchell/la-stack --allow-git-mutations --payload target/bench-reports/full/run.json --manifest target/bench-reports/full/evidence.json --report target/bench-reports/full/report.md

# Measure the comparison suite while retaining baseline-phase nalgebra/faer context.
performance-local-non-exact: _ensure-gh python-sync
    {{ _run }} uv run --locked research-repo-tools performance measure tooling/measurements/non-exact.toml --mode current-vs-latest --repository acgetchell/la-stack --allow-git-mutations --payload target/bench-reports/non-exact/run.json --manifest target/bench-reports/non-exact/evidence.json --report target/bench-reports/non-exact/report.md

# Measure two existing tags with the full or non-exact declaration.
performance-measure current_tag baseline_tag view="full": python-sync
    {{ _run }} uv run --locked research-repo-tools performance measure {{ quote("tooling/measurements/" + view + ".toml") }} {{ quote(current_tag) }} {{ quote(baseline_tag) }} --allow-git-mutations --payload {{ quote("target/bench-reports/" + view + "/run.json") }} --manifest {{ quote("target/bench-reports/" + view + "/evidence.json") }} --report {{ quote("target/bench-reports/" + view + "/report.md") }}

# Save independent source assertions; opt in to fetching with --fetch-tags --allow-git-mutations.
[positional-arguments]
performance-prepare *args: _ensure-gh python-sync
    #!/usr/bin/env bash
    set -euo pipefail
    {{ _run }} uv run --locked --no-sync research-repo-tools performance prepare tooling/performance-release.toml "$@"

# Promote the explicitly selected full scratch run; missing inputs never fall back.
performance-promote: python-sync
    {{ _run }} uv run --locked research-repo-tools performance promote tooling/performance-report.toml --payload target/bench-reports/full/run.json --manifest target/bench-reports/full/evidence.json

# Publish the README using preparation, an explicit current series baseline, or a pair.
[positional-arguments]
performance-readme *args: python-sync
    #!/usr/bin/env bash
    set -euo pipefail
    if [[ $# -gt 0 && $1 != -* ]]; then
        sources=()
        while [[ $# -gt 0 && $1 != -* ]]; do
            sources+=("$1")
            shift
        done
        case ${#sources[@]} in
            2) set -- --current-release "${sources[0]}" --current-revision "${sources[1]}" "$@" ;;
            4) set -- --current-release "${sources[0]}" --current-revision "${sources[1]}" --baseline-release "${sources[2]}" --baseline-revision "${sources[3]}" "$@" ;;
            *) echo "Expected a release and revision for each selected benchmark source." >&2; exit 2 ;;
        esac
    fi
    {{ _run }} uv run --locked --no-sync research-repo-tools performance readme tooling/performance-release.toml "$@"

# Fetch tags, prepare source assertions, measure, retain, and promote the release report.
performance-release progress="human" cadence="300" checkpoint="target/bench-reports/full/checkpoint" mode="fresh": _ensure-gh python-sync
    #!/usr/bin/env bash
    set -euo pipefail
    mkdir -p target/bench-reports/full
    started=$(date +%s)
    trap 'status=$?; elapsed=$(($(date +%s) - started)); printf "performance-release: %s seconds; exit %s\\n" "$elapsed" "$status" | tee target/bench-reports/full/runtime.txt' EXIT
    args=(--checkpoint {{ quote(checkpoint) }})
    case {{ quote(mode) }} in
        fresh)
            {{ _run }} uv run --locked --no-sync research-repo-tools performance prepare tooling/performance-release.toml --fetch-tags --allow-git-mutations --release-intent "${args[@]}"
            ;;
        resume) args+=(--resume) ;;
        *) echo "mode must be fresh or resume" >&2; exit 2 ;;
    esac
    owner=$(just _performance-owner)
    printf 'Independent acquisition record: %s\n' "$owner" >&2
    {{ _run }} uv run --locked --no-sync research-repo-tools performance release tooling/performance-release.toml --release-intent --allow-git-mutations --progress {{ quote(progress) }} --progress-cadence {{ quote(cadence) }} "${args[@]}"

# Revalidate a checkpoint and acquire only eligible missing work, reusing saved preparation.
performance-resume checkpoint="target/bench-reports/full/checkpoint" progress="human" cadence="300": (performance-release progress cadence checkpoint "resume")

# Render a named metric/statistic/axis view from explicitly retained or scratch inputs.
plot-vs-linalg current_tag current_revision baseline_tag baseline_revision view="lu_solve-median-linear" input="retained": python-sync
    {{ _run }} uv run --locked research-repo-tools performance publish {{ quote("tooling/plots/" + input + "/" + view + ".toml") }} --artifacts-only --current-release {{ quote(current_tag) }} --current-revision {{ quote(current_revision) }} --baseline-release {{ quote(baseline_tag) }} --baseline-revision {{ quote(baseline_revision) }}

# Verify clean Cargo source packaging with default and exact features, without upload.
publish-check:
    {{ _release_cargo }} cargo publish --locked --package la-stack --registry crates-io --dry-run
    {{ _release_cargo }} cargo publish --locked --package la-stack --registry crates-io --dry-run --features exact

# Check Python formatting, lint, fixtures, and types.
python-check: python-sync
    uv run --locked research-repo-tools python check

# Check Python tooling and run its consumer integration tests.
python-ci: python-check test-python
    @echo "✅ Python checks complete!"

# Apply Python lint fixes and formatting.
python-fix: python-sync
    uv run --locked research-repo-tools python fix

# Lint deliberate Python fixtures with their declared exceptions.
python-fixture-lint: python-sync
    uv run --locked ruff check tests/semgrep/scripts/

# Check Python formatting, including static-analysis fixtures.
python-format-check: python-sync
    uv run --locked research-repo-tools files run --include '*.py' --include '*.pyi' -- ruff format --check --no-force-exclude --no-respect-gitignore

# Lint Python support tools and their tests.
python-lint: python-sync
    uv run --locked research-repo-tools files run --include '*.py' --include '*.pyi' -- ruff check --no-fix --no-fix-only --no-force-exclude --no-respect-gitignore

# Synchronize the locked Python development environment.
python-sync: _ensure-uv
    uv sync --locked --group dev

# Check all Python support and fixture types; fail on every diagnostic.
python-typecheck: python-sync
    uv run --locked research-repo-tools python typecheck

# Use explicit shared asset/recovery operations with an isolated trusted runtime.
[positional-arguments]
release-assets +args:
    uv run --locked --isolated --managed-python --only-group tooling python -I -m research_repo_tools release --isolated-runtime assets "$@"

# Verify the staged benchmark attachment. Complete --recover-run for a lost receipt before any rerun.
[positional-arguments]
release-benchmarks tag *args:
    just _release-controller release workflow benchmarks "$@"

# Verify upstream tooling publication before release preparation or acquisition.
release-dependencies:
    {{ _run }} uv run --locked --no-sync research-repo-tools release dependencies

# Rebuild declared registry sources and authenticate this machine's installed wheels.
release-dependency-builds: python-sync
    {{ _release_cargo }} cargo fetch --locked
    {{ _release_cargo }} uv run --locked --no-sync research-repo-tools release dependency-builds

# Freeze the original native and benchmark evidence for the clean main commit.
[positional-arguments]
release-evidence *args:
    just _release-controller release evidence accept "$@"

# Compare the staged draft and generated notes with their original identities.
[positional-arguments]
release-inspect tag:
    just _release-controller release workflow inspect "$1"

# Print release notes from the root changelog or a completed minor archive.
release-notes tag: python-sync
    uv run --locked --group dev research-repo-tools changelog notes {{ quote(tag) }}

# Verify default and all-feature archive identity and the exact-feature dry run.
[positional-arguments]
release-package directory:
    {{ _release_cargo }} cargo publish --locked --package la-stack --registry crates-io --dry-run --features exact
    {{ _release_cargo }} research-repo-tools validation cargo-package --package la-stack --output "$1"

# Verify the clean release commit against the original, independently retained acquisition.
[positional-arguments]
release-preflight commit="" owner="":
    #!/usr/bin/env bash
    set -euo pipefail
    if [[ -z "${1:-}" && -z "${2:-}" ]]; then
        exec just _release-controller release workflow preflight
    fi
    commit=${1:-$(git rev-parse HEAD)}
    owner=${2:-$(just _performance-owner)}
    acquisition=$(cat -- "$owner/acquisition.sha256")
    publication=$(cat -- "$owner/publication.sha256")
    just _release-controller release evidence candidate-preflight \
        --checkout . --commit "$commit" --policy "$owner/policy.json" --payload "$owner/run.json" --manifest "$owner/evidence.json" \
        --acquisition-sha256 "$acquisition" --publication-receipt "$owner/publication.json" --publication-sha256 "$publication"

# Publish the reviewed immutable inventory to GitHub.
[positional-arguments]
release-publish tag *args:
    just _release-controller release workflow publish "$@" --approve

# Recover a failed original published event against the reviewed crate.
[positional-arguments]
release-recover-event tag +args:
    just _release-controller release workflow recover-event "$@"

# Check whether the registry version is present or absent. Use release-verify for its checksum.
[positional-arguments]
release-registry tag +args:
    just _release-controller release registry "$@"

# Recheck the complete draft and record its reviewed digest.
[positional-arguments]
release-review tag *args:
    just _release-controller release workflow review "$@"

# Invoke a Just recipe under the reviewed exact uv, including from a mismatched shell.
[env("RRT_RELEASE_JUSTFILE", justfile())]
[env("RRT_RELEASE_PATH", env("PATH"))]
[env("RRT_RELEASE_UV", env("UV", ""))]
[env("RRT_RELEASE_UV_RUN_RECURSION_DEPTH", env("UV_RUN_RECURSION_DEPTH", ""))]
[env("RRT_RELEASE_VIRTUAL_ENV", env("VIRTUAL_ENV", ""))]
[positional-arguments]
[script("uv", "run", "--no-config", "--no-project", "--isolated", "--python", ">=3.11,<4", "python", "-I")]
release-run +args: _ensure-release-uv
    import os, re, subprocess, sys, tomllib
    with open("pyproject.toml", "rb") as manifest:
        tool = tomllib.load(manifest).get("tool")
    uv = tool.get("uv") if isinstance(tool, dict) else None
    pin = uv.get("required-version") if isinstance(uv, dict) else None
    if not isinstance(pin, str) or not re.fullmatch(r"==(?:0|[1-9][0-9]*)(?:\.(?:0|[1-9][0-9]*)){2}", pin):
        sys.exit("release-run requires [tool.uv].required-version = ==X.Y.Z")

    # The bootstrap interpreter is temporary. Restore the caller's resolver and controller identity.
    for key in ("PATH", "UV", "UV_RUN_RECURSION_DEPTH", "VIRTUAL_ENV"):
        original = os.environ.pop("RRT_RELEASE_" + key)
        if original:
            os.environ[key] = original
        else:
            os.environ.pop(key, None)
    selected = os.environ.pop("RRT_RELEASE_JUSTFILE")
    args = sys.argv[1:]
    if args[0] == "--exec-uv":
        if len(args) < 3:
            sys.exit("release-run --exec-uv requires an environment argument and a uv command")
        environment, *arguments = args[1:]
        if environment:
            os.environ["VIRTUAL_ENV"] = environment
        command = ["uv", *arguments]
    else:
        command = ["just", "--justfile", selected, *args]
    if subprocess.check_output(["uv", "--version"], text=True).split()[:2] != ["uv", pin[2:]]:
        command = ["uv", "tool", "run", "--no-config", "--isolated", "--from", "uv" + pin, "--", *command]
    sys.exit(subprocess.run(command).returncode)

# Stage the verified files or resume the journal on the same draft.
[positional-arguments]
release-stage *args:
    just _release-controller release workflow stage "$@" --approve

# Show the retained state for this release commit.
[positional-arguments]
release-status *args:
    just _release-controller release workflow status "$@"

# Open or recover the protected crates.io deployment.
[positional-arguments]
release-upload tag *args:
    just _release-controller release workflow upload "$@" --approve

# Verify the immutable release inventory and the published crate checksum.
[positional-arguments]
release-verify tag *args:
    just _release-controller release workflow verify "$@"

# Require final changelog, citation date and package metadata agreement.
release-version-check: python-sync
    uv run --locked --group dev research-repo-tools release check --final-release

# Review branch and local changes against a verified origin/main, or an explicit local base.
review base="origin/main":
    uv run --locked --group dev research-repo-tools review branch --base={{ quote(base) }}

# Review staged, unstaged, and non-ignored untracked changes without a remote lookup.
review-uncommitted:
    uv run --locked --group dev research-repo-tools review uncommitted

# Check library contracts, docs, static analysis, and dependencies.
rust-core-check: cargo-lock-check fmt-check clippy-core doc-check semgrep semgrep-test unused-deps
    @echo "✅ Rust core checks complete!"

# Run the shared dependency and full-history secret scans.
security: audit security-secrets

# Scan reachable Git history and current tracked/nonignored files with redacted reports.
security-secrets:
    uv run --locked --group dev research-repo-tools security secrets

# Repository-owned Semgrep rules for project-specific diagnostics.
semgrep: _ensure-uv
    {{ semgrep_stack_limit }} uv run --locked --group dev semgrep --metrics off --error --strict --timeout 30 --config semgrep.yaml .

# Fixture tests for repository-owned Semgrep rules.
semgrep-test: python-sync
    {{ semgrep_stack_limit }} uv run --locked --group dev research-repo-tools semgrep check-fixtures

# Install declared managed tools and explicitly synchronize dev.
setup: _ensure-gh _ensure-jq
    uv run --locked --managed-python --only-group tooling research-repo-tools setup
    {{ _run }} cargo build

# Tool-only setup; compilation belongs to setup.
setup-tools: _ensure-gh _ensure-jq
    uv run --locked --managed-python --only-group tooling research-repo-tools setup

# Check shell script lint and formatting.
shell-check: _ensure-shellcheck _ensure-shfmt
    uv run --locked research-repo-tools files run --include '*.sh' --batch-size 4 -- shellcheck -x
    uv run --locked research-repo-tools files run --include '*.sh' -- shfmt -d

# Format maintained shell scripts.
shell-fix: _ensure-shfmt
    uv run --locked research-repo-tools files run --include '*.sh' --batch-size 1 -- shfmt -w

# Spell check (typos)
spell-check: tools-check
    {{ _run }} research-repo-tools files run --exclude typos.toml -- typos --config typos.toml --force-exclude --

# Recheck final evidence and create the annotated tag with managed Cargo.
[positional-arguments]
tag version *args:
    just _release-controller changelog tag "$@"

# Replace an existing local tag only after rechecking saved release evidence.
[positional-arguments]
tag-force version *args:
    just tag "$@" --force

# Preview the annotation after verifying the selected tag target.
[positional-arguments]
tag-preview version *args:
    just tag "$@" --dry-run

# Run library unit tests and default-feature doctests.
test: test-unit test-doc

# Run all Rust tests, doctests, and Python integration tests.
test-all: test-rust test-python
    @echo "✅ All tests passed"

# Exercise the full exact benchmark harness in Criterion test mode.
test-bench-exact: (bench-exact "--test")

# Smoke-test deterministic inputs and configuration shared with benchmark suites.
test-bench-inputs: tools-check
    {{ _run }} cargo nextest run --workspace --profile ci --features bench,exact --test vs_linalg_inputs --test exact_bench_config --test column_basis --test rational_dot --test interval_solve --test polynomial_bench_inputs --verbose

# Run default-feature Rust doctests.
test-doc:
    {{ _run }} cargo test --doc --verbose

# Run Rust doctests with exact arithmetic enabled.
test-doc-exact:
    {{ _run }} cargo test --features exact --doc --verbose

# Tests for the "exact" feature (exact determinants, conversions, and Bareiss solves)
test-exact: tools-check test-doc-exact
    {{ _run }} cargo nextest run --profile ci --features exact --verbose

# Run Rust integration tests with nextest.
test-integration: tools-check
    {{ _run }} cargo nextest run --profile ci --tests --verbose

# Compile all integration-test targets without running them.
test-integration-compile: tools-check
    {{ _run }} cargo nextest run --all-features --tests --no-run

# Run Python consumer integration and benchmark-policy tests.
[positional-arguments]
test-python *args: tools-check python-sync
    {{ semgrep_stack_limit }} {{ _run }} uv run --locked --no-sync pytest -q {{ _pytest_parallel }} --durations=20 "$@"

# Run all runnable Rust tests and both doctest configurations.
test-rust: test-rust-ci test-doc test-doc-exact
    @echo "✅ Rust tests passed"

# Run the ordinary unit and integration suite, including benchmark input tests.
test-rust-ci: tools-check
    {{ _run }} cargo nextest run --workspace --release --profile ci --all-features --lib --tests --verbose

# Run the release-only complement of CI's test selection with an expanded property sample.
test-slow: tools-check
    PROPTEST_CASES=256 {{ _run }} cargo nextest run --locked --workspace --release --profile ci --all-features --lib --tests --ignore-default-filter -E 'not default()' --no-tests fail

# Run library unit tests with nextest.
test-unit: tools-check
    {{ _run }} cargo nextest run --profile ci --lib --verbose

# Check TOML parsing, formatting, and lint without changing files.
toml-check: toml-parse-check toml-fmt-check toml-lint

# Format maintained TOML files.
toml-fix: tools-check
    {{ _run }} research-repo-tools files run --include '*.toml' -- taplo fmt

# Check TOML formatting without changing files.
toml-fmt-check: tools-check
    {{ _run }} research-repo-tools files run --include '*.toml' -- taplo fmt --check

# Lint maintained TOML files.
toml-lint: tools-check
    {{ _run }} research-repo-tools files run --include '*.toml' -- taplo lint

# Validate TOML syntax independently with Python's standard-library parser.
toml-parse-check: python-sync
    uv run --locked research-repo-tools files run --include '*.toml' -- uv run --locked python -c 'import pathlib, sys, tomllib; [tomllib.loads(pathlib.Path(path).read_text(encoding="utf-8")) for path in sys.argv[1:]]'

# Check installed tools without synchronization, downloads, or installation.
[positional-arguments]
tools-check *args:
    uv run --locked --no-sync --no-python-downloads research-repo-tools toolchain check "$@"

# Preview obsolete managed installations; pass --apply for explicit removal.
[positional-arguments]
tools-clean *args:
    uv run --locked --no-sync research-repo-tools toolchain clean "$@"

# Export verified managed paths to GITHUB_ENV in hosted workflows.
[positional-arguments]
tools-export *args:
    uv run --locked --no-sync --no-python-downloads research-repo-tools toolchain export "$@"

# Run a command with verified tools; optional --tool selections precede --.
[positional-arguments]
tools-run +args:
    uv run --locked --no-sync --no-python-downloads research-repo-tools toolchain run "$@"

# Install selected declared tools, or the complete catalog when no selection is given.
[positional-arguments]
tools-sync *args:
    uv run --locked --managed-python --only-group tooling research-repo-tools toolchain sync "$@"

# Check for unused direct Cargo dependencies.
unused-deps: tools-check
    {{ _run }} cargo machete

# Upgrade tools before updating dependency requirements and lock resolutions.
update: update-tools update-dependencies
    @echo "✅ Repository dependencies and tools updated."

# Update explicitly selected Actions pins; --dry-run and --check only preview.
[positional-arguments]
update-actions *args:
    uv run --locked --only-group tooling --inexact research-repo-tools actions update --policy .github/action-updates.toml {{ _actions_inputs }} "$@"

# num-bigint and num-rational share public types and must advance together.
update-cargo-dependencies:
    uv run --locked --only-group tooling --inexact research-repo-tools toolchain run -- cargo upgrade --incompatible allow --exclude num-bigint --exclude num-rational
    uv run --locked --only-group tooling --inexact research-repo-tools toolchain run -- cargo update

# Upgrade only declared managed Cargo tools and publish verified TOML pins.
update-cargo-tools:
    uv run --locked --only-group tooling --inexact research-repo-tools toolchain upgrade

# Dependency-only updates leave uv and managed Cargo tool pins unchanged.
update-dependencies: update-cargo-dependencies update-python-dependencies

# Adopt the eligible supplier, advance dev pins, and sync the root environment.
update-python-dependencies:
    uv run --isolated --locked --only-group tooling research-repo-tools deps update-python --all-projects --adopt-supplier tooling

# Upgrade uv through its owner, then declared Cargo tools, then synchronize setup.
update-tools: update-uv update-cargo-tools setup-tools

# Bootstrap outside the project's old uv-version requirement; do not sync here.
update-uv:
    uv run --no-config --no-sync --no-python-downloads research-repo-tools deps update-uv

# Update deterministic release metadata, inferring the previous stable published GitHub release.
[doc('Update package, citation, lockfile, and non-artifact documentation release versions.')]
[positional-arguments]
update-version tag *args: _ensure-gh python-sync
    {{ _run }} research-repo-tools release update "$@"

# Check maintained JSON syntax.
validate-json: _ensure-jq
    uv run --locked research-repo-tools files run --include '*.json' --batch-size 1 -- jq empty

# Validate external workflow and composite-action dependencies against the repository allowlist.
workflow-allowlist-check: python-sync
    uv run --locked research-repo-tools actions allowlist --policy .github/actions-allowlist.json .github/workflows
    # Keep this allowlist scoped to workflows; Semgrep checks composite actions.
    {{ semgrep_stack_limit }} uv run --locked --group dev semgrep --metrics off --error --strict --timeout 30 --config semgrep.yaml .github/actions

# Check YAML and CFF formatting and lint.
yaml-check: yaml-fmt-check yaml-lint

# Format maintained YAML and CFF files.
yaml-fix: tools-check
    {{ _run }} research-repo-tools files run --include '*.yml' --include '*.yaml' --include CITATION.cff -- dprint fmt --incremental=false

# Check YAML and CFF formatting without changing files.
yaml-fmt-check: tools-check
    {{ _run }} research-repo-tools files run --include '*.yml' --include '*.yaml' --include CITATION.cff -- dprint check --incremental=false

# Lint maintained YAML and CFF files.
yaml-lint: _ensure-yamllint
    uv run --locked research-repo-tools files run --include '*.yml' --include '*.yaml' --include CITATION.cff -- yamllint --strict -c .yamllint

# Audit workflows with the declared scanner and shared authentication policy.
[positional-arguments]
zizmor *args:
    uv run --locked --group dev research-repo-tools zizmor check "$@"
