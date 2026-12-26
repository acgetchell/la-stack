# Measuring Coverage

la-stack uses `cargo-llvm-cov` with `cargo-nextest` for local and CI coverage.
Both coverage recipes use Rust's LLVM source-based instrumentation, run the
same unit and integration test surface, and select nextest's `coverage`
profile:

```bash
cargo llvm-cov nextest --features exact --workspace --lib --tests \
  --remap-path-prefix --ignore-filename-regex '^/cargo/(registry|git)/' -P coverage
```

## Local HTML

Generate the local developer report with:

```bash
just coverage
```

The HTML report is written to:

```text
target/llvm-cov/html/index.html
```

The report opens automatically after generation.

## CI reports

Generate the CI-compatible reports with:

```bash
just coverage-ci
```

The Cobertura coverage report is written to:

```text
coverage/cobertura.xml
```

Nextest also writes JUnit test results to:

```text
target/nextest/coverage/test-results/junit.xml
```

The Codecov workflow uses the shared tool setup to install the `cargo-llvm-cov`
and `cargo-nextest` versions declared in `pyproject.toml` under
`[tool.research-repo-tools.toolchain.cargo]`, plus the `llvm-tools-preview`
component declared in `rust-toolchain.toml`, and runs `just coverage-ci`.
The recipe uses RRT to parse Cobertura XML and summarize line coverage by file.
It also checks that nextest wrote a nonempty JUnit report. The workflow uploads
both reports to Codecov and archives each report directory as a workflow artifact.
Local setup via `just setup-tools` installs the same Rust component and Cargo
subcommands. Run `just coverage-report` to summarize the saved XML again without
rerunning tests.

## Coverage policy

- Keep `just coverage-ci` as the single source of truth for CI coverage
  arguments; workflows should install tools and upload artifacts, not duplicate
  the coverage command.
- Keep nextest's `coverage` profile deterministic: retries are disabled,
  timeouts allow for LLVM instrumentation overhead, and JUnit output is
  configured in `.config/nextest.toml`.
- Use `--cobertura --output-path coverage/cobertura.xml` for services that
  consume Cobertura XML.
- Use `--open --output-dir target/llvm-cov` for local reports.
- Preserve the crate's full coverage surface with the `exact` feature and
  `--workspace --lib --tests`.
- Report library coverage while still running integration tests. With Cargo's
  `trim-paths`, workspace paths are relative. Use `--remap-path-prefix` so
  `cargo-llvm-cov` recognizes `tests/`, `examples/`, and `benches/` at those
  paths. Exclude dependencies under the virtual `/cargo/registry/` and
  `/cargo/git/` roots. Codecov applies [its configuration](../.codecov.yml)
  to the resulting report.
- Doc-test coverage remains intentionally disabled because `cargo-llvm-cov`
  marks that path as unstable.
