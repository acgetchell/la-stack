# Rust 1.100 compiler and sample-PGO study

Keep the existing compiler policy and leave sample PGO disabled in the default build.
On one Apple M4 Max, Rust 1.100.0 reduced median latency for the near-singular exact sign by 3.0–4.1% across two sessions.
The same compiler increased median latency for the 4D LU factorization and solve by 1.2–1.7%.
These measurements support workload-specific conclusions. [Study scope (#347)](https://github.com/acgetchell/la-stack/issues/347)

## Matched compiler comparison

Both compilers built the unmodified library, benchmark harness, tests and Cargo.lock from
[`32de48e`](https://github.com/acgetchell/la-stack/tree/32de48e4cc216f2d58ae4dc9a4d8c6d028328f90),
the last commit before the 1.100 migration. Current library sources use methods such as `bool::toggle` that fail to compile with stable 1.99.1.
The archived inputs keep features, fixtures and dependency resolution identical. Cargo.lock SHA-256 is
`2c943cfe75caf4128c449b6b33dc74f4055a256cd10b248f1ff2c48c0f3de3b3`.

Both builds used the native `aarch64-apple-darwin` target, Cargo's bench profile, fat LTO and one codegen unit.
There were no compiler flag, CPU-target or build-profile overrides. Rust 1.99.1 used LLVM 23.1.1 and Rust 1.100.0 used LLVM 23.1.5.
Each compiler passed all 1,143 release-mode workspace unit and integration tests, including the independent benchmark input oracles.
The property-test configuration requested 256 cases with seed 347. Each measured binary also passed Criterion test mode on the selected inputs.

The eight cases exercise a closed-form determinant, two factorizations with solves, a certified bound,
well-conditioned and fallback exact signs, a near-singular exact solve and a prepared linear form with cancellation.
The fixed 4D cases exercise common small-matrix operations. The 3D near-singular input forces the integer sign fallback.
Other dimensions, third-party library timings and allocation costs are outside this comparison.

The December 6 sessions ran serially on macOS 27.2.1 (26B131). Session 1 ran 1.99.1 then 1.100.0. Session 2 reversed the order.
Each observation used a 3 s warm-up, 5 s measurement, 100 samples and 100,000 bootstrap resamples.
The percentage is the change in the median time per operation, measured in nanoseconds. Negative values indicate lower latency with 1.100.0.

| Operation | Session 1, 1.99.1 → 1.100.0 (ns) | Change | Session 2, 1.99.1 → 1.100.0 (ns) | Change |
|---|---:|---:|---:|---:|
| 4D determinant | 2.582 → 2.593 | +0.4% | 2.600 → 2.601 | +0.03% |
| 4D LU factorization and solve | 23.848 → 24.253 | +1.7% | 23.683 → 23.959 | +1.2% |
| 4D LDLT factorization and solve | 17.281 → 16.839 | −2.6% | 16.727 → 16.553 | −1.0% |
| 4D direct determinant with error bound | 6.924 → 6.900 | −0.3% | 6.882 → 6.853 | −0.4% |
| 4D well-conditioned exact determinant sign | 8.058 → 8.020 | −0.5% | 7.969 → 7.997 | +0.4% |
| 3D near-singular exact determinant sign | 173.514 → 166.373 | −4.1% | 171.236 → 166.076 | −3.0% |
| 3D near-singular exact solve | 1,179.804 → 1,128.329 | −4.4% | 1,142.804 → 1,175.600 | +2.9% |
| 4D prepared difference with cancellation | 12.650 → 12.235 | −3.3% | 12.420 → 11.881 | −4.3% |

The near-singular exact solve changed direction between sessions. Two sessions on one desktop give limited information about run-to-run variation.
The raw results include the individual 95% bootstrap intervals. Those intervals describe each measurement and do not give a confidence interval for the ratio.
No repository validators or builds ran during sampling. Other desktop activity and core placement were uncontrolled.

## Sample PGO

Stable 1.100.0 accepts `-Cprofile-sample-use`. On this macOS arm64 host Xcode 27.2 provides Instruments and `llvm-profdata`.
Neither Xcode nor the installed command-line tools provide `llvm-profgen` or `create_llvm_prof`.
The documented LLVM conversion takes Linux perf or Intel SEP samples. The installed macOS samplers do not supply that input.
This blocks a validated sample-profile experiment on this host. There is no profile digest or PGO speedup to report.
The matched compiler measurements above used ordinary optimized builds.
[Rust sampling procedure](https://doc.rust-lang.org/rustc/profile-guided-optimization.html#profiling-with-sampling) ·
[LLVM profile generator](https://llvm.org/docs/CommandGuide/llvm-profgen.html)

A follow-up on a compatible Linux perf runner should train a representative consumer on a separate corpus, retain the converted profile and its digest,
and compare ordinary and sample-PGO builds of the same consumer on held-out typical and fallback-heavy inputs.
Keep debug information, code-generation flags and correctness gates matched across those evaluation builds.

## Evidence and replay

The [evidence archive](rust-1.100/evidence.tar.gz) contains raw iterations, times, estimates, discovery, preflight, test and build logs,
compiler identities, and paths and SHA-256 hashes for the six measured executables.
Its SHA-256 is `b3ef9314a10a6f3c80cbb6c9f54c445ad7835b43838324f790530d861d3d1551`.
To verify the retained measurements with the locked RRT version, run from the repository root:

```bash
evidence=$(mktemp -d)
tar -xzf docs/archive/performance/studies/rust-1.100/evidence.tar.gz -C "$evidence"
uv run --locked python -I docs/archive/performance/studies/rust-1.100/summarize.py "$evidence/results"
```

To repeat the experiment, start with a fresh `target/compiler-study-347` directory in the visible worktree.
The input is a read-only export of the scientific files. Each compiler has its own build directory.

```bash
study="$PWD/target/compiler-study-347"
mkdir -p "$study/input"
git archive 32de48e4cc216f2d58ae4dc9a4d8c6d028328f90 Cargo.toml Cargo.lock README.md src benches tests examples .config tooling/criterion-saved.toml |
  tar -x -C "$study/input"
(
  set -eu
  cd "$study/input"
  export PROPTEST_CASES=256 PROPTEST_RNG_SEED=347
  for compiler in 1.99.1 1.100.0; do
    export CARGO_TARGET_DIR="$study/build-$compiler"
    cargo +"$compiler" nextest run --locked --workspace --release --profile ci --all-features --lib --tests
    cargo +"$compiler" bench --locked --workspace --features bench,exact --bench vs_linalg --bench exact --bench linear_form \
      --no-run --message-format=json > "$study/build-$compiler.json"
  done
)
bash docs/archive/performance/studies/rust-1.100/measure.sh
uv run --locked python -I docs/archive/performance/studies/rust-1.100/summarize.py "$study/results"
```
