# Runtime solve dispatch at D=2–5 (#382)

Keep `Matrix::solve` on partial-pivoting LU with zero pivot tolerance for
v0.6.1. Both explicit LU and `Matrix::solve` had lower median times than
`solve_direct` on all 12 systems. The methods have different accuracy
contracts. LU gives an approximate result. The direct method rounds each
component once and also supports constant evaluation.

## Time per system

Each entry gives the median in nanoseconds and its marginal 95% Criterion
confidence interval. Each call solves for one right-hand side from runtime
inputs, including factorization for both LU paths. No factors are reused.

| D | System | `solve_direct` | Explicit LU | `Matrix::solve` |
| ---: | --- | ---: | ---: | ---: |
| 2 | Well-conditioned | 452.29 [451.72, 452.81] | 2.1154 [2.1096, 2.1257] | 2.1633 [2.1499, 2.1759] |
| 2 | Pivoting | 453.29 [452.81, 453.98] | 2.0859 [2.0832, 2.0895] | 2.2387 [2.2198, 2.2569] |
| 2 | Ill-conditioned | 446.00 [445.28, 446.47] | 2.0996 [2.0961, 2.1027] | 2.1405 [2.1316, 2.1530] |
| 3 | Well-conditioned | 868.07 [866.04, 870.84] | 12.608 [12.261, 13.406] | 15.099 [15.019, 15.220] |
| 3 | Pivoting | 900.43 [898.07, 903.26] | 25.996 [25.849, 26.131] | 24.621 [23.990, 25.428] |
| 3 | Ill-conditioned | 784.23 [780.80, 788.33] | 12.342 [12.058, 12.547] | 15.006 [14.938, 15.161] |
| 4 | Well-conditioned | 2958.9 [2946.1, 2973.7] | 22.226 [22.205, 22.257] | 22.714 [22.608, 22.747] |
| 4 | Pivoting | 3184.7 [3169.5, 3217.1] | 36.104 [36.077, 36.134] | 44.745 [44.578, 44.942] |
| 4 | Ill-conditioned | 2272.8 [2265.1, 2276.5] | 22.439 [22.311, 22.497] | 22.777 [22.750, 22.841] |
| 5 | Well-conditioned | 18961 [18910, 19009] | 52.887 [52.740, 53.064] | 52.156 [51.960, 52.267] |
| 5 | Pivoting | 20222 [20084, 20412] | 91.440 [91.263, 91.718] | 90.973 [90.647, 92.313] |
| 5 | Ill-conditioned | 12816 [12730, 12891] | 52.298 [52.218, 52.375] | 52.079 [51.853, 52.341] |

These are descriptive results from one run on one host. The intervals
describe individual medians. They do not estimate a paired difference or
establish a universal speedup. Explicit LU and the public method perform
the same factorization and substitution. This experiment does not isolate
the cause of timing differences between those two call sites.

## Inputs and checks

The [harness](../../../../benches/vs_linalg.rs) passes the same matrix and
right-hand side through `black_box` for each method and applies the same
barrier to the result. It uses three families at each dimension.

- **Well-conditioned** uses the [diagonally dominant matrix](../../../../benches/common/baseline_matrix.rs)
  and right-hand side `[1, …, D]`.
- **Pivoting** rotates the baseline rows left by one and forms the right-hand
  side from the target solution `[1, …, D]`.
- **Ill-conditioned** adds `2^-16 I` to the all-ones matrix and uses the
  exactly representable right-hand side for that same target solution.

Before timing, the harness checks each direct result bitwise against
`solve_exact` rounded to binary64. The [input checks](../../../../benches/common/vs_linalg.rs)
verify the LU and dispatcher solutions against a reference and the stored
equations. All checks passed. The [compile-time study](const-solve.measurements.json)
uses a separate fixed system and measures different operations.

## Reproduction

The run took place on 2026-12-27 from 02:19:13 to 02:21:24 UTC on an
Apple M4 Max running macOS 27.3.1 (26C91). The target was
`aarch64-apple-darwin`, with Rust 1.101.0 (`4fe83d837`), Cargo 1.101.0
(`6b5fa4792`), LLVM 23.1.8 and Criterion 0.8.2. All 36 rows used one
optimized benchmark executable with fat LTO, one codegen unit and no
Rust flag overrides.

```bash
cargo bench --locked -p la-stack-comparison --features bench,exact --bench vs_linalg -- \
  '^solve_cutoff_' --noplot --warm-up-time 1 --measurement-time 2 --sample-size 100 --save-baseline solve382_review
```

For each row, dividing the elapsed times by the corresponding iteration
counts and taking the median of the 100 samples reproduced Criterion’s
`median.point_estimate`. The table rounds each estimate and bound to five
significant digits. Raw samples stay under the ignored
`target/criterion/solve_cutoff_<family>_d<D>/<method>/solve382_review/`.
The method IDs are `direct`, `lu_zero` and `solve`.

The measured worktree was `feat/382-direct-solves` with uncommitted changes
on `7896e56eab5f56dc6ce7f534f4ab2e92a7b8b2d7`. The following SHA-256
digests identify the build.

| Input | SHA-256 |
| --- | --- |
| Cargo.lock | `20aac1e202a166736b539796ce40f433c69f1d5630876bb98250f39262c1cf53` |
| Source and harness manifest | `2a56047ce1988d3d2f81adf263906c23488b778e617d06f64f7c74efc1a9fd6b` |
| Benchmark executable | `1c7420af35d2ad87065057b34acbbd35c5174720b8f876d7e3ee0cbe91f4c673` |

Reproduce the 41-file manifest digest from the repository root.

```bash
git --no-pager ls-files -- Cargo.toml Cargo.lock rust-toolchain.toml 'src/*.rs' \
  benches/comparison/Cargo.toml benches/vs_linalg.rs benches/common/bench_utils.rs \
  benches/common/vs_linalg.rs benches/common/baseline_matrix.rs benches/comparison/known_system.rs \
  | LC_ALL=C sort | xargs shasum -a 256 | shasum -a 256
```
