# Criterion release protocol calibration

[La-stack #354](https://github.com/acgetchell/la-stack/issues/354) evaluates whether the release benchmarks
can use a shorter Criterion measurement window while still detecting a verified 5% slowdown.
The v0.5.4 acquisition took about 8 h 21 min for 2,838 observations across two revisions.
Keep the current 3 s warm-up and 5 s measurement window for every release family.
Both complete local reference series admitted zero families. The earlier interrupted
series measured substantial savings for one interval case, but detected only
18 of 30 verified slowdowns under either protocol.

## Contents

- [Workloads and decision rule](#workloads-and-decision-rule)
- [RRT main retry](#rrt-main-retry)
- [December 3 reference results](#december-3-reference-results)
- [Interrupted series](#interrupted-series)
- [Reproduce the measurements](#reproduce-the-measurements)

## Workloads and decision rule

The pilot covers six cases required by both phases of the release acquisition.
Each native executable also has a result check, run before timing.

| Family | Release case | Result check |
| --- | --- | --- |
| Exact rational | `rational_input_wide1024_d4/solve_row_cleared_bareiss` | Each solution component equals the known rational value `(i + 1) / (i + 2)` for zero-based `i`. |
| Factor-plus-solve | `d5/la_stack_lu_solve`, `d5/nalgebra_lu_solve`, `d5/faer_lu_solve` | Each component of the residual has absolute value below `1e-12`. |
| Fast kernel | `d3/la_stack_norm2_sq` | The squared norm equals the direct sum of squares for the chosen input. |
| Interval filter | `interval_det_sign/d4_inconclusive_lifted` | The interval sign classifier returns `Inconclusive` for this fixture. |

The baseline and positive-control binaries share a timed loop and compiler settings.
The December 3 builds used `--cap-lints=warn`. Their executable digests and source patches
are retained with the samples. The consumer's development gates run separately.
The positive control rounds the requested iteration count to approximately 21 evaluations
of the real workload per 20 logical iterations. Both binaries must return the same checked result.
Three independent reference sessions each use a 5 s warm-up and a 15 s measurement target.
Every case in a family must show a 4–6% increase in median time per iteration in **each** session.
Each arm's first-half and second-half sample medians must differ by at most 5%, relative to the first half.
The plan fixes these criteria before collecting references.

Each qualifying family is scheduled for 80 independent paired sessions with a 3 s warm-up and 5 s measurement
target under the current protocol and 1 s and 3 s under the candidate protocol.
Both use 100 samples, 100,000 bootstrap resamples and 95% confidence. With seed `354316`, RRT randomizes
pair order and the order of the two binaries independently for each session. A pair signals a regression when
the ratio of comparison to baseline median time per iteration reaches 1.03. Any same-binary case signaling
counts as a false alarm for its family. Detection requires every positive-control case in the family to signal.

The unit for the detection and false-alarm rates is the independent session. At 95% Wilson confidence,
the lower bound on detection must reach 90% and the upper bound on false alarms must be at most 5%.
Every trial arm also has to pass the drift check. Adoption requires at least a 20% reduction in total
observed paired command time for that family across the two kinds of pairs. This decision applies to the
sampled workloads on the study host. Published release evidence retains its original protocol.

## RRT main retry

On December 4, 2026, the Apple M4 Max ran all three reference sessions with the adapter
exported from RRT `7f664c0c9dad055f8d746161375b47a0eba6b243`. Both native builds used
la-stack's ordinary compiler lint settings. All 151 benchmark-input tests passed.
Both builds listed all six cases in both release inventories, and both arms returned
the expected scientific result for each case. The table gives the positive control's
increase in median time per iteration and the largest within-arm drift across all three references.

| Release case | Reference 1 | Reference 2 | Reference 3 | Max drift |
| --- | ---: | ---: | ---: | ---: |
| `d3/la_stack_norm2_sq` | 6.78% | 5.39% | 6.09% | 1.45% |
| `d5/faer_lu_solve` | 5.26% | 6.19% | 5.32% | 0.72% |
| `d5/la_stack_lu_solve` | 6.33% | 2.93% | 5.20% | 1.42% |
| `d5/nalgebra_lu_solve` | 5.68% | 4.01% | 5.82% | 2.91% |
| `interval_det_sign/d4_inconclusive_lifted` | 8.80% | 6.56% | 4.37% | 3.47% |
| `rational_input_wide1024_d4/solve_row_cleared_bareiss` | 5.10% | 2.25% | 4.87% | 0.49% |

All 36 arms stayed within the 5% drift limit. The positive control fell outside 4–6% in
at least one reference for every family, and RRT refused admission to trial 1. Detection,
false-alarm rates and wall-time savings under the two candidate timings are therefore
unmeasured in this series. The independent audit reproduced 18 pairs from 3,600 samples.

The [December 4 evidence](criterion-protocols/rrt-7f664c0c-evidence.tar.gz) retains the
measured source patch, plan, binary digests, raw units, report and audit.
Its SHA-256 is `c85da25f8e64ba1d95c813a30de0f74319d1cc11e6173070657103c144479e5c`.
The measured lock temporarily excluded Intel macOS during the RRT migration. Before the
subsequent dependency refresh, the universal lock resolved to the same installed packages
on this Mac. All six native executable hashes and both release inventories matched at that point.
The archived adapter passed la-stack's default and all-feature Clippy checks, production
Semgrep scan and fixture checks after [RRT #330](https://github.com/acgetchell/research-repo-tools/issues/330).

## December 3 reference results

All 151 benchmark-input tests passed. The local builds listed all six selected cases in both arms
and both phases of the release inventory. The table gives the measured slowdown per reference session
and the largest within-arm drift for that case across the three sessions.

| Release case | Reference 1 | Reference 2 | Reference 3 | Max drift |
| --- | ---: | ---: | ---: | ---: |
| `d3/la_stack_norm2_sq` | 5.17% | 7.53% | 5.21% | 3.33% |
| `d5/faer_lu_solve` | 5.50% | 2.18% | 4.08% | 6.04% |
| `d5/la_stack_lu_solve` | 5.40% | 1.61% | 0.33% | 3.01% |
| `d5/nalgebra_lu_solve` | 4.80% | 4.48% | 4.73% | 0.62% |
| `interval_det_sign/d4_inconclusive_lifted` | 5.47% | 6.90% | 5.66% | 7.11% |
| `rational_input_wide1024_d4/solve_row_cleared_bareiss` | 4.81% | 11.27% | 5.22% | 2.08% |

Reference 1 qualified every case individually. In reference 2 each family missed the
4–6% slowdown range in at least one case. The faer and interval cases also exceeded
5% drift. RRT refused trial admission after reference 3. The audit reproduced all
18 paired comparisons from 36 arms and 3,600 samples. Each family therefore has zero
local trials and unmeasured detection, false-alarm, and savings rates for both protocols.
Passing three references for the nalgebra case alone does not qualify the factor-plus-solve family.

The existing timings remain the release baseline. Their sensitivity is still unverified.
A follow-up needs a host and controls that can reproduce the target slowdown across independent
references before testing a shorter window. Keep the full acquisition and the
previously published v0.5.4 evidence under their existing protocols.

## Interrupted series

The initial series used Rust 1.100.1, Criterion 0.8.2, uv 0.13.12, Python 3.15.1 and
RRT revision `f3ac96536ace83e972ac96297f9a3c33c76d51e3` on an Apple M4 Max with
16 logical CPUs and 64 GiB of RAM running macOS 27.2.1. The interval filter qualified
with reference slowdowns of 4.50%, 4.85%, and 5.33%. The other families missed the
4–6% interval in at least one reference. Collection stopped after 30 of 80 planned
trials to move the study into the visible local worktree.

| Timing protocol | Detections (95% Wilson interval) | False alarms (95% Wilson interval) |
| --- | ---: | ---: |
| 3 s + 5 s | 18/30, 60.0% (42.3–75.4%) | 6/30, 20.0% (9.5–37.3%) |
| 1 s + 3 s | 18/30, 60.0% (42.3–75.4%) | 5/30, 16.7% (7.3–33.6%) |

Total paired-command time for this case fell from 1,199.5 s to 520.8 s, a 56.6% reduction.
Per-session median wall time was 40.28 s (interquartile range 39.26–40.68 s) under the
current protocol and 17.45 s (17.15–17.61 s) under the shorter protocol. The median
same-binary operation estimates across sessions were 71.97 ns (68.52–73.95 ns)
and 72.68 ns (68.56–74.40 ns), respectively. These savings apply to this case and host.
Neither protocol met the false-alarm or detection criteria. The local
worktree replay reproduced the original report byte for byte, and an independent audit
verified 276 arms and 27,600 samples. RRT bound collection to the original environment
and executable paths, so the restarted series has its own references and trial counts.

## Reproduce the measurements

### Replay the recorded samples

The [December 3 archive](criterion-protocols/evidence.tar.gz) holds the local and interrupted
series. The [December 4 archive](criterion-protocols/rrt-7f664c0c-evidence.tar.gz) also contains
the independent audit program in its measured source patch. Both archives retain the original
plans and raw Criterion samples. The audit verifies each session digest and recomputes the
comparisons, drift and family decisions. A successful `cmp` reproduces that series' audit byte for byte.

From the repository root, use Bash, the project's pinned uv and Python 3.15. The commands extract
only the audit program from the patch into a fresh directory under `target/`.

```bash
set -eu
archives=docs/archive/performance/studies/criterion-protocols
(cd "$archives" && shasum -a 256 -c <<'SUMS'
2743f3d435506d21dd39c8bb964bad6f88065ad7b7dee54f15403617acdb8b18  evidence.tar.gz
c85da25f8e64ba1d95c813a30de0f74319d1cc11e6173070657103c144479e5c  rrt-7f664c0c-evidence.tar.gz
SUMS
)
mkdir -p target
replay=$(mktemp -d target/criterion-replay.XXXXXX)
mkdir "$replay/dec3" "$replay/dec4"
tar -xzf "$archives/evidence.tar.gz" -C "$replay/dec3"
tar -xzf "$archives/rrt-7f664c0c-evidence.tar.gz" -C "$replay/dec4"
audit=tooling/measurements/calibration/audit.py
git apply --directory="$replay" --include="$replay/$audit" "$replay/dec4/source.patch"

verify_series() {
    uv run --locked --no-sync python -I "$replay/$audit" \
        --supplier-revision "$1" --plan "$2" "$3/units" "$3/report.json" > "$3/recomputed.json"
    cmp "$3/audit.json" "$3/recomputed.json"
}
for series in local interrupted; do
    verify_series f3ac96536ace83e972ac96297f9a3c33c76d51e3 "$replay/dec3/plan.toml" "$replay/dec3/$series"
done
verify_series 7f664c0c9dad055f8d746161375b47a0eba6b243 "$replay/dec4/plan.toml" "$replay/dec4"
```

### Repeat the native experiment

To collect a fresh series with the December 4 protocol, keep the extracted archive from the
replay above and set `evidence=$(cd "$replay/dec4" && pwd)` before switching revisions.
Use your visible local checkout on a clean issue branch at la-stack commit
`58b64aa3cc79bdb5114e1189c0c1845b28bf670a`. Its archived patch restores the measured
dependency locks, benchmark sources, result checks, build script and session collector.
Run from the repository root on Apple Silicon macOS with Bash, jq, the declared development
tools, uv 0.13.12 and Rust 1.100.1 on `PATH`, as in the recorded study.

```bash
set -eu
test "$(git rev-parse HEAD)" = 58b64aa3cc79bdb5114e1189c0c1845b28bf670a
git apply --check "$evidence/source.patch"
git apply "$evidence/source.patch"
cmp study-354.toml "$evidence/plan.toml"
uv sync --locked --group dev
just test-bench-inputs
bash study-354-build.sh
uv run --locked --no-sync python -I tooling/measurements/calibration/check-native.py
output=$(mktemp -d target/criterion-repeat.XXXXXX)
caffeinate -i bash tooling/measurements/calibration/collect.sh "$output"
```

The collector waits for AC power and two consecutive readings of at least 80% CPU idle.
It pauses 45 s between references and 30 s before each trial. A fresh series has its own
checkpoint and measurements. Shared tooling for future calibrations is tracked in
[RRT #336](https://github.com/acgetchell/research-repo-tools/issues/336).
