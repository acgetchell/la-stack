"""Verify the compiler study's raw Criterion inventory and print paired medians."""

# ruff: noqa: INP001 -- standalone analysis script retained with the study.

import csv
import sys
from pathlib import Path

from research_repo_tools.complete_runs import CompletePolicy, collect_complete_sample

CASES = (
    "d4/la_stack_det",
    "d4/la_stack_lu_solve",
    "d4/la_stack_ldlt_solve",
    "exact_d4/det_direct_with_errbound",
    "exact_d4/det_sign_exact",
    "exact_near_singular_3x3/det_sign_exact",
    "exact_near_singular_3x3/solve_exact",
    "linear_form_d4_prepared/cancellation/difference",
)


def medians(directory: Path) -> dict[str, float]:
    """Require the same eight discovered and measured cases with 100 samples each."""
    discovered = sorted(
        line.removesuffix(": benchmark")
        for suite in ("vs_linalg", "exact", "linear_form")
        for line in (directory / f"{suite}.list").read_text(encoding="utf-8").splitlines()
        if line
    )
    if discovered != sorted(CASES):
        msg = f"Unexpected Criterion discovery in {directory}: {discovered}"
        raise ValueError(msg)
    sample = collect_complete_sample(directory, "new", CompletePolicy(CASES))
    return {case.full_id: case.estimate("median").point for case in sample.cases}


if __name__ == "__main__":
    results = Path(sys.argv[1])
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("session", "case", "rust_1.99.1_ns", "rust_1.100.0_ns", "change_percent"))
    for session in ("session-1", "session-2"):
        before = medians(results / session / "1.99.1")
        after = medians(results / session / "1.100.0")
        for case in CASES:
            writer.writerow((session, case, before[case], after[case], 100 * (after[case] / before[case] - 1)))
