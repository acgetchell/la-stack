"""Verify the compiler study's raw Criterion inventory and print paired medians."""

# ruff: noqa: INP001 -- standalone analysis script retained with the study.

import argparse
import csv
import sys
from pathlib import Path

from research_repo_tools.complete_runs import CompletePolicy, collect_complete_sample
from research_repo_tools.criterion_inventory import parse_benchmark_list

SUITES = {
    "vs_linalg": ("d4/la_stack_det", "d4/la_stack_lu_solve", "d4/la_stack_ldlt_solve"),
    "exact": (
        "exact_d4/det_direct_with_errbound",
        "exact_d4/det_sign_exact",
        "exact_near_singular_3x3/det_sign_exact",
        "exact_near_singular_3x3/solve_exact",
    ),
    "linear_form": ("linear_form_d4_prepared/cancellation/difference",),
}
CASES = tuple(case for cases in SUITES.values() for case in cases)


def medians(directory: Path) -> dict[str, float]:
    """Require the same eight discovered and measured cases with 100 samples each."""
    for suite, expected in SUITES.items():
        path = directory / f"{suite}.list"
        discovered = parse_benchmark_list(path.read_text(encoding="utf-8"))
        if set(discovered) != set(expected):
            msg = f"Unexpected Criterion discovery in {path}: {discovered}"
            raise ValueError(msg)
    sample = collect_complete_sample(directory, "new", CompletePolicy(CASES))
    return {case.full_id: case.estimate("median").point for case in sample.cases}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="directory containing session-1 and session-2")
    results = parser.parse_args().results
    rows = []
    try:
        for session in ("session-1", "session-2"):
            before = medians(results / session / "1.99.1")
            after = medians(results / session / "1.100.0")
            rows.extend((session, case, before[case], after[case], 100 * (after[case] / before[case] - 1)) for case in CASES)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("session", "case", "rust_1.99.1_ns", "rust_1.100.0_ns", "change_percent"))
    writer.writerows(rows)
