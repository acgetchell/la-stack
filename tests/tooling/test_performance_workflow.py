"""Installed workflow acceptance with independent la-stack scientific declarations."""

import csv
import fnmatch
import hashlib
import html
import io
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tomllib
from collections import ChainMap
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING, Any, cast

import pytest
import tomli_w
from research_repo_tools import release_workflow
from research_repo_tools.benchmark_series import SeriesBaseline, SeriesPair, series_contract
from research_repo_tools.candidate_reuse import parse_candidate_policy
from research_repo_tools.cli import main, parser
from research_repo_tools.common_measurement import CompleteMeasurementPlan, DiscoveryPolicy, validate_run_policy
from research_repo_tools.complete_runs import UniformCount, ratio_incompatibilities
from research_repo_tools.config import load as load_config
from research_repo_tools.evidence import deterministic_json, load_evidence, publish_evidence, sha256
from research_repo_tools.just_inspect import dry_run, inspect_justfile
from research_repo_tools.measurement import load_measurement, measure_pair, resolve_revision
from research_repo_tools.performance_progress import ProgressReporter
from research_repo_tools.performance_release import Preparation, load_performance_release, prepare_performance, serialize_preparation
from research_repo_tools.process import run_command, run_command_live
from research_repo_tools.release_assets import ReleaseTarget
from research_repo_tools.release_backup import evidence_directory, handoff_directory
from research_repo_tools.release_metadata import read_package_info
from research_repo_tools.release_pairs import ReleasePair
from research_repo_tools.run_presentation import RunLayout, RunRow, SeriesSelection
from research_repo_tools.scheduled_runs import select_trial
from research_repo_tools.suite_measurement import SuiteMeasurementPlan
from research_repo_tools.suite_runs import comparison_incompatibilities, parse_suite_run
from research_repo_tools.worktrees import capture_snapshot

from tests.tooling.support_checkout import PYTHON_ENV_FILES, REPO_ROOT as ROOT, copy_repo_files, fixture_git, installed_python_env, use_paired_release
from tests.tooling.support_evidence import REPOSITORY, recorded_arguments, run_bash_fixture, staged_transfer
from tests.tooling.support_workflow import read_workflow

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence

    from research_repo_tools.evidence import Evidence, Provenance

RELEASE_SETTINGS = "tooling/performance-release.toml"
PUBLIC_SERIES = "benchmark-series/public.toml"
RELEASE_SCRATCH = Path("target/bench-reports/public")
PAIR = ReleasePair("v0.6.1", "v0.6.0")
FULL_PAIR = ReleasePair("v0.6.2", "v0.6.1")
README_SOLVES = ("la_stack_solve", "nalgebra_lu_solve", "faer_lu_solve")
DRIVER = """import json, os, sys
from pathlib import Path
from statistics import mean as sample_mean, median as sample_median
suite, action = sys.argv[1:]
phase = Path("src/lib.rs").read_text(encoding="utf-8").strip().removeprefix("// ").split()[0]
with Path(NATIVE_CALLS).open("a", encoding="utf-8", newline="\\n") as stream:
    stream.write(f"{phase} {suite} {action}\\n")
assert suite in IDS, "unsupported API was compiled/invoked"
if action == "gate":
    Path("target").mkdir(exist_ok=True)
    with Path("target/gates.txt").open("a", encoding="utf-8", newline="\\n") as stream:
        stream.write("gate\\n")
    raise SystemExit(0)
ids = IDS[suite]
if action == "list":
    for name in ids:
        print(name + ": benchmark")
    raise SystemExit(0)
assert Path("target/gates.txt").exists()
for name in ids:
    path = Path(os.environ["CRITERION_HOME"]) / name / "new"
    path.mkdir(parents=True)
    median = TIMINGS[phase][name]["median"]
    mean = TIMINGS[phase][name]["mean"]
    times = [median] * 75 + [median + 4] * 25
    assert sample_median(times) == median and sample_mean(times) == mean
    def estimate(value, lower, upper):
        return {"point_estimate": value, "confidence_interval": {"lower_bound": lower, "upper_bound": upper, "confidence_level": .95}}
    # A bootstrap sample has Binomial(100, 1/4) high observations.
    # Its 2.5% and 97.5% count quantiles are 17 and 34. Both median quantiles equal the low value.
    data = {
        "benchmark.json": {"full_id": name},
        "estimates.json": {"mean": estimate(mean, median + .68, median + 1.36), "median": estimate(median, median, median)},
        "sample.json": {"iters": [1] * len(times), "times": times},
        # With linear interpolation Q1 = median and Q3 = median + 1.
        "tukey.json": [median - 3, median - 1.5, median + 2.5, median + 4],
    }
    for filename, value in data.items():
        (path / filename).write_text(json.dumps(value), encoding="utf-8", newline="\\n")
"""


def declaration(root: Path, view: str = "full") -> CompleteMeasurementPlan | SuiteMeasurementPlan:
    plan = load_measurement(root, f"tooling/measurements/{view}.toml")
    assert isinstance(plan, (CompleteMeasurementPlan, SuiteMeasurementPlan))
    return plan


def scientific_ids(view: str = "full") -> tuple[set[str], set[str]]:
    """Derive expectations from the independent domain catalog, not a measured run."""
    catalog = tomllib.loads((ROOT / "tooling/performance-policy.toml").read_text(encoding="utf-8"))
    if view == "full":
        return set(catalog["release"]["default"] + catalog["release"]["exact"]), {
            f"d{dimension}/{peer}_lu_solve" for dimension in catalog["dimensions"] for peer in ("nalgebra", "faer")
        }
    library: set[str] = set()
    peers: set[str] = set()
    for dimension in catalog["dimensions"]:
        for metric in catalog["metrics"].values():
            operation, *comparisons = metric["benchmarks"]
            library.add(f"d{dimension}/{operation}")
            peers.update(f"d{dimension}/{peer}" for peer in comparisons)
    return library, peers


def suite_ids() -> Mapping[str, set[str]]:
    """Partition the scientific catalog independently of the acquisition declaration."""
    catalog = tomllib.loads((ROOT / "tooling/performance-policy.toml").read_text(encoding="utf-8"))
    library, peers = scientific_ids()
    families = {
        "column-basis": {name for name in library if name.startswith("column_basis/")},
        "interval-solve": {name for name in library if name.startswith(("interval_division/", "interval_solve_d"))},
        "polynomial": {name for name in library if name.startswith("polynomial/")},
        "rational-dot": {name for name in library if name.startswith("rational_dot/")},
        "solve": {name for name in library if name.endswith("/la_stack_solve")} | peers,
    }
    separate = set().union(*families.values())
    core = {"core-default": set(catalog["release"]["default"]) - separate, "core-exact": set(catalog["release"]["exact"]) - separate}
    return ChainMap(families, core)


def synthetic_timings() -> dict[str, dict[str, dict[str, float]]]:
    """Distinguish every case, phase, and statistic so selection errors stay visible."""
    library, peers = scientific_ids()
    diagnostic_library, diagnostic_peers = scientific_ids("non-exact")
    return {
        phase: {
            name: {"median": float(offset + index * 4), "mean": float(offset + index * 4 + 1)}
            for index, name in enumerate(sorted(library | peers | diagnostic_library | diagnostic_peers), start=1)
        }
        for phase, offset in (("current", 0), ("baseline", 10_000))
    }


@pytest.mark.parametrize("release", [FULL_PAIR.baseline, FULL_PAIR.current])
def test_full_diagnostic_uses_matching_inventories_and_current_peers(release: str) -> None:
    plan = declaration(ROOT)
    assert isinstance(plan, SuiteMeasurementPlan)
    expected = suite_ids()
    library, peers = scientific_ids()
    assert len(library) == 1077
    assert len(peers) == 16
    assert set().union(*expected.values()) == library | peers
    assert sum(map(len, expected.values())) == len(library | peers)
    for suite in plan.suites:
        assert suite.since is None
        assert suite.before is None
        assert suite.decision(release, "{}")["state"] == "available"
        assert suite.nominal_seconds_per_case == 8
        assert suite.measurement.measurement.minimum_release == "v0.6.1"
        assert suite.measurement.baseline == suite.measurement.current
        assert suite.measurement.baseline.sources is None
        assert "README.md" not in suite.measurement.sources
        assert dict(suite.measurement.measurement.context)["acquisition-owner"] == "local"
        for phase in (suite.measurement.baseline, suite.measurement.current):
            assert isinstance(phase.policy, DiscoveryPolicy)
            assert set(phase.policy.discovery.required) == expected[suite.name]
            assert phase.policy.sampling == UniformCount(100)
            assert phase.policy.statistics == ("mean", "median")
            assert phase.policy.confidence_level == 0.95
            assert phase.policy.unit == "ns"
            environment = dict(phase.environment)
            assert environment["RUSTFLAGS"] == environment["CARGO_ENCODED_RUSTFLAGS"] == "--cap-lints=warn"
            assert environment["CARGO_TARGET_DIR"] == "target/build"
            assert environment["CARGO_BUILD_BUILD_DIR"] == "target/build/intermediates"
            assert environment["RUSTUP_TOOLCHAIN"] == tomllib.loads((ROOT / "rust-toolchain.toml").read_text(encoding="utf-8"))["toolchain"]["channel"]
        provenance = suite.measurement.measurement
        assert dict(provenance.probes)["cargo-fingerprint"] == ("research-repo-tools", "performance", "cargo-fingerprint")
        assert {"context.os", "context.architecture", "context.cpu", "context.tool.cargo-fingerprint", "harness_sha256"} <= set(provenance.compatible)
    solve = next(suite for suite in plan.suites if suite.name == "solve")
    assert {item.name: item.phase for item in solve.measurement.series} == {
        "la-stack baseline": "baseline",
        "la-stack current": "current",
        "nalgebra": "current",
        "faer": "current",
    }
    assert {
        "benches/**/*.rs",
        "tests/exact_bench_config.rs",
        "tooling/performance.just",
        "tooling/measurements/*.toml",
        "pyproject.toml",
        "uv.lock",
        "dependency-sources.toml",
        ".python-version",
        "tests/column_basis.rs",
        "tests/rational_dot.rs",
        "tests/interval_solve.rs",
        "tests/common/interval_solve_oracle.rs",
        "tests/common/proptest_config.rs",
        "tests/polynomial_bench_inputs.rs",
    } <= set(plan.harness)


@pytest.mark.parametrize("file", [PUBLIC_SERIES, "tooling/measurements/full.toml", "tooling/measurements/non-exact.toml"])
def test_measurement_inputs_exist_before_adding_the_fixture_driver(file: str) -> None:
    plan = load_measurement(ROOT, file)
    assert isinstance(plan, (CompleteMeasurementPlan, SuiteMeasurementPlan))
    for pattern in (*plan.sources, *plan.harness):
        matches = list(ROOT.glob(pattern))
        assert matches, pattern
        assert all(path.is_file() for path in matches), pattern


def test_public_series_requires_the_complete_current_inventory() -> None:
    plan = load_measurement(ROOT, PUBLIC_SERIES)
    assert isinstance(plan, SuiteMeasurementPlan)
    assert plan.benchmark_series is not None
    assert plan.benchmark_series.name == "public"
    assert plan.benchmark_series.first == "v0.6.0"
    assert plan.benchmark_series.declaration == PUBLIC_SERIES
    assert plan.history_policy == "current-only"
    assert plan.schedule is None
    assert {name: set(cases) for name, cases in plan.benchmark_series.workloads} == suite_ids()
    diagnostic = declaration(ROOT)
    assert isinstance(diagnostic, SuiteMeasurementPlan)
    for suite, paired in zip(plan.suites, diagnostic.suites, strict=True):
        assert (suite.name, suite.contract, suite.nominal_seconds_per_case) == (paired.name, paired.contract, paired.nominal_seconds_per_case)
        assert suite.contract == f"la-stack-{suite.name}"
        context = dict(suite.measurement.measurement.context)
        assert context["scope"] == plan.benchmark_series.name
        assert context["contract-version"] == dict(paired.measurement.measurement.context)["contract-version"]
        assert {item.phase for item in suite.measurement.series} == {"current"}
        current = suite.measurement.current
        assert suite.measurement.baseline == current
        reference = paired.measurement.current
        assert isinstance(current.policy, DiscoveryPolicy)
        assert isinstance(reference.policy, DiscoveryPolicy)
        # Series discovery already enforces exact equality with its workload inventory.
        discovery = replace(reference.policy.discovery, required=())
        assert current == replace(reference, policy=replace(reference.policy, discovery=discovery))


def test_non_exact_diagnostic_measures_only_the_eight_peer_metrics() -> None:
    plan = declaration(ROOT, "non-exact")
    assert isinstance(plan, CompleteMeasurementPlan)
    library, peers = scientific_ids("non-exact")
    assert (len(library), len(peers)) == (64, 128)
    assert (plan.schema, plan.harness_mode, plan.backend) == (4, "common", "export")
    assert plan.measurement.minimum_release == "v0.6.0"
    assert plan.baseline == plan.current
    assert isinstance(plan.current.policy, DiscoveryPolicy)
    assert set(plan.current.policy.discovery.required) == library | peers
    assert plan.current.policy.sampling == UniformCount(100)
    assert plan.current.policy.statistics == ("mean", "median")
    assert plan.current.policy.confidence_level == 0.95
    assert {item.name: item.phase for item in plan.series} == {
        "la-stack baseline": "baseline",
        "la-stack current": "current",
        "nalgebra": "current",
        "faer": "current",
    }


def test_non_exact_gate_uses_only_peer_inputs() -> None:
    """The v0.6.0 baseline lacks the D=5 bound required by exact_bench_config."""
    plan = declaration(ROOT, "non-exact")
    assert isinstance(plan, CompleteMeasurementPlan)
    assert plan.baseline.gate == plan.current.gate
    gate = dry_run(ROOT, plan.baseline.gate[-1], justfile=Path("tooling/performance.just")).stderr
    test, build = [shlex.split(line) for line in gate.splitlines() if line.startswith("cargo ")]
    assert test[:3] == ["cargo", "test", "--locked"]
    assert [test[i + 1] for i, arg in enumerate(test) if arg == "--test"] == ["vs_linalg_inputs"]
    assert test[test.index("-p") + 1] == "la-stack-comparison"
    assert test[test.index("--features") + 1] == "peers"
    assert build[:5] == ["cargo", "build", "--locked", "--release", "--lib"]
    assert build[build.index("--features") + 1] == "bench"
    assert "benchmark compilation reads README.md" in gate


def test_routine_ci_validates_benchmarks_without_acquiring_timings() -> None:
    """Preserve the native CI checks and reserve sampling for explicit requests."""
    workflows = ROOT / ".github/workflows"
    ci = read_workflow(workflows / "ci.yml")
    ci_events = ci["on"]
    assert ci_events["push"]["branches"] == ci_events["pull_request"]["branches"] == ["main"]
    build = ci["jobs"]["build"]
    platforms = build["strategy"]["matrix"]["os"]
    assert set(platforms) == {"ubuntu-latest", "macos-latest", "windows-latest"}
    assert build["needs"] == ["prepare", "native"]
    native = ci["jobs"]["native"]
    assert "rust" in native["strategy"]["matrix"]["stage"]
    assert {
        "name": "Run native validation",
        "shell": "bash",
        "env": {"CI_STAGE": "${{ matrix.stage }}"},
        "run": 'just "ci-$CI_STAGE"',
    } in native["steps"]
    ruleset = json.loads((ROOT / ".github/settings/main-ruleset.json").read_bytes())
    required = next(rule["parameters"]["required_status_checks"] for rule in ruleset["rules"] if rule["type"] == "required_status_checks")
    contexts = {check["context"] for check in required}
    assert {f"build ({platform})" for platform in platforms} <= contexts

    commands = dry_run(ROOT, "ci").stderr.splitlines()
    assert any("cargo nextest run --workspace --release --profile ci --all-features --lib --tests --examples" in line for line in commands)
    assert not any("--ignore-default-filter" in line for line in commands)
    slow = dry_run(ROOT, "test-slow").stderr
    assert "--ignore-default-filter -E 'not default()' --no-tests fail" in slow
    bench_commands = [line.split(" cargo bench ", 1)[1] for line in commands if " cargo bench " in line]
    compile_commands = [line for line in bench_commands if "--no-run" in line.split()]
    assert any("--workspace --no-run --features bench" in line for line in compile_commands)
    assert any("--no-run --features bench,exact --bench exact" in line for line in compile_commands)
    assert [line for line in bench_commands if line not in compile_commands] == ['--locked --features bench,exact --bench exact -- "$@"']
    recipes = inspect_justfile(ROOT).recipes
    assert "_ci-rust" in {dep["recipe"] for dep in recipes["ci-rust"]["dependencies"]}
    assert {"test-bench-exact", "bench-compile", "test-rust-ci"} <= {dep["recipe"] for dep in recipes["_ci-rust"]["dependencies"]}
    smoke = recipes["test-bench-exact"]["dependencies"]
    assert [(dep["recipe"], dep["arguments"]) for dep in smoke] == [("bench-exact", ["--test"])]

    diagnostic = read_workflow(workflows / "benchmarks.yml")
    assert set(diagnostic["on"]) == {"workflow_dispatch"}
    assert diagnostic["permissions"] == {"contents": "read"}
    assert {"bench", "Benchmarks / bench"}.isdisjoint(contexts)
    steps = diagnostic["jobs"]["bench"]["steps"]
    assert [step["run"] for step in steps if "run" in step] == ["just test-bench-inputs", "just bench-exact --noplot"]
    assert steps[-1]["with"]["path"] == "target/criterion/"
    assert steps[-1]["with"]["name"].startswith("exploratory-exact-")
    assert not any(step.get("uses", "").startswith("actions/download-artifact@") for step in steps)


@pytest.mark.parametrize(
    ("pattern", "count"),
    [
        ("angle_d*/*", 72),
        ("angle_d*/prepared_vector", 56),
        ("canonical_conversion_*", 80),
        ("column_basis/*", 55),
        ("interval_division/*", 5),
        ("interval_solve_d*/*", 30),
        ("linear_form_d4/decision_*", 3),
        ("polynomial/*", 6),
        ("rational_dot/*", 54),
        ("rational_solve/*", 122),
        ("rational_solve/*/prepared", 98),
    ],
)
def test_release_selection_preserves_representative_public_workloads(pattern: str, count: int) -> None:
    library, _peers = scientific_ids()
    current = {name for name in library if fnmatch.fnmatchcase(name, pattern)}
    assert len(current) == count


def test_named_views_keep_every_metric_statistic_axis_and_explicit_input_choice() -> None:
    catalog = tomllib.loads((ROOT / "tooling/performance-policy.toml").read_text(encoding="utf-8"))
    for source in ("scratch", "retained", "non-exact"):
        files = sorted((ROOT / "tooling/plots" / source).glob("*.toml"))
        assert len(files) == (len(catalog["metrics"]) if source == "non-exact" else 1) * 4
        for path in files:
            metric, statistic, axis = path.stem.split("-")
            view = tomllib.loads(path.read_text(encoding="utf-8"))
            assert view["statistic"] == statistic
            assert statistic in {"mean", "median"}
            assert view["unit"] == "ns"
            assert view["plot"]["y-scale"] == axis
            assert axis in {"linear", "log"}
            assert [row["coordinate"] for row in view["rows"]] == catalog["dimensions"]
            assert [series["name"] for series in view["series"]] == [
                ("" if source == "non-exact" else "solve/") + name for name in ("la-stack current", "nalgebra", "faer")
            ]
            if source == "non-exact":
                operations = catalog["metrics"][metric]["benchmarks"]
            else:
                assert metric == "solve"
                assert view["plot"]["title"] == f"Linear solve — {statistic} time vs dimension"
                assert view["csv"] == f"docs/assets/bench/vs_linalg_solve_{statistic}_{axis}.csv"
                operations = README_SOLVES
            for series, benchmark in zip(view["series"], operations, strict=True):
                assert series["rows"] == {str(d): f"d{d}/{benchmark}" for d in catalog["dimensions"]}
            diagnostic = source == "non-exact"
            scratch = Path("target/bench-reports/non-exact") if diagnostic else RELEASE_SCRATCH
            assert view["measurement"] == ("tooling/measurements/non-exact.toml" if diagnostic else PUBLIC_SERIES)
            if not diagnostic:
                assert view["provenance"] == {"current": {}}
                assert "trial" not in view
                assert "comparisons" not in view
            assert ("archive" in view) == (source == "retained")
            if source != "retained":
                assert view["payload"] == (scratch / "run.json").as_posix()
                assert view["manifest"] == (scratch / "evidence.json").as_posix()
            else:
                assert "payload" not in view
                assert "manifest" not in view


def test_canonical_readme_selects_absolute_dispatch_and_peer_medians() -> None:
    catalog = tomllib.loads((ROOT / "tooling/performance-policy.toml").read_text(encoding="utf-8"))
    view = tomllib.loads((ROOT / "tooling/performance-readme.toml").read_text(encoding="utf-8"))
    assert view["measurement"] == PUBLIC_SERIES
    assert view["release"] is True
    assert view["provenance"] == {"current": {}}
    assert "trial" not in view
    assert "comparisons" not in view
    assert view["statistic"] == "median"
    assert view["unit"] == "ns"
    assert view["rows"] == [{"key": str(d), "label": str(d), "coordinate": d} for d in catalog["dimensions"]]
    assert [series["name"] for series in view["series"]] == ["solve/la-stack current", "solve/nalgebra", "solve/faer"]
    assert view["plot"]["title"] == "Linear solve — median time vs dimension"
    assert view["plot"]["path"] == "docs/assets/bench/vs_linalg_solve_median_log.svg"
    assert view["csv"] == "docs/assets/bench/vs_linalg_solve_median_log.csv"
    for series, benchmark in zip(view["series"], README_SOLVES, strict=True):
        assert series["rows"] == {str(d): f"d{d}/{benchmark}" for d in catalog["dimensions"]}
    assert view["table"]["intervals"] == "below"
    assert {reference["source"] for reference in view["references"]} == {"version", "tag"}


def test_readme_rejects_missing_dispatcher_row() -> None:
    view = tomllib.loads((ROOT / "tooling/performance-readme.toml").read_text(encoding="utf-8"))
    assert view["series"][0]["rows"].pop("5") == "d5/la_stack_solve"
    series = tuple(SeriesSelection(item["name"], item["label"], tuple(item["rows"].items())) for item in view["series"])
    rows = tuple(RunRow(**row) for row in view["rows"])
    with pytest.raises(ValueError, match="missing rows"):
        RunLayout(series, rows, view["statistic"], view["unit"], view["missing"])


@pytest.fixture
def gate_workspace(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Provide an offline Cargo workspace with no cached gate artifacts."""
    copy_repo_files(tmp_path, *PYTHON_ENV_FILES, "rust-toolchain.toml")
    monkeypatch.delenv("CARGO_TARGET_DIR", raising=False)
    monkeypatch.delenv("CARGO_BUILD_BUILD_DIR", raising=False)
    monkeypatch.setenv("CARGO_HOME", str(tmp_path / "cargo home"))
    monkeypatch.setenv("CARGO_NET_OFFLINE", "true")
    (tmp_path / "Cargo.toml").write_text(
        '[package]\nname = "la-stack"\nversion = "0.0.0"\nedition = "2024"\n\n[features]\nbench = []\n',
        encoding="utf-8",
        newline="\n",
    )
    for name in ("src/lib.rs", "tests/column_basis.rs"):
        source = tmp_path / name
        source.parent.mkdir()
        source.touch()
    run_command("cargo", ["generate-lockfile", "--offline"], cwd=tmp_path)
    return tmp_path


@pytest.mark.parametrize(
    ("failure", "diagnostic"),
    [
        ("none", ""),
        ("readme", "benchmark compilation reads README.md"),
        ("debug-readme", "benchmark compilation reads README.md"),
        ("case-alias", "benchmark compilation reads README.md"),
        ("missing-bench", "missing benchmark-discovery or correctness-gate"),
        ("missing-gate", "missing benchmark-discovery or correctness-gate"),
        ("empty", "missing library input"),
    ],
)
def test_input_gate_requires_both_native_profiles(gate_workspace: Path, failure: str, diagnostic: str) -> None:
    """Exercise the actual native-Just input guard without compiling or measuring."""
    for profile in ("debug", "release"):
        if (failure, profile) in {("missing-bench", "release"), ("missing-gate", "debug")}:
            continue
        path = gate_workspace / "custom build" / profile / "deps/la_stack-abcdef.d"
        path.parent.mkdir(parents=True)
        data = b"target: src/lib.rs\n"
        if (failure, profile) in {("readme", "release"), ("debug-readme", "debug")}:
            data += b"src/../README.md:\n"
        elif (failure, profile) == ("case-alias", "release"):
            data += b"C:\\fixture\\src\\..\\ReadMe.MD:\r\n"
        elif (failure, profile) == ("empty", "release"):
            data = b""
        path.write_bytes(data)
    result = run_command(
        "just",
        ["--no-deps", "--justfile", str(ROOT / "tooling/performance.just"), "--working-directory", str(gate_workspace), "_readme-input-check"],
        cwd=gate_workspace,
        env=installed_python_env(CARGO_BUILD_BUILD_DIR="custom build"),
        check=False,
    )
    assert result.returncode == (0 if failure == "none" else 1), result.stderr
    if diagnostic:
        assert diagnostic in result.stderr


@pytest.mark.parametrize(
    ("build_dir", "output"),
    [
        (None, "target/build/intermediates"),
        ("{workspace-root}/custom build", "custom build"),
        ("{cargo-cache-home}/custom build/{workspace-path-hash}", "cargo home/custom build"),
    ],
)
def test_standalone_gate_builds_both_profiles(gate_workspace: Path, build_dir: str | None, output: str) -> None:
    """Run the real gate without discovery, cached artifacts, or network dependencies."""
    env = installed_python_env()
    if build_dir is not None:
        env["CARGO_BUILD_BUILD_DIR"] = build_dir
    result = run_command(
        "just",
        ["--justfile", str(ROOT / "tooling/performance.just"), "--working-directory", str(gate_workspace), "gate-column-basis"],
        cwd=gate_workspace,
        env=env,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    for profile in ("debug", "release"):
        assert any((gate_workspace / output).rglob(f"{profile}/**/la_stack-*.d"))


def test_checkpoint_resume_preserves_completed_scientific_pairs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Recover the real solve and column-basis declarations without repeating solve samples."""
    _baseline, root = prepared(tmp_path)
    full = declaration(root)
    assert isinstance(full, SuiteMeasurementPlan)
    selected = replace(full, suites=tuple(suite for suite in full.suites if suite.name in {"solve", "column-basis"}))
    checkpoint = root / "target/checkpoint"
    checkpoint.parent.mkdir()
    calls: list[tuple[str, str]] = []
    interrupted = False

    def native(command: str, args: Sequence[str] = (), **kwargs: Any) -> Any:
        nonlocal interrupted
        if args and args[-1] in {"solve", "column-basis"}:
            phase = (cast("Path", kwargs["cwd"]) / "src/lib.rs").read_text(encoding="utf-8").strip().removeprefix("// ")
            if (args[-1], phase) == ("column-basis", "current") and not interrupted:
                interrupted = True
                raise KeyboardInterrupt
            calls.append((args[-1], phase))
        return run_command_live(command, args, **kwargs)

    monkeypatch.setattr("research_repo_tools.common_measurement.run_command_live", native)
    with pytest.raises(KeyboardInterrupt):
        measure_pair(root, selected, FULL_PAIR, working_tree=True, checkpoint=checkpoint, progress=ProgressReporter(mode="none"))
    original = (checkpoint / "events.jsonl").read_bytes()
    assert calls == [("solve", "baseline"), ("solve", "current"), ("column-basis", "baseline")]
    evidence = measure_pair(root, selected, FULL_PAIR, working_tree=True, checkpoint=checkpoint, resume=True, progress=ProgressReporter(mode="none"))
    validate_run_policy(evidence, selected, release=True)
    assert (checkpoint / "events.jsonl").read_bytes().startswith(original)
    assert calls == [
        ("solve", "baseline"),
        ("solve", "current"),
        ("column-basis", "baseline"),
        ("column-basis", "baseline"),
        ("column-basis", "current"),
    ]
    trial = select_trial(evidence, 1)
    for dimension in (2, 3, 4, 5, 8, 16, 32, 64):
        name = f"d{dimension}/la_stack_solve"
        assert comparison_incompatibilities(trial, ("baseline", name), ("current", name)) == ()
    # Input drift rejects before another native measurement and preserves the journal.
    completed = (checkpoint / "events.jsonl").read_bytes()
    before_calls = list(calls)
    (root / "src/lib.rs").write_text("// changed current input\n", encoding="utf-8", newline="\n")
    with pytest.raises(ValueError, match="identity changed"):
        measure_pair(root, selected, FULL_PAIR, working_tree=True, checkpoint=checkpoint, resume=True, progress=ProgressReporter(mode="none"))
    assert calls == before_calls
    assert (checkpoint / "events.jsonl").read_bytes() == completed


def recipe(root: Path, name: str, *arguments: str) -> subprocess.CompletedProcess[str]:
    """Reuse the installed test environment for ordinary recipes and let release-preflight provision its own."""
    if name == "release-preflight":
        # This gate intentionally provisions an independent locked runtime.
        environment = {key: value for key, value in os.environ.items() if key not in {"UV_NO_SYNC", "UV_PROJECT_ENVIRONMENT"}}
    else:
        environment = installed_python_env()
    return run_command(
        "just",
        ["--no-deps", "--justfile", str(ROOT / "justfile"), "--working-directory", str(root), name, *arguments],
        env=environment,
        # Full-inventory publication exceeded the shared 300-second command
        # budget on macOS and Windows CI; allow 3x for these workflow tests.
        timeout=900,
        check=False,
    )


@pytest.mark.parametrize(("mode", "flags"), [([], []), (["measure"], []), (["list"], ["--list"]), (["test"], ["--test"]), (["lsti"], None)])
def test_comparison_recipe_modes(tmp_path: Path, mode: list[str], flags: list[str] | None) -> None:
    """Exercise the rendered recipe with a Cargo stub so even a typo cannot start sampling."""
    script = dry_run(ROOT, "peer-metrics", mode, justfile=Path("tooling/performance.just")).stderr
    result = run_bash_fixture('rustc() { echo host; }\ncargo() { printf "%s\\n" "$@"; }\n' + script, tmp_path)
    if flags is None:
        assert result.returncode == 2
        assert "unknown acquisition mode" in result.stderr
        assert result.stdout == ""
    else:
        assert result.returncode == 0, result.stderr
        args = result.stdout.splitlines()
        assert args[args.index("-p") + 1] == "la-stack-comparison"
        assert args[args.index("--features") + 1] == "peers"
        selector = args[args.index("--bench") + 3]
        assert args[args.index("--bench") :] == ["--bench", "vs_linalg", "--", selector, "--noplot", *flags]
        library, peers = scientific_ids("non-exact")
        public, _ = scientific_ids()
        candidates = public | library | peers | {"d1/faer_lu", "d8/faer_dot", "d4/nalgebra_norm2_sq"}
        assert {name for name in candidates if re.search(selector, name)} == library | peers


@pytest.mark.parametrize(
    ("recipe_name", "target", "prefixes", "excluded"),
    [
        ("default-operations", "angle", ("angle_",), {"angle_d3/dense_varied/borrowed_slice", "angle_d4/dense/prepared_vector_extra"}),
        (
            "common-public-exact",
            "exact",
            ("canonical_conversion_", "exact_", "rational_input_"),
            {"canonical_conversion_below_overflow_d2/rounded_result", "exact_d6/det", "rational_input_d2/solve_row_cleared_bareiss_extra"},
        ),
        (
            "common-public-exact",
            "rational_solve",
            ("rational_solve/",),
            {"rational_solve/dense/dyadic_d3/adapter", "rational_solve/diagonal/rational_d8/construct_extra"},
        ),
    ],
)
def test_public_selectors_match_the_scientific_catalog(tmp_path: Path, recipe_name: str, target: str, prefixes: tuple[str, ...], excluded: set[str]) -> None:
    """Check the filters passed to Cargo without starting a benchmark."""
    script = dry_run(ROOT, recipe_name, ["list"], justfile=Path("tooling/performance.just")).stderr
    result = run_bash_fixture('cargo() { printf "%s\\0" "$@"; }\n' + script, tmp_path)
    assert result.returncode == 0, result.stderr
    args = recorded_arguments(result.stdout)
    position = args.index(target)
    assert args[position - 1 : position + 2] == ["--bench", target, "--"]
    selector = args[position + 2]
    library, _ = scientific_ids()
    expected = {case for case in library if case.startswith(prefixes)}
    assert expected
    assert expected.isdisjoint(excluded)
    assert {case for case in expected | excluded if re.search(selector, case)} == expected


def test_native_recipes_preserve_scientific_gates_and_peer_reuse() -> None:
    justfile = Path("tooling/performance.just")
    plan = declaration(ROOT)
    assert isinstance(plan, SuiteMeasurementPlan)
    measured_targets: set[str] = set()
    dedicated_tests = {
        "column-basis": "column_basis",
        "interval-solve": "interval_solve",
        "polynomial": "polynomial_bench_inputs",
        "rational-dot": "rational_dot",
    }
    for suite in plan.suites:
        command = suite.measurement.current.command[-1]
        measured = dry_run(ROOT, command, justfile=justfile).stderr
        discovered = dry_run(ROOT, command, ["list"], justfile=justfile).stderr
        assert measured.count("cargo bench --locked") == discovered.count("args+=(--list)")
        assert "--target" in measured
        for manifest in (ROOT / "Cargo.toml", ROOT / "benches/comparison/Cargo.toml"):
            for target in tomllib.loads(manifest.read_text(encoding="utf-8"))["bench"]:
                if f"--bench '{target['name']}'" in measured:
                    measured_targets.add(target["name"])
        gate = dry_run(ROOT, suite.measurement.current.gate[-1], justfile=justfile).stderr
        check = gate.index("benchmark compilation reads README.md")
        assert gate.index("cargo test --locked") < check
        assert gate.index("cargo build --locked --release --lib") < check
        if suite.name in dedicated_tests:
            assert dedicated_tests[suite.name] in re.findall(r"--test\s+([\w-]+)", gate)
        else:
            assert set(re.findall(r"--test\s+([\w-]+)", gate)) == {"vs_linalg_inputs", "exact_bench_config"}
    targets = {
        bench["name"]
        for manifest in (ROOT / "Cargo.toml", ROOT / "benches/comparison/Cargo.toml")
        for bench in tomllib.loads(manifest.read_text(encoding="utf-8"))["bench"]
    }
    assert measured_targets == targets
    core = dry_run(ROOT, "core-default", justfile=justfile).stderr
    assert "|lu|lu_pivoting|lu_ill_conditioned|" in core
    assert "la_stack_lu_solve" not in core
    solve = dry_run(ROOT, "solve", justfile=justfile).stderr
    assert "(la_stack_solve|(nalgebra|faer)_lu_solve)$" in solve
    assert "solve_from_.*" in core
    assert solve.count("cargo bench --locked") == 1
    for name in ("performance-local", "performance-local-non-exact"):
        command = dry_run(ROOT, name).stderr
        assert "research-repo-tools performance measure" in command
        assert "--mode current-vs-latest" in command
        assert "--allow-git-mutations" not in command
    assert "--allow-git-mutations" not in dry_run(ROOT, "performance-measure", [FULL_PAIR.current, FULL_PAIR.baseline]).stderr


def prepared(tmp_path: Path, pair: ReleasePair = FULL_PAIR, *, public_series: bool = False) -> tuple[Path, Path]:
    """Replace only native timing/gates with a bounded fixture, retaining real policy."""
    plan = declaration(ROOT)
    assert isinstance(plan, SuiteMeasurementPlan)
    diagnostic_library, diagnostic_peers = scientific_ids("non-exact")
    suites = {name: sorted(cases) for name, cases in suite_ids().items()}
    ids = {**suites, "all": [], "vs_linalg": sorted(diagnostic_library | diagnostic_peers)}
    for phase in ("baseline", "current"):
        root = tmp_path / phase
        root.mkdir(parents=True)
        copy_repo_files(root, *PYTHON_ENV_FILES, "justfile")
        # Retain every runtime/configuration input. Operational guides link to
        # the full repository, which this bounded generated-README fixture lacks.
        shutil.copytree(ROOT / "tooling", root / "tooling", ignore=shutil.ignore_patterns("__pycache__", "*.md"))
        for pattern in plan.harness:
            copy_repo_files(root, *(source.relative_to(ROOT) for source in ROOT.glob(pattern)))
        (root / "src").mkdir()
        (root / "src/lib.rs").write_text(f"// {phase}\n", encoding="utf-8", newline="\n")
        (root / "README.md").write_text("# Fixture\n\n<!-- BENCHMARKS:BEGIN -->\nOld table\n<!-- BENCHMARKS:END -->\n", encoding="utf-8", newline="\n")
        (root / ".gitignore").write_text("/target/\n", encoding="utf-8", newline="\n")
        manifest = root / "Cargo.toml"
        contents = manifest.read_text(encoding="utf-8")
        version = tomllib.loads(contents)["package"]["version"]
        manifest.write_text(
            contents.replace(f'version = "{version}"', f'version = "{(pair.baseline if phase == "baseline" else pair.current).removeprefix("v")}"', 1),
            encoding="utf-8",
            newline="\n",
        )
        # Every exported/copy checkout writes to the same external observation log.
        constants = f"NATIVE_CALLS = {str(tmp_path / 'native-calls.log')!r}\nIDS = {ids!r}\nTIMINGS = {synthetic_timings()!r}\n"
        (root / "tooling/fixture.py").write_text(constants + DRIVER, encoding="utf-8", newline="\n")
        driver = f"{shlex.quote(sys.executable)} -X utf8 tooling/fixture.py"
        native = 'export CRITERION_HOME := absolute_path(env("CRITERION_HOME", "target/criterion"))\n'
        for suite in plan.suites:
            command = suite.measurement.current.command[-1]
            native += f'\n{command} mode="measure":\n    {driver} {suite.name} {{{{mode}}}}\n'
        native += f'\npeer-metrics mode="measure":\n    {driver} vs_linalg {{{{mode}}}}\n'
        gates = {phase.gate[-1] for suite in plan.suites for phase in (suite.measurement.baseline, suite.measurement.current)}
        for gate in sorted(gates | {"gate-peers"}):
            native += f"\n{gate}:\n    {driver} all gate\n"
        (root / "tooling/performance.just").write_text(native, encoding="utf-8", newline="\n")
        if public_series and (phase == "current" or pair.baseline == "v0.6.0"):
            copy_repo_files(root, PUBLIC_SERIES)
            if phase == "baseline":
                # v0.6.0 published the LU workload before the dispatcher and explicit history policy.
                path = root / PUBLIC_SERIES
                previous = (
                    path.read_text(encoding="utf-8")
                    .replace('history-policy = "current-only"\n', "")
                    .replace("\nsolve = [", "\nlu-solve = [")
                    .replace('"solve"', '"lu-solve"')
                    .replace('"la-stack-solve"', '"la-stack-lu-solve"')
                    .replace('/la_stack_solve"', '/la_stack_lu_solve"')
                )
                path.write_text(previous, encoding="utf-8", newline="\n")
        for config in (*root.glob("tooling/measurements/*.toml"), *root.glob("benchmark-series/*.toml")):
            config.write_text(
                config.read_text(encoding="utf-8").replace("harness = [\n", 'harness = [\n    "tooling/fixture.py",\n'),
                encoding="utf-8",
                newline="\n",
            )
        fixture_git(root, "init", "--quiet")
        fixture_git(root, "add", ".")
        fixture_git(root, "commit", "--allow-empty", "--quiet", "-m", phase)
    baseline, current = tmp_path / "baseline", tmp_path / "current"
    run_command("git", ["fetch", str(baseline), "HEAD"], cwd=current)
    fixture_git(current, "tag", pair.baseline, "FETCH_HEAD")
    (current / "src/untracked.rs").write_bytes(b"// included working-tree input\n")
    return baseline, current


def configure_paired_publication(root: Path) -> None:
    """Exercise paired trials, previous-tag assertions and peer ratios on compatible revisions."""
    use_paired_release(root)
    tooling = root / "tooling"
    report = tooling / "performance-report.toml"
    report.write_text(report.read_text(encoding="utf-8").replace(PUBLIC_SERIES, "tooling/measurements/full.toml"), encoding="utf-8")
    readme = tooling / "performance-readme.toml"
    for path in (readme, *tooling.glob("plots/scratch/*.toml"), *tooling.glob("plots/retained/*.toml")):
        view = tomllib.loads(path.read_text(encoding="utf-8"))
        view.update(measurement="tooling/measurements/full.toml", trial=1)
        view["provenance"]["baseline"] = {}
        view["comparisons"] = [{"numerator": f"solve/{peer}", "denominator": "solve/la-stack current"} for peer in ("nalgebra", "faer")]
        if path == readme:
            view["table"].update(
                {"comparison-columns": ["ratio"], "ratio-headings": ["Speedup vs nalgebra", "Speedup vs faer"], "ratio-suffix": "\N{MULTIPLICATION SIGN}"}
            )
            current = next(ref for ref in view["references"] if ref["source"] == "tag")
            view["references"].append({**current, "source": "previous-tag", "pattern": current["pattern"].replace("current:", "baseline:")})
        path.write_text(tomli_w.dumps(view), encoding="utf-8", newline="\n")


@pytest.fixture(scope="module")
def measured_run(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, Evidence]:
    """Measure once per module and share the read-only checkout and evidence."""
    baseline, current = prepared(tmp_path_factory.mktemp("performance"))
    configure_paired_publication(current)
    asserted = [
        FULL_PAIR.current,
        resolve_revision(current, "HEAD"),
        FULL_PAIR.baseline,
        resolve_revision(baseline, "HEAD"),
    ]
    (current / "fixture-identities.json").write_text(json.dumps(asserted), encoding="utf-8", newline="\n")
    progress = io.StringIO()
    events: list[dict[str, object]] = []
    evidence = measure_pair(
        current,
        declaration(current),
        FULL_PAIR,
        working_tree=True,
        progress=ProgressReporter(stream=progress, observer=events.append),
    )
    (current / "target").mkdir(exist_ok=True)
    (current / "target/progress.json").write_text(json.dumps(events), encoding="utf-8", newline="\n")
    (current / "target/progress.txt").write_text(progress.getvalue(), encoding="utf-8", newline="\n")
    (current / "README.md").write_text("# Fixture\n\n<!-- BENCHMARKS:BEGIN -->\nOld table\n<!-- BENCHMARKS:END -->\n", encoding="utf-8", newline="\n")
    publish_evidence(evidence, current / RELEASE_SCRATCH / "run.json", current / RELEASE_SCRATCH / "evidence.json")
    return current, evidence


def test_shared_progress_reports_validated_inventory_and_unknown_eta(measured_run: tuple[Path, Evidence]) -> None:
    """Exercise the installed reporter with the real consumer plan and captured logs."""
    root, evidence = measured_run
    events = json.loads((root / "target/progress.json").read_text(encoding="utf-8"))
    budget = next(event for event in events if event["event"] == "budget")
    library, peers = scientific_ids()
    total = 2 * len(library | peers)
    assert total == 2186
    assert budget["total"] == budget["remaining"] == budget["unknown_cases"] == total
    assert budget["completed"] == 0
    assert budget["eta_seconds"] is None
    assert budget["nominal_seconds"] == total * 8
    assert sum(row["total"] for row in budget["inventory"]) == total
    accepted = [event for event in events if event["event"] == "validated"]
    assert accepted[-1]["completed"] == total
    assert accepted[-1]["remaining"] == 0
    assert all(event["completed"] + event["remaining"] == total for event in accepted)
    assert accepted[-1]["eta_seconds"] == 0
    assert {event["state"] for event in events} >= {"discovery", "gate", "acquisition"}
    assert all(event["schema"] == "research-repo-tools/acquisition-progress/v1" for event in events)
    log = (root / "target/progress.txt").read_text(encoding="utf-8", newline="")
    assert "ETA unknown" in log
    assert f"{total} validated, 0 remaining" in log
    assert "\x1b" not in log
    assert "\r" not in log
    validate_run_policy(evidence, declaration(root))
    trial = select_trial(evidence, 1)
    for dimension in (2, 3, 4, 5, 8, 16, 32, 64):
        library_id = f"d{dimension}/la_stack_solve"
        assert comparison_incompatibilities(trial, ("baseline", library_id), ("current", library_id)) == ()
        for peer in ("nalgebra", "faer"):
            assert comparison_incompatibilities(trial, ("current", f"d{dimension}/{peer}_lu_solve"), ("current", library_id)) == ()


def test_supported_api_discovery_failure_is_not_treated_as_unavailable(tmp_path: Path) -> None:
    """Failed native compilation cannot remove required column-basis coverage."""
    _baseline, current = prepared(tmp_path)
    plan = declaration(current)
    assert isinstance(plan, SuiteMeasurementPlan)
    suite = next(item for item in plan.suites if item.name == "column-basis")
    assert suite.since is None
    policy = suite.measurement.baseline.policy
    assert isinstance(policy, DiscoveryPolicy)
    assert len(policy.discovery.required) == 55
    failure = (sys.executable, "-c", 'import sys; sys.stderr.write("fixture column-basis compilation failed\\n"); sys.exit(7)')
    discovery = replace(policy.discovery, suites=(replace(policy.discovery.suites[0], command=failure),))
    baseline = replace(suite.measurement.baseline, policy=replace(policy, discovery=discovery))
    selected = replace(plan, suites=(replace(suite, measurement=replace(suite.measurement, baseline=baseline)),))
    progress = io.StringIO()
    with pytest.raises(subprocess.CalledProcessError) as raised:
        measure_pair(current, selected, FULL_PAIR, working_tree=True, progress=ProgressReporter(mode="json", stream=progress))
    assert raised.value.returncode == 7
    assert b"fixture column-basis compilation failed" in raised.value.stderr
    events = [json.loads(line) for line in progress.getvalue().splitlines()]
    # Discovery failed before an observed inventory could establish the budget.
    assert not any(event["event"] == "budget" for event in events)
    assert {key: events[-1][key] for key in ("event", "state", "suite", "phase", "completed")} == {
        "event": "failed",
        "state": "discovery",
        "suite": "column-basis",
        "phase": "baseline",
        "completed": 0,
    }
    assert not any(event["event"] == "validated" for event in events)
    assert not any(event["state"] in {"gate", "acquisition"} for event in events)


@pytest.fixture
def complete_run(tmp_path: Path, measured_run: tuple[Path, Evidence]) -> tuple[Path, Evidence]:
    """Copy the checkout for mutation while sharing the original evidence."""
    root, evidence = measured_run
    destination = tmp_path / "current"
    shutil.copytree(root, destination)
    return destination, evidence


def identities(root: Path) -> tuple[str, str, str, str]:
    """Read assertions captured from the fixture's Git sources before acquisition."""
    path = root / "fixture-identities.json"
    match json.loads(path.read_text(encoding="utf-8")):
        case [str() as current_tag, str() as current_revision, str() as baseline_tag, str() as baseline_revision]:
            return current_tag, current_revision, baseline_tag, baseline_revision
        case _:
            msg = f"Expected four identity strings in {path}"
            raise ValueError(msg)


@pytest.mark.parametrize("document", ['{"a":1,"b":2,"c":3,"d":4}', '["v2","abc","v1"]', '["v2","abc","v1",4]'])
def test_fixture_identities_reject_wrong_shape(tmp_path: Path, document: str) -> None:
    (tmp_path / "fixture-identities.json").write_text(document, encoding="utf-8")
    with pytest.raises(ValueError, match="Expected four identity strings"):
        identities(tmp_path)


@pytest.mark.release_candidate
def test_local_candidate_capture_and_final_acceptance_reuse_original_bytes(
    complete_run: tuple[Path, Evidence],
    measured_run: tuple[Path, Evidence],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Stub only the separately tested native CI provider; preserve real candidate binding."""
    root, _evidence = complete_run
    current_tag, current_revision, _, _ = identities(root)
    record = save_paired_preparation(root)
    native_calls = measured_run[0].parent / "native-calls.log"
    before = native_calls.read_bytes()
    assert b" measure\n" in before
    monkeypatch.delenv("RRT_RELEASE_ACQUISITION", raising=False)
    owner = handoff_directory(root, REPOSITORY, current_tag) / "acquisition"

    # This synthetic checkout tests retained bytes without contacting release registries.
    acquired = recipe(root, "performance-capture", str(owner))
    assert acquired.returncode == 0, acquired.stderr
    assert json.loads(acquired.stdout)["owner_directory"] == str(owner)
    assert (owner / "preparation.json").read_bytes() == record
    assert (owner / "run.json").read_bytes() == (root / RELEASE_SCRATCH / "run.json").read_bytes()
    assert (owner / "evidence.json").read_bytes() == (root / RELEASE_SCRATCH / "evidence.json").read_bytes()
    original = {path.name: path.read_bytes() for path in owner.iterdir()}
    retry = recipe(root, "performance-capture", str(owner), "--promote")
    assert retry.returncode == 0, retry.stderr
    assert json.loads(retry.stdout) == json.loads(acquired.stdout)
    assert {path.name: path.read_bytes() for path in owner.iterdir()} == original
    result = recipe(root, "performance-readme", *identities(root))
    assert result.returncode == 0, result.stdout + result.stderr
    fixture_git(root, "add", ".")
    fixture_git(root, "commit", "--quiet", "-m", "final outputs")
    commit = resolve_revision(root, "HEAD")
    assert_preflight(root, owner, commit)
    native = fixture_native(current_tag, commit)
    expected_selections: list[bytes | None] = []

    def native_evidence(*_args: object, expected: bytes | None = None, **_kwargs: object) -> bytes:
        expected_selections.append(expected)
        return native

    monkeypatch.setattr("research_repo_tools.candidate_reuse.verify_release_evidence", native_evidence)
    monkeypatch.setattr("research_repo_tools.dependency_provenance.check_release_dependencies", lambda *_args, **_kwargs: None)
    accepted = accept_fixture(root, owner, commit, native, monkeypatch)
    original_acceptance = accepted.read_bytes()
    assert accept_fixture(root, owner, commit, native, monkeypatch).read_bytes() == original_acceptance
    assert expected_selections == [None, native]
    artifact = fixture_archive(root, accepted)
    original_archive = artifact.read_bytes()
    assert fixture_archive(root, accepted).read_bytes() == original_archive
    assert {name: (owner / name).read_bytes() for name in original} == original
    assert json.loads(original_acceptance)["binding"]["candidate"]["revision"] == current_revision
    assert json.loads(original_acceptance)["binding"]["final"]["revision"] == commit
    assert_hosted_reuse(root, owner, accepted, artifact, monkeypatch)
    # Changed receipt bytes fail against the separately frozen digest.
    (owner / "publication.json").write_bytes(original["publication.json"] + b" ")
    with pytest.raises(ValueError, match="publication"):
        accept_fixture(root, owner, commit, native, monkeypatch)
    assert accepted.read_bytes() == original_acceptance
    assert artifact.read_bytes() == original_archive
    assert native_calls.read_bytes() == before


def save_paired_preparation(root: Path) -> bytes:
    current_tag, current_revision, baseline_tag, baseline_revision = identities(root)
    record = serialize_preparation(
        Preparation(
            "acgetchell/la-stack",
            "tooling/measurements/full.toml",
            sha256((root / "tooling/measurements/full.toml").read_bytes()),
            current_tag.removeprefix("v"),
            ReleasePair(current_tag, baseline_tag),
            current_revision,
            baseline_revision,
            working_tree=True,
        )
    )
    destination = root / RELEASE_SCRATCH / "release-inputs.json"
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(record)
    return record


def fixture_native(tag: str, commit: str) -> bytes:
    return deterministic_json(
        {
            "package": {"name": "la-stack", "version": tag.removeprefix("v")},
            "policy": {"repository": "acgetchell/la-stack", "guarantee": "cargo-archive", "event": "push", "ref": "refs/heads/main", "signing_job": "sign"},
            "run": {"head_sha": commit, "id": 123, "run_attempt": 1, "path": ".github/workflows/ci.yml"},
            "artifact": {"id": 456, "digest": "sha256:" + "a" * 64},
        }
    )


def accept_fixture(root: Path, owner: Path, commit: str, native: bytes, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Accept the fixture acquisition through the supplier's actual tag and staging handoff."""
    settings = load_config(root=root)
    assert settings.publishing is not None
    checks = [
        {"id": index, "name": check.name, "head_sha": commit, "app": {"id": check.app_id}, "status": "completed", "conclusion": "success"}
        for index, check in enumerate(settings.publishing.required_checks, 1)
    ]

    def provider(_root: Path, _repo: str, endpoint: str, *, paginate: bool) -> object:
        assert paginate
        assert endpoint == f"commits/{commit}/check-runs?filter=latest&per_page=100"
        return [{"total_count": len(checks), "check_runs": checks}]

    monkeypatch.setenv("RRT_RELEASE_ACQUISITION", str(owner))
    monkeypatch.setattr("research_repo_tools.release_publishing._api", provider)
    tag = "v" + read_package_info(root).version
    state = evidence_directory(root, REPOSITORY, tag, commit).parent
    release_workflow.accept_benchmarks(settings, tag, commit, native, require_saved=(state / "acceptance.json").exists())
    return state / "acceptance.json"


def fixture_archive(root: Path, acceptance: Path) -> Path:
    settings = load_config(root=root)
    tag = "v" + read_package_info(root).version
    name = f"la-stack-{tag}-criterion-baseline.tar.gz"
    state = acceptance.parent
    files = release_workflow._benchmark_files(settings, state, name, tag)
    artifact = state / "benchmark.tar.gz"
    assert files[name] == artifact.read_bytes()
    return artifact


def assert_preflight(root: Path, owner: Path, commit: str) -> None:
    preflight = recipe(root, "release-preflight")
    assert preflight.returncode == 0, preflight.stderr
    verified = json.loads(preflight.stdout)
    assert verified["commit"] == commit
    raw = root / "docs/performance-runs/runs" / verified["identity"] / "run.json"
    assert raw.read_bytes() == (owner / "run.json").read_bytes()


def assert_hosted_reuse(root: Path, owner: Path, accepted: Path, artifact: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify the real archive and final binding through the hosted consumer."""
    policy = parse_candidate_policy((accepted.parent / "policy.json").read_bytes())
    tag = policy.tag
    commit = policy.commit
    assert commit is not None
    target = ReleaseTarget("acgetchell/la-stack", tag, 42, commit, tag)
    directory = owner.parent / "incoming"
    directory.mkdir()
    shutil.copyfile(artifact, directory / f"la-stack-{tag}-criterion-baseline.tar.gz")
    for path in (accepted, accepted.parent / "policy.json"):
        shutil.copyfile(path, directory / path.name)
    crate = directory / f"la-stack-{tag[1:]}.crate"
    crate_bytes = b"staged native package"
    crate.write_bytes(crate_bytes)
    transfer = staged_transfer(target, {path.name: path.read_bytes() for path in directory.iterdir()})
    event = owner.parent / "benchmark-dispatch.json"
    event.write_bytes(deterministic_json({"inputs": {"tag": tag, "transfer": transfer.decode(), "digest": sha256(transfer)}}))
    monkeypatch.setenv("GITHUB_EVENT_PATH", str(event))
    monkeypatch.setenv("GITHUB_EVENT_NAME", "workflow_dispatch")
    monkeypatch.setenv("GITHUB_RUN_ATTEMPT", "1")
    monkeypatch.setenv("GITHUB_REPOSITORY", REPOSITORY)
    monkeypatch.setenv("GITHUB_SHA", commit)
    monkeypatch.setenv("GITHUB_REF", f"refs/tags/{tag}")
    monkeypatch.setenv("GITHUB_WORKFLOW_REF", f"{REPOSITORY}/.github/workflows/release-benchmarks.yml@refs/tags/{tag}")
    args = parser().parse_args(["release", "workflow", "check-benchmark", "--directory", str(directory)])
    settings = load_config(root=root)
    original = accepted.read_bytes()
    selected = deterministic_json(json.loads(original)["native"])
    signed_crate = crate_bytes

    def signed_native(*_args: object, expected: bytes, collect_crate: Callable[[bytes], None], **_kwargs: object) -> bytes:
        assert expected == selected
        collect_crate(signed_crate)
        return selected

    def changed_attempt(*_args: object, expected: bytes, **_kwargs: object) -> bytes:
        assert expected == selected
        message = "approved native attempt changed"
        raise ValueError(message)

    with monkeypatch.context() as hosted:
        hosted.setattr("research_repo_tools.candidate_reuse.verify_release_evidence", signed_native)
        release_workflow.run_workflow(settings, args)
        signed_crate = b"different signed crate"
        with pytest.raises(ValueError, match="staged Cargo archive differs from the independently signed native artifact"):
            release_workflow.run_workflow(settings, args)
        hosted.setattr("research_repo_tools.candidate_reuse.verify_release_evidence", changed_attempt)
        with pytest.raises(ValueError, match="approved native attempt changed"):
            release_workflow.run_workflow(settings, args)
    (directory / "acceptance.json").write_bytes(b" " + original[1:])
    with pytest.raises(ValueError, match="staged bytes differ"):
        release_workflow.run_workflow(settings, args)
    assert accepted.read_bytes() == original


def configure_polynomial_baseline(root: Path) -> tuple[str, dict[str, Any], list[str]]:
    """Rewrite release, report and README settings in place for a polynomial-only series."""
    source = tomllib.loads((root / "tooling/measurements/full.toml").read_text(encoding="utf-8"))
    suite = next(item for item in source["suites"] if item["name"] == "polynomial")
    cases = suite["measurement"]["phases"]["current"]["discovery"]["required"]
    # The inaugural release becomes the baseline of the next pair.
    (root / "src/lib.rs").write_text("// baseline\n", encoding="utf-8", newline="\n")
    file = "benchmark-series/polynomial.toml"
    declaration = {
        "schema": 5,
        "outputs": ["README.md"],
        "suites": [suite],
        "benchmark-series": {"id": "polynomial", "first-release": PAIR.current, "workloads": {"polynomial": cases}},
    }
    (root / file).parent.mkdir()
    (root / file).write_text(tomli_w.dumps(declaration), encoding="utf-8")
    for name in ("release", "report"):
        path = root / f"tooling/performance-{name}.toml"
        path.write_text(
            path.read_text(encoding="utf-8").replace(PUBLIC_SERIES, file),
            encoding="utf-8",
        )
    readme = {
        "schema": 2,
        "document": "README.md",
        "begin": "<!-- BENCHMARKS:BEGIN -->",
        "end": "<!-- BENCHMARKS:END -->",
        "archive": "docs/performance-runs",
        "measurement": file,
        "unit": "ns",
        "statistic": "median",
        "rows": [{"key": "order4", "label": "Order four"}],
        "series": [{"name": "polynomial/la-stack current", "label": "Current", "rows": {"order4": cases[0]}}],
        "references": [
            {"path": "Cargo.toml", "pattern": r'^version = "(?P<value>[^"]+)"\r?$', "source": "version"},
            {"path": "series-tag.txt", "pattern": r"^(?P<value>v[^\r\n]+)\r?$", "source": "tag"},
        ],
        "provenance": {"current": {}},
    }
    (root / "tooling/performance-readme.toml").write_text(tomli_w.dumps(readme), encoding="utf-8")
    # Exercise Windows line endings in the actual publication verifier on every host.
    (root / "series-tag.txt").write_text(PAIR.current + "\n", encoding="utf-8", newline="\r\n")
    return file, declaration, cases


@pytest.fixture
def series_checkout(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, dict[str, str]]:
    """Isolate release history and dependency proofs for the shared series workflow."""
    return prepare_series_checkout(tmp_path, monkeypatch, PAIR)


def prepare_series_checkout(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, pair: ReleasePair, *, public_series: bool = False) -> tuple[Path, dict[str, str]]:
    """Stub dependency checks and return the live tag map shared by all three release API fixtures."""
    _, root = prepared(tmp_path, pair, public_series=public_series)
    published = {pair.baseline: fixture_git(root, "rev-parse", pair.baseline)}

    def provider(endpoint: str, **_kwargs: object) -> object:
        if endpoint == "releases?per_page=100&page=1":
            return [
                {"id": i, "tag_name": tag, "draft": False, "prerelease": False, "published_at": "2026-01-01T00:00:00Z"} for i, tag in enumerate(published, 1)
            ]
        tag = endpoint.removeprefix("git/ref/tags/")
        return {"ref": f"refs/tags/{tag}", "object": {"type": "commit", "sha": published[tag]}}

    monkeypatch.setattr("research_repo_tools.release_validation.api", provider)
    monkeypatch.setattr("research_repo_tools.release_interfaces.api", provider)
    monkeypatch.setattr("research_repo_tools.staged_benchmark.api", provider)
    monkeypatch.setattr("research_repo_tools.dependency_provenance.check_release_dependencies", lambda *_args, **_kwargs: ())
    return root, published


def series_release(root: Path, owner: Path, checkpoint: str) -> list[str]:
    return ["--root", str(root), "performance", "release", RELEASE_SETTINGS, "--owner", str(owner), "--checkpoint", checkpoint]


@pytest.mark.release_candidate
@pytest.mark.parametrize("pair", [ReleasePair("v0.6.0", "v0.5.4"), PAIR], ids=["first", "successor"])
def test_public_series_verifies_history_without_measuring_the_previous_release(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, pair: ReleasePair) -> None:
    """Exercise all seven production suites with synthetic native measurements and history."""
    root, published = prepare_series_checkout(tmp_path, monkeypatch, pair, public_series=True)
    settings = load_performance_release(root, RELEASE_SETTINGS)
    preparation = prepare_performance(root, settings, release_intent=True)
    assert isinstance(preparation.pair, SeriesBaseline)
    assert preparation.pair.history.predecessor == ((pair.baseline, published[pair.baseline]) if pair == PAIR else None)
    if pair == PAIR:
        plan = load_measurement(root, PUBLIC_SERIES)
        assert isinstance(plan, SuiteMeasurementPlan)
        _, _, _, previous_contract = preparation.pair.history.releases[0]
        assert previous_contract is not None
        assert previous_contract != series_contract(plan)
    assert preparation.identities == {"current": (pair.current, resolve_revision(root, "HEAD"))}
    owner = tmp_path / "public-owner"
    assert main(series_release(root, owner, "target/checkpoint")) == 0
    expected = suite_ids()
    calls = (tmp_path / "native-calls.log").read_text(encoding="utf-8").splitlines()
    assert all(line.startswith("current ") for line in calls)
    assert sorted(line for line in calls if line.endswith(" measure")) == sorted(f"current {name} measure" for name in expected)
    run = parse_suite_run(load_evidence(owner / "run.json", owner / "evidence.json"))
    assert {(suite, phase): {case.full_id for case in samples.cases} for suite, phase, samples, _ in run.observations} == {
        (name, "current"): cases for name, cases in expected.items()
    }
    report = (root / "docs/performance.md").read_text(encoding="utf-8")
    assert report.count("(0.95 confidence)") == 2 * sum(map(len, expected.values()))
    assert "v0.5.4" not in report
    if pair == PAIR:
        assert "Historical comparison was not requested" in report
    assert set(re.findall(r"^## (.+)$", report, re.MULTILINE)) == set(expected)
    result = recipe(root, "performance-readme")
    assert result.returncode == 0, result.stdout + result.stderr
    document = (root / "README.md").read_text(encoding="utf-8")
    assert "Speedup" not in document
    assert "Confidence level: 95%" in document
    assert len(expected["solve"]) == 24
    provenance = next(source for suite, phase, _, source in run.observations if (suite, phase) == ("solve", "current"))
    assert_readme_solve_view(root, document, pair.current, provenance)
    for source in ("scratch", "retained"):
        result = recipe(root, "plot-vs-linalg", pair.current, preparation.current_revision, "solve-mean-log", source)
        assert result.returncode == 0, result.stdout + result.stderr
    assert (root / "docs/assets/bench/vs_linalg_solve_mean_log.svg").is_file()


def readme_solve_table(document: str) -> tuple[list[str], list[list[str]]]:
    """Read only the generated runtime table, leaving the compile-time table out."""
    _, after_begin = document.split("<!-- BENCHMARKS:BEGIN -->")
    section, _ = after_begin.split("<!-- BENCHMARKS:END -->")
    header, _, *rows = [[cell.strip() for cell in line.strip("|").split("|")] for line in section.splitlines() if line.startswith("|")]
    return header, rows


def assert_readme_solve_view(root: Path, document: str, release: str, provenance: Provenance) -> None:
    """Check each dispatcher and peer median against its measurement and source."""
    dimensions = (2, 3, 4, 5, 8, 16, 32, 64)
    context = dict(provenance.context)
    timings = synthetic_timings()["current"]
    header, rendered = readme_solve_table(document)
    assert header == ["Dimension", f"la-stack {release}", f"nalgebra {context['dependency.nalgebra']}", f"faer {context['dependency.faer']}"]
    for dimension, (label, *cells) in zip(dimensions, rendered, strict=True):
        assert label == str(dimension)
        for operation, cell in zip(README_SOLVES, cells, strict=True):
            median, interval = cell.split("<br>")
            expected = timings[f"d{dimension}/{operation}"]["median"]
            assert float(median) == expected
            assert interval == f"[{expected:g}, {expected:g}]"

    csv_path = root / "docs/assets/bench/vs_linalg_solve_median_log.csv"
    assert "Linear solve — median time vs dimension" in csv_path.with_suffix(".svg").read_text(encoding="utf-8")
    with csv_path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 24
    assert {row["benchmark"] for row in rows} == {f"d{d}/{operation}" for d in dimensions for operation in README_SOLVES}
    assert len({row["run_id"] for row in rows}) == 1
    run_id = rows[0]["run_id"]
    assert re.fullmatch(r"[0-9a-f]{64}", run_id)
    assert run_id in document
    for row in rows:
        assert (row["phase"], row["release"], row["statistic"], row["unit"]) == ("current", release, "median", "ns")
        assert float(row["lower"]) == float(row["point"]) == float(row["upper"]) == timings[row["benchmark"]]["median"]
        assert row["harness_sha256"] == provenance.harness_sha256
        if row["benchmark"].endswith("/la_stack_solve"):
            assert (row["source_kind"], row["revision"], row["source_sha256"]) == ("working-tree", provenance.revision, provenance.source_sha256)
        else:
            # The fixture supplies locked peer versions without crate archives.
            peer = row["benchmark"].split("/")[1].removesuffix("_lu_solve")
            assert (row["source_kind"], row["dependency"], row["version"]) == ("version-only", peer, context[f"dependency.{peer}"])
            assert row["revision"] == row["source_sha256"] == ""
        assert float(row["confidence_level"]) == 0.95


@pytest.mark.release_candidate
def test_interrupted_series_capture_keeps_report_promotion_separate(
    series_checkout: tuple[Path, dict[str, str]], tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    root, _ = series_checkout
    configure_polynomial_baseline(root)
    settings = load_performance_release(root, RELEASE_SETTINGS)
    prepare_performance(root, settings, release_intent=True)
    owner = tmp_path / "series-owner"
    report = root / "docs/performance.md"
    scratch = root / settings.payload
    scratch.parent.mkdir(parents=True, exist_ok=True)
    scratch.write_bytes(b"previous run")
    release = series_release(root, owner, "target/checkpoint")
    assert main(release) == 1
    assert "retained scratch" in capsys.readouterr().err
    assert scratch.read_bytes() == b"previous run"
    assert not owner.exists()
    scratch.rename(tmp_path / "previous-run.json")

    def interrupt(*_args: object) -> None:
        message = "interrupted handoff"
        raise OSError(message)

    with monkeypatch.context() as interrupted:
        interrupted.setattr("research_repo_tools.candidate_handoff.capture_candidate_handoff", interrupt)
        assert main(release) == 1
        assert "interrupted handoff" in capsys.readouterr().err

    raw = (root / settings.payload).read_bytes()
    assert not report.exists()
    monkeypatch.setattr("research_repo_tools.common_measurement.run_command_live", lambda *_args, **_kwargs: pytest.fail("recovery started acquisition"))
    assert main(["--root", str(root), "performance", "capture", RELEASE_SETTINGS, "--owner", str(owner)]) == 0
    assert (owner / "run.json").read_bytes() == raw
    assert not report.exists()
    promotion = recipe(root, "performance-promote")
    assert promotion.returncode == 0, promotion.stderr
    assert "| Workload | Current |" in report.read_text(encoding="utf-8")


def publish_series_readme(root: Path, cases: list[str], revision: str) -> None:
    """Preview and publish the captured series using the maintainer's default commands."""
    readme = root / "README.md"
    previous_readme = readme.read_bytes()
    preview = recipe(root, "performance-readme", "--preview")
    assert preview.returncode == 0, preview.stderr
    assert "README.md" in preview.stdout
    explicit = recipe(root, "performance-readme", PAIR.current, revision, "--preview")
    assert explicit.returncode == 0, explicit.stderr
    assert explicit.stdout == preview.stdout
    assert readme.read_bytes() == previous_readme
    result = recipe(root, "performance-readme")
    assert result.returncode == 0, result.stderr
    report = (root / "docs/performance.md").read_text(encoding="utf-8")
    assert all(case in html.unescape(report) for case in cases)
    assert report.count("(0.95 confidence)") == 2 * len(cases)
    assert "| Workload | Current |" in report
    assert "| Case | Current |" in (root / "README.md").read_text(encoding="utf-8")


@pytest.mark.release_candidate
def test_new_polynomial_series_then_paired_successor(
    series_checkout: tuple[Path, dict[str, str]], tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Acquire and approve a baseline, then compare with its first published release."""
    root, published = series_checkout
    file, declaration, cases = configure_polynomial_baseline(root)
    settings = load_performance_release(root, RELEASE_SETTINGS)
    preparation = prepare_performance(root, settings, release_intent=True)
    assert isinstance(preparation.pair, SeriesBaseline)
    owner = tmp_path / "series-owner"
    assert main(series_release(root, owner, "target/checkpoint")) == 0
    original = (owner / "run.json").read_bytes()
    publish_series_readme(root, cases, preparation.current_revision)
    fixture_git(root, "add", ".")
    fixture_git(root, "commit", "-m", "Retain inaugural series")
    commit = fixture_git(root, "rev-parse", "HEAD")
    native = fixture_native(PAIR.current, commit)
    with monkeypatch.context() as approval:
        approval.setattr("research_repo_tools.common_measurement.run_command_live", lambda *_args, **_kwargs: pytest.fail("approval started acquisition"))
        approval.setattr("research_repo_tools.candidate_reuse.verify_release_evidence", lambda *_args, **_kwargs: native)
        accepted = accept_fixture(root, owner, commit, native, approval)
        artifact = fixture_archive(root, accepted)
        original_archive = artifact.read_bytes()
        assert_hosted_reuse(root, owner, accepted, artifact, approval)
        assert fixture_archive(root, accepted).read_bytes() == original_archive
    fixture_git(root, "tag", PAIR.current)
    published[PAIR.current] = commit
    (root / "src/lib.rs").write_text("// current\n", encoding="utf-8", newline="\n")
    manifest = root / "Cargo.toml"
    manifest.write_text(manifest.read_text(encoding="utf-8").replace('version = "0.6.1"', 'version = "0.6.2"', 1), encoding="utf-8")
    full = tomllib.loads((root / "tooling/measurements/full.toml").read_text(encoding="utf-8"))
    declaration.update({"schema": 6, "schedule": full["schedule"]})
    (root / file).write_text(tomli_w.dumps(declaration), encoding="utf-8")
    # A successor always uses fresh scratch and retains the original owner.
    path = root / RELEASE_SETTINGS
    path.write_text(path.read_text(encoding="utf-8").replace("target/bench-reports", "target/successor"), encoding="utf-8")
    fixture_git(root, "add", "--", "Cargo.toml", "src/lib.rs", file, RELEASE_SETTINGS)
    fixture_git(root, "commit", "-m", "Prepare the paired successor")
    paired = prepare_performance(root, load_performance_release(root, RELEASE_SETTINGS))
    assert isinstance(paired.pair, SeriesPair)
    assert paired.current_revision != commit
    assert paired.pair.baseline == PAIR.current
    assert paired.baseline_revision == commit
    successor = tmp_path / "successor-owner"
    resume_completed_successor(root, successor, monkeypatch, capsys)
    trial = select_trial(load_evidence(successor / "run.json", successor / "evidence.json"), 1)
    assert {phase: source.revision for phase, source in trial.sources} == {"baseline": commit, "current": paired.current_revision}
    assert_polynomial_samples(trial, cases)
    assert (owner / "run.json").read_bytes() == original


def assert_polynomial_samples(trial: Evidence, cases: list[str]) -> None:
    """Check every retained sample against its phase after checkpoint recovery."""
    observations = parse_suite_run(trial).observations
    timings = synthetic_timings()
    assert len(observations) == 2
    assert {phase for _, phase, _, _ in observations} == {"baseline", "current"}
    for suite, phase, sample, _source in observations:
        assert suite == "polynomial"
        assert {case.full_id for case in sample.cases} == set(cases)
        for case in sample.cases:
            median = timings[phase][case.full_id]["median"]
            assert json.loads(case.sample)["times"] == [median] * 75 + [median + 4] * 25


def resume_completed_successor(root: Path, successor: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]) -> None:
    """Interrupt before retention and verify RRT reuses every completed scheduled measurement."""
    release = series_release(root, successor, "target/next-checkpoint")
    call_log = root.parent / "native-calls.log"

    def polynomial_measurements() -> list[bytes]:
        return [line for line in call_log.read_bytes().splitlines() if line.endswith(b" polynomial measure")]

    before_acquisition = polynomial_measurements()

    def interrupt_retention(*_args: object, **_kwargs: object) -> None:
        message = "fixture interrupted raw retention"
        raise OSError(message)

    with monkeypatch.context() as interrupted:
        interrupted.setattr("research_repo_tools.performance_acquisition.publish_evidence", interrupt_retention)
        assert main(release) == 1
        assert "fixture interrupted raw retention" in capsys.readouterr().err
    assert not successor.exists()
    assert not (root / "target/successor/public/run.json").exists()

    completed = polynomial_measurements()
    assert completed[: len(before_acquisition)] == before_acquisition
    assert sorted(completed[len(before_acquisition) :]) == [b"baseline polynomial measure", b"current polynomial measure"]
    assert main([*release, "--resume"]) == 0
    assert polynomial_measurements() == completed


def test_working_tree_inputs_include_nonignored_untracked_consumer_sources(complete_run: tuple[Path, Evidence]) -> None:
    root, evidence = complete_run
    snapshot = capture_snapshot(root)
    files = {name: data for name, data, _mode in snapshot.untracked}
    assert files["src/untracked.rs"] == b"// included working-tree input\n"
    assert not any(name.startswith("target/") for name in files)
    observations = [source for _suite, phase, _sample, source in parse_suite_run(select_trial(evidence, 1)).observations if phase == "current"]
    assert len(observations) == 7
    for source in observations:
        assert "src/untracked.rs" in json.loads(dict(source.context)["source-inventory"])


def assert_matching_measurements(evidence: Evidence) -> None:
    """Allow only ratio exclusions explained by missing facts on the same host."""
    hosts = {phase: json.loads(dict(source.context)["host"]) for phase, source in evidence.sources}
    assert hosts["baseline"] == hosts["current"]
    missing = {field for field, value in hosts["current"].items() if value is None}
    expected = {f"{phase} host {field} is unknown" for phase in hosts for field in missing}
    expected.update(f"context.{field}: differs or is unknown" for field in missing & {"os", "architecture", "cpu"})
    assert set(ratio_incompatibilities(evidence)) == expected


def test_actual_non_exact_measurement_recipe_discovers_and_retains_complete_samples(tmp_path: Path) -> None:
    baseline, root = prepared(tmp_path, PAIR)
    fixture_git(root, "tag", PAIR.current)
    asserted = [PAIR.current, resolve_revision(root, "HEAD"), PAIR.baseline.removeprefix("v"), resolve_revision(baseline, "HEAD")]
    result = recipe(root, "performance-measure", PAIR.current, PAIR.baseline, "non-exact")
    assert result.returncode == 0, result.stdout + result.stderr
    evidence = load_evidence(root / "target/bench-reports/non-exact/run.json", root / "target/bench-reports/non-exact/evidence.json")
    plan = declaration(root, "non-exact")
    assert isinstance(plan, CompleteMeasurementPlan)
    run = validate_run_policy(evidence, plan)
    assert_matching_measurements(evidence)
    assert "context.tool.cargo-fingerprint" in plan.measurement.compatible
    library, peers = scientific_ids("non-exact")
    assert all(set(sample.policy.expected) == library | peers for _phase, sample in run.phases)
    catalog = tomllib.loads((ROOT / "tooling/performance-policy.toml").read_text(encoding="utf-8"))
    for series in run.series:
        column = {"la-stack baseline": 0, "la-stack current": 0, "nalgebra": 1, "faer": 2}[series.name]
        assert dict(series.rows) == {
            f"d{dimension}/{metric['benchmarks'][0]}": f"d{dimension}/{metric['benchmarks'][column]}"
            for dimension in catalog["dimensions"]
            for metric in catalog["metrics"].values()
        }
    assert (root / "target/bench-reports/non-exact/report.md").is_file()
    assert not (root / "target/bench-reports/full").exists()
    result = recipe(root, "plot-vs-linalg", *asserted, "lu_solve-median-log", "non-exact")
    assert result.returncode == 0, result.stdout + result.stderr
    csv_path = root / "docs/assets/bench/vs_linalg_non_exact_lu_solve_median_log.csv"
    rows = list(csv.DictReader(io.StringIO(csv_path.read_text(encoding="utf-8"))))
    assert len(rows) == 24
    assert {row["phase"] for row in rows} == {"current"}
    timings = synthetic_timings()["current"]
    assert all(float(row["point"]) == timings[row["benchmark"]]["median"] for row in rows)
    assert not (root / "docs/assets/bench/vs_linalg_solve_median_log.csv").exists()


@pytest.mark.parametrize(("statistic", "axis", "source"), [("mean", "linear", "scratch"), ("median", "log", "retained")])
def test_actual_retention_offline_plot_and_readme_recipes(complete_run: tuple[Path, Evidence], statistic: str, axis: str, source: str) -> None:
    root, _evidence = complete_run
    result = recipe(root, "performance-promote")
    assert result.returncode == 0, result.stdout + result.stderr
    if source == "retained":
        shutil.rmtree(root / "target")
        result = recipe(root, "performance-doc")
        assert result.returncode == 0, result.stdout + result.stderr
    result = recipe(root, "plot-vs-linalg", *identities(root), f"solve-{statistic}-{axis}", source)
    assert result.returncode == 0, result.stdout + result.stderr
    csv_text = (root / f"docs/assets/bench/vs_linalg_solve_{statistic}_{axis}.csv").read_text(encoding="utf-8")
    csv_rows = list(csv.DictReader(io.StringIO(csv_text)))
    catalog = tomllib.loads((ROOT / "tooling/performance-policy.toml").read_text(encoding="utf-8"))
    timings = synthetic_timings()
    expected_points = {}
    for dimension in catalog["dimensions"]:
        for series, benchmark in zip(("la-stack current", "nalgebra", "faer"), README_SOLVES, strict=True):
            case = f"d{dimension}/{benchmark}"
            expected_points[f"solve/{series}", dimension, case] = timings["current"][case][statistic]
    assert len(csv_rows) == len(expected_points) == 24
    assert {(row["series"], float(row["coordinate"]), row["benchmark"]): float(row["point"]) for row in csv_rows} == expected_points
    assert {row["phase"] for row in csv_rows} == {"current"}
    assert {row["statistic"] for row in csv_rows} == {statistic}
    if source == "retained":
        save_paired_preparation(root)
    result = recipe(root, "performance-readme", *([] if source == "retained" else identities(root)))
    assert result.returncode == 0, result.stdout + result.stderr
    document = (root / "README.md").read_text(encoding="utf-8")
    assert "Speedup vs nalgebra" in document
    assert "Speedup vs faer" in document
    assert "Complete run evidence" in document
    assert "Evidence envelope" in document
    assert f"la-stack {FULL_PAIR.current}" in document
    assert "Statistic: median. Unit: ns." in document
    _, rows = readme_solve_table(document)
    assert [row[0] for row in rows] == [str(d) for d in catalog["dimensions"]]
    for dimension, row in zip(catalog["dimensions"], rows, strict=True):
        assert len(row) == 6
        expected = [timings["current"][f"d{dimension}/{benchmark}"]["median"] for benchmark in README_SOLVES]
        assert [float(cell.split("<br>")[0]) for cell in row[1:4]] == pytest.approx(expected)
        # Published ratios have six significant digits; the oracle uses the
        # intended peer/current medians, independently of the view declaration.
        assert [float(cell.removesuffix("\N{MULTIPLICATION SIGN}")) for cell in row[4:]] == pytest.approx(
            [expected[1] / expected[0], expected[2] / expected[0]], rel=1e-5
        )
    checked = recipe(root, "markdown-check")
    assert checked.returncode == 0, checked.stdout + checked.stderr


@pytest.mark.parametrize("failure", ["partial-scratch", "stale-source", "stale-harness", "formatter"])
def test_publication_boundaries_leave_all_outputs_unchanged(
    complete_run: tuple[Path, Evidence],
    failure: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    root, _evidence = complete_run
    result = recipe(root, "performance-promote")
    assert result.returncode == 0, result.stdout + result.stderr
    manifest = root / RELEASE_SCRATCH / "evidence.json"
    if failure == "partial-scratch":
        manifest.unlink()
    elif failure == "stale-source":
        (root / "src/lib.rs").write_text("// changed\n", encoding="utf-8", newline="\n")
    elif failure == "stale-harness":
        (root / "tooling/performance.just").write_text("# changed\n", encoding="utf-8", newline="\n")

    def published_outputs() -> dict[Path, bytes | None]:
        paths = [root / "README.md", *(root / "docs").rglob("*")]
        return {path: path.read_bytes() if path.is_file() else None for path in paths}

    before = published_outputs()
    if failure == "formatter":
        # Frozen publisher configuration must not change after measurement.
        # Simulate a transient formatter process failure at its real boundary.
        def failed_formatter(*_args: object, **_kwargs: object) -> None:
            raise subprocess.CalledProcessError(7, ["rumdl"], stderr="fixture formatter failure")

        with pytest.MonkeyPatch.context() as patch:
            patch.setattr("research_repo_tools.postprocess_changelog.run_safe_command", failed_formatter)
            current, revision, baseline, previous = identities(root)
            status = main(
                [
                    "--root",
                    str(root),
                    "performance",
                    "readme",
                    "tooling/performance-release.toml",
                    "--current-release",
                    current,
                    "--current-revision",
                    revision,
                    "--baseline-release",
                    baseline,
                    "--baseline-revision",
                    previous,
                ]
            )
        diagnostic = capsys.readouterr()
        result = subprocess.CompletedProcess([], status, diagnostic.out, diagnostic.err)
    else:
        result = recipe(root, "performance-promote") if failure == "partial-scratch" else recipe(root, "performance-readme", *identities(root))
    assert result.returncode == 1, result.stdout + result.stderr
    diagnostics = {
        "partial-scratch": repr(str(manifest)),
        "stale-source": "current core-default source-inventory differs from measured inputs",
        "stale-harness": "current core-default harness-inventory differs from measured inputs",
        "formatter": "rumdl could not format README.md",
    }
    assert diagnostics[failure] in result.stderr
    assert published_outputs() == before
    if failure == "partial-scratch":
        assert "[Errno 2]" in result.stderr
        result = recipe(root, "plot-vs-linalg", *identities(root), "solve-median-log", "scratch")
        assert result.returncode == 1, result.stdout + result.stderr
        assert "[Errno 2]" in result.stderr
        assert repr(str(manifest)) in result.stderr
        assert published_outputs() == before
    if failure == "formatter":
        # Retry publication after repairing its formatter. Archived measurements
        # remain byte-identical; no timing or discovery command is involved.
        retained = {path: path.read_bytes() for path in (root / "docs/performance-runs").rglob("*") if path.is_file()}
        result = recipe(root, "performance-readme", *identities(root))
        assert result.returncode == 0, result.stdout + result.stderr
        assert {path: path.read_bytes() for path in retained} == retained


@pytest.mark.parametrize(
    ("view", "release"),
    [(view, tag) for view in ("full", "non-exact") for tag in ("v0.4.6", "v0.5.0", "v0.5.1", "v0.5.4")] + [("full", "v0.6.0")],
)
@pytest.mark.parametrize("phase", ["baseline", "current"])
def test_actual_measurement_recipe_rejects_old_releases_before_git(phase: str, view: str, release: str, tmp_path: Path) -> None:
    root = tmp_path / "consumer"
    root.mkdir()
    copy_repo_files(root, *PYTHON_ENV_FILES, "Cargo.toml", "rust-toolchain.toml")
    for pattern in declaration(ROOT).harness:
        copy_repo_files(root, *(source.relative_to(ROOT) for source in ROOT.glob(pattern)))
    (root / "src").mkdir()
    (root / "src/lib.rs").write_text("// fixture\n", encoding="utf-8", newline="\n")
    pair = FULL_PAIR if view == "full" else PAIR
    result = recipe(root, "performance-measure", release if phase == "current" else pair.current, release if phase == "baseline" else pair.baseline, view)
    assert result.returncode != 0
    assert f"requires {pair.baseline} or newer" in result.stderr
    assert not (root / ".git").exists()
    assert not (root / "target").exists()


def test_legacy_bytes_hashes_are_unchanged() -> None:
    directory = ROOT / "docs/performance/v0.4.6-vs-v0.4.5/39719a1eb599d294dbbc1e46dc6fb0de2028ad2e59aab5f94fb48c7bf3d7f841"
    hashes = {
        "performance.csv": "b263bb34bcfd43b8fc8109110db9f2e908516aef6c01ce16f70f5ac18dc7ef2d",
        "performance.full.csv": "4fa5cc13159f5dc91e711ae67554845bcbd1ace2cfc3e31487fc85f75d3dc459",
        "performance.full.provenance.json": "a43f66e52035aecd8d235dfded916b23c3240529d0c07f793d27322521cfb0d0",
        "performance.provenance.json": "89144a2899ba73f55d009da4fa20b4e6477600902b93cde469383f719c497508",
    }
    assert {name: hashlib.sha256((directory / name).read_bytes()).hexdigest() for name in hashes} == hashes


def test_pre_declaration_complete_run_is_preserved_as_a_frozen_record() -> None:
    directory = ROOT / "docs/performance-runs/runs/634bc9527c2caf0a431a9bdfac082c190e1094f0b29eb6e3f28c4b96961cdec5"
    hashes = {
        "evidence.json": "6565bbb489662b68df8cbb039947a35de9ecdec0b25aa7f4de03dcf76bf8ed9d",
        "report.md": "ac5ca08784750ea04211dc3142e8b33ecf01fe7c3520d6d5de7cab78187235a7",
        "run.json": "9b860d8a56a4313d60031039fd518f142c1aa2e74933fc9e73fb128a00023b2a",
    }
    evidence = load_evidence(directory / "run.json", directory / "evidence.json")
    with pytest.raises(ValueError, match=r"scheduled run fields must be \['declaration', 'schema', 'trials'\]"):
        validate_run_policy(evidence, declaration(ROOT), release=True)
    assert {name: hashlib.sha256((directory / name).read_bytes()).hexdigest() for name in hashes} == hashes


def test_shared_saved_comparison_recipe_reports_coverage(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Exercise the actual recipe and installed CLI, with no consumer package."""
    copy_repo_files(tmp_path, *PYTHON_ENV_FILES, "justfile", "rust-toolchain.toml")
    for name, sample, value in (("workload/shared", "last", 10), ("workload/shared", "new", 8), ("diagnostic/new", "new", 3)):
        path = tmp_path / "target/criterion" / name / sample
        path.mkdir(parents=True)
        (path / "benchmark.json").write_text(json.dumps({"full_id": name}), encoding="utf-8")
        estimate = {"point_estimate": value, "confidence_interval": {"lower_bound": value * 0.9, "upper_bound": value * 1.1}}
        (path / "estimates.json").write_text(json.dumps({"median": estimate}), encoding="utf-8")
    monkeypatch.setenv("UV_PROJECT_ENVIRONMENT", sys.prefix)
    result = run_command("just", ["--no-deps", "bench-compare", "last"], cwd=tmp_path, check=False)
    assert result.returncode == 0, result.stdout + result.stderr
    report = (tmp_path / "target/bench-reports/performance.md").read_text(encoding="utf-8")
    assert "workload/shared" in report
    assert "diagnostic/new" in report
    assert not (tmp_path / "target/bench-reports/performance.csv").exists()
    assert not (tmp_path / "target/bench-reports/performance.provenance.json").exists()
