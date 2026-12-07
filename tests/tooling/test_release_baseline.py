"""Exercise complete release archives and the workflow's publication barriers."""

import json
import os
import re
import shutil
import sys
import tomllib
from pathlib import Path
from typing import TYPE_CHECKING

import pytest
import yaml
from research_repo_tools.criterion_inventory import CriterionInventory, load_discovery, serialize_inventory
from research_repo_tools.process import run_command

from tests.tooling.support_evidence import artifact_api_fixture, run_bash_fixture

if TYPE_CHECKING:
    import subprocess

REPO_ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = REPO_ROOT / ".github/workflows/release-benchmarks.yml"
CATALOG = tomllib.loads((REPO_ROOT / "tooling/performance-policy.toml").read_text(encoding="utf-8"))
REQUIRED = set(CATALOG["release"]["default"] + CATALOG["release"]["exact"])
# Retain optional diagnostic additions without letting a declaration omission
# remove independently required scientific cases from the archive fixture.
DECLARED = set(load_discovery(REPO_ROOT, "tooling/criterion-inventory.toml").required) | set(
    tomllib.loads((REPO_ROOT / "tooling/criterion-saved.toml").read_text(encoding="utf-8"))["required"]
)
IDS = {
    "public-default": sorted(set(CATALOG["release"]["default"])),
    "public-exact": sorted(set(CATALOG["release"]["exact"]) | (DECLARED - REQUIRED)),
}
STORAGE = tomllib.loads((REPO_ROOT / "tooling/criterion-saved.toml").read_text(encoding="utf-8"))["storage-paths"]
BASELINE = "v1.2.3"
RAW_FILES = ("benchmark.json", "estimates.json", "sample.json", "tukey.json")


def write_json(path: Path, data: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data) + "\n", encoding="utf-8", newline="\n")


@pytest.fixture
def dataset(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    monkeypatch.chdir(tmp_path)
    for name in ("pyproject.toml", "uv.lock", ".python-version", "rust-toolchain.toml"):
        shutil.copyfile(REPO_ROOT / name, tmp_path / name)
    (tmp_path / "Cargo.toml").write_text('[package]\nname = "fixture"\nversion = "1.2.3"\n', encoding="utf-8")
    tooling = tmp_path / "tooling"
    tooling.mkdir()
    shutil.copyfile(REPO_ROOT / "tooling/criterion-saved.toml", tooling / "criterion-saved.toml")
    shutil.copyfile(REPO_ROOT / "tooling/criterion-inventory.toml", tooling / "criterion-inventory.toml")
    criterion = tmp_path / "target/criterion"
    manifest = tmp_path / "target/release-benchmark-inventory.json"
    manifest.parent.mkdir(parents=True)
    manifest.write_bytes(serialize_inventory(CriterionInventory(tuple((name, tuple(ids)) for name, ids in IDS.items()))))
    estimate = {"point_estimate": 2.0, "confidence_interval": {"confidence_level": 0.95, "lower_bound": 1.0, "upper_bound": 3.0}}
    for ids in IDS.values():
        for benchmark in ids:
            for sample in ("new", BASELINE):
                directory = criterion / STORAGE.get(benchmark, benchmark) / sample
                write_json(directory / "benchmark.json", {"full_id": benchmark})
                write_json(directory / "sample.json", {"iters": [1.0] * 100, "times": [2.0] * 100})
                write_json(directory / "estimates.json", {"mean": estimate, "median": estimate})
                write_json(directory / "tukey.json", [1.0, 2.0, 3.0, 4.0])
    return criterion


def verify_saved(root: Path) -> subprocess.CompletedProcess[str]:
    """Exercise the installed verifier through the local saved-baseline recipe."""
    return run_command(
        "just",
        ["--no-deps", "--justfile", str(REPO_ROOT / "justfile"), "--working-directory", str(root), "bench-release-check", BASELINE, "target/criterion"],
        env={**os.environ, "UV_NO_SYNC": "1", "UV_PROJECT_ENVIRONMENT": sys.prefix},
        check=False,
    )


def test_complete_saved_baseline_passes_verification(dataset: Path) -> None:
    result = verify_saved(dataset.parent.parent)
    assert result.returncode == 0, result.stdout + result.stderr
    assert f"Verified {sum(map(len, IDS.values()))} complete saved Criterion benchmarks" in result.stdout


@pytest.mark.parametrize(
    "benchmark",
    [
        "d2/la_stack_dot",
        "column_basis/8x14/near_dependent",
        "interval_solve_d6/uncertain_dense",
        "polynomial/coincident_lifted/order8/determinant",
        "rational_dot/large/d22/slice",
    ],
)
def test_saved_baseline_must_match_fresh_samples(dataset: Path, benchmark: str) -> None:
    criterion = dataset
    write_json(criterion / STORAGE[benchmark] / BASELINE / "sample.json", {"iters": [1.0] * 100, "times": [3.0] * 100})
    result = verify_saved(criterion.parent.parent)
    assert result.returncode != 0
    assert "saved baseline differs from fresh measurement" in result.stderr


@pytest.mark.parametrize("relocation", ["moved", "swapped"])
def test_report_consumers_require_canonical_paths(dataset: Path, relocation: str) -> None:
    criterion = dataset
    original = criterion / "d2/la_stack_dot"
    moved = original.rename(criterion / "d2/misplaced")
    if relocation == "swapped":
        peer = criterion / "exact_d2/det_exact"
        peer.rename(original)
        moved.rename(peer)
    before = {path: path.read_bytes() for path in criterion.rglob("*") if path.is_file()}

    result = verify_saved(criterion.parent.parent)
    assert result.returncode != 0
    assert "required storage path differs" in result.stderr
    assert "d2/la_stack_dot" in result.stderr
    assert {path: path.read_bytes() for path in criterion.rglob("*") if path.is_file()} == before


def assert_scientific_inventory(root: Path) -> None:
    """Require the independent domain catalog while allowing diagnostic extras."""
    discovery = load_discovery(root, "tooling/criterion-inventory.toml")
    missing = REQUIRED - set(discovery.required)
    assert not missing, f"discovery omitted scientific cases: {sorted(missing)}"
    assert {suite.name for suite in discovery.suites} == {"public-default", "public-exact"}
    assert all(suite.command[-1] == "list" for suite in discovery.suites)
    saved = tomllib.loads((root / "tooling/criterion-saved.toml").read_text(encoding="utf-8"))
    missing = REQUIRED - set(saved["required"])
    assert not missing, f"saved inventory omitted scientific cases: {sorted(missing)}"
    assert set(saved["storage-paths"]) == set(saved["required"])
    assert saved["raw-files"] == list(RAW_FILES)


def test_configured_inventory_includes_public_workloads_without_peers() -> None:
    assert_scientific_inventory(REPO_ROOT)
    assert len(CATALOG["release"]["default"]) == 736
    assert len(CATALOG["release"]["exact"]) == 667
    assert len(REQUIRED) == 1403
    assert not any("/nalgebra_" in name or "/faer_" in name for name in REQUIRED)


@pytest.mark.parametrize("declaration", ["criterion-inventory.toml", "criterion-saved.toml", "both"])
@pytest.mark.parametrize(
    "removed",
    [
        "d3/la_stack_norm2_sq",
        "public_d4/interval_det",
        "canonical_conversion_dyadic_d3/strict_array",
        "column_basis/8x14/near_dependent",
        "interval_solve_d6/uncertain_dense",
        "polynomial/coincident_lifted/order8/determinant",
        "rational_dot/large/d22/slice",
    ],
)
def test_scientific_inventory_detects_a_nonsentinel_omission(tmp_path: Path, declaration: str, removed: str) -> None:
    tooling = tmp_path / "tooling"
    tooling.mkdir()
    for filename in ("criterion-inventory.toml", "criterion-saved.toml"):
        contents = (REPO_ROOT / "tooling" / filename).read_text(encoding="utf-8")
        if declaration in {filename, "both"}:
            assert removed in tomllib.loads(contents)["required"]
            contents = contents.replace(f'    "{removed}",\n', "").replace(f'"{removed}" = "{removed}"\n', "")
            assert removed not in tomllib.loads(contents)["required"]
        (tooling / filename).write_text(contents, encoding="utf-8", newline="\n")
    with pytest.raises(AssertionError, match=f"omitted scientific cases:.*{re.escape(removed)}"):
        assert_scientific_inventory(tmp_path)


def test_workflow_reuses_original_acquisition_and_isolates_write_credentials(tmp_path: Path) -> None:
    workflow = yaml.safe_load(WORKFLOW.read_bytes())
    assert set(workflow[True]) == {"workflow_dispatch"}
    assert set(workflow[True]["workflow_dispatch"]["inputs"]) == {"tag", "transfer", "digest"}
    assert workflow["concurrency"]["cancel-in-progress"] is False
    jobs = workflow["jobs"]
    assert set(jobs) == {"runtime", "fetch", "verify"}
    runtime, fetch, verify = (jobs[name] for name in ("runtime", "fetch", "verify"))
    assert "run_attempt" not in runtime["if"]
    for job in (runtime, fetch, verify):
        guard = job["steps"][0]
        assert guard["if"] == "github.run_attempt != '1'"
        assert guard == runtime["steps"][0]
    rejected = run_bash_fixture(runtime["steps"][0]["run"], tmp_path, {"GITHUB_RUN_ATTEMPT": "2"})
    assert rejected.returncode == 1
    assert "reconcile the original run" in rejected.stderr
    assert "github.triggering_actor == 'acgetchell'" in runtime["if"]
    assert runtime["permissions"] == {"contents": "read"}
    assert "benchmark-dispatch.json" in yaml.safe_dump(runtime)
    assert fetch["needs"] == "runtime"
    assert fetch["permissions"] == {"actions": "read", "contents": "write"}
    assert all("checkout@" not in step.get("uses", "") and not step.get("uses", "").startswith("./") for step in fetch["steps"])
    assert verify["needs"] == ["fetch", "runtime"]
    assert verify["permissions"] == {"contents": "read", "checks": "read", "actions": "read"}
    checkout = verify["steps"][1]
    assert checkout["with"] == {"ref": "${{ github.sha }}", "fetch-depth": 0, "persist-credentials": False}
    steps = {step.get("name"): step for step in verify["steps"]}
    candidate = steps["Download exact candidate input"]["with"]
    assert candidate["artifact-ids"] == "${{ needs.fetch.outputs.artifact-id }}"
    assert candidate["digest-mismatch"] == "error"
    assert "release workflow check-benchmark" in steps["Verify original acquisition and full frozen acceptance"]["run"]
    assert any("release workflow receive-benchmark" in step.get("run", "") for step in fetch["steps"])
    for forbidden in ("cargo bench", "performance measure", "publish_release_asset", "--clobber", "continue-on-error"):
        assert forbidden not in WORKFLOW.read_text(encoding="utf-8")


@pytest.mark.parametrize("validated_attempt", ["", "1", "2"])
def test_retry_requires_current_retrieval(tmp_path: Path, validated_attempt: str) -> None:
    workflow = yaml.safe_load(WORKFLOW.read_bytes())
    step = next(step for step in workflow["jobs"]["verify"]["steps"] if step.get("name") == "Require this retrieval attempt")
    provider, env = artifact_api_fixture("candidate-input", workflow="release-benchmarks.yml", event="workflow_dispatch", ref="refs/tags/v0.5.5")
    env["HANDOFF_ATTEMPT"] = validated_attempt
    result = run_bash_fixture(provider + step["run"], tmp_path, env)
    assert result.returncode == (0 if validated_attempt == "2" else 1), result.stderr
    if validated_attempt != "2":
        assert "Producer attempt changed" in result.stderr
