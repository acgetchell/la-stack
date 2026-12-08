"""Exercise complete release archives and the workflow's publication barriers."""

import os
import re
import sys
import tomllib
from typing import TYPE_CHECKING

import pytest
import yaml
from research_repo_tools.criterion_inventory import CriterionInventory, load_discovery, serialize_inventory
from research_repo_tools.evidence import deterministic_json
from research_repo_tools.process import run_command

from tests.tooling.support_checkout import PYTHON_ENV_FILES, REPO_ROOT, copy_repo_files
from tests.tooling.support_evidence import artifact_api_fixture, run_bash_fixture
from tests.tooling.support_workflow import read_workflow

if TYPE_CHECKING:
    import subprocess
    from pathlib import Path

WORKFLOW = REPO_ROOT / ".github/workflows/release-benchmarks.yml"
CATALOG = tomllib.loads((REPO_ROOT / "tooling/performance-policy.toml").read_text(encoding="utf-8"))
REQUIRED = set(CATALOG["release"]["default"] + CATALOG["release"]["exact"])
# Retain optional diagnostic additions without letting a declaration omission
# remove independently required scientific cases from the archive fixture.
SAVED = tomllib.loads((REPO_ROOT / "tooling/criterion-saved.toml").read_text(encoding="utf-8"))
DECLARED = set(load_discovery(REPO_ROOT, "tooling/criterion-inventory.toml").required) | set(SAVED["required"])
IDS = {
    "public-default": sorted(set(CATALOG["release"]["default"])),
    "public-exact": sorted(set(CATALOG["release"]["exact"]) | (DECLARED - REQUIRED)),
}
STORAGE = SAVED["storage-paths"]
BASELINE = "v1.2.3"
RAW_FILES = ("benchmark.json", "estimates.json", "sample.json", "tukey.json")


@pytest.fixture
def dataset(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    monkeypatch.chdir(tmp_path)
    copy_repo_files(tmp_path, *PYTHON_ENV_FILES, "rust-toolchain.toml", "tooling/criterion-saved.toml", "tooling/criterion-inventory.toml")
    (tmp_path / "Cargo.toml").write_text('[package]\nname = "fixture"\nversion = "1.2.3"\n', encoding="utf-8")
    criterion = tmp_path / "target/criterion"
    manifest = tmp_path / "target/release-benchmark-inventory.json"
    manifest.parent.mkdir(parents=True)
    manifest.write_bytes(serialize_inventory(CriterionInventory(tuple((name, tuple(ids)) for name, ids in IDS.items()))))
    estimate = {"point_estimate": 2.0, "confidence_interval": {"confidence_level": 0.95, "lower_bound": 1.0, "upper_bound": 3.0}}
    common_files = {
        "sample.json": deterministic_json({"iters": [1.0] * 100, "times": [2.0] * 100}),
        "estimates.json": deterministic_json({"mean": estimate, "median": estimate}),
        "tukey.json": deterministic_json([1.0, 2.0, 3.0, 4.0]),
    }
    for ids in IDS.values():
        for benchmark in ids:
            files = {**common_files, "benchmark.json": deterministic_json({"full_id": benchmark})}
            for sample in ("new", BASELINE):
                directory = criterion / STORAGE.get(benchmark, benchmark) / sample
                directory.mkdir(parents=True)
                for name, payload in files.items():
                    (directory / name).write_bytes(payload)
    return criterion


def verify_saved(root: Path) -> subprocess.CompletedProcess[str]:
    """Exercise the installed verifier through the local saved-baseline recipe."""
    return run_command(
        "just",
        ["--no-deps", "--justfile", str(REPO_ROOT / "justfile"), "--working-directory", str(root), "bench-release-check", BASELINE, "target/criterion"],
        env={**os.environ, "UV_NO_SYNC": "1", "UV_PROJECT_ENVIRONMENT": sys.prefix},
        check=False,
    )


def test_complete_saved_baseline_verifies_and_detects_a_changed_sample(dataset: Path) -> None:
    result = verify_saved(dataset.parent.parent)
    assert result.returncode == 0, result.stdout + result.stderr
    assert f"Verified {sum(map(len, IDS.values()))} complete saved Criterion benchmarks" in result.stdout
    sample = dataset / STORAGE["column_basis/8x14/near_dependent"] / BASELINE / "sample.json"
    sample.write_bytes(deterministic_json({"iters": [1.0] * 100, "times": [3.0] * 100}))
    result = verify_saved(dataset.parent.parent)
    assert result.returncode != 0
    assert "saved baseline differs from fresh measurement" in result.stderr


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
    for benchmark in ("d2/la_stack_dot", "exact_d2/det_exact"):
        assert saved["storage-paths"][benchmark] == benchmark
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
    workflow = read_workflow(WORKFLOW)
    assert set(workflow["on"]) == {"workflow_dispatch"}
    assert set(workflow["on"]["workflow_dispatch"]["inputs"]) == {"tag", "transfer", "digest"}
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
    workflow = read_workflow(WORKFLOW)
    step = next(step for step in workflow["jobs"]["verify"]["steps"] if step.get("name") == "Require this retrieval attempt")
    provider, env = artifact_api_fixture("candidate-input", workflow="release-benchmarks.yml", event="workflow_dispatch", ref="refs/tags/v0.5.5")
    env["HANDOFF_ATTEMPT"] = validated_attempt
    result = run_bash_fixture(provider + step["run"], tmp_path, env)
    assert result.returncode == (0 if validated_attempt == "2" else 1), result.stderr
    if validated_attempt != "2":
        assert "Producer attempt changed" in result.stderr
