"""Regression tests for the Just recipe surface."""

import json
import re
import shlex
import tomllib
from pathlib import Path
from typing import TYPE_CHECKING

from research_repo_tools.cargo_examples import discover_examples
from research_repo_tools.cli import main
from research_repo_tools.just_inspect import dry_run, inspect_justfile
from research_repo_tools.process import run_command
from research_repo_tools.selection import select_files
from research_repo_tools.workflow_uses import workflow_paths

from tests.tooling.support_checkout import REPO_ROOT
from tests.tooling.support_evidence import run_bash_fixture
from tests.tooling.support_workflow import read_workflow

if TYPE_CHECKING:
    import subprocess

    import pytest


def run_just(
    *args: str,
    check: bool = True,
) -> subprocess.CompletedProcess[str]:
    """Run the repository's installed Just executable without a shell."""
    return run_command("just", args, cwd=REPO_ROOT, check=check)


def test_exact_benchmark_package_excludes_peer_libraries() -> None:
    # No dependency resolution: this also runs before Cargo caches exist in CI.
    metadata = json.loads(
        run_command(
            "cargo",
            ["metadata", "--locked", "--offline", "--no-deps", "--format-version", "1"],
            cwd=REPO_ROOT,
        ).stdout
    )
    packages = {package["name"]: package for package in metadata["packages"]}
    library = packages["la-stack"]
    comparison = packages["la-stack-comparison"]
    dependencies = {dependency["name"] for dependency in library["dependencies"]}

    assert metadata["workspace_default_members"] == [library["id"]]
    assert {"criterion", "num-rational"} <= dependencies
    assert not {"nalgebra", "faer", "la-stack-comparison"} & dependencies
    assert "exact" in {target["name"] for target in library["targets"]}
    assert "vs_linalg" not in {target["name"] for target in library["targets"]}
    assert {"nalgebra", "faer"} <= {dependency["name"] for dependency in comparison["dependencies"]}
    assert "vs_linalg" in {target["name"] for target in comparison["targets"]}


def test_cargo_lock_check_rejects_stale_package_version(tmp_path: Path) -> None:
    """Resolving a new package version must fail without changing the lockfile."""
    manifest = tmp_path / "Cargo.toml"
    manifest.write_text('[package]\nname = "fixture"\nversion = "0.1.0"\nedition = "2024"\n', encoding="utf-8", newline="\n")
    (tmp_path / "src").mkdir()
    (tmp_path / "src/lib.rs").touch()
    run_command("cargo", ["generate-lockfile", "--offline"], cwd=tmp_path)
    args = ["--justfile", str(REPO_ROOT / "justfile"), "--working-directory", str(tmp_path), "--set", "_run", "", "cargo-lock-check"]
    lock = tmp_path / "Cargo.lock"
    original = lock.read_bytes()
    assert run_just(*args).returncode == 0
    manifest.write_text(manifest.read_text(encoding="utf-8").replace("0.1.0", "0.2.0"), encoding="utf-8", newline="\n")
    rejected = run_just(*args, check=False)
    assert rejected.returncode != 0
    assert "--locked" in rejected.stderr
    assert "lock file" in rejected.stderr.lower()
    assert lock.read_bytes() == original


def test_saved_release_baseline_selects_only_public_workloads(tmp_path: Path) -> None:
    baseline = dry_run(REPO_ROOT, "bench-save-baseline", ["v0.4.5", "all"])
    # Intercept the complete toolchain runner. The rendered script must never
    # fall through to a real acquisition, even when the recipe changes.
    script = 'uv() { printf "%s\\0" "$@"; }\ncargo() { exit 91; }\njust() { exit 92; }\n' + baseline.stderr
    result = run_bash_fixture(script, tmp_path)
    assert result.returncode == 0, result.stderr
    assert result.stdout.split("\0") == [
        *shlex.split(run_just("--evaluate", "_run").stdout)[1:],
        "just",
        "--justfile",
        "tooling/performance.just",
        "--working-directory",
        ".",
        "la-stack",
        "measure",
        "v0.4.5",
        "",
    ]
    native = dry_run(REPO_ROOT, "la-stack", ["measure", "v0.4.5"], justfile=Path("tooling/performance.just")).stderr
    assert native.count("cargo bench --locked") == 13
    assert native.count("args+=(--save-baseline") == 13
    for target in ("column_basis", "interval_solve", "polynomial", "rational_dot"):
        assert f"--bench '{target}'" in native
    assert "^d[0-9]+/la_stack_" in native
    assert "(nalgebra|faer)_lu_solve$" not in native


def test_isolated_tools_use_the_project_python_version() -> None:
    """The release bootstrap and citation validator run outside the locked project."""
    version = (REPO_ROOT / ".python-version").read_text(encoding="utf-8").strip()
    attributes = inspect_justfile(REPO_ROOT).recipes["release-run"]["attributes"]
    assert {"env": ["UV_PYTHON", ["variable", "_python"]]} in attributes
    assert run_just("--evaluate", "_python").stdout.strip() == version
    citation = shlex.split(dry_run(REPO_ROOT, "citation-check").stderr)
    assert citation[citation.index("--python") + 1] == version


def test_ci_enforces_full_python_fixture_lint_policy() -> None:
    """Canonical CI should lint fixtures without narrowing the Ruff configuration."""
    recipes = inspect_justfile(REPO_ROOT).recipes
    ci_dependencies = {dependency["recipe"] for dependency in recipes["_ci-policy"]["dependencies"]}
    python_body = json.dumps(recipes["python-check"]["body"])

    assert "python-check" in ci_dependencies
    assert "research-repo-tools python check" in python_body
    assert "--select" not in python_body
    inventory = set(select_files(REPO_ROOT, include=("*.py", "*.pyi")))
    assert {"tests/tooling/test_semgrep_integration.py", "tests/tooling/test_release_evidence.py", "tests/semgrep/scripts/python_portability.py"} <= inventory
    assert not any(".venv" in Path(name).parts for name in inventory)


def test_example_policy_covers_cargo_targets_and_required_features() -> None:
    """Future Cargo examples join automatically; exact targets need explicit policy."""
    policy = tomllib.loads((REPO_ROOT / "tooling/examples.toml").read_text(encoding="utf-8"))
    assert policy["package"] == "la-stack"
    assert "include" not in policy
    assert "exclude" not in policy
    discovered = discover_examples(REPO_ROOT, package="la-stack")
    assert {example.name for example in discovered} >= {"vector_angles", "exact_solve_3x3", "rational_input_5x5"}
    overrides = policy["examples"]
    for example in discovered:
        assert set(example.required_features) <= set(overrides.get(example.name, {}).get("features", []))
    assert set(overrides) <= {example.name for example in discovered}
    assert "validation cargo-examples tooling/examples.toml" in dry_run(REPO_ROOT, "examples").stderr


def test_bare_just_lists_the_complete_documented_surface_after_source_sorting() -> None:
    """Discover new recipes from Just metadata without another maintained help list."""
    recipes = inspect_justfile(REPO_ROOT).recipes
    listed = run_just().stdout
    assert listed == run_just("--list").stdout
    assert recipes["_default"]["private"]
    assert "default" in recipes["_default"]["attributes"]
    assert "help-workflows" not in recipes
    public = {name: recipe for name, recipe in recipes.items() if not recipe["private"]}
    assert set(re.findall(r"^    ([a-z][a-z0-9-]*)", listed, re.MULTILINE)) == set(public)
    for name, recipe in public.items():
        assert recipe["doc"], name
        line = next(line for line in listed.splitlines() if re.match(rf"^    {re.escape(name)}(?:\s|$)", line))
        for parameter in recipe["parameters"]:
            assert parameter["name"] in line
    source = (REPO_ROOT / "justfile").read_text(encoding="utf-8")
    definitions = re.findall(r"^(?![^\n]*:=)([a-z_][a-z0-9_-]*)(?: [^:\n]*)?:", source, re.MULTILINE)
    assert definitions == sorted(definitions)


def test_dependabot_shared_caller_covers_dependencies_with_explicit_manual_review() -> None:
    """Every dependency file has an explicit automatic or manual review policy."""
    workflow = read_workflow(REPO_ROOT / ".github/workflows/dependabot-auto-merge.yml")
    events = workflow["on"]
    assert set(events) == {"pull_request_target"}
    assert events["pull_request_target"]["branches"] == ["main"]
    assert workflow["permissions"] == {}
    assert len(workflow["jobs"]) == 1
    job = workflow["jobs"]["approve-and-enable-auto-merge"]
    path, revision = job["uses"].split("@")
    assert path == "acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml"
    assert re.fullmatch(r"[0-9a-f]{40}", revision)
    assert "steps" not in job
    assert "secrets" not in job
    assert job["permissions"] == {"contents": "write", "pull-requests": "write"}
    assert job["with"]["repository"] == "acgetchell/la-stack"
    policy = json.loads(job["with"]["policy"])
    assert set(policy) == {"cargo", "uv", "github_actions"}
    assert set(policy["cargo"]["files"]) == {"Cargo.toml", "Cargo.lock", "benches/comparison/Cargo.toml"}
    assert set(policy["uv"]["files"]) == {"pyproject.toml", "uv.lock"}
    actions = {path.relative_to(REPO_ROOT).as_posix() for path in workflow_paths(REPO_ROOT, [".github/workflows", ".github/actions"])}
    # Publication and signed evidence production retain maintainer review.
    manual_review = {
        ".github/workflows/publish-crates.yml",
        ".github/workflows/ci.yml",
        ".github/workflows/prepare-release.yml",
        ".github/workflows/verify-release.yml",
    }
    assert manual_review <= actions
    assert set(policy["github_actions"]["files"]) == actions - manual_review


def test_zizmor_workflow_separates_findings_from_sarif_export() -> None:
    """SARIF's successful exit cannot mask findings in the blocking audit."""
    recipes = inspect_justfile(REPO_ROOT).recipes
    assert "research-repo-tools zizmor check" in json.dumps(recipes["zizmor"]["body"])
    workflow = read_workflow(REPO_ROOT / ".github/workflows/zizmor.yml")
    steps = workflow["jobs"]["analyze"]["steps"]
    audit = next(step for step in steps if step.get("id") == "audit")
    sarif = next(step for step in steps if step.get("id") == "sarif")
    assert audit["run"] == "just zizmor --require-online"
    assert "continue-on-error" not in audit
    assert "just zizmor --require-online --format sarif" in sarif["run"]
    assert "!cancelled()" in sarif["if"]
    upload = next(step for step in steps if step.get("uses", "").startswith("github/codeql-action/upload-sarif@"))
    assert "steps.sarif.outcome == 'success'" in upload["if"]
    assert "github.actor != 'dependabot[bot]'" in upload["if"]


def test_composite_allowlist_reads_quoted_uses_from_repository_policy(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Exercise the deployed recipe arguments against a quoted composite dependency."""
    args = shlex.split(dry_run(REPO_ROOT, "workflow-allowlist-check").stderr)
    args = args[args.index("actions") :]
    assert args[-2:] == [".github/workflows", ".github/actions"]
    workflow = tmp_path / ".github/workflows/ci.yml"
    workflow.parent.mkdir(parents=True)
    workflow.write_text("jobs: {ci: {runs-on: ubuntu-latest, steps: [{run: echo ok}]}}\n", encoding="utf-8", newline="\n")
    action = tmp_path / ".github/actions/example/action.yml"
    action.parent.mkdir(parents=True)
    policy_path = Path(".github/actions-allowlist.json")
    policy = json.loads((REPO_ROOT / policy_path).read_bytes())
    approved = "astral-sh/setup-uv"
    pin = "a" * 40
    action.write_text(f'runs:\n  using: composite\n  steps:\n    - uses: "{approved}@{pin}"\n', encoding="utf-8", newline="\n")
    (tmp_path / policy_path).write_text(json.dumps(policy), encoding="utf-8", newline="\n")
    assert main(["--root", str(tmp_path), *args]) == 0
    policy["patterns_allowed"].remove(f"{approved}@*")
    (tmp_path / policy_path).write_text(json.dumps(policy), encoding="utf-8", newline="\n")
    assert main(["--root", str(tmp_path), *args]) == 1
    assert f"unapproved reference '{approved}@{pin}'" in capsys.readouterr().err


def test_semgrep_sarif_upload_honors_only_in_source_suppressions() -> None:
    """GitHub receives actionable findings with their original metadata across every run."""
    workflow = read_workflow(REPO_ROOT / ".github/workflows/semgrep-sarif.yml")
    steps = workflow["jobs"]["semgrep-sarif"]["steps"]
    scan = next(step for step in steps if step.get("id") == "semgrep")
    assert scan["run"] == "just semgrep"
    assert "continue-on-error" not in scan
    prepare = next(step for step in steps if step.get("id") == "report")
    assert "steps.semgrep.outcome == 'failure'" in prepare["if"]
    assert prepare["run"].splitlines()[0] == "uv run --locked --group dev research-repo-tools semgrep check-reports"
    command = next(line.strip() for line in prepare["run"].splitlines() if line.strip().startswith("jq "))
    arguments = shlex.split(command)
    actionable = {"ruleId": "actionable", "partialFingerprints": {"primaryLocationLineHash": "original"}}
    reviewed = {"ruleId": "reviewed", "suppressions": [{"kind": "inSource"}]}
    external = {"ruleId": "external", "suppressions": [{"kind": "external"}]}
    other_run = {"ruleId": "other-run", "locations": [{"physicalLocation": {"artifactLocation": {"uri": "other.yml"}}}]}
    report = {
        "version": "2.1.0",
        "runs": [
            {"tool": {"driver": {"name": "Semgrep OSS"}}, "results": [reviewed, actionable, external]},
            {"tool": {"driver": {"name": "Semgrep OSS"}}, "results": [other_run, reviewed]},
        ],
    }
    filtered = json.loads(run_command("jq", arguments[1:2], input=json.dumps(report)).stdout)
    assert filtered["version"] == report["version"]
    assert filtered["runs"][0]["results"] == [actionable, external]
    assert filtered["runs"][1]["results"] == [other_run]
    assert filtered["runs"][0]["tool"] == report["runs"][0]["tool"]
    upload = next(step for step in steps if step.get("uses", "").startswith("github/codeql-action/upload-sarif@"))
    assert arguments[2:] == ["target/security/semgrep/semgrep.sarif", ">", upload["with"]["sarif_file"]]
    assert "!cancelled()" in upload["if"]
    assert "steps.report.outcome == 'success'" in upload["if"]
    assert "github.event.pull_request.head.repo.full_name == github.repository" in upload["if"]
