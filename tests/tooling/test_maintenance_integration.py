"""Published maintenance CLI integration with la-stack's actual consumer policy."""

import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import sysconfig
import tomllib
from collections import Counter
from pathlib import Path

import pytest
from packaging.requirements import Requirement
from packaging.version import Version
from research_repo_tools import action_updates, semgrep_tool
from research_repo_tools.cli import main
from research_repo_tools.just_inspect import dry_run, inspect_justfile
from research_repo_tools.process import run_command
from research_repo_tools.release_metadata import read_package_info
from research_repo_tools.selection import select_files

from tests.tooling.support_checkout import REPO_ROOT, copy_repo_files


@pytest.fixture
def actions_consumer(tmp_path: Path) -> Path:
    """Keep the real coupled pins and separate allowlist in a disposable tree."""
    shutil.copytree(REPO_ROOT / ".github", tmp_path / ".github")
    return tmp_path


def actions_arguments(recipe: str, *extra: str) -> list[str]:
    """Exercise the installed Just parser before invoking the shared CLI."""
    command = shlex.split(dry_run(REPO_ROOT, recipe, extra).stderr)
    if recipe == "update-actions":
        assert "positional-arguments" in inspect_justfile(REPO_ROOT).recipes[recipe]["attributes"]
        assert command.pop() == "$@"
        command.extend(extra)
    return command[command.index("actions") :]


@pytest.mark.parametrize("changed", [None, "setup-uv", "codeql-init", "codeql-analyze", "codeql-upload"])
def test_offline_actions_check_rejects_partial_coupled_bumps_without_writes(
    actions_consumer: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], changed: str | None
) -> None:
    details = None
    if changed is not None:
        filename, identity = {
            "setup-uv": ("actions/setup-tools/action.yml", "astral-sh/setup-uv"),
            "codeql-init": ("workflows/codeql.yml", "github/codeql-action/init"),
            "codeql-analyze": ("workflows/codeql.yml", "github/codeql-action/analyze"),
            "codeql-upload": ("workflows/rust-clippy.yml", "github/codeql-action/upload-sarif"),
        }[changed]
        details = filename, identity
        path = actions_consumer / ".github" / filename
        source = path.read_text(encoding="utf-8")
        # Keep the tag intact. A one-off subaction must still match the reviewed commit.
        source, count = re.subn(rf"({re.escape(identity)}@)[0-9a-f]{{40}}", rf"\g<1>{'a' * 40}", source, count=1)
        assert count == 1
        path.write_text(source, encoding="utf-8", newline="\n")
    arguments = actions_arguments("actions-check")
    command = shlex.split(dry_run(REPO_ROOT, "actions-check").stderr)
    assert all(option in command for option in ("--no-sync", "--no-python-downloads", "--offline"))
    before = snapshot(actions_consumer)
    monkeypatch.setattr(subprocess, "run", lambda *_args, **_kwargs: pytest.fail("offline pin checks must not launch gh or another process"))
    assert main(["--root", str(actions_consumer), *arguments]) == (0 if changed is None else 1)
    assert snapshot(actions_consumer) == before
    if details is not None:
        filename, identity = details
        diagnostic = capsys.readouterr().err
        assert identity in diagnostic
        assert str(actions_consumer / ".github" / filename) in diagnostic


@pytest.mark.parametrize("mode", ["--dry-run", "--check", "apply"])
def test_actions_updater_uses_the_checked_scope_and_keeps_allowlist_separate(actions_consumer: Path, monkeypatch: pytest.MonkeyPatch, mode: str) -> None:
    check = actions_arguments("actions-check")
    update = actions_arguments("update-actions", *([] if mode == "apply" else [mode]))
    assert check[2:] == update[2 : len(check)]
    policy = tomllib.loads((actions_consumer / ".github/action-updates.toml").read_text(encoding="utf-8"))
    reviewed = policy["consistency"]["releases"][0]
    workflow = actions_consumer / ".github/workflows/codeql.yml"
    workflow.write_text(workflow.read_text(encoding="utf-8").replace(reviewed["commit"], "b" * 40), encoding="utf-8", newline="\n")
    codeql = {tag for name, tag in policy["actions"].items() if name.startswith("github/codeql-action/")}
    assert len(codeql) == 1
    assert "latest" not in codeql
    observed: set[str] = set()

    def resolve(action: str, target: str, root: Path) -> tuple[str, str]:
        assert root == actions_consumer
        observed.add(action)
        if target == "latest":
            return "a" * 40, "v99.0.0"
        assert action in reviewed["actions"]
        assert target == reviewed["tag"]
        commit = reviewed["commit"]
        assert isinstance(commit, str)
        return commit, target

    monkeypatch.setattr(action_updates, "resolve", resolve)
    before = snapshot(actions_consumer)
    assert main(["--root", str(actions_consumer), *update]) == (1 if mode == "--check" else 0)
    assert observed == set(policy["actions"])
    after = snapshot(actions_consumer)
    if mode != "apply":
        assert after == before
    else:
        assert after[".github/actions-allowlist.json"] == before[".github/actions-allowlist.json"]
        assert after[".github/actions/setup-tools/action.yml"] != before[".github/actions/setup-tools/action.yml"]
        assert after[".github/workflows/codeql.yml"] != before[".github/workflows/codeql.yml"]
        assert main(["--root", str(actions_consumer), *check]) == 0


@pytest.fixture
def consumer(tmp_path: Path) -> Path:
    """Copy release inputs and real documentation, without live repository state."""
    inputs = (
        "*.md",
        "Cargo.toml",
        "Cargo.lock",
        "benches/comparison/Cargo.toml",
        "pyproject.toml",
        "uv.lock",
        "CITATION.cff",
        ".python-version",
        "rust-toolchain.toml",
    )
    copy_repo_files(tmp_path, *select_files(REPO_ROOT, include=inputs))
    return tmp_path


def snapshot(root: Path) -> dict[str, bytes]:
    """Capture exact source bytes for previews, failures, and retained evidence."""
    return {path.relative_to(root).as_posix(): path.read_bytes() for path in root.rglob("*") if path.is_file()}


def release_args(root: Path, *args: str) -> list[str]:
    """Prepare the next patch only in a disposable consumer."""
    current = read_package_info(root, kind="cargo").version
    major, minor, patch = current.split(".")
    return ["--root", str(root), "release", "update", f"v{major}.{minor}.{int(patch) + 1}", "--previous-release", f"v{current}", "--date", "2026-10-01", *args]


def test_release_preview_and_update_preserve_scientific_evidence_and_dependency_versions(consumer: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Exercise every real release selector while retaining measured and historical data."""
    before = snapshot(consumer)
    assert main(["--root", str(consumer), "release", "check"]) == 0
    assert main(release_args(consumer, "--dry-run")) == 0
    assert snapshot(consumer) == before
    assert main(release_args(consumer)) == 0
    after = snapshot(consumer)
    for name, contents in before.items():
        if name.startswith(("docs/archive/", "docs/archives/", "docs/performance/", "docs/performance-runs/")) or name in {
            "docs/performance.md",
            "CHANGELOG.md",
        }:
            assert after[name] == contents, name
    original_cargo = tomllib.loads(before["Cargo.lock"].decode())
    updated_cargo = tomllib.loads(after["Cargo.lock"].decode())
    assert [entry for entry in updated_cargo["package"] if "source" in entry] == [entry for entry in original_cargo["package"] if "source" in entry]
    original_uv = tomllib.loads(before["uv.lock"].decode())
    updated_uv = tomllib.loads(after["uv.lock"].decode())
    assert [entry for entry in updated_uv["package"] if "registry" in entry["source"]] == [
        entry for entry in original_uv["package"] if "registry" in entry["source"]
    ]
    artifact = r"https://[^\s)]+/docs/assets/bench/[^\s)]+"
    assert re.findall(artifact, after["README.md"].decode()) == re.findall(artifact, before["README.md"].decode())
    assert after["docs/BENCHMARKING.md"] == before["docs/BENCHMARKING.md"]
    assert after["benches/comparison/Cargo.toml"] == before["benches/comparison/Cargo.toml"]
    # Metadata preparation deliberately leaves old notes intact. The release gate
    # remains red until dated notes for the target are generated.
    assert main(["--root", str(consumer), "release", "check"]) == 1
    assert "latest generated changelog release" in capsys.readouterr().err
    target = tomllib.loads(after["Cargo.toml"].decode())["package"]["version"]
    changelog = consumer / "CHANGELOG.md"
    changelog.write_text(f"# Changelog\n\n## [{target}] - 2026-10-01\n\n- Fixture release notes.\n", encoding="utf-8")
    assert main(["--root", str(consumer), "release", "check", "--final-release"]) == 0


@pytest.mark.parametrize("file", ["CITATION.cff", "README.md", "REFERENCES.md"])
def test_concept_doi_policy_rejects_drift_before_publication(consumer: Path, file: str) -> None:
    path = consumer / file
    path.write_text(path.read_text(encoding="utf-8").replace("10.5281/zenodo.18158926", "10.5281/zenodo.99999999"), encoding="utf-8")
    before = snapshot(consumer)
    assert main(["--root", str(consumer), "release", "check"]) == 1
    assert main(release_args(consumer)) == 1
    assert snapshot(consumer) == before


def test_readme_release_selector_requires_the_reviewed_link_inventory(consumer: Path) -> None:
    path = consumer / "README.md"
    text = path.read_text(encoding="utf-8")
    path.write_text(text.replace("/blob/main/LICENSE", "/blob/removed/LICENSE", 1), encoding="utf-8")
    before = snapshot(consumer)
    assert main(release_args(consumer, "--dry-run")) == 1
    assert snapshot(consumer) == before


def test_release_updates_preserve_new_complete_evidence_links_and_reports(consumer: Path) -> None:
    """New publication links retain their measured tag through later metadata updates."""
    readme = consumer / "README.md"
    links = [f"https://github.com/acgetchell/la-stack/blob/v0.5.0/docs/performance-runs/runs/frozen/{name}.json" for name in ("run", "evidence")]
    with readme.open("a", encoding="utf-8", newline="\n") as stream:
        stream.write("\n" + "\n".join(f"[Retained {index}]({link})" for index, link in enumerate(links)) + "\n")
    report = consumer / "docs/performance-runs/frozen.md"
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_bytes(b"# la-stack v0.5.0 measured report\n")
    assert main(release_args(consumer)) == 0
    assert all(link in readme.read_text(encoding="utf-8") for link in links)
    assert report.read_bytes() == b"# la-stack v0.5.0 measured report\n"


def test_update_recipe_runs_the_installed_cli_with_preview_arguments(consumer: Path) -> None:
    """Execute the imported adapter with managed tools, skipping sync and gh lookup."""
    wrapper = consumer / "recipes.just"
    shutil.copyfile(REPO_ROOT / "justfile", consumer / "justfile")
    wrapper.write_text(
        "set allow-duplicate-recipes\nimport 'justfile'\npython-sync:\n\n_ensure-gh:\n",
        encoding="utf-8",
    )
    before = snapshot(consumer)
    args = release_args(consumer, "--dry-run")[4:]
    result = run_command(
        "just",
        ["--justfile", str(wrapper), "--working-directory", str(consumer), "update-version", *args],
        cwd=consumer,
        env=os.environ | {"UV_NO_SYNC": "1", "UV_PROJECT_ENVIRONMENT": sys.prefix},
    )
    assert "Cargo.toml" in result.stdout
    assert snapshot(consumer) == before


def test_markdown_recipe_preserves_active_and_historical_selection(consumer: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """The real shared selector includes new guides and preserves measured history."""
    run_command("git", ["init", "--quiet"], cwd=consumer)
    added = consumer / "docs/new guide.md"
    added.write_text("# New guide\n", encoding="utf-8")
    selection = shlex.split(run_command("just", ["--evaluate", "_markdown_inputs"], cwd=REPO_ROOT).stdout)
    assert main(["--root", str(consumer), "files", "list", *selection]) == 0
    selected = set(capsys.readouterr().out.splitlines())
    assert {"README.md", "docs/new guide.md", "docs/RELEASING.md", "tooling/README.md"} <= selected
    assert not any(name.startswith(("docs/archive/", "docs/archives/changelog/", "docs/performance-runs/")) for name in selected)
    assert not {"CHANGELOG.md", "docs/performance.md"} & selected
    checked = dry_run(REPO_ROOT, "markdown-check").stderr
    fixed = dry_run(REPO_ROOT, "markdown-fix").stderr
    assert "research-repo-tools files run" in checked
    assert "research-repo-tools files run" in fixed
    assert "--exclude README.md -- research-repo-tools docs check-lines" in checked
    assert "-- rumdl check" in checked


def test_semgrep_fixture_recipe_uses_the_published_cli() -> None:
    """The shared checker validates the supplied namespace, including hidden workflows."""
    config = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))["tool"]["research-repo-tools"]["semgrep"]
    assert config["config"] == "semgrep.yaml"
    assert config["fixtures"] == "tests/semgrep"
    assert config["namespace"] == "la-stack."
    result = dry_run(REPO_ROOT, "semgrep-test")
    assert "uv run --locked --group dev research-repo-tools semgrep check-fixtures" in result.stderr


def test_semgrep_runs_in_the_root_python_315_environment_with_compatible_dependencies() -> None:
    """The unified scanner starts with its native engine and patched dependencies."""
    root = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert root["project"]["requires-python"] == ">=3.15"
    assert root["tool"]["uv"]["no-build-package"] == ["semgrep"]
    assert not (REPO_ROOT / "tooling/semgrep/pyproject.toml").exists()
    overrides = {requirement.name: requirement.specifier for requirement in map(Requirement, root["tool"]["uv"]["override-dependencies"])}
    lock = tomllib.loads((REPO_ROOT / "uv.lock").read_text(encoding="utf-8"))
    versions = {package["name"]: Version(package["version"]) for package in lock["package"]}
    assert versions["pywin32"] == Version("312")
    for name, vulnerable, patched in (("mcp", "1.29.0", "1.30.0"), ("pyjwt", "2.15.0", "2.15.1")):
        assert Version(vulnerable) not in overrides[name]
        assert Version(patched) in overrides[name]
        assert versions[name] in overrides[name]
        assert versions[name] >= Version(patched)
    assert versions["mcp"] < Version("2")
    assert versions["opentelemetry-api"] >= Version("1.45.2")
    assert versions["opentelemetry-api"] == versions["opentelemetry-sdk"] == versions["opentelemetry-exporter-otlp-proto-http"]
    assert (
        versions["opentelemetry-semantic-conventions"]
        == versions["opentelemetry-instrumentation-requests"]
        == versions["opentelemetry-instrumentation-threading"]
    )
    scanners = [package for package in lock["package"] if package["name"] == "semgrep"]
    assert any("none-win_amd64" in wheel["url"] for scanner in scanners for wheel in scanner["wheels"])
    assert all(Version(scanner["version"]) >= Version("1.188.0") for scanner in scanners)
    assert any("macosx" in wheel["url"] and "_arm64.whl" in wheel["url"] for scanner in scanners for wheel in scanner["wheels"])
    windows = next(package for package in lock["package"] if package["name"] == "pywin32")
    assert any("cp315-cp315-win_amd64" in wheel["url"] for wheel in windows["wheels"])
    assert sys.version_info[:2] == (3, 15)
    scripts = Path(sysconfig.get_path("scripts"))
    production_scanner = shutil.which("semgrep", path=str(scripts))
    assert production_scanner is not None
    verified = semgrep_tool.verify(REPO_ROOT)
    assert verified.path.samefile(production_scanner)
    result = run_command("uv", ["run", "--locked", "--group", "dev", "semgrep", "--disable-version-check", "--version"], cwd=REPO_ROOT)
    assert result.stdout.strip() == verified.version
    assert verified.version in {scanner["version"] for scanner in scanners}


def test_python_update_uses_the_unified_environment() -> None:
    """The shared updater refreshes the root lock containing all development tools."""
    root = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert not root["tool"]["research-repo-tools"].get("deps", {}).get("python-projects", [])
    result = dry_run(REPO_ROOT, "update-python-dependencies")
    assert "uv run --isolated --locked --only-group tooling research-repo-tools deps update-python --all-projects --adopt-supplier tooling" in result.stderr
    assert "uv lock --upgrade" not in result.stderr


def test_semgrep_enforces_python_test_policies_at_the_relocated_path(tmp_path: Path) -> None:
    """Real production path filters still detect violations and allow compliant cases."""
    copy_repo_files(tmp_path, ".semgrepignore", "semgrep.yaml")
    target = tmp_path / "tests/tooling/test_policy.py"
    target.parent.mkdir(parents=True)
    shutil.copyfile(REPO_ROOT / "tests/semgrep/scripts/tests/python_exceptions.py", target)
    command = [
        "uv",
        "run",
        "--locked",
        "--project",
        str(REPO_ROOT),
        "semgrep",
        "--metrics",
        "off",
        "--disable-version-check",
        "--error",
        "--strict",
        "--config",
        "semgrep.yaml",
        "--json",
        ".",
    ]
    if sys.platform == "linux":
        # Cap both stack limits in the scanner child, including direct pytest runs.
        command = [
            "bash",
            "-euc",
            'if [[ "$(ulimit -Hs)" == unlimited ]]; then ulimit -s 1048576; fi; exec "$@"',
            "semgrep",
            *command,
        ]
    result = run_command(command[0], command[1:], cwd=tmp_path, check=False)
    assert result.returncode == 1, result.stderr
    report = json.loads(result.stdout)
    assert report["errors"] == []
    findings = report["results"]
    assert {Path(finding["path"]).as_posix() for finding in findings} == {"tests/tooling/test_policy.py"}
    expected = {
        "la-stack.python.explicit-path-text-encoding-in-tests": 2,
        "la-stack.python.no-adhoc-completedprocess-mock": 4,
        "la-stack.python.no-broad-exception": 2,
    }
    assert Counter(finding["check_id"] for finding in findings) == expected


@pytest.mark.parametrize("output_args", [pytest.param((), id="local"), pytest.param(("--sarif",), id="sarif")])
def test_semgrep_production_targets_include_tests_and_exclude_rule_fixtures(tmp_path: Path, output_args: tuple[str, ...]) -> None:
    """Exercise both scan formats without Git ignores masking Semgrep exclusions."""
    shutil.copyfile(REPO_ROOT / ".semgrepignore", tmp_path / ".semgrepignore")
    included = {
        "tests/proptest_exact.rs",
        "benches/comparison/tests/vs_linalg_inputs.rs",
        "tests/tooling/test_release_baseline.py",
        ".github/workflows/semgrep-sarif.yml",
        "test/control.rs",
        "testsuite/control.py",
        "src/control.go",
        "assets/control.js",
    }
    excluded = {
        f"{directory}/ignored.py"
        for directory in (
            ".svn",
            ".hg",
            "_darcs",
            "CVS",
            "build",
            "vendor",
            "dist",
            ".env",
            ".tox",
            "node_modules",
            ".npm",
            ".yarn",
            ".venv",
            "_opam",
            "_build",
            "_cargo",
            "tests/semgrep",
            "nested/dist",
            "nested/.env",
            "nested/_build",
        )
    } | {"assets/bundle.min.js", "src/example_test.go", "nested/example_test.go"}
    for name in included | excluded:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        comment = "#" if path.suffix in {".py", ".yml"} else "//"
        path.write_text(f"{comment} Target selection fixture.\n", encoding="utf-8")
    result = run_command(
        "uv",
        [
            "run",
            "--locked",
            "--project",
            str(REPO_ROOT),
            "semgrep",
            "scan",
            "--metrics",
            "off",
            "--disable-version-check",
            "--error",
            "--strict",
            "--timeout",
            "30",
            "--config",
            str(REPO_ROOT / "semgrep.yaml"),
            *output_args,
            "--x-ls-long",
            ".",
        ],
        cwd=tmp_path,
    )
    selected = {Path(line.removeprefix("selected ")).as_posix() for line in result.stdout.splitlines() if line.startswith("selected ")}
    assert included <= selected
    assert not (excluded & selected)
