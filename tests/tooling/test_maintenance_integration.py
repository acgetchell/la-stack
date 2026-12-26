"""Published maintenance CLI integration with la-stack's actual consumer policy."""

import json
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

from tests.tooling.support_checkout import PYTHON_ENV_FILES, REPO_ROOT, copy_repo_files, fixture_git, installed_python_env
from tests.tooling.support_workflow import read_workflow


@pytest.mark.parametrize("recipe", ["coverage", "coverage-ci"])
def test_coverage_filters_trimmed_paths(recipe: str) -> None:
    """Exercise integration tests while reporting coverage of the library sources."""
    args = shlex.split(dry_run(REPO_ROOT, recipe).stderr)
    assert "--tests" in args
    assert "--remap-path-prefix" in args
    excluded = args[args.index("--ignore-filename-regex") + 1]
    assert re.search(excluded, "/cargo/registry/25cdd57fae9f0462/proptest-1.12.0/src/sugar.rs")
    assert not re.search(excluded, "src/rational/vector.rs")


def test_codecov_checks_both_reports_before_upload(tmp_path: Path) -> None:
    """Keep the real report checks while substituting only the expensive Cargo acquisition."""
    steps = read_workflow(REPO_ROOT / ".github/workflows/codecov.yml")["jobs"]["coverage"]["steps"]
    assert next(step["run"] for step in steps if step["name"] == "Run coverage") == "just coverage-ci"
    copy_repo_files(tmp_path, *PYTHON_ENV_FILES, "justfile")

    def check_reports() -> subprocess.CompletedProcess[str]:
        return run_command("just", ["--no-deps", "--set", "_run", "echo", "coverage-ci"], cwd=tmp_path, env=installed_python_env(), check=False)

    report = tmp_path / "coverage/cobertura.xml"
    report.parent.mkdir()
    report.write_text('<coverage><class filename="src/lib.rs"><lines><line number="1" hits="1"/></lines></class></coverage>', encoding="utf-8")
    junit = tmp_path / "target/nextest/coverage/test-results/junit.xml"
    junit.parent.mkdir(parents=True)
    junit.touch()
    missing = check_reports()
    assert missing.returncode != 0
    assert "Missing or empty nextest report" in missing.stderr

    junit.write_text("<testsuites/>", encoding="utf-8")
    valid = check_reports()
    assert valid.returncode == 0, valid.stderr
    assert "100.00%  src/lib.rs" in valid.stdout

    report.write_text("<coverage>", encoding="utf-8")
    malformed = check_reports()
    assert malformed.returncode != 0
    assert "Coverage report must be valid XML" in malformed.stderr


@pytest.fixture
def actions_consumer(tmp_path: Path) -> Path:
    """Keep the real coupled pins and separate allowlist in a disposable tree."""
    shutil.copytree(REPO_ROOT / ".github", tmp_path / ".github")
    return tmp_path


def actions_arguments(recipe: str, *extra: str) -> list[str]:
    """Exercise the installed Just parser before invoking the shared CLI."""
    command = shlex.split(dry_run(REPO_ROOT, recipe, extra).stderr)
    if recipe == "actions-check":
        assert all(option in command for option in ("--no-sync", "--no-python-downloads", "--offline"))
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
def test_actions_updater_uses_the_checked_scope_and_keeps_allowlist_separate(
    actions_consumer: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], mode: str
) -> None:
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
    observed: list[tuple[str, str]] = []

    def resolve(action: str, target: str, root: Path) -> tuple[str, str]:
        assert root == actions_consumer
        assert policy["actions"][action] == target
        observed.append(("/".join(action.split("/")[:2]), target))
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
    # CodeQL subactions share one release lookup but each must appear in the update plan.
    assert Counter(observed) == Counter({("astral-sh/setup-uv", "latest"), ("github/codeql-action", reviewed["tag"])})
    report = capsys.readouterr().out
    for action in policy["actions"]:
        assert f": {action} " in report
    after = snapshot(actions_consumer)
    if mode != "apply":
        assert after == before
    else:
        assert after[".github/actions-allowlist.json"] == before[".github/actions-allowlist.json"]
        assert after[".github/actions/setup-tools/action.yml"] != before[".github/actions/setup-tools/action.yml"]
        assert after[".github/workflows/codeql.yml"] != before[".github/workflows/codeql.yml"]
        assert main(["--root", str(actions_consumer), *check]) == 0


def test_reviewed_codeql_candidate_updates_the_whole_group(actions_consumer: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]) -> None:
    """Preview and apply the same release across all CodeQL consumers and the offline policy."""
    tag, commit = "v99.0.0", "a" * 40
    candidate = ["--candidate", f"github/codeql-action@{tag}={commit}"]
    monkeypatch.setattr(action_updates, "resolve", lambda *_args: (commit, tag))
    before = snapshot(actions_consumer)
    cli = ["--root", str(actions_consumer)]
    assert main([*cli, *actions_arguments("update-actions", "--dry-run", *candidate)]) == 0
    assert snapshot(actions_consumer) == before
    preview = capsys.readouterr().out
    plan = next(line.removeprefix("Plan ID: ") for line in preview.splitlines() if line.startswith("Plan ID: "))
    assert main([*cli, *actions_arguments("update-actions", "--apply-plan", plan, *candidate)]) == 0
    after = snapshot(actions_consumer)
    policy = tomllib.loads(after[".github/action-updates.toml"].decode("utf-8"))
    release = policy["consistency"]["releases"][0]
    assert (release["tag"], release["commit"]) == (tag, commit)
    assert all(policy["actions"][name] == tag for name in release["actions"])
    assert policy["actions"]["astral-sh/setup-uv"] == "latest"
    assert after[".github/actions-allowlist.json"] == before[".github/actions-allowlist.json"]
    assert main([*cli, *actions_arguments("actions-check")]) == 0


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
def test_concept_doi_policy_rejects_drift_before_publication(consumer: Path, file: str, capsys: pytest.CaptureFixture[str]) -> None:
    path = consumer / file
    original = path.read_text(encoding="utf-8")
    assert "10.5281/zenodo.18158926" in original
    path.write_text(original.replace("10.5281/zenodo.18158926", "10.5281/zenodo.99999999"), encoding="utf-8")
    before = snapshot(consumer)
    for command in (["--root", str(consumer), "release", "check"], release_args(consumer)):
        assert main(command) == 1
        diagnostic = capsys.readouterr().err
        assert file in diagnostic
        assert "10.5281/zenodo.18158926" in diagnostic
        assert snapshot(consumer) == before


def test_readme_release_selector_requires_the_reviewed_link_inventory(consumer: Path, capsys: pytest.CaptureFixture[str]) -> None:
    path = consumer / "README.md"
    text = path.read_text(encoding="utf-8")
    assert "/blob/main/LICENSE" in text
    path.write_text(text.replace("/blob/main/LICENSE", "/blob/removed/LICENSE", 1), encoding="utf-8")
    before = snapshot(consumer)
    assert main(release_args(consumer, "--dry-run")) == 1
    diagnostic = capsys.readouterr().err
    assert "README.md" in diagnostic
    assert "release rule requires exactly" in diagnostic
    assert "matches" in diagnostic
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
        env=installed_python_env(),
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
    assert set(config["shared-rules"]) == {
        "rrt.github-actions.checkout-persist-credentials-false",
        "rrt.github-actions.external-action-sha-pinned",
        "rrt.github-actions.external-action-version-comment",
        "rrt.github-actions.github-script-no-expression-interpolation",
        "rrt.github-actions.no-pull-request-target",
        "rrt.github-actions.uv-sync-locked-in-workflows",
    }
    assert "research-repo-tools semgrep validate" in dry_run(REPO_ROOT, "semgrep-validate").stderr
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
    assert overrides.keys().isdisjoint({"semgrep", "pywin32"})
    for name, vulnerable, patched in (("mcp", "1.29.0", "1.30.0"), ("pyjwt", "2.15.0", "2.15.1"), ("wcmatch", "11.2", "13.0.2")):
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
    assert {scanner["version"] for scanner in scanners} == {verified.version}


def test_python_update_uses_the_unified_environment() -> None:
    """The shared updater refreshes the root lock containing all development tools."""
    root = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert not root["tool"]["research-repo-tools"].get("deps", {}).get("python-projects", [])
    result = dry_run(REPO_ROOT, "update-python-dependencies")
    assert "uv run --isolated --locked --only-group tooling research-repo-tools deps update-python --all-projects --adopt-supplier tooling" in result.stderr
    assert "uv lock --upgrade" not in result.stderr


def test_production_scan_combines_shared_workflow_rules_and_local_python_rules(tmp_path: Path) -> None:
    """A single scan produces current, paired reports even when real violations block CI."""
    copy_repo_files(tmp_path, *PYTHON_ENV_FILES, ".semgrepignore", "semgrep.yaml", "justfile", "tests/semgrep/scripts/tests/python_exceptions.py")
    fixture_git(tmp_path, "init", "--quiet")
    target = tmp_path / "tests/tooling/test_policy.py"
    target.parent.mkdir(parents=True)
    shutil.copyfile(tmp_path / "tests/semgrep/scripts/tests/python_exceptions.py", target)
    workflow = tmp_path / ".github/workflows/unsafe.yaml"
    workflow.parent.mkdir(parents=True)
    workflow.write_text(
        "on: [push, pull_request_target]\njobs:\n  build:\n    uses: org/shared/.github/workflows/build.yml@main\n",
        encoding="utf-8",
        newline="\n",
    )
    composite = tmp_path / ".github/actions/setup/action.yml"
    composite.parent.mkdir(parents=True)
    composite.write_text(f"runs:\n  using: composite\n  steps:\n    - uses: actions/cache@{'a' * 40}\n", encoding="utf-8", newline="\n")
    result = run_command("just", ["--no-deps", "semgrep"], cwd=tmp_path, env=installed_python_env(), check=False)
    assert result.returncode == 1, result.stderr
    assert main(["--root", str(tmp_path), "semgrep", "check-reports"]) == 0
    reports = tmp_path / "target/security/semgrep"
    report = json.loads((reports / "semgrep.json").read_bytes())
    assert report["errors"] == []
    findings = report["results"]
    inputs = {target.resolve(), workflow.resolve(), composite.resolve()}
    assert {(tmp_path / finding["path"]).resolve() for finding in findings} == inputs
    assert {item["path"] for item in report["input_coverage"]} == {"justfile", *(path.relative_to(tmp_path.resolve()).as_posix() for path in inputs)}
    expected = {
        "la-stack.python.explicit-path-text-encoding-in-tests": 2,
        "la-stack.python.no-adhoc-completedprocess-mock": 4,
        "la-stack.python.no-broad-exception": 2,
        "rrt.github-actions.external-action-sha-pinned": 1,
        "rrt.github-actions.external-action-version-comment": 1,
        "rrt.github-actions.no-pull-request-target": 1,
    }
    assert Counter(finding["check_id"] for finding in findings) == expected
    [run] = json.loads((reports / "semgrep.sarif").read_bytes())["runs"]
    assert run["automationDetails"]["id"] == "semgrep-repository-rules/"
    assert Counter(finding["ruleId"] for finding in run["results"]) == expected


@pytest.mark.parametrize("output_args", [pytest.param((), id="local"), pytest.param(("--sarif",), id="sarif")])
def test_native_semgrep_ignore_includes_tests_and_excludes_rule_fixtures(tmp_path: Path, output_args: tuple[str, ...]) -> None:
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
