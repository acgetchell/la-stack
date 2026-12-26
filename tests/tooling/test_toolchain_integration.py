"""Consumer toolchain and update integration with the installed shared release."""

import json
import os
import runpy
import shlex
import sys
import tomllib
import zipfile
from collections import ChainMap
from importlib.metadata import distribution, version
from pathlib import Path
from typing import TYPE_CHECKING, cast

import pytest
from packaging.requirements import Requirement
from research_repo_tools.cli import main
from research_repo_tools.dependency_policy import load_policy
from research_repo_tools.dependency_provenance import DependencyIdentity, check_development_dependency
from research_repo_tools.just_inspect import inspect_justfile
from research_repo_tools.process import run_command
from research_repo_tools.python_tools import TOOLS, versions as shared_tool_versions
from research_repo_tools.toml_source import remove_value, set_value
from research_repo_tools.toolchain_config import shared_rust_channel

from tests.tooling.support_checkout import PYTHON_ENV_FILES, REPO_ROOT, copy_repo_files

if TYPE_CHECKING:
    import subprocess


TOOLING_VERSION = version("research-repo-tools")
CHECKED = ["run", "--locked", "--no-sync", "--no-python-downloads", "research-repo-tools", "toolchain", "run", "--"]
UPDATER = ["run", "--locked", "--only-group", "tooling", "--inexact", "research-repo-tools"]
UV_UPDATE = ["run", "--no-config", "--no-sync", "--no-python-downloads", "research-repo-tools", "deps", "update-uv"]
TOOL_UPDATE = [*UPDATER, "toolchain", "upgrade"]
SETUP = ["run", "--locked", "--managed-python", "--only-group", "tooling", "research-repo-tools", "setup"]
CARGO_UPDATE = [
    [*UPDATER, "toolchain", "run", "--", "cargo", "upgrade", "--incompatible", "allow", "--exclude", "num-bigint", "--exclude", "num-rational"],
    [*UPDATER, "toolchain", "run", "--", "cargo", "update"],
]
PYTHON_UPDATE = [
    [
        "run",
        "--isolated",
        "--locked",
        "--only-group",
        "tooling",
        "research-repo-tools",
        "deps",
        "update-python",
        "--all-projects",
        "--adopt-supplier",
        "tooling",
    ],
]
WORKFLOWS = {
    "update": [UV_UPDATE, TOOL_UPDATE, SETUP, *CARGO_UPDATE, *PYTHON_UPDATE],
    "update-tools": [UV_UPDATE, TOOL_UPDATE, SETUP],
    "update-dependencies": [*CARGO_UPDATE, *PYTHON_UPDATE],
    "update-cargo-dependencies": CARGO_UPDATE,
    "update-python-dependencies": PYTHON_UPDATE,
    "update-cargo-tools": [TOOL_UPDATE],
    "update-uv": [UV_UPDATE],
}


def test_tooling_selection_matches_manifest_lock_and_installation() -> None:
    """Require the declared registry release or verified immutable Git supplier."""
    expected_version = TOOLING_VERSION
    manifest = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert manifest["project"]["dependencies"] == []
    assert manifest["tool"]["uv"]["package"] is False
    assert "build-system" not in manifest
    assert manifest["dependency-groups"]["tooling"] == [f"research-repo-tools[python-tools]=={expected_version}"]
    assert {"include-group": "tooling"} in manifest["dependency-groups"]["dev"]
    assert f"research-repo-tools[python-tools,semgrep]=={expected_version}" in manifest["dependency-groups"]["dev"]
    toolchain = manifest["tool"]["research-repo-tools"]["toolchain"]
    for pin in ("inherit-python", "inherit-python-tools", "inherit-rust", "inherit-rust-msrv"):
        assert toolchain[pin] is True
    assert not {Requirement(item).name for item in manifest["dependency-groups"]["dev"] if isinstance(item, str)} & TOOLS
    lock = tomllib.loads((REPO_ROOT / "uv.lock").read_text(encoding="utf-8"))
    package = next(item for item in lock["package"] if item["name"] == "research-repo-tools")
    assert package["version"] == expected_version
    development = check_development_dependency(REPO_ROOT)
    selection = tomllib.loads((REPO_ROOT / "dependency-sources.toml").read_text(encoding="utf-8"))["sources"]["tooling"]
    package_selection = {"project": "python", "package": "research-repo-tools"}
    if development is None:
        assert selection == ChainMap({"version": expected_version}, package_selection)
        assert "research-repo-tools" not in manifest["tool"]["uv"].get("sources", {})
        assert package["source"] == {"registry": "https://pypi.org/simple"}
        assert package["sdist"]["hash"].startswith("sha256:")
        assert package["wheels"]
        assert all(wheel["hash"].startswith("sha256:") for wheel in package["wheels"])
        # Distribution.read_text decodes UTF-8 internally and has no encoding argument.
        # nosemgrep: la-stack.python.explicit-path-text-encoding-in-tests
        installed = distribution("research-repo-tools").read_text("direct_url.json")
        assert installed is None
    else:
        # The shared checker binds declaration, lock and both installed runtimes.
        assert development.version == expected_version
        assert development.revision is not None
        assert selection == ChainMap({"github": "acgetchell/research-repo-tools", "commit": development.revision, "directory": "."}, package_selection)
    locked = {item["name"]: item["version"] for item in lock["package"]}
    for name, expected in shared_tool_versions().items():
        assert locked[name] == version(name) == expected


def test_release_dependency_policy_covers_tooling_and_private_comparison_workspace() -> None:
    policy = load_policy(REPO_ROOT)
    assert policy is not None
    assert {(project.ecosystem, project.directory, project.owned) for project in policy.projects} == {
        ("python", ".", (".",)),
        ("cargo", ".", (".", "benches/comparison")),
    }
    manifest = tomllib.loads((REPO_ROOT / "Cargo.toml").read_text(encoding="utf-8"))
    assert manifest["workspace"]["members"] == ["benches/comparison"]
    comparison = tomllib.loads((REPO_ROOT / "benches/comparison/Cargo.toml").read_text(encoding="utf-8"))
    assert comparison["package"]["publish"] is False
    assert manifest["package"]["rust-version"] == comparison["package"]["rust-version"] == {"workspace": True}
    assert manifest["workspace"]["package"]["rust-version"] == shared_rust_channel()
    assert tomllib.loads((REPO_ROOT / "clippy.toml").read_text(encoding="utf-8"))["msrv"] == shared_rust_channel()


def test_source_build_policy_covers_native_dependencies_and_pinned_build_tools() -> None:
    policy = load_policy(REPO_ROOT)
    assert policy is not None
    builds = policy.source_builds
    assert builds is not None
    assert builds.packages == ("actionlint-py", "pyyaml")
    assert builds.group == "build"
    manifest = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    tools = {Requirement(item).name for item in manifest["dependency-groups"][builds.group]}
    assert tools == {"cython", "hatchling", "requests", "semver", "setuptools", "wheel"}
    assert {"include-group": "build"} not in manifest["dependency-groups"]["dev"]
    lock = tomllib.loads((REPO_ROOT / "uv.lock").read_text(encoding="utf-8"))
    locked = {item["name"]: item for item in lock["package"]}
    assert set(builds.packages) <= locked.keys()
    for item in manifest["dependency-groups"][builds.group]:
        requirement = Requirement(item)
        assert locked[requirement.name]["version"] in requirement.specifier
        assert locked[requirement.name]["source"] == {"registry": "https://pypi.org/simple"}
    assert {item.platform for item in builds.external} == {"darwin-arm64", "darwin-x86_64", "linux-arm64", "linux-x86_64", "win32-arm64", "win32-x86_64"}
    for item in builds.external:
        assert item.package == "actionlint-py"
        assert item.wheel_member == f"actionlint_py-{locked['actionlint-py']['version']}.data/scripts/{item.member}"
        assert item.member == ("actionlint.exe" if item.platform.startswith("win32-") else "actionlint")
    (selection,) = policy.selections
    assert selection.name == "tooling"
    assert selection.source.package == "research-repo-tools"


@pytest.mark.parametrize("outcome", ["development", "published", "invalid-pin", "fetch-failure", "build-failure", "proof-failure"])
def test_ci_dependency_recipe_preserves_development_pins_and_propagates_failures(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, outcome: str) -> None:
    recipe = inspect_justfile(REPO_ROOT).recipes["ci-dependencies"]
    interpreter = next(attribute["script"] for attribute in recipe["attributes"] if "script" in attribute)
    assert interpreter["command"] == "uv"
    assert interpreter["arguments"][-7:] == ["toolchain", "run", "--tool", "cargo", "--", "python", "-I"]
    script = tmp_path / "native provenance.py"
    script.write_text("\n".join("".join(line) for line in recipe["body"]), encoding="utf-8", newline="\n")
    calls: list[list[str]] = []

    def source(root: Path) -> DependencyIdentity | None:
        assert root == REPO_ROOT
        if outcome == "invalid-pin":
            message = "development source identity differs"
            raise ValueError(message)
        return DependencyIdentity("research-repo-tools", TOOLING_VERSION, "git", "a" * 40) if outcome == "development" else None

    def invoke(arguments: list[str]) -> int:
        calls.append(arguments)
        failures = {"fetch-failure": "cargo-fetch", "build-failure": "dependency-builds", "proof-failure": "dependencies"}
        return 17 if failures.get(outcome) == arguments[-1] else 0

    monkeypatch.chdir(REPO_ROOT)
    monkeypatch.setattr("research_repo_tools.dependency_provenance.check_development_dependency", source)
    monkeypatch.setattr("research_repo_tools.cli.main", invoke)

    if outcome == "invalid-pin":
        with pytest.raises(ValueError, match="development source identity differs"):
            runpy.run_path(str(script))
    elif outcome.endswith("-failure"):
        with pytest.raises(SystemExit) as stopped:
            runpy.run_path(str(script))
        assert stopped.value.code == 17
    else:
        runpy.run_path(str(script))
    expected = [] if outcome in {"development", "invalid-pin"} else [["release", "cargo-fetch"]]
    if outcome in {"published", "build-failure", "proof-failure"}:
        expected.append(["release", "dependency-builds"])
    if outcome in {"published", "proof-failure"}:
        expected.append(["release", "dependencies"])
    assert calls == expected


def test_shared_cargo_fetch_uses_the_locked_workspace(monkeypatch: pytest.MonkeyPatch) -> None:
    """Use the release policy and managed Cargo selection without contacting the registry."""
    commands: list[list[str]] = []

    def record(_runtime: object, command: list[str]) -> int:
        commands.append(command)
        return 0

    monkeypatch.setattr("research_repo_tools.toolchain.run_command", record)
    assert main(["--root", str(REPO_ROOT), "release", "cargo-fetch"]) == 0
    assert commands == [["cargo", "fetch", "--locked", "--manifest-path", str(REPO_ROOT / "Cargo.toml")]]


@pytest.mark.parametrize(
    "command",
    [
        ["release", "dependencies"],
        ["performance", "prepare", "tooling/performance-release.toml", "--release-intent"],
        ["performance", "release", "tooling/performance-release.toml", "--release-intent"],
    ],
)
def test_development_pin_cannot_enter_release_work(command: list[str], tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """The installed public gate rejects before reading plans or creating evidence."""
    copy_repo_files(tmp_path, "pyproject.toml", "uv.lock", "dependency-sources.toml")
    # Exercise the rejection independently of the checkout's selected supplier.
    manifest = tmp_path / "pyproject.toml"
    source = manifest.read_text(encoding="utf-8")
    override = '{ git = "https://github.com/acgetchell/research-repo-tools", rev = "' + "a" * 40 + '" }'
    manifest.write_text(set_value(source, "tool.uv.sources", "research-repo-tools", override), encoding="utf-8")
    before = {path.name: path.read_bytes() for path in tmp_path.iterdir()}
    assert main(["--root", str(tmp_path), *command]) == 1
    diagnostic = capsys.readouterr().err
    assert "release requires a published registry dependency without tool.uv.sources overrides" in diagnostic
    assert "Publish the supplying upstream version" in diagnostic
    assert {path.name: path.read_bytes() for path in tmp_path.iterdir()} == before


def test_system_prerequisites_leave_project_environment_untouched(tmp_path: Path) -> None:
    """Checking system tools before setup must not create or replace the dev environment."""
    copy_repo_files(tmp_path, *PYTHON_ENV_FILES, "justfile", "rust-toolchain.toml")
    environment = {key: value for key, value in os.environ.items() if key not in {"UV_NO_SYNC", "UV_PROJECT_ENVIRONMENT", "VIRTUAL_ENV"}}
    run_command("just", ["_ensure-gh", "_ensure-jq"], cwd=tmp_path, env=environment)
    assert not (tmp_path / ".venv").exists()


def test_isolated_release_runtime_uses_the_same_selection_outside_checkout(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Exercise the actual trusted runtime on each native CI platform."""
    expected = TOOLING_VERSION
    source = (REPO_ROOT / "justfile").read_text(encoding="utf-8")
    assert "research-repo-tools==" not in source
    (tmp_path / "research_repo_tools.py").write_text('raise RuntimeError("untrusted checkout import")\n', encoding="utf-8")
    (tmp_path / "tooling").mkdir()
    copy_repo_files(tmp_path, *PYTHON_ENV_FILES, "rust-toolchain.toml", "tooling/release-assets.toml")
    # Observe the action after the installed CLI has parsed the asset command and entered its isolated runtime.
    entry = "-m research_repo_tools release --isolated-runtime assets"
    assert source.count(entry) == 1
    (tmp_path / "justfile").write_text(source.replace(entry, entry.replace("-m research_repo_tools", "probe.py")), encoding="utf-8")
    (tmp_path / "probe.py").write_text(
        "import json, os, sys, research_repo_tools\nfrom importlib.metadata import distribution\n"
        "from importlib.util import find_spec\nfrom pathlib import Path\n"
        "assert find_spec('semgrep') is None, 'development scanner leaked into release runtime'\n"
        "from research_repo_tools.dependency_provenance import check_development_dependency\n"
        "check_development_dependency(Path.cwd())\n"
        "from research_repo_tools import cli\n"
        "def observe(args, settings):\n"
        '    d = distribution("research-repo-tools")\n'
        '    identity = [d.version, research_repo_tools.__file__, d.read_text("direct_url.json")]\n'
        '    print(json.dumps([*identity, str(args.output), os.environ["PATH"], sys.flags.isolated]))\n'
        "    return 0\n"
        "cli.run = observe\n"
        "raise SystemExit(cli.main())\n",
        encoding="utf-8",
        newline="\n",
    )
    monkeypatch.setenv("PYTHONPATH", str(tmp_path))
    outside = tmp_path.parent / "external tools with spaces"
    outside.mkdir(exist_ok=True)
    alias = tmp_path / "tooling" / ".."
    monkeypatch.setenv("PATH", os.pathsep.join((os.environ["PATH"], str(tmp_path / ".venv" / "bin"), str(alias / "bin"), ".", "", str(outside))))
    result = run_command(
        "just",
        [
            "--no-deps",
            "--justfile",
            str(tmp_path / "justfile"),
            "--working-directory",
            str(tmp_path),
            "release-assets",
            "preflight",
            "tooling/release-assets.toml",
            "--checkout",
            str(tmp_path),
            "--tag",
            "v0.5.42",
            "--commit",
            "a" * 40,
            "--output",
            str(tmp_path / "output with spaces.json"),
        ],
        timeout=180,
        cwd=tmp_path,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    installed_version, location, provenance, arguments, search_path, isolated = json.loads(result.stdout)
    assert installed_version == expected
    development = check_development_dependency(REPO_ROOT)
    if development is None:
        assert provenance is None
    else:
        assert json.loads(provenance) == {
            "url": development.source,
            "vcs_info": {"vcs": "git", "commit_id": development.revision, "requested_revision": development.revision},
        }
    assert not Path(location).resolve().is_relative_to(REPO_ROOT)
    assert not Path(location).resolve().is_relative_to(tmp_path)
    assert arguments == str(tmp_path / "output with spaces.json")
    assert isolated == 1
    paths = search_path.split(os.pathsep)
    assert str(outside.resolve()) in paths
    assert all(Path(entry).is_absolute() and not Path(entry).resolve().is_relative_to(tmp_path.resolve()) for entry in paths)


@pytest.fixture
def consumer(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Use the actual recipes and declarations; record updater process boundaries."""
    root = tmp_path / "maintainer's checkout with spaces"
    root.mkdir()
    copy_repo_files(root, *PYTHON_ENV_FILES, "Cargo.toml", "Cargo.lock", "rust-toolchain.toml", "justfile")
    (root / "recipes.just").write_text(
        "set allow-duplicate-recipes\nimport 'justfile'\n_ensure-gh:\n\n_ensure-jq:\n",
        encoding="utf-8",
    )
    recorder = root / "record calls.py"
    recorder.write_text(
        "import json, os, pathlib, sys\n"
        "log = pathlib.Path('calls.jsonl')\n"
        "with log.open('a', encoding='utf-8') as stream: stream.write(json.dumps(sys.argv[1:]) + '\\n')\n"
        "if len(log.read_text(encoding='utf-8').splitlines()) == int(os.environ.get('UPDATE_FAIL_STEP', '0')):\n"
        "    print('fixture update failed', file=sys.stderr)\n"
        "    sys.exit(23)\n",
        encoding="utf-8",
    )
    shim = root / "uv"
    shim.write_text(f'#!/bin/sh\nexec {shlex.quote(Path(sys.executable).as_posix())} {shlex.quote(recorder.as_posix())} "$@"\n', encoding="utf-8", newline="\n")
    shim.chmod(0o755)
    monkeypatch.setenv("PATH", f"{root}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.delenv("UPDATE_FAIL_STEP", raising=False)
    return root


def invoke(root: Path, recipe: str) -> tuple[subprocess.CompletedProcess[str], list[list[str]]]:
    """Run Just's actual dependency sequencing without live upgrades."""
    result = run_command("just", ["--justfile", str(root / "recipes.just"), "--working-directory", str(root), recipe], cwd=root, check=False)
    calls = [cast("list[str]", json.loads(line)) for line in (root / "calls.jsonl").read_text(encoding="utf-8").splitlines()]
    return result, calls


@pytest.mark.parametrize("recipe", WORKFLOWS)
def test_update_recipes_sequence_and_preserve_coupled_exclusions(consumer: Path, recipe: str) -> None:
    """Direct and aggregate updates share boundaries, order, exclusions, and dev sync."""
    result, calls = invoke(consumer, recipe)
    assert result.returncode == 0, result.stderr
    assert calls == WORKFLOWS[recipe]


@pytest.mark.parametrize("arguments", [[], ["--apply"]])
def test_source_transition_recipe_previews_by_default_and_forwards_explicit_apply(consumer: Path, arguments: list[str]) -> None:
    result = run_command(
        "just", ["--justfile", str(consumer / "recipes.just"), "--working-directory", str(consumer), "dependency-source", "tooling", *arguments], cwd=consumer
    )
    assert result.returncode == 0, result.stderr
    calls = [json.loads(line) for line in (consumer / "calls.jsonl").read_text(encoding="utf-8").splitlines()]
    assert calls == [[*UPDATER, "deps", "source", "tooling", *arguments]]


def test_local_and_hosted_package_checks_only_differ_in_retention(consumer: Path) -> None:
    """Both checks exercise exact alone and delegate default/all archive equality to RRT."""
    output = "verified archives"
    run_command("just", ["publish-check", "release-package", output], cwd=consumer)
    cargo = ["run", "--locked", "--no-sync", "research-repo-tools", "toolchain", "run", "--tool", "cargo", "--"]
    exact = [*cargo, "cargo", "publish", "--locked", "--package", "la-stack", "--registry", "crates-io", "--dry-run", "--features", "exact"]
    package = [*cargo, "research-repo-tools", "validation", "cargo-package", "--package", "la-stack"]
    calls = [json.loads(line) for line in (consumer / "calls.jsonl").read_text(encoding="utf-8").splitlines()]
    assert calls == [exact, package, exact, [*package, "--output", output]]


def test_shared_workflow_follows_the_reviewed_supplier_plan(consumer: Path) -> None:
    """Keep workflow verification and reviewed adoption separate from general upgrades."""
    manifest = tomllib.loads((consumer / "pyproject.toml").read_text(encoding="utf-8"))
    assert manifest["tool"]["research-repo-tools"]["toolchain"]["supplier-workflows"] == [
        {"path": ".github/workflows/dependabot-auto-merge.yml", "job": "approve-and-enable-auto-merge", "reusable": "dependabot-approve.yml"}
    ]
    plan_id = "a" * 64
    run_command("just", ["shared-python-workflows-check", "shared-python-plan", "shared-python-update", plan_id], cwd=consumer)
    runner = ["run", "--isolated", "--locked", "--only-group", "tooling", "research-repo-tools"]
    supplier = [*runner, "deps", "update-python", "--adopt-supplier", "tooling"]
    assert [json.loads(line) for line in (consumer / "calls.jsonl").read_text(encoding="utf-8").splitlines()] == [
        [*runner, "toolchain", "supplier-workflows-check"],
        [*supplier, "--dry-run"],
        [*supplier, "--apply-plan", plan_id],
    ]


@pytest.mark.parametrize("step", range(1, len(WORKFLOWS["update"]) + 1))
def test_update_failure_stops_later_steps(consumer: Path, monkeypatch: pytest.MonkeyPatch, step: int) -> None:
    monkeypatch.setenv("UPDATE_FAIL_STEP", str(step))
    result, calls = invoke(consumer, "update")
    assert result.returncode == 23
    assert "fixture update failed" in result.stderr
    assert calls == WORKFLOWS["update"][:step]


@pytest.mark.parametrize("workers", [None, "0", "2"])
@pytest.mark.parametrize("failure", [False, True])
def test_python_recipe_preserves_worker_selection_and_failure(consumer: Path, monkeypatch: pytest.MonkeyPatch, workers: str | None, failure: bool) -> None:
    if workers is None:
        monkeypatch.delenv("LA_STACK_TEST_WORKERS", raising=False)
    else:
        monkeypatch.setenv("LA_STACK_TEST_WORKERS", workers)
    if failure:
        monkeypatch.setenv("UPDATE_FAIL_STEP", "4")

    result, calls = invoke(consumer, "test-python")

    assert result.returncode == (23 if failure else 0), result.stderr
    assert len(calls) == 4
    invocation = calls[-1]
    assert invocation[invocation.index("pytest") :] == [
        "pytest",
        "-q",
        "-n",
        workers or "4",
        "--dist",
        "worksteal",
        "--max-worker-restart",
        "0",
        "--durations=20",
    ]
    if failure:
        assert "fixture update failed" in result.stderr


def test_declared_tools_are_verified_and_cargo_edit_runs_from_managed_store(capsys: pytest.CaptureFixture[str], tmp_path: Path) -> None:
    """Exercise the installed public CLI on each native CI platform, without installs."""
    assert main(["--root", str(REPO_ROOT), "toolchain", "check", "--json"]) == 0
    report = json.loads(capsys.readouterr().out)
    assert all(status["ok"] for status in report)
    result = run_command("uv", [*CHECKED, "cargo", "upgrade", "--version"], cwd=REPO_ROOT)
    declared = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))["tool"]["research-repo-tools"]["toolchain"]["cargo"]
    names = {"cargo-edit": "cargo-edit-upgrade", "taplo-cli": "taplo"}
    for package, expected in declared.items():
        status = next(item for item in report if item["name"] == names.get(package, package))
        assert status["actual"] == status["required"] == expected
        directory = Path(status["path"]).parent
        assert directory.name == "bin"
        assert directory.parent.name == expected
        assert directory.parent.parent.name == package
    assert result.stdout.strip() == f"cargo-edit-upgrade {declared['cargo-edit']}"
    # The checked runner supplies the same managed Rust to subprocesses, including native Python builds.
    probe = tmp_path / "locate cargo.py"
    probe.write_text("import shutil\nprint(shutil.which('cargo'))\n", encoding="utf-8")
    result = run_command("uv", [*CHECKED, "uv", "run", "--locked", "--no-sync", "python", "-I", str(probe)], cwd=REPO_ROOT)
    rustup = next(status for status in report if status["name"] == "rustup")
    assert Path(result.stdout.strip()).parent == Path(rustup["path"]).parent


def fixture_wheel(registry: Path, requirement: str) -> None:
    """Supply offline resolution candidates; installed CLI code comes from the host."""
    parsed = Requirement(requirement)
    pin = next(iter(parsed.specifier))
    assert pin.operator == "=="
    name, version = parsed.name, pin.version
    distribution = name.replace("-", "_")
    info = f"{distribution}-{version}.dist-info"
    extra = ""
    if name == "research-repo-tools":
        extra = "Provides-Extra: python-tools\n" + "".join(
            f"Requires-Dist: {tool}=={expected}; extra == 'python-tools'\n" for tool, expected in shared_tool_versions().items()
        )
    with zipfile.ZipFile(registry / f"{distribution}-{version}-py3-none-any.whl", "w") as archive:
        archive.writestr(f"{info}/METADATA", f"Metadata-Version: 2.3\nName: {name}\nVersion: {version}\nRequires-Python: >=3.15\n{extra}")
        archive.writestr(f"{info}/WHEEL", "Wheel-Version: 1.0\nRoot-Is-Purelib: true\nTag: py3-none-any\n")
        archive.writestr(f"{info}/RECORD", "")
        if name == "research-repo-tools":
            archive.write(REPO_ROOT / "rust-toolchain.toml", "research_repo_tools/rust-toolchain.toml")


def test_python_update_preserves_shared_pin_and_tools_with_explicit_dev_sync(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Run the published updater and real uv against consumer config and offline wheels."""
    root = tmp_path / "offline consumer"
    root.mkdir()
    copy_repo_files(root, ".python-version", "rust-toolchain.toml", "Cargo.toml")
    registry = tmp_path / "wheels"
    registry.mkdir()
    original = (REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8")
    # This offline updater fixture supplies registry wheels; actual Git identity
    # is checked above against the real installed supplier and isolated runtime.
    if "research-repo-tools" in tomllib.loads(original)["tool"]["uv"].get("sources", {}):
        original = remove_value(original, "tool.uv.sources", "research-repo-tools")
    source = original.replace("package = false", "package = false\ndefault-groups = []")
    manifest = root / "pyproject.toml"
    manifest.write_text(source, encoding="utf-8")
    before = tomllib.loads(source)
    groups = before["dependency-groups"]
    shared = shared_tool_versions()
    for requirement in [
        *groups["build"],
        *groups["tooling"],
        *(entry for entry in groups["dev"] if isinstance(entry, str)),
        *(f"{tool}=={expected}" for tool, expected in shared.items()),
        "yamllint==99.0.0",
        "ruff==99.0.0",
        "ty==99.0.0",
    ]:
        fixture_wheel(registry, requirement)
    for name in ("UV_PROJECT", "UV_WORKING_DIR", "UV_WORKING_DIRECTORY", "UV_CONFIG_FILE"):
        monkeypatch.delenv(name, raising=False)
    for name, value in {
        "UV_CACHE_DIR": str(tmp_path / "cache"),
        "UV_FIND_LINKS": str(registry),
        "UV_NO_INDEX": "1",
        "UV_OFFLINE": "1",
        "UV_PYTHON": sys.executable,
        "UV_PYTHON_DOWNLOADS": "never",
        "UV_PROJECT_ENVIRONMENT": str(root / ".venv"),
    }.items():
        monkeypatch.setenv(name, value)

    run_command("uv", ["lock"], cwd=root)
    assert main(["--root", str(root), "deps", "update-python", "--all-projects"]) == 0
    after = tomllib.loads(manifest.read_text(encoding="utf-8"))
    assert "yamllint==99.0.0" in after["dependency-groups"]["dev"]
    assert after["dependency-groups"]["tooling"] == groups["tooling"]
    assert after["dependency-groups"]["build"] == groups["build"]
    assert after["tool"]["research-repo-tools"] == before["tool"]["research-repo-tools"]
    assert after["tool"]["uv"] == before["tool"]["uv"]
    lock = tomllib.loads((root / "uv.lock").read_text(encoding="utf-8"))
    packages = {package["name"]: package["version"] for package in lock["package"]}
    requirement = Requirement(groups["tooling"][0])
    assert packages[requirement.name] in requirement.specifier
    assert packages["yamllint"] == "99.0.0"
    for name, pinned in shared.items():
        assert packages[name] == pinned
    # Observe the updater's environment before any command can repair it.
    expected = {**shared, "yamllint": "99.0.0", requirement.name: packages[requirement.name]}
    probe = tmp_path / "installed versions.py"
    probe.write_text(
        "import json\nimport sys\nfrom importlib.metadata import version\nprint(json.dumps({key: version(key) for key in sys.argv[1:]}))\n",
        encoding="utf-8",
    )
    inspect = ["run", "--locked", "--no-sync", "python", "-I", str(probe), *expected]
    assert json.loads(run_command("uv", inspect, cwd=root).stdout) == expected
    run_command("uv", ["lock", "--upgrade"], cwd=root)
    run_command("uv", ["sync", "--locked", "--group", "dev"], cwd=root)
    assert json.loads(run_command("uv", inspect, cwd=root).stdout) == expected
