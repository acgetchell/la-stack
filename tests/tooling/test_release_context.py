"""Check that acquisition and the shared release workflow select the same handoff."""

import json
import shlex
from typing import TYPE_CHECKING

import pytest
from research_repo_tools.cli import main
from research_repo_tools.just_inspect import dry_run
from research_repo_tools.release_backup import handoff_directory

from tests.tooling.support_checkout import PYTHON_ENV_FILES, REPO_ROOT as ROOT, copy_repo_files
from tests.tooling.support_evidence import run_bash_fixture

if TYPE_CHECKING:
    from pathlib import Path


def capture_arguments(root: Path, *arguments: str) -> list[str]:
    """Run the capture recipe's argument handling without contacting registries."""
    script = dry_run(ROOT, "performance-capture", arguments).stderr
    setup = 'uv() { printf "%s\\n" "$@"; }\nset -- ' + shlex.join(arguments) + "\n"
    invocation = run_bash_fixture(setup + script, root)
    assert invocation.returncode == 0, invocation.stderr
    command = invocation.stdout.splitlines()
    return command[command.index("performance") :]


@pytest.mark.parametrize(
    ("arguments", "expected"),
    [
        (["--promote"], ["--release-intent", "--promote"]),
        (["original acquisition", "--promote"], ["--owner", "original acquisition", "--promote"]),
        (["--promote", "--owner", "original acquisition"], ["--promote", "--owner", "original acquisition"]),
        (["--owner=original acquisition", "--promote"], ["--owner=original acquisition", "--promote"]),
        (["--release-intent", "--owner", "original acquisition"], ["--release-intent", "--owner", "original acquisition"]),
    ],
)
def test_capture_defaults_to_release_intent_only_without_an_owner(tmp_path: Path, arguments: list[str], expected: list[str]) -> None:
    assert capture_arguments(tmp_path, *arguments) == ["performance", "capture", "tooling/performance-release.toml", *expected]


@pytest.mark.parametrize("selection", ["default", "explicit", "external", "relative"])
def test_release_acquisition_selects_the_workflow_owner(
    tmp_path: Path, selection: str, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    root = tmp_path / "checkout"
    root.mkdir()
    copy_repo_files(root, *PYTHON_ENV_FILES, "tooling/performance-release.toml")
    (root / "Cargo.toml").write_text('[package]\nname = "la-stack"\nversion = "0.5.42"\n', encoding="utf-8")
    monkeypatch.delenv("RRT_RELEASE_ACQUISITION", raising=False)
    original = tmp_path / "original acquisition"
    if selection == "explicit":
        declaration = root / "tooling/performance-release.toml"
        source = declaration.read_text(encoding="utf-8")
        declaration.write_text(
            source.replace('mode = "infer-release"', 'mode = "explicit"\ncurrent = "v0.5.41"\nbaseline = "v0.5.40"'), encoding="utf-8", newline="\n"
        )
    elif selection != "default":
        monkeypatch.setenv("RRT_RELEASE_ACQUISITION", str(original) if selection == "external" else "relative")

    # Exercise the recipe and RRT owner selection without registry reads or publishing a report.
    arguments = capture_arguments(root)
    monkeypatch.setattr("research_repo_tools.dependency_provenance.check_release_dependencies", lambda *_args, **_kwargs: ())
    monkeypatch.setattr("research_repo_tools.candidate_handoff.capture_candidate_handoff", lambda *_args, **_kwargs: (None, "a" * 64, "b" * 64))
    status = main(["--root", str(root), *arguments])
    captured = capsys.readouterr()
    if selection == "relative":
        assert status != 0
        assert "must identify the original absolute acquisition directory" in captured.err
    else:
        assert status == 0, captured.err
        tag = "v0.5.41" if selection == "explicit" else "v0.5.42"
        expected = original if selection == "external" else handoff_directory(root, "acgetchell/la-stack", tag) / "acquisition"
        assert json.loads(captured.out)["owner_directory"] == str(expected)
        assert not expected.exists()
