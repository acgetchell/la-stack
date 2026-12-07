"""Check that acquisition and the shared release workflow select the same handoff."""

import os
import sys
from pathlib import Path

import pytest
from research_repo_tools.process import run_command
from research_repo_tools.release_backup import handoff_directory

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize("selection", ["default", "external", "relative"])
def test_release_acquisition_selects_the_workflow_owner(tmp_path: Path, selection: str) -> None:
    root = tmp_path / "checkout"
    root.mkdir()
    for name in ("pyproject.toml", "uv.lock", ".python-version"):
        (root / name).write_bytes((ROOT / name).read_bytes())
    (root / "tooling").mkdir()
    (root / "tooling/performance-release.toml").write_bytes((ROOT / "tooling/performance-release.toml").read_bytes())
    (root / "Cargo.toml").write_text('[package]\nname = "la-stack"\nversion = "0.5.42"\n', encoding="utf-8")
    environment = os.environ | {"UV_NO_SYNC": "1", "UV_PROJECT_ENVIRONMENT": sys.prefix}
    environment.pop("RRT_RELEASE_ACQUISITION", None)
    original = tmp_path / "original acquisition"
    if selection != "default":
        environment["RRT_RELEASE_ACQUISITION"] = str(original) if selection == "external" else "relative"
    result = run_command(
        "just", ["--justfile", str(ROOT / "justfile"), "--working-directory", str(root), "_performance-owner"], cwd=root, env=environment, check=False
    )
    if selection == "relative":
        assert result.returncode != 0
        assert "must identify the original absolute acquisition directory" in result.stderr
    else:
        assert result.returncode == 0, result.stderr
        expected = handoff_directory(root, "acgetchell/la-stack", "v0.5.42") / "acquisition" if selection == "default" else original
        assert result.stdout == str(expected)
        assert not expected.exists()
