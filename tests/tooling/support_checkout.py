"""Build disposable consumer checkouts from the repository under test."""

import os
import shutil
import sys
from collections import ChainMap
from pathlib import Path

from research_repo_tools.process import run_command

REPO_ROOT = Path(__file__).resolve().parents[2]
PYTHON_ENV_FILES = ("pyproject.toml", "uv.lock", ".python-version")


def installed_python_env(**overrides: str) -> ChainMap[str, str]:
    """Layer command overrides and the installed uv environment over the parent environment."""
    return ChainMap(overrides, {"UV_NO_SYNC": "1", "UV_PROJECT_ENVIRONMENT": sys.prefix}, os.environ)


def copy_repo_files(destination: Path, *names: str | Path) -> None:
    """Copy the selected repository-relative files byte for byte into a fixture."""
    for name in names:
        target = destination / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(REPO_ROOT / name, target)


def fixture_git(root: Path, *args: str) -> str:
    """Run Git in a fixture with an explicit author and unsigned commits and tags."""
    return run_command(
        "git",
        ["--no-pager", "-c", "user.name=Fixture", "-c", "user.email=fixture@example.invalid", "-c", "commit.gpgsign=false", "-c", "tag.gpgsign=false", *args],
        cwd=root,
    ).stdout.strip()
