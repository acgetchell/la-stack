"""Build disposable consumer checkouts from the repository under test."""

import os
import shutil
import sys
import tomllib
from collections import ChainMap
from pathlib import Path
from typing import TYPE_CHECKING

import tomli_w
from research_repo_tools.process import run_command

if TYPE_CHECKING:
    import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
PYTHON_ENV_FILES = ("pyproject.toml", "uv.lock", ".python-version")


def isolate_git_environment(monkeypatch: pytest.MonkeyPatch) -> None:
    """Remove local Git routing, hook and configuration overrides from fixture processes."""
    # Git exports these variables to hooks. A child cwd alone cannot override them.
    for key in (
        "GIT_DIR",
        "GIT_COMMON_DIR",
        "GIT_WORK_TREE",
        "GIT_IMPLICIT_WORK_TREE",
        "GIT_INDEX_FILE",
        "GIT_OBJECT_DIRECTORY",
        "GIT_ALTERNATE_OBJECT_DIRECTORIES",
        "GIT_CONFIG",
        "GIT_CONFIG_COUNT",
        "GIT_CONFIG_PARAMETERS",
        "GIT_TEMPLATE_DIR",
        "GIT_GRAFT_FILE",
        "GIT_NO_REPLACE_OBJECTS",
        "GIT_REPLACE_REF_BASE",
        "GIT_PREFIX",
        "GIT_SHALLOW_FILE",
        "GIT_NAMESPACE",
    ):
        monkeypatch.delenv(key, raising=False)
    monkeypatch.setenv("GIT_CONFIG_GLOBAL", os.devnull)
    monkeypatch.setenv("GIT_CONFIG_NOSYSTEM", "1")


def installed_python_env(**overrides: str) -> ChainMap[str, str]:
    """Layer command overrides and the installed uv environment over the parent environment."""
    return ChainMap(overrides, {"UV_NO_SYNC": "1", "UV_PROJECT_ENVIRONMENT": sys.prefix}, os.environ)


def copy_repo_files(destination: Path, *names: str | Path) -> None:
    """Copy the selected repository-relative files byte for byte into a fixture."""
    for name in names:
        target = destination / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(REPO_ROOT / name, target)


def use_paired_release(root: Path) -> None:
    """Use the diagnostic pair for tests of the pre-series publication workflow."""
    path = root / "tooling/performance-release.toml"
    release = tomllib.loads(path.read_text(encoding="utf-8"))
    release.update(measurement="tooling/measurements/full.toml", order="published")
    path.write_text(tomli_w.dumps(release), encoding="utf-8", newline="\n")


def fixture_git(root: Path, *args: str) -> str:
    """Run Git in a fixture with an explicit author and unsigned commits and tags."""
    return run_command(
        "git",
        ["--no-pager", "-c", "user.name=Fixture", "-c", "user.email=fixture@example.invalid", "-c", "commit.gpgsign=false", "-c", "tag.gpgsign=false", *args],
        cwd=root,
    ).stdout.strip()
