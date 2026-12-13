"""Consumer policy and authored history against the installed published CLI."""

import tomllib
from typing import TYPE_CHECKING

from research_repo_tools.cli import main
from research_repo_tools.just_inspect import dry_run, inspect_justfile

from tests.tooling.support_checkout import REPO_ROOT as ROOT, copy_repo_files, fixture_git, isolate_git_environment

if TYPE_CHECKING:
    from pathlib import Path

    import pytest


def test_consumer_changelog_policy_uses_the_shared_formatter() -> None:
    """Retain la-stack's repository, formatter and authored-body policy."""
    manifest = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert manifest["tool"]["research-repo-tools"]["changelog"] == {
        "owner": "acgetchell",
        "repository": "la-stack",
        "formatter": "changelog-rumdl.toml",
        "dependency-bodies": "preserve",
        "date-source": "citation",
        "citation": "CITATION.cff",
    }
    assert not (ROOT / "cliff.toml").exists()


def test_fixture_git_ignores_an_inherited_checkout(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    decoy = tmp_path / "decoy"
    target = tmp_path / "target"
    for root in (decoy, target):
        root.mkdir()
        fixture_git(root, "init", "--quiet")
        fixture_git(root, "commit", "--quiet", "--allow-empty", "-m", root.name)
    head = fixture_git(decoy, "rev-parse", "HEAD")
    index = decoy / ".git/index"
    original = index.read_bytes()
    with monkeypatch.context() as environment:
        environment.setenv("GIT_DIR", str(decoy / ".git"))
        environment.setenv("GIT_WORK_TREE", str(decoy))
        environment.setenv("GIT_INDEX_FILE", str(index))
        isolate_git_environment(environment)
        (target / "new").write_bytes(b"fixture")
        fixture_git(target, "add", "new")
        fixture_git(target, "commit", "--quiet", "-m", "fixture")
        fixture_git(target, "tag", "fixture")
    assert fixture_git(target, "show", "fixture:new") == "fixture"
    assert fixture_git(decoy, "rev-parse", "HEAD") == head
    assert fixture_git(decoy, "tag") == ""
    assert index.read_bytes() == original


def test_consumer_generation_preserves_an_authored_dependency_note(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]) -> None:
    """Exercise the installed CLI with la-stack's actual formatter and policy."""
    copy_repo_files(tmp_path, "pyproject.toml", "changelog-rumdl.toml", ".python-version", "rust-toolchain.toml")
    fixture_git(tmp_path, "init", "--quiet")
    fixture_git(tmp_path, "commit", "--quiet", "--allow-empty", "-m", "feat: initial history")
    fixture_git(tmp_path, "tag", "v0.4.5")
    note = "Read [release notes](https://github.com/astral-sh/ruff/compare/0.16.1...0.16.2) before changing `Vector<D>` checks."
    fixture_git(tmp_path, "commit", "--quiet", "--allow-empty", "-m", f"chore(deps-dev): bump ruff\n\n{note}")
    (tmp_path / "CHANGELOG.md").write_text("# Changelog\n\n## [0.4.5] - 2000-01-02\n\n- Historical date.\n", encoding="utf-8")
    citation = tmp_path / "CITATION.cff"
    citation.write_text('version: "0.4.6"\ndate-released: 2000-02-29\n', encoding="utf-8")
    original_citation = citation.read_bytes()
    monkeypatch.chdir(tmp_path)
    changelog = tmp_path / "CHANGELOG.md"
    historical = changelog.read_bytes()
    assert main(["changelog", "generate", "--tag", "v0.4.6", "--dry-run"]) == 0
    assert "## [0.4.6] - 2000-02-29" in capsys.readouterr().out
    assert changelog.read_bytes() == historical
    assert citation.read_bytes() == original_citation
    assert main(["changelog", "generate", "--tag", "v0.4.6"]) == 0
    generated = (tmp_path / "CHANGELOG.md").read_text(encoding="utf-8")
    assert "### Dependencies" in generated
    assert note in generated
    assert "## [0.4.6] - 2000-02-29" in generated
    assert "## [0.4.5] - 2000-01-02" in generated
    assert main(["changelog", "generate", "--tag", "v0.4.6"]) == 0
    assert (tmp_path / "CHANGELOG.md").read_text(encoding="utf-8") == generated
    assert citation.read_bytes() == original_citation


def test_consumer_recipes_and_retained_history(capsys: pytest.CaptureFixture[str]) -> None:
    """Native recipes delegate generation and all historical notes remain readable."""
    recipes = inspect_justfile(ROOT)
    assert recipes.aliases == {}
    assert "changelog-release" in recipes.recipes
    implicit = dry_run(ROOT, "changelog-release", ["v0.5.1"]).stderr
    explicit = dry_run(ROOT, "changelog-release", ["v0.5.1", "2000-02-29"]).stderr
    assert "changelog generate --tag 'v0.5.1'" in implicit
    assert "--date" not in implicit
    assert "changelog generate --tag 'v0.5.1' --date '2000-02-29'" in explicit
    result = dry_run(ROOT, "changelog-preview", ["--tag", "v0.4.7", "--date", "2026-10-09"])
    assert 'research-repo-tools changelog generate --dry-run "$@"' in result.stderr
    assert main(["--root", str(ROOT), "changelog", "check"]) == 0
    for tag in ("v0.1.0", "v0.2.0", "v0.3.0", "v0.4.6"):
        assert main(["--root", str(ROOT), "changelog", "notes", tag]) == 0
        assert capsys.readouterr().out.strip()
