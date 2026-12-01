"""Consumer integration with the published review CLI; no live CodeRabbit calls."""

import json
import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest
from research_repo_tools.just_inspect import inspect_justfile
from research_repo_tools.process import run_command

REPO_ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture
def consumer(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Import actual recipes and configuration into isolated Git history."""
    root = tmp_path / "consumer with spaces"
    root.mkdir()
    for name in ("pyproject.toml", "uv.lock", "AGENTS.md", ".coderabbit.yaml"):
        shutil.copyfile(REPO_ROOT / name, root / name)
    (root / "recipes.just").write_text(f"import '{(REPO_ROOT / 'justfile').as_posix()}'\n", encoding="utf-8")
    monkeypatch.setenv("GIT_CONFIG_GLOBAL", os.devnull)
    monkeypatch.setenv("GIT_CONFIG_NOSYSTEM", "1")
    run_command("git", ["--no-pager", "init", "--quiet", "--initial-branch=main"], cwd=root)
    run_command(
        "git",
        ["--no-pager", "-c", "user.name=Review fixture", "-c", "user.email=fixture@example.invalid", "commit", "--quiet", "--allow-empty", "-m", "fixture"],
        cwd=root,
    )
    head = run_command("git", ["--no-pager", "rev-parse", "HEAD"], cwd=root).stdout.strip()
    run_command("git", ["--no-pager", "update-ref", "refs/remotes/origin/main", head], cwd=root)
    run_command("git", ["--no-pager", "remote", "add", "origin", str(root)], cwd=root)
    return root


@pytest.fixture
def stub(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Shadow the service executable on all supported platforms."""
    directory = tmp_path / "bin"
    directory.mkdir()
    script = directory / "stub.py"
    script.write_text(
        "import json, os, subprocess, sys\n"
        "if sys.argv[1:] == ['--version']:\n"
        "    print('0.7.7')\n"
        "    sys.exit(0)\n"
        "print(json.dumps({'type': 'fixture_arguments', 'arguments': sys.argv[1:]}))\n"
        "print('fixture diagnostic', file=sys.stderr)\n"
        "status = int(os.environ.get('REVIEW_STUB_STATUS', '0'))\n"
        "if status == 0 and os.environ.get('REVIEW_STUB_COMPLETE', '1') == '1':\n"
        "    result = {'type': 'complete', 'status': 'review_completed', 'findings': 0, 'reviewedFiles': ['AGENTS.md']}\n"
        "    if os.environ.get('REVIEW_STAGED_FIXTURE'):\n"
        "        result['reviewedFiles'] = subprocess.check_output(['git', 'diff', '--cached', '--name-only'], text=True).splitlines()\n"
        "    if skipped := os.environ.get('REVIEW_SKIPPED_FIXTURE'):\n"
        "        result['unreviewedFiles'] = [{'path': skipped, 'reason': 'diff_too_large'}]\n"
        "    print(json.dumps(result))\n"
        "sys.exit(status)\n",
        encoding="utf-8",
    )
    if os.name == "nt":
        launcher = directory / "coderabbit.cmd"
        launcher.write_text(f"@echo off\n{subprocess.list2cmdline([sys.executable, str(script)])} %*\n", encoding="utf-8")
    else:
        launcher = directory / "coderabbit"
        launcher.write_text(f"#!{sys.executable}\n{script.read_text(encoding='utf-8')}", encoding="utf-8")
        launcher.chmod(launcher.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", f"{directory}{os.pathsep}{os.environ['PATH']}")
    return launcher


def recipe(root: Path, *args: str) -> subprocess.CompletedProcess[str]:
    """Execute the imported adapter with the installed locked package."""
    return run_command(
        "just",
        ["--justfile", str(root / "recipes.just"), "--working-directory", str(root), *args],
        cwd=root,
        env=os.environ | {"UV_NO_SYNC": "1", "UV_PROJECT_ENVIRONMENT": sys.prefix},
        check=False,
    )


@pytest.mark.parametrize(
    ("args", "scope"),
    [(("review",), "--base=origin/main"), (("review", "HEAD"), "--base=HEAD"), (("review-uncommitted",), "--uncommitted")],
)
def test_actual_recipes_forward_scopes_and_consumer_instructions(consumer: Path, stub: Path, args: tuple[str, ...], scope: str) -> None:
    """Both scopes use structured output, untracked inputs, and consumer instructions."""
    before = run_command("git", ["--no-pager", "show-ref"], cwd=consumer).stdout
    result = recipe(consumer, *args)
    assert result.returncode == 0, result.stderr
    arguments, completion, outcome = [json.loads(line) for line in result.stdout.splitlines()]
    assert arguments["type"] == "fixture_arguments"
    assert arguments["arguments"] == [
        "review",
        "--agent",
        "--include-untracked",
        scope,
        "--config",
        str(consumer / "AGENTS.md"),
        str(consumer / ".coderabbit.yaml"),
    ]
    assert completion == {"type": "complete", "status": "review_completed", "findings": 0, "reviewedFiles": ["AGENTS.md"]}
    assert outcome == {
        "type": "rrt_review_result",
        "schema": "research-repo-tools/review-result/v1",
        "status": "completed",
        "findings": 0,
        "reviewed_files": ["AGENTS.md"],
        "reused": False,
        "skipped": False,
    }
    assert "fixture diagnostic" in result.stderr
    assert run_command("git", ["--no-pager", "show-ref"], cwd=consumer).stdout == before


@pytest.mark.parametrize("status", [7, 130])
def test_service_failures_and_interruption_status_reach_just(consumer: Path, stub: Path, monkeypatch: pytest.MonkeyPatch, status: int) -> None:
    monkeypatch.setenv("REVIEW_STUB_STATUS", str(status))
    result = recipe(consumer, "review-uncommitted")
    assert result.returncode == status
    assert f"exit code {status}" in result.stderr
    assert "fixture diagnostic" in result.stderr


def test_successful_exit_without_completion_is_rejected(consumer: Path, stub: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("REVIEW_STUB_COMPLETE", "0")
    result = recipe(consumer, "review-uncommitted")
    assert result.returncode == 1
    arguments, outcome = [json.loads(line) for line in result.stdout.splitlines()]
    assert arguments["type"] == "fixture_arguments"
    assert outcome == {
        "type": "rrt_review_result",
        "schema": "research-repo-tools/review-result/v1",
        "status": "failed",
        "reason": "CodeRabbit exited without a completion event",
    }
    assert outcome["reason"] in result.stderr


def test_projected_branch_review_keeps_siblings_and_blocks_a_provider_skip(consumer: Path, stub: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Exercise the documented projection on disposable history with a real multi-megabyte run."""

    def git(*args: str) -> str:
        return run_command("git", ["--no-pager", "-c", "user.name=Fixture", "-c", "user.email=fixture@example.invalid", *args], cwd=consumer).stdout.strip()

    git("add", ".")
    git("commit", "--quiet", "-m", "consumer configuration")
    base = git("rev-parse", "HEAD")
    large_runs = [path for path in (REPO_ROOT / "docs/performance-runs/runs").glob("*/run.json") if path.stat().st_size > 1024 * 1024]
    assert large_runs, "review projection needs a retained run larger than 1 MiB"
    source = min(large_runs, key=lambda path: path.stat().st_size)
    raw = source.relative_to(REPO_ROOT)
    report = raw.with_name("report.md")
    assert "docs/performance" not in (consumer / ".coderabbit.yaml").read_text(encoding="utf-8")
    (consumer / raw).parent.mkdir(parents=True)
    shutil.copyfile(source, consumer / raw)
    shutil.copyfile(REPO_ROOT / report, consumer / report)
    note = Path("docs/performance.md")
    (consumer / note).write_text("Retained scientific interpretation.\n", encoding="utf-8")
    git("add", ".")
    git("commit", "--quiet", "-m", "release preparation")
    preparation = git("rev-parse", "HEAD")
    git("switch", "--quiet", "--detach", base)
    git("restore", f"--source={preparation}", "--staged", "--worktree", "--", ":/")
    git("--literal-pathspecs", "restore", f"--source={base}", "--staged", "--worktree", "--", raw.as_posix())
    git("diff", "--cached", "--quiet", preparation, "--", ".", f":(top,exclude,literal){raw.as_posix()}")
    git("--literal-pathspecs", "diff", "--cached", "--quiet", base, "--", raw.as_posix())
    git("diff", "--quiet")
    assert git("ls-files", "--others", "--exclude-standard") == ""
    monkeypatch.setenv("REVIEW_STAGED_FIXTURE", "1")
    result = recipe(consumer, "review", base)
    assert result.returncode == 0, result.stderr
    assert set(json.loads(result.stdout.splitlines()[-1])["reviewed_files"]) == {note.as_posix(), report.as_posix()}
    monkeypatch.setenv("REVIEW_SKIPPED_FIXTURE", report.as_posix())
    incomplete = recipe(consumer, "review", base)
    assert incomplete.returncode != 0
    assert report.as_posix() in incomplete.stderr


def test_shell_metacharacters_are_passed_as_one_rejected_base(consumer: Path, stub: Path) -> None:
    result = recipe(consumer, "review", "HEAD'; echo INJECTION_EXECUTED; #")
    assert result.returncode != 0
    assert "review base must be" in result.stderr
    assert result.stdout == ""


def test_reviews_are_discoverable_and_outside_routine_gates() -> None:
    surface = inspect_justfile(REPO_ROOT).recipes
    help_text = run_command("just", [], cwd=REPO_ROOT).stdout
    listed = run_command("just", ["--list"], cwd=REPO_ROOT).stdout
    for name in ("review", "review-uncommitted"):
        assert name in help_text
        assert name in listed
        assert not surface[name]["dependencies"]
    for gate in ("check", "ci", "setup", "update"):
        pending = [gate]
        seen: set[str] = set()
        while pending:
            name = pending.pop()
            if name in seen:
                continue
            seen.add(name)
            pending.extend(dependency["recipe"] for dependency in surface[name]["dependencies"])
        assert not {"review", "review-uncommitted"} & seen
