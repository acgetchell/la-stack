"""Installed preparation saves independent assertions and rejects stale inputs."""

import os
import stat
import subprocess
from collections import ChainMap
from datetime import UTC, datetime
from typing import TYPE_CHECKING

import pytest
from research_repo_tools import performance_release
from research_repo_tools.cli import main
from research_repo_tools.just_inspect import dry_run
from research_repo_tools.process import run_command, run_git_command
from research_repo_tools.releases import PublishedRelease

from tests.tooling.support_checkout import REPO_ROOT as ROOT, copy_repo_files, fixture_git, installed_python_env, use_paired_release

if TYPE_CHECKING:
    from pathlib import Path

INPUTS = "target/bench-reports/public/release-inputs.json"


@pytest.fixture
def consumer(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    root = tmp_path / "consumer with spaces"
    root.mkdir()
    (root / "Cargo.toml").write_text('[package]\nname = "fixture"\nversion = "0.6.2"\n', encoding="utf-8")
    (root / ".gitignore").write_bytes(b"/target/\n")
    copy_repo_files(root, "tooling/measurements/full.toml", "tooling/performance-release.toml")
    use_paired_release(root)
    fixture_git(root, "init", "--quiet")
    for tag in ("v0.5.4", "v0.6.0", "v0.6.1", "head"):
        release = "0.6.2" if tag == "head" else tag.removeprefix("v")
        (root / "Cargo.toml").write_text(f'[package]\nname = "fixture"\nversion = "{release}"\n', encoding="utf-8", newline="\n")
        fixture_git(root, "add", "Cargo.toml")
        fixture_git(root, "commit", "--allow-empty", "--quiet", "-m", tag)
        if tag != "head":
            fixture_git(root, "tag", tag)
    monkeypatch.chdir(root)
    return root


def settings(root: Path) -> performance_release.PerformanceRelease:
    return performance_release.load_performance_release(root, "tooling/performance-release.toml")


def releases(monkeypatch: pytest.MonkeyPatch, *tags: str) -> None:
    history = tuple(PublishedRelease(tag, datetime(2026, 10, index, tzinfo=UTC)) for index, tag in enumerate(tags, start=1))
    monkeypatch.setattr(performance_release, "published_releases", lambda _root, **_kwargs: history)


@pytest.mark.parametrize("published", [False, True])
def test_preparation_resolves_prospective_head_or_publication_order(
    consumer: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], published: bool
) -> None:
    current = "v0.6.1" if published else "v0.6.2"
    (consumer / "Cargo.toml").write_text(f'[package]\nname = "fixture"\nversion = "{current[1:]}"\n', encoding="utf-8")
    releases(monkeypatch, *(("v0.6.0", "v0.6.1") if published else ("v0.6.1", "v0.6.0")))
    before = run_git_command(["--no-pager", "show-ref"], cwd=consumer).stdout
    assert main(["performance", "prepare", "tooling/performance-release.toml"]) == 0
    assert f"Saved preparation: {INPUTS}" in capsys.readouterr().out
    record = performance_release.load_preparation(consumer, settings(consumer))
    assert record.identities == {
        "current": (current, run_git_command(["--no-pager", "rev-parse", "v0.6.1" if published else "HEAD"], cwd=consumer).stdout.strip()),
        "baseline": ("v0.6.0", run_git_command(["--no-pager", "rev-parse", "v0.6.0"], cwd=consumer).stdout.strip()),
    }
    assert run_git_command(["--no-pager", "show-ref"], cwd=consumer).stdout == before
    assert not (consumer / settings(consumer).payload).exists()
    assert not (consumer / settings(consumer).manifest).exists()


@pytest.mark.parametrize("failure", ["empty-history", "provider", "missing-tag", "old-release"])
def test_failed_preparation_never_writes_partial_assertions(
    consumer: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], failure: str
) -> None:
    releases(monkeypatch, *(() if failure == "empty-history" else ("v0.5.4" if failure == "old-release" else "v0.6.1",)))
    if failure == "missing-tag":
        fixture_git(consumer, "tag", "-d", "v0.6.1")
    if failure == "provider":

        def unavailable(*_args: object, **_kwargs: object) -> tuple[PublishedRelease, ...]:
            raise subprocess.CalledProcessError(1, ["gh", "release", "list"], stderr="provider unavailable")

        monkeypatch.setattr(performance_release, "published_releases", unavailable)
    assert main(["performance", "prepare", "tooling/performance-release.toml"]) == 1
    assert not (consumer / INPUTS).exists()
    expected = {
        "empty-history": "a published stable release is required",
        "provider": "provider unavailable",
        "missing-tag": "refs/tags/v0.6.1^{commit}",
        "old-release": "requires v0.6.0 or newer",
    }
    assert expected[failure] in capsys.readouterr().err


@pytest.mark.parametrize("changed", ["head", "baseline", "declaration", "package"])
def test_readme_rejects_stale_preparation_before_publication(consumer: Path, monkeypatch: pytest.MonkeyPatch, changed: str) -> None:
    releases(monkeypatch, "v0.6.1")
    performance_release.prepare_performance(consumer, settings(consumer))
    if changed == "head":
        fixture_git(consumer, "commit", "--allow-empty", "--quiet", "-m", "later")
    elif changed == "baseline":
        fixture_git(consumer, "tag", "--force", "v0.6.1", "HEAD")
    elif changed == "declaration":
        path = consumer / "tooling/measurements/full.toml"
        path.write_bytes(path.read_bytes() + b"\n# changed\n")
    else:
        (consumer / "Cargo.toml").write_bytes(b'[package]\nname="fixture"\nversion="0.6.3"\n')
    monkeypatch.setattr(performance_release, "published_releases", lambda *_args, **_kwargs: pytest.fail("README must not rediscover"))
    with pytest.raises(ValueError, match="stale preparation"):
        performance_release.load_readme_plan(consumer, settings(consumer))


@pytest.mark.parametrize("record", [None, "{"], ids=["missing", "invalid-json"])
def test_invalid_preparation_stops_before_readme_and_measurement(consumer: Path, record: str | None, capsys: pytest.CaptureFixture[str]) -> None:
    path = consumer / INPUTS
    expected = repr(str(path))
    if record is not None:
        path.parent.mkdir(parents=True)
        path.write_text(record, encoding="utf-8")
        expected = "invalid performance preparation"
    for command in ("readme", "release"):
        assert main(["performance", command, "tooling/performance-release.toml"]) == 1
        assert expected in capsys.readouterr().err
    assert not (consumer / settings(consumer).payload).exists()
    assert not (consumer / settings(consumer).manifest).exists()


@pytest.mark.parametrize("owner_kind", ["directory", "file"])
def test_fresh_acquisition_preserves_existing_owner_with_recovery_guidance(
    consumer: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], owner_kind: str
) -> None:
    releases(monkeypatch, "v0.6.1")
    performance_release.prepare_performance(consumer, settings(consumer))
    owner = consumer.parent / "independent owner"
    if owner_kind == "directory":
        owner.mkdir()
    retained = owner / "preparation.json" if owner_kind == "directory" else owner
    original = b"original owner bytes\r\n\xff"
    retained.write_bytes(original)
    monkeypatch.setattr(
        "research_repo_tools.performance_acquisition.measure_and_retain", lambda *_args, **_kwargs: pytest.fail("existing owner started acquisition")
    )
    assert main(["performance", "release", "tooling/performance-release.toml", "--owner", str(owner), "--checkpoint", "target/checkpoint"]) == 1
    diagnostic = capsys.readouterr().err
    assert ("use performance capture" if owner_kind == "directory" else "not a directory") in diagnostic
    assert retained.read_bytes() == original
    if owner_kind == "directory":
        assert list(owner.iterdir()) == [retained]
    assert not (consumer / "target/checkpoint").exists()


@pytest.mark.parametrize("retained", ["payload", "manifest", "owner", "checkpoint"])
def test_fresh_recipe_preserves_configured_acquisition(consumer: Path, tmp_path: Path, retained: str) -> None:
    (consumer / "justfile").write_bytes((ROOT / "justfile").read_bytes())
    config = consumer / "tooling/performance-release.toml"
    config.write_bytes(config.read_bytes().replace(b"target/bench-reports", b"target/successor series"))
    plan = settings(consumer)
    owner = tmp_path / "external owner"
    env = installed_python_env(RRT_RELEASE_ACQUISITION=str(owner), GIT_ALLOW_PROTOCOL="file")
    prior = consumer / "target/bench-reports/full/run.json"
    prior.parent.mkdir(parents=True)
    prior.write_bytes(b"prior series")
    preparation = consumer / plan.preparation
    preparation.parent.mkdir(parents=True)
    preparation.write_bytes(b"original preparation")
    checkpoint = consumer / "target/custom checkpoint"
    retained_paths = {
        "owner": owner / "run.json",
        "payload": consumer / plan.payload,
        "manifest": consumer / plan.manifest,
        "checkpoint": checkpoint / "journal",
    }
    target = retained_paths[retained]
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(b"retained bytes")
    # Run the installed prepare command against the fixture. Retained inputs must stop it before its tag fetch.
    command = ["--no-deps", "--set", "_run", "", "performance-release", "human", "300", "target/custom checkpoint"]
    result = run_command("just", command, cwd=consumer, env=env, check=False)
    assert result.returncode == 1, result.stderr
    existing = target.parent if retained in {"owner", "checkpoint"} else target
    assert f"existing acquisition at {existing}" in result.stderr
    assert "resume or capture the original" in result.stderr
    assert prior.read_bytes() == b"prior series"
    assert target.read_bytes() == b"retained bytes"
    assert preparation.read_bytes() == b"original preparation"


def test_release_prepares_before_measurement_and_readme_remains_separate() -> None:
    preparation = dry_run(ROOT, "performance-prepare").stderr
    runner = "uv run --locked --no-sync --no-python-downloads research-repo-tools toolchain run -- "
    assert f'{runner}uv run --locked --no-sync research-repo-tools performance prepare tooling/performance-release.toml "$@"' in preparation
    assert "git fetch" not in preparation
    measurement = dry_run(ROOT, "performance-release").stderr
    assert measurement.count("--allow-git-mutations") == 1
    assert measurement.count("performance prepare tooling/performance-release.toml --fetch-tags --allow-git-mutations") == 1
    assert measurement.count("--release-intent") == 2
    assert measurement.count("research-repo-tools performance release tooling/performance-release.toml --release-intent") == 1
    assert measurement.index("performance prepare") < measurement.index("research-repo-tools performance release")
    assert "performance readme" not in measurement
    assert "--progress 'human' --progress-cadence '300'" in measurement
    captured = dry_run(ROOT, "performance-release", ["json", "60"]).stderr
    assert "--progress 'json' --progress-cadence '60'" in captured
    assert captured.count("research-repo-tools performance release") == 1
    publication = dry_run(ROOT, "performance-readme").stderr
    assert "performance readme tooling/performance-release.toml" in publication
    assert "performance measure" not in publication
    assert "performance prepare" not in publication
    assert "performance release" not in publication


@pytest.mark.parametrize(
    ("mode", "failed_phase"),
    [("fresh", "none"), ("fresh", "prepare"), ("fresh", "release"), ("resume", "none"), ("resume", "release")],
)
def test_release_recipe_stops_on_failure_without_publishing_readme(tmp_path: Path, failed_phase: str, mode: str) -> None:
    """Execute the real Bash recipe with a bounded CLI substitute, never fetching or timing."""
    root = tmp_path / "release with spaces"
    root.mkdir()
    directory = tmp_path / "fixture bin"
    directory.mkdir()
    launcher = directory / "uv"
    launcher.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        'printf "%s\\0" "$@" >> "$PERFORMANCE_COMMAND_LOG"\n'
        'printf "\\0" >> "$PERFORMANCE_COMMAND_LOG"\n'
        'while (( $# )) && [[ "$1" != performance ]]; do shift; done\n'
        'if [[ "$2" == "$PERFORMANCE_FAIL_PHASE" ]]; then\n'
        '    printf "fixture %s failure\\n" "$PERFORMANCE_FAIL_PHASE" >&2\n'
        "    exit 7\n"
        "fi\n",
        encoding="utf-8",
        newline="\n",
    )
    launcher.chmod(launcher.stat().st_mode | stat.S_IXUSR)
    log = root / "commands.log"
    result = run_command(
        "just",
        [
            "--no-deps",
            "--justfile",
            str(ROOT / "justfile"),
            "--working-directory",
            str(root),
            "performance-release",
            "human",
            "300",
            "target/custom checkpoint",
            mode,
        ],
        cwd=root,
        env=ChainMap(
            {
                "PATH": f"{directory}{os.pathsep}{os.environ['PATH']}",
                "PERFORMANCE_COMMAND_LOG": str(log),
                "PERFORMANCE_FAIL_PHASE": failed_phase,
            },
            os.environ,
        ),
        check=False,
    )
    # All arguments here are nonempty. A second NUL terminates each command.
    recorded = log.read_bytes().decode("utf-8")
    assert recorded.endswith("\0\0")
    commands = [command.split("\0") for command in recorded[:-2].split("\0\0")]
    # Preparation and acquisition must observe the same managed Cargo cache.
    for command in commands:
        assert command[:9] == ["run", "--locked", "--no-sync", "--no-python-downloads", "research-repo-tools", "toolchain", "run", "--", "uv"]
    phases = [command[command.index("performance") + 1 :] for command in commands]
    expected = (
        [
            [
                "prepare",
                "tooling/performance-release.toml",
                "--fetch-tags",
                "--allow-git-mutations",
                "--release-intent",
                "--checkpoint",
                "target/custom checkpoint",
            ]
        ]
        if mode == "fresh"
        else []
    )
    if failed_phase != "prepare":
        expected.append(
            [
                "release",
                "tooling/performance-release.toml",
                "--release-intent",
                "--progress",
                "human",
                "--progress-cadence",
                "300",
                "--checkpoint",
                "target/custom checkpoint",
            ]
            + (["--resume"] if mode == "resume" else [])
        )
    assert phases == expected
    status = 0 if failed_phase == "none" else 7
    assert result.returncode == status, result.stderr
    if status:
        assert f"fixture {failed_phase} failure" in result.stderr
    assert f"exit {status}" in (root / "target/bench-reports/public/runtime.txt").read_text(encoding="utf-8")
