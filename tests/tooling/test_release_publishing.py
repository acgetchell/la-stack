"""Exercise la-stack's published release contract without credentials or uploads."""

import json
import os
import runpy
import shlex
import subprocess
import sys
import tomllib
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest
import yaml
from research_repo_tools import changelog, config, dependency_provenance, registry, release_publishing
from research_repo_tools.cli import main
from research_repo_tools.just_inspect import dry_run
from research_repo_tools.release_assets import ReleaseTarget, serialize_release_target

from tests.tooling.support_evidence import install_clean_checkout, run_bash_fixture

REPO_ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = REPO_ROOT / ".github/workflows/publish-crates.yml"
SHA = "a" * 40
POLICY = config.load(root=REPO_ROOT)
VERSION = tomllib.loads((REPO_ROOT / "Cargo.toml").read_text(encoding="utf-8"))["package"]["version"]
TAG = f"v{VERSION}"
CHECKS = ("build (ubuntu-latest)", "build (macos-latest)", "build (windows-latest)", "Clippy SARIF Analysis", "Repository Rule SARIF Analysis")


def test_publishing_policy_requires_native_scientific_gates_and_the_criterion_asset() -> None:
    assert POLICY.release.published_dependencies == ("research-repo-tools",)
    assert POLICY.publishing is not None
    assert (POLICY.publishing.registry, POLICY.publishing.package, POLICY.publishing.repository) == ("crates-io", "la-stack", "acgetchell/la-stack")
    assert tuple((check.name, check.app_id) for check in POLICY.publishing.required_checks) == tuple((name, 15368) for name in CHECKS)
    assert POLICY.publishing.required_assets == ("la-stack-{version}.crate", "la-stack-v{version}-criterion-baseline.tar.gz")
    assert POLICY.publishing.expected_title == "tag"
    assert POLICY.publishing.generated_notes
    assert POLICY.publishing.require_immutable


@pytest.fixture
def release_event(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    """Supply only provider/read-only Git evidence to the installed release CLI."""
    event = {
        "action": "published",
        "repository": {"full_name": "acgetchell/la-stack"},
        "release": {"id": 42, "tag_name": TAG, "draft": False, "prerelease": False},
    }
    event_file = tmp_path / "event.json"
    event_file.write_text(json.dumps(event), encoding="utf-8")
    for key, value in {
        "GITHUB_EVENT_NAME": "release",
        "GITHUB_REPOSITORY": "acgetchell/la-stack",
        "GITHUB_SHA": SHA,
        "GITHUB_REF": f"refs/tags/{TAG}",
        "GITHUB_EVENT_PATH": str(event_file),
    }.items():
        monkeypatch.setenv(key, value)

    def git(args: list[str], **_kwargs: object) -> subprocess.CompletedProcess[str]:
        assert args in (["--no-pager", "rev-parse", "HEAD"], ["--no-pager", "status", "--porcelain", "--untracked-files=all"])
        return subprocess.CompletedProcess(args, 0, stdout=SHA if "rev-parse" in args else "", stderr="")

    checks = [
        {"id": index, "name": name, "head_sha": SHA, "app": {"id": 15368}, "status": "completed", "conclusion": "success"}
        for index, name in enumerate(CHECKS, 1)
    ]
    responses: dict[str, object] = {
        "": {"full_name": "acgetchell/la-stack", "default_branch": "main"},
        "branches/main": {"name": "main", "protected": True},
        f"compare/{SHA}...main": {"status": "identical"},
        f"commits/{SHA}/check-runs?filter=latest&per_page=100": [{"total_count": len(checks), "check_runs": checks}],
    }
    monkeypatch.setattr(release_publishing, "run_git_command", git)

    # These fixtures model a published supplier while testing native release
    # identities. Separate consumer tests exercise the real development-pin gate.
    def published(root: Path, *, packages: tuple[str, ...] | None = None) -> tuple[dependency_provenance.DependencyIdentity, ...]:
        assert root == REPO_ROOT
        assert packages == ("research-repo-tools",)
        return (dependency_provenance.DependencyIdentity("research-repo-tools", "0.2.8", "https://pypi.org/simple"),)

    monkeypatch.setattr(dependency_provenance, "check_release_dependencies", published)
    install_clean_checkout(monkeypatch, REPO_ROOT, SHA)
    monkeypatch.setattr(release_publishing, "_api", lambda _root, _repo, endpoint, **_kwargs: responses[endpoint])
    monkeypatch.setattr(release_publishing, "_remote_commit", lambda *_args: SHA)
    release = release_publishing.GitHubRelease(
        repository="acgetchell/la-stack",
        tag=TAG,
        identifier=42,
        draft=False,
        immutable=True,
        prerelease=False,
        assets=((f"la-stack-{TAG}-criterion-baseline.tar.gz", 7, 100, "digest"), (f"la-stack-{VERSION}.crate", 8, 42, "a" * 64)),
        title=TAG,
        body=changelog.notes(POLICY, TAG)[0],
    )
    monkeypatch.setattr(release_publishing, "lookup_release", lambda *_args: release)
    return {"checks": checks, "release": release}


def test_installed_gate_accepts_actual_metadata_and_required_native_results(release_event: dict[str, Any]) -> None:
    assert main(["--root", str(REPO_ROOT), "release", "gate", TAG]) == 0


@pytest.mark.parametrize("name", CHECKS)
def test_each_configured_native_check_is_required(release_event: dict[str, Any], capsys: pytest.CaptureFixture[str], name: str) -> None:
    check = next(item for item in release_event["checks"] if item["name"] == name)
    check["name"] = "unrelated check"
    assert main(["--root", str(REPO_ROOT), "release", "gate", TAG]) == 1
    diagnostic = capsys.readouterr().err
    assert f"Unmet release checks on exact commit {SHA}:" in diagnostic
    assert f"required check {name!r} (app ID 15368): missing" in diagnostic


@pytest.mark.parametrize("immutable", [True, False, None])
def test_installed_gate_requires_immutable_publication(
    release_event: dict[str, Any], monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], immutable: bool | None
) -> None:
    release = replace(release_event["release"], immutable=immutable)
    monkeypatch.setattr(release_publishing, "lookup_release", lambda *_args: release)
    assert main(["--root", str(REPO_ROOT), "release", "gate", TAG]) == (0 if immutable is True else 1)
    if immutable is not True:
        assert ("must be immutable" if immutable is False else "lifecycle fields") in capsys.readouterr().err


@pytest.mark.parametrize("mismatch", ["none", "title", "notes", "crlf"])
def test_installed_gate_checks_generated_body_and_title(
    release_event: dict[str, Any], monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], mismatch: str
) -> None:
    release = release_event["release"]
    body = release.body.replace("\n", "\r\n") if mismatch == "crlf" else "wrong" if mismatch == "notes" else release.body
    release = replace(release, title="wrong" if mismatch == "title" else TAG, body=body)
    monkeypatch.setattr(release_publishing, "lookup_release", lambda *_args: release)
    assert main(["--root", str(REPO_ROOT), "release", "gate", TAG]) == (0 if mismatch in {"none", "crlf"} else 1)
    if mismatch in {"title", "notes"}:
        assert ("release title differs" if mismatch == "title" else "release body differs") in capsys.readouterr().err


def test_release_notes_stdout_excludes_setup_diagnostics() -> None:
    # Include the dependency commands that polluted the generated notes.
    script = dry_run(REPO_ROOT, "release-notes", [TAG]).stderr
    runner = (
        "uv() {\n"
        '  if [[ "$*" == "run --locked --no-sync --no-python-downloads research-repo-tools deps check-uv" ]]; then\n'
        "    printf '%s\\n' 'fixture setup diagnostic'\n"
        '  elif [[ "$*" == "sync --locked --group dev" ]]; then\n'
        "    return 0\n"
        "  else\n"
        '    [[ "$1 $2 $3 $4 $5" == "run --locked --group dev research-repo-tools" ]] || return 90\n'
        "    shift 5\n"
        f'    {shlex.quote(sys.executable)} -m research_repo_tools --root {shlex.quote(str(REPO_ROOT))} "$@"\n'
        "  fi\n"
        "}\n"
    )
    result = run_bash_fixture(runner + script, REPO_ROOT)
    assert result.returncode == 0, result.stderr
    assert result.stdout == changelog.notes(POLICY, TAG)[0]
    assert "fixture setup diagnostic" in result.stderr


def test_workflow_requires_approval_revalidation_and_absence_before_oidc() -> None:
    workflow = yaml.safe_load(WORKFLOW.read_bytes())
    assert set(workflow[True]) == {"workflow_dispatch"}
    assert set(workflow[True]["workflow_dispatch"]["inputs"]) == {"tag", "transfer", "proof"}
    assert workflow["concurrency"] == {"group": "publish-crates-la-stack", "cancel-in-progress": False}
    verify, publish = (workflow["jobs"][name] for name in ("verify", "publish"))
    assert publish["needs"] == "verify"
    assert publish["environment"] == "crates-io"
    assert "github.actor == 'acgetchell'" in verify["if"]
    assert "github.triggering_actor == 'acgetchell'" in verify["if"]
    read_permissions = {"contents": "read", "checks": "read", "actions": "read"}
    assert verify["permissions"] == read_permissions
    assert publish["permissions"] == {**read_permissions, "id-token": "write"}
    for job in (verify, publish):
        checkout = next(step for step in job["steps"] if "checkout@" in step.get("uses", ""))
        assert checkout["with"] == {"ref": "${{ github.sha }}", "fetch-depth": 0, "persist-credentials": False}
        assert any(step.get("with", {}).get("cache") == "false" for step in job["steps"])
        runs = [step.get("run", "") for step in job["steps"]]
        assert "just release-dependency-builds" in runs
        check = next(i for i, command in enumerate(runs) if "release workflow check-dispatch" in command)
        assert any("cargo publish --dry-run" in command or "cargo package --no-verify" in command for command in runs[:check])
    steps = publish["steps"]
    oidc = next(i for i, step in enumerate(steps) if step.get("id") == "auth")
    assert "release workflow check-dispatch" in steps[oidc - 1]["run"]
    assert [i for i, step in enumerate(steps) if "CARGO_REGISTRY_TOKEN" in step.get("env", {})] == [oidc + 1]
    assert "cargo publish --locked --no-verify" in steps[oidc + 1]["run"]
    assert "--require-crate-asset --publication-only" in steps[oidc + 2]["run"]
    assert steps[oidc + 2]["if"] == "${{ !cancelled() && steps.auth.outcome == 'success' }}"
    event = yaml.safe_load((REPO_ROOT / ".github/workflows/verify-release.yml").read_bytes())
    assert event[True] == {"release": {"types": ["published"]}}
    receipt = event["jobs"]["published-release"]
    assert receipt["runs-on"] == "ubuntu-24.04"
    assert receipt["permissions"] == read_permissions
    assert "release workflow event-receipt" in receipt["steps"][-2]["run"]
    assert receipt["steps"][-1]["with"]["name"] == "published-release-${{ github.run_id }}-${{ github.run_attempt }}"


@pytest.mark.parametrize("attempt", ["", "1", "2"])
def test_registry_requires_verification_from_this_attempt(tmp_path: Path, attempt: str) -> None:
    workflow = yaml.safe_load(WORKFLOW.read_bytes())
    guard = workflow["jobs"]["publish"]["steps"][0]["run"]
    result = run_bash_fixture(guard, tmp_path, {"VERIFIED_ATTEMPT": attempt, "GITHUB_RUN_ATTEMPT": "2"})
    assert result.returncode == (0 if attempt == "2" else 1)
    assert result.stderr.strip() == ("" if attempt == "2" else "Rerun all jobs of the original dispatch to verify this publishing attempt.")


def test_main_ci_seals_only_complete_native_and_cargo_validation() -> None:
    workflow = yaml.safe_load((REPO_ROOT / ".github/workflows/ci.yml").read_bytes())
    jobs = workflow["jobs"]
    platforms = ["ubuntu-latest", "macos-latest", "windows-latest"]
    for job in ("prepare", "native", "build"):
        assert jobs[job]["strategy"]["matrix"]["os"] == platforms
        assert jobs[job]["strategy"]["fail-fast"] is False
    assert jobs["prepare"]["runs-on"] == jobs["native"]["runs-on"] == "${{ matrix.os }}"
    assert jobs["prepare"]["timeout-minutes"] == 90
    assert jobs["prepare"]["steps"][-1] == {"name": "Run CI policy checks", "run": "just ci-policy"}
    assert jobs["native"]["needs"] == "prepare"
    assert jobs["native"]["name"] == "native-${{ matrix.stage }} (${{ matrix.os }})"
    assert jobs["native"]["strategy"]["matrix"]["stage"] == ["rust", "python", "candidate", "dependencies"]
    assert jobs["native"]["timeout-minutes"] == 120
    assert jobs["native"]["steps"][-1] == {
        "name": "Run native validation",
        "shell": "bash",
        "env": {"CI_STAGE": "${{ matrix.stage }}"},
        "run": 'just "ci-$CI_STAGE"',
    }
    assert jobs["build"]["needs"] == ["prepare", "native"]
    # Required checks must execute and reject cancellation, rather than skip.
    assert jobs["build"]["if"] == "${{ always() }}"
    assert jobs["build"]["runs-on"] == "ubuntu-latest"
    assert jobs["build"]["timeout-minutes"] == 5
    package = jobs["release-package"]
    assert package["permissions"] == {"contents": "read", "actions": "read"}
    assert package["steps"][1]["with"]["cache"] == "false"
    steps = {step.get("name"): step for step in package["steps"]}
    assert steps["Verify default and exact Cargo packages"]["run"] == 'just ci-dependencies\njust release-package "$RUNNER_TEMP/cargo-promotion"\n'
    evidence = jobs["release-evidence"]
    assert evidence["needs"] == ["build", "release-package"]
    assert "github.ref == 'refs/heads/main'" in evidence["if"]
    assert "needs.release-package.outputs.eligible == 'true'" in evidence["if"]
    assert evidence["permissions"] == {"contents": "read", "actions": "read", "attestations": "write", "id-token": "write"}
    assert all("checkout@" not in step.get("uses", "") and not step.get("uses", "").startswith("./") for step in evidence["steps"])
    assert steps["Retain original package and validation manifest"]["if"] == "steps.evidence.outputs.eligible == 'true'"
    assert '"--archive", str(handoff / archive)' in steps["Bind validated package bytes to the main commit"]["run"]
    signer = {step["name"]: step for step in evidence["steps"]}
    handoff = steps["Verify the uploaded package handoff"]
    assert handoff["shell"] == 'uv run --locked --no-sync python -I "{0}"'
    download = signer["Download the verified package artifact"]
    assert download["uses"].startswith("actions/download-artifact@")
    assert download["with"] == {
        "artifact-ids": "${{ needs.release-package.outputs.artifact-id }}",
        "path": "${{ runner.temp }}/cargo-promotion",
        "merge-multiple": True,
        "digest-mismatch": "error",
    }
    assert signer["Sign original main validation evidence"]["with"]["subject-path"] == "${{ runner.temp }}/cargo-promotion/validation.json"
    assert signer["Upload signed validation evidence"]["with"]["if-no-files-found"] == "error"
    assert signer["Upload signed validation evidence"]["with"]["name"] == "release-evidence-${{ github.run_id }}-${{ github.run_attempt }}"


@pytest.mark.parametrize("mismatch", ["none", "missing-id", "several-ids", "producer-attempt", "current-attempt", "digest"])
def test_signer_checks_original_identity_before_attestation(tmp_path: Path, mismatch: str) -> None:
    workflow = yaml.safe_load((REPO_ROOT / ".github/workflows/ci.yml").read_bytes())
    signer = {step["name"]: step for step in workflow["jobs"]["release-evidence"]["steps"]}
    digest = "a" * 64
    env = {
        "GITHUB_REPOSITORY": "acgetchell/la-stack",
        "GITHUB_RUN_ID": "101",
        "GITHUB_RUN_ATTEMPT": "1",
        "VALIDATED_ATTEMPT": "2" if mismatch == "producer-attempt" else "1",
        "ARTIFACT_ID": {"missing-id": "", "several-ids": "301,302"}.get(mismatch, "301"),
        "ARTIFACT_DIGEST": digest,
        "OBSERVED_DIGEST": "sha256:" + ("b" * 64 if mismatch == "digest" else digest),
        "OBSERVED_ATTEMPT": "2" if mismatch == "current-attempt" else "1",
    }
    guard = run_bash_fixture(signer["Require the verified package producer"]["run"], tmp_path, env)
    if mismatch in {"missing-id", "several-ids", "producer-attempt"}:
        assert guard.returncode == 1
        assert "original package artifact" in guard.stderr
        return
    assert guard.returncode == 0, guard.stderr
    provider = """gh() {
      case "$*" in
        'api repos/acgetchell/la-stack/actions/artifacts/301 --jq .digest') echo "$OBSERVED_DIGEST" ;;
        'api repos/acgetchell/la-stack/actions/runs/101 --jq .run_attempt') echo "$OBSERVED_ATTEMPT" ;;
        *) return 2 ;;
      esac
    }
    """
    checked = run_bash_fixture(provider + signer["Capture successful native validation identities"]["run"], tmp_path, env)
    if mismatch == "none":
        assert checked.returncode == 0, checked.stderr
    else:
        assert checked.returncode == 1
        assert "changed before signing" in checked.stderr


@pytest.mark.parametrize(
    ("prepare", "native"),
    [
        ("success", "success"),
        ("failure", "success"),
        ("skipped", "success"),
        ("cancelled", "success"),
        ("", "success"),
        ("success", "failure"),
        ("success", "skipped"),
        ("success", "cancelled"),
        ("success", ""),
    ],
)
def test_main_ci_required_checks_reject_incomplete_native_stages(tmp_path: Path, prepare: str, native: str) -> None:
    workflow = yaml.safe_load((REPO_ROOT / ".github/workflows/ci.yml").read_bytes())
    step = workflow["jobs"]["build"]["steps"][0]
    assert step["env"] == {"PREPARE_RESULT": "${{ needs.prepare.result }}", "NATIVE_RESULT": "${{ needs.native.result }}"}
    environment = {**os.environ, "PREPARE_RESULT": prepare, "NATIVE_RESULT": native}
    completed = run_bash_fixture(step["run"], tmp_path, environment)
    assert completed.returncode == (0 if prepare == native == "success" else 1), completed.stderr


@pytest.mark.parametrize("source", ["development", "published", "rejected"])
def test_main_ci_creates_no_release_evidence_for_development_pins(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, source: str) -> None:
    """Run the actual workflow adapter; only a successful release gate enables signing."""
    workflow = yaml.safe_load((REPO_ROOT / ".github/workflows/ci.yml").read_bytes())
    step = next(item for item in workflow["jobs"]["release-package"]["steps"] if item.get("id") == "evidence")
    script = tmp_path / "capture.py"
    script.write_text(step["run"].split("<<'PY'\n", 1)[1].rsplit("\nPY", 1)[0], encoding="utf-8")
    output = tmp_path / "github output"
    original = b"prior=value\n"
    output.write_bytes(original)
    for key, value in {"GITHUB_OUTPUT": str(output), "GITHUB_SHA": SHA, "GITHUB_RUN_ID": "11", "GITHUB_RUN_ATTEMPT": "1"}.items():
        monkeypatch.setenv(key, value)
    monkeypatch.setenv("RUNNER_TEMP", str(tmp_path))
    monkeypatch.setattr(sys, "argv", [str(script), VERSION, f"la-stack-{VERSION}.crate"])
    pin = dependency_provenance.DependencyIdentity("research-repo-tools", "0.2.8", "git", "a" * 40) if source == "development" else None
    monkeypatch.setattr(dependency_provenance, "check_development_dependency", lambda _root: pin)
    calls: list[list[str]] = []

    def create(arguments: list[str]) -> int:
        calls.append(arguments)
        return 1 if source == "rejected" else 0

    monkeypatch.setattr("research_repo_tools.cli.main", create)
    with pytest.raises(SystemExit) as stopped:
        runpy.run_path(str(script), run_name="__main__")
    assert stopped.value.code == (1 if source == "rejected" else 0)
    assert len(calls) == (0 if source == "development" else 1)
    if calls:
        assert calls[0][:4] == ["release", "evidence", "create", "tooling/release-evidence.toml"]
    data = output.read_bytes()
    assert data.startswith(original)
    assert (b"eligible" in data) == (source == "published")


@pytest.mark.parametrize("outcome", ["visible", "captured-target", "replacement-target", "draft", "missing-asset", "incomplete-asset", "absent-version"])
def test_release_visibility_checks_remote_state_without_local_release_preparation(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], outcome: str
) -> None:
    arguments = [TAG]
    if outcome in {"captured-target", "replacement-target"}:
        target = tmp_path / "captured target.json"
        target.write_bytes(serialize_release_target(ReleaseTarget("acgetchell/la-stack", TAG, 42, SHA, TAG)))
        arguments.append(str(target))
    command = [
        "release",
        "visibility",
        "--repository",
        "acgetchell/la-stack",
        "--registry",
        "crates-io",
        "--package",
        "la-stack",
        "--required-asset",
        f"la-stack-{TAG}-criterion-baseline.tar.gz",
        "--attempts",
        "7",
        *(["--target", arguments[1]] if len(arguments) == 2 else []),
        "--",
        TAG,
    ]
    monkeypatch.chdir(tmp_path)
    calls: list[str] = []
    release = release_publishing.GitHubRelease(
        repository="acgetchell/la-stack",
        tag=TAG,
        identifier=43 if outcome == "replacement-target" else 42,
        draft=outcome == "draft",
        immutable=outcome != "draft",
        prerelease=False,
        assets=() if outcome == "missing-asset" else ((f"la-stack-{TAG}-criterion-baseline.tar.gz", 7, 100, None),),
        title=TAG,
        asset_states=((7, "starter" if outcome == "incomplete-asset" else "uploaded"),),
    )

    def github(root: Path, repository: str, tag: str) -> release_publishing.GitHubRelease:
        assert (root, repository, tag) == (tmp_path.resolve(), "acgetchell/la-stack", TAG)
        calls.append("github")
        return release

    def visible(destination: str, package: str, version: str, *, attempts: int, interval: int) -> registry.RegistryVersion:
        assert (destination, package, version, attempts, interval) == ("crates-io", "la-stack", VERSION, 7, 10)
        calls.append("registry")
        return registry.RegistryVersion("crates-io", package, version, outcome != "absent-version", "a" * 64 if outcome != "absent-version" else None)

    def commit(root: Path, repository: str, tag: str) -> str:
        assert (root, repository, tag) == (tmp_path.resolve(), "acgetchell/la-stack", TAG)
        calls.append("tag")
        return SHA

    monkeypatch.setattr(release_publishing, "lookup_release", github)
    monkeypatch.setattr(release_publishing, "wait_for_version", visible)
    monkeypatch.setattr(release_publishing, "_remote_commit", commit)
    monkeypatch.setattr(dependency_provenance, "check_release_dependencies", lambda *_args, **_kwargs: pytest.fail("visibility repeated local provenance"))
    monkeypatch.setattr(changelog, "notes", lambda *_args: pytest.fail("visibility regenerated local notes"))
    status = main(command)
    output = capsys.readouterr()
    if outcome in {"visible", "captured-target"}:
        assert status == 0
        assert f"Registry archive SHA-256 {'a' * 64}" in output.out
        expected = ["github", "tag"] if outcome == "captured-target" else ["github"]
        assert calls == [*expected, "registry", *expected]
    else:
        assert status == 1
        if outcome == "absent-version":
            assert "exact registry version is not yet visible" in output.err
            assert calls == ["github", "registry"]
        else:
            diagnostic = {
                "draft": "published, stable, immutable GitHub release",
                "missing-asset": "is missing, empty or incomplete",
                "incomplete-asset": "is missing, empty or incomplete",
                "replacement-target": "release identity differs from captured target",
            }[outcome]
            assert diagnostic in output.err
            assert calls == ["github"]


def test_native_packaging_failure_stops_before_further_validation(tmp_path: Path) -> None:
    script = dry_run(REPO_ROOT, "publish-check").stderr
    calls = tmp_path / "calls"
    # Cargo/dependency failure is propagated by the real recipe's strict shell.
    runner = f"uv() {{ echo invoked >> {shlex.quote(calls.as_posix())}; return 17; }}\n"
    result = run_bash_fixture(runner + script, tmp_path)
    assert result.returncode == 17
    assert calls.read_text(encoding="utf-8").splitlines() == ["invoked"]
