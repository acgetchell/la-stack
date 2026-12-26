"""Exercise la-stack's published release contract without credentials or uploads."""

import hashlib
import json
import shlex
import subprocess
import sys
import tomllib
from collections import ChainMap
from dataclasses import replace
from importlib.metadata import version
from typing import TYPE_CHECKING, Any
from unittest.mock import Mock

import pytest
from research_repo_tools import cargo_handoff, changelog, config, dependency_provenance, registry, registry_dispatch, release_publishing, release_workflow
from research_repo_tools.cli import main, parser
from research_repo_tools.just_inspect import dry_run
from research_repo_tools.release_assets import ReleaseAsset, ReleaseTarget, serialize_release_target

from tests.tooling.support_checkout import REPO_ROOT
from tests.tooling.support_evidence import (
    COMMIT,
    REPOSITORY,
    EvidenceProvider,
    artifact_api_fixture,
    install_clean_checkout,
    recorded_arguments,
    run_bash_fixture,
)
from tests.tooling.support_workflow import read_workflow

if TYPE_CHECKING:
    from pathlib import Path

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
        return (dependency_provenance.DependencyIdentity("research-repo-tools", version("research-repo-tools"), "https://pypi.org/simple"),)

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
        asset_records=(
            ReleaseAsset(f"la-stack-{TAG}-criterion-baseline.tar.gz", 7, 100, "b" * 64, "uploaded"),
            ReleaseAsset(f"la-stack-{VERSION}.crate", 8, 42, "a" * 64, "uploaded"),
        ),
        title=TAG,
        body=changelog.notes(POLICY, TAG)[0],
    )
    monkeypatch.setattr(release_publishing, "lookup_release", lambda *_args: release)
    return {"checks": checks, "release": release}


def test_installed_gate_accepts_actual_metadata_and_required_native_results(release_event: dict[str, Any]) -> None:
    assert main(["--root", str(REPO_ROOT), "release", "gate", TAG]) == 0


@pytest.mark.usefixtures("release_event")
@pytest.mark.parametrize(
    ("status", "diagnostic"),
    [
        (registry.AbsentVersion("crates-io"), "exact registry version is not yet visible"),
        (registry.PublishedCrate("b" * 64), f"crates.io SHA-256 for la-stack {VERSION} is {'b' * 64}, expected {'a' * 64} from the retained .crate"),
        (registry.PublishedCrate("a" * 64), None),
    ],
)
def test_verify_retained_crate_checksum(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], status: registry.PublicationStatus, diagnostic: str | None
) -> None:
    observed = registry.RegistryVersion(package="la-stack", version=VERSION, status=status)
    monkeypatch.setattr(release_publishing, "wait_for_version", Mock(return_value=observed))
    result = main(["--root", str(REPO_ROOT), "release", "verify", TAG, "--require-crate-asset"])
    if diagnostic is None:
        assert result == 0
    else:
        assert result == 1
        assert diagnostic in capsys.readouterr().err


@pytest.mark.parametrize("name", CHECKS)
def test_each_configured_native_check_is_required(release_event: dict[str, Any], capsys: pytest.CaptureFixture[str], name: str) -> None:
    check = next(item for item in release_event["checks"] if item["name"] == name)
    check["name"] = "unrelated check"
    assert main(["--root", str(REPO_ROOT), "release", "gate", TAG]) == 1
    diagnostic = capsys.readouterr().err
    assert f"Unmet release checks on exact commit {SHA}:" in diagnostic
    assert f"required check {name!r} (app ID 15368): missing" in diagnostic


@pytest.mark.parametrize("immutable", [False, None])
def test_installed_gate_requires_immutable_publication(
    release_event: dict[str, Any], monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], immutable: bool | None
) -> None:
    release = replace(release_event["release"], immutable=immutable)
    monkeypatch.setattr(release_publishing, "lookup_release", lambda *_args: release)
    assert main(["--root", str(REPO_ROOT), "release", "gate", TAG]) == 1
    assert ("must be immutable" if immutable is False else "lifecycle fields") in capsys.readouterr().err


@pytest.mark.parametrize("mismatch", ["title", "notes", "crlf"])
def test_installed_gate_checks_generated_body_and_title(
    release_event: dict[str, Any], monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], mismatch: str
) -> None:
    release = release_event["release"]
    body = release.body.replace("\n", "\r\n") if mismatch == "crlf" else "wrong" if mismatch == "notes" else release.body
    release = replace(release, title="wrong" if mismatch == "title" else TAG, body=body)
    monkeypatch.setattr(release_publishing, "lookup_release", lambda *_args: release)
    assert main(["--root", str(REPO_ROOT), "release", "gate", TAG]) == (0 if mismatch == "crlf" else 1)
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


@pytest.mark.parametrize("key", ["on", '"on"', "true"])
def test_workflow_trigger_preserves_spelling_and_boolean_settings(tmp_path: Path, key: str) -> None:
    path = tmp_path / "workflow.yml"
    path.write_text(f"{key}: workflow_dispatch\njobs: {{build: {{continue-on-error: false}}}}\n", encoding="utf-8", newline="\n")
    workflow = read_workflow(path)
    if key == "true":
        assert workflow[True] == "workflow_dispatch"
        assert "on" not in workflow
    else:
        assert workflow["on"] == "workflow_dispatch"
    assert workflow["jobs"]["build"]["continue-on-error"] is False


@pytest.mark.parametrize("document", ["", "- jobs", "true"])
def test_workflow_rejects_nonmapping_root(tmp_path: Path, document: str) -> None:
    path = tmp_path / "workflow.yml"
    path.write_text(document, encoding="utf-8")
    with pytest.raises(TypeError, match="Expected a workflow mapping") as failure:
        read_workflow(path)
    assert str(path) in str(failure.value)


def test_workflow_requires_approval_revalidation_and_absence_before_oidc(monkeypatch: pytest.MonkeyPatch) -> None:
    workflow = read_workflow(WORKFLOW)
    assert set(workflow["on"]) == {"workflow_dispatch"}
    assert set(workflow["on"]["workflow_dispatch"]["inputs"]) == {"tag", "transfer", "proof"}
    assert workflow["concurrency"] == {"group": "publish-crates-la-stack", "cancel-in-progress": False}
    verify, publish = (workflow["jobs"][name] for name in ("verify", "publish"))
    assert publish["needs"] == "verify"
    assert publish["environment"] == "crates-io"
    assert "github.actor == 'acgetchell'" in verify["if"]
    assert "github.triggering_actor == 'acgetchell'" in verify["if"]
    read_permissions = {"contents": "read", "checks": "read", "actions": "read"}
    assert verify["permissions"] == read_permissions
    assert publish["permissions"] == ChainMap({"id-token": "write"}, read_permissions)
    for job in (verify, publish):
        checkout = next(step for step in job["steps"] if "checkout@" in step.get("uses", ""))
        assert checkout["with"] == {"ref": "${{ github.sha }}", "fetch-depth": 0, "persist-credentials": False}
        assert any(step.get("with", {}).get("enable-cache") is False for step in job["steps"])
        runs = [step.get("run", "") for step in job["steps"]]
        if job is verify:
            assert any("release dependency-builds" in command for command in runs)
        else:
            assert any("release runtime verify" in command for command in runs)
        check = next(i for i, command in enumerate(runs) if "release workflow check-dispatch" in command)
        assert any("cargo publish --dry-run" in command or "cargo package --no-verify" in command for command in runs[:check])
    steps = publish["steps"]
    oidc = next(i for i, step in enumerate(steps) if step.get("id") == "auth")
    assert "release workflow check-dispatch" in steps[oidc - 1]["run"]
    assert [i for i, step in enumerate(steps) if "CARGO_REGISTRY_TOKEN" in step.get("env", {})] == [oidc + 1]
    assert "cargo publish --locked --no-verify" in steps[oidc + 1]["run"]
    assert "--require-crate-asset --publication-only" in steps[oidc + 2]["run"]
    assert steps[oidc + 2]["if"] == "${{ !cancelled() && steps.auth.outcome == 'success' }}"
    released_policy = Mock(return_value=(REPO_ROOT / "tooling/release-workflow.toml").read_bytes())
    monkeypatch.setattr(release_workflow, "_released_workflow_policy", released_policy)
    validation = registry_dispatch._policy(POLICY, SHA).validation
    released_policy.assert_called_once_with(REPO_ROOT, SHA)
    assert (validation.repository, validation.workflow) == (REPOSITORY, ".github/workflows/verify-release.yml")
    event = read_workflow(REPO_ROOT / validation.workflow)
    assert event["on"] == {"release": {"types": ["published"]}}
    receipt = event["jobs"]["published-release"]
    assert receipt["runs-on"] == "ubuntu-24.04"
    assert receipt["permissions"] == read_permissions
    command = shlex.split(receipt["steps"][-2]["run"])
    interpreter = ["python", "-I", "-m", "research_repo_tools"]
    release = command.index("release")
    assert command[:release] == [
        "uv",
        "run",
        "--isolated",
        "--locked",
        "--managed-python",
        "--only-group",
        "tooling",
        "--no-python-downloads",
        *interpreter,
        "toolchain",
        "run",
        "--tool",
        "cargo",
        "--",
        *interpreter,
    ]
    parsed = parser().parse_args(command[release:])
    assert parsed.isolated_runtime
    assert (parsed.action, parsed.operation) == ("workflow", "event-receipt")
    assert parsed.output.as_posix() == "$RUNNER_TEMP/published-release.json"
    assert receipt["steps"][-1]["with"]["name"] == "published-release-${{ github.run_id }}-${{ github.run_attempt }}"


@pytest.mark.parametrize("attempt", ["", "1", "2"])
def test_registry_requires_verification_from_this_attempt(tmp_path: Path, attempt: str) -> None:
    workflow = read_workflow(WORKFLOW)
    guard = workflow["jobs"]["publish"]["steps"][0]["run"]
    result = run_bash_fixture(guard, tmp_path, {"VERIFIED_ATTEMPT": attempt, "GITHUB_RUN_ATTEMPT": "2"})
    assert result.returncode == (0 if attempt == "2" else 1)
    assert result.stderr.strip() == ("" if attempt == "2" else "Rerun all jobs of the original dispatch to verify this publishing attempt.")


def test_main_ci_seals_only_complete_native_and_cargo_validation() -> None:
    workflow = read_workflow(REPO_ROOT / ".github/workflows/ci.yml")
    assert workflow["concurrency"] == {
        "group": "ci-${{ github.workflow }}-${{ github.event_name }}-${{ github.event.pull_request.number || github.run_id }}",
        "cancel-in-progress": "${{ github.event_name == 'pull_request' }}",
    }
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
    assert steps["Verify default and exact Cargo packages"]["run"] == 'just ci-dependencies\njust release-package "$RUNNER_TEMP/validated"\n'
    evidence = jobs["release-evidence"]
    assert evidence["needs"] == ["build", "release-package"]
    assert "github.ref == 'refs/heads/main'" in evidence["if"]
    assert "needs.release-package.outputs.eligible == 'true'" in evidence["if"]
    assert evidence["permissions"] == {"contents": "read", "actions": "read", "attestations": "write", "id-token": "write"}
    assert all("checkout@" not in step.get("uses", "") and not step.get("uses", "").startswith("./") for step in evidence["steps"])
    assert steps["Retain original package and validation manifest"]["if"] == "steps.producer.outputs.eligible == 'true'"
    producer = steps["Prepare signing inputs from the validated package"]
    assert 'release cargo-handoff --directory "$RUNNER_TEMP/validated" --output "$RUNNER_TEMP/cargo-producer"' in producer["run"]
    signer = {step["name"]: step for step in evidence["steps"]}
    download = signer["Download the verified package artifact"]
    assert download["uses"].startswith("actions/download-artifact@")
    assert download["with"] == {
        "artifact-ids": "${{ env.HANDOFF_ID }}",
        "path": "${{ runner.temp }}/cargo-producer",
        "merge-multiple": True,
        "digest-mismatch": "error",
    }
    assert signer["Sign original main validation evidence"]["with"]["subject-path"] == "${{ runner.temp }}/cargo-producer/validation.json"
    assert signer["Upload signed validation evidence"]["with"]["if-no-files-found"] == "error"
    assert signer["Upload signed validation evidence"]["with"]["name"] == "release-evidence-${{ github.run_id }}-${{ github.run_attempt }}"


@pytest.mark.parametrize("mismatch", ["none", "missing-id", "several-ids", "producer-attempt", "current-attempt", "digest", "artifact-commit"])
def test_signer_checks_original_identity_before_attestation(tmp_path: Path, mismatch: str) -> None:
    workflow = read_workflow(REPO_ROOT / ".github/workflows/ci.yml")
    signer = {step["name"]: step for step in workflow["jobs"]["release-evidence"]["steps"]}
    provider, env = artifact_api_fixture("cargo-producer", workflow="ci.yml", event="push", ref="refs/heads/main")
    expected_error = ""
    if mismatch in {"missing-id", "several-ids"}:
        env["HANDOFF_ID"] = "" if mismatch == "missing-id" else "301,302"
        expected_error = "Invalid producer artifact ID or digest"
    elif mismatch == "producer-attempt":
        env["HANDOFF_ATTEMPT"] = "1"
        expected_error = "Producer attempt changed"
    elif mismatch == "current-attempt":
        env["FIXTURE_RUN"] = json.dumps(json.loads(env["FIXTURE_RUN"]) | {"run_attempt": 3})
        expected_error = "Producer run or attempt changed"
    elif mismatch == "digest":
        env["HANDOFF_DIGEST"] = "b" * 64
        expected_error = "Producer artifact digest changed"
    elif mismatch == "artifact-commit":
        artifact = json.loads(env["FIXTURE_ARTIFACT"])
        artifact["workflow_run"]["head_sha"] = "d" * 40
        env["FIXTURE_ARTIFACT"] = json.dumps(artifact)
        expected_error = "Producer artifact belongs to a different run"
    guard = run_bash_fixture(provider + signer["Require the verified package producer"]["run"], tmp_path, env)
    if expected_error:
        assert guard.returncode != 0
        assert expected_error in guard.stderr
        return
    assert guard.returncode == 0, guard.stderr
    env["PACKAGE_NAME"] = name = "la-stack-0.5.5.crate"
    archive = b"original archive"
    (tmp_path / name).write_bytes(archive)
    manifest = {
        "policy": {"repository": env["GITHUB_REPOSITORY"]},
        "archive": {"file": name, "sha256": hashlib.sha256(archive).hexdigest()},
        "package": {"name": "la-stack", "version": "0.5.5"},
        "run": {
            "id": 101,
            "run_attempt": 2,
            "head_sha": COMMIT,
            "event": "push",
            "head_branch": "main",
            "path": ".github/workflows/ci.yml",
            "repository_id": 42,
            "head_repository_id": 42,
        },
    }
    (tmp_path / "validation.json").write_text(json.dumps(manifest), encoding="utf-8")
    script = provider + signer["Capture successful native validation identities"]["run"]
    checked = run_bash_fixture(script, tmp_path, env)
    assert checked.returncode == 0, checked.stderr
    (tmp_path / name).write_bytes(archive + b" changed")
    assert run_bash_fixture(script, tmp_path, env).returncode != 0


@pytest.mark.parametrize("outcome", ["complete", "missing", "earlier-attempt", "failed", "duplicate"])
def test_signer_requires_native_jobs_in_the_package_attempt(tmp_path: Path, outcome: str) -> None:
    workflow = read_workflow(REPO_ROOT / ".github/workflows/ci.yml")
    steps = [step["name"] for step in workflow["jobs"]["release-evidence"]["steps"]]
    index = steps.index("Require successful native jobs from this attempt")
    assert steps.index("Download the verified package artifact") < index < steps.index("Sign original main validation evidence")
    evidence = EvidenceProvider(tmp_path)
    job_name = "native-python (windows-latest)"
    job = next(job for job in evidence.jobs if job["name"] == job_name)
    if outcome == "missing":
        evidence.jobs.remove(job)
    elif outcome == "earlier-attempt":
        job["run_attempt"] = 1
    elif outcome == "failed":
        job["conclusion"] = "failure"
    elif outcome == "duplicate":
        evidence.jobs.append(job.copy())
    (tmp_path / "validation.json").write_text(json.dumps(evidence.document), encoding="utf-8")
    pages = [json.dumps({"jobs": jobs}) for jobs in (evidence.jobs[:5], evidence.jobs[5:])]
    (tmp_path / "jobs.json").write_text("\n".join(pages), encoding="utf-8")
    endpoint = f"repos/{REPOSITORY}/actions/runs/101/attempts/2/jobs?per_page=100"
    provider = f'gh() {{ [[ "$*" == "api --paginate {endpoint}" ]] || return 2; cat jobs.json; }}\n'
    env = {"GITHUB_REPOSITORY": REPOSITORY, "GITHUB_RUN_ID": "101", "HANDOFF_ATTEMPT": "2", "GITHUB_SHA": COMMIT}
    result = run_bash_fixture(provider + workflow["jobs"]["release-evidence"]["steps"][index]["run"], tmp_path, env)
    if outcome == "complete":
        assert result.returncode == 0, result.stderr
    else:
        assert result.returncode != 0
        assert "Select Re-run all jobs" in result.stderr
        assert job_name in result.stderr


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
def test_main_ci_required_checks_reject_incomplete_native_stages(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, prepare: str, native: str) -> None:
    workflow = read_workflow(REPO_ROOT / ".github/workflows/ci.yml")
    step = workflow["jobs"]["build"]["steps"][0]
    assert step["env"] == {"PREPARE_RESULT": "${{ needs.prepare.result }}", "NATIVE_RESULT": "${{ needs.native.result }}"}
    # Even empty results must override inherited successes.
    monkeypatch.setenv("PREPARE_RESULT", "success")
    monkeypatch.setenv("NATIVE_RESULT", "success")
    completed = run_bash_fixture(step["run"], tmp_path, {"PREPARE_RESULT": prepare, "NATIVE_RESULT": native})
    assert completed.returncode == (0 if prepare == native == "success" else 1), completed.stderr


def test_workflow_replay_preserves_a_trailing_empty_argument(tmp_path: Path) -> None:
    invocation = run_bash_fixture(r"""printf '%s\0' 'github output' ''""", tmp_path)
    assert invocation.returncode == 0, invocation.stderr
    assert recorded_arguments(invocation.stdout) == ["github output", ""]


@pytest.mark.parametrize("source", ["development", "published", "rejected"])
def test_main_ci_creates_no_release_evidence_for_development_pins(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, source: str) -> None:
    """Only a published supplier on the selected CI push can produce signing inputs."""
    workflow = read_workflow(REPO_ROOT / ".github/workflows/ci.yml")
    step = next(item for item in workflow["jobs"]["release-package"]["steps"] if item.get("id") == "producer")
    validated, handoff, output = tmp_path / "validated", tmp_path / "cargo-producer", tmp_path / "github output"
    validated.mkdir()
    archive = validated / f"la-stack-{VERSION}.crate"
    archive.write_bytes(b"original package")
    output.write_bytes(b"prior=value\n")
    _, env = artifact_api_fixture("cargo-producer", workflow="ci.yml", event="push", ref="refs/heads/main")
    for key, value in env.items():
        monkeypatch.setenv(key, value)
    pin = dependency_provenance.DependencyIdentity("research-repo-tools", "0.2.8", "git", "a" * 40) if source == "development" else None
    monkeypatch.setattr(cargo_handoff, "check_development_dependency", lambda _root: pin)

    def dependencies(*_args: object, **_kwargs: object) -> None:
        if source == "rejected":
            msg = "fixture dependency verification failed"
            raise ValueError(msg)

    monkeypatch.setattr(dependency_provenance, "check_release_dependencies", dependencies)
    monkeypatch.setattr(cargo_handoff, "_checkout", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(cargo_handoff, "_tools", lambda _root: {})
    manifest = json.dumps({"archive": {"sha256": hashlib.sha256(archive.read_bytes()).hexdigest()}}).encode()
    monkeypatch.setattr(cargo_handoff, "create_evidence_manifest", lambda *_args, **_kwargs: manifest)
    shell = 'uv() { printf "%s\\0" "$@"; }\n' + step["run"]
    invocation = run_bash_fixture(shell, tmp_path, {"RUNNER_TEMP": tmp_path.as_posix(), "GITHUB_OUTPUT": output.as_posix()})
    assert invocation.returncode == 0, invocation.stderr
    args = recorded_arguments(invocation.stdout)
    assert args[:11] == ["run", "--isolated", "--locked", "--only-group", "tooling", "research-repo-tools", "toolchain", "run", "--tool", "cargo", "--"]
    assert args[11] == "research-repo-tools"
    status = main(["--root", str(REPO_ROOT), *args[12:]])
    assert status == (1 if source == "rejected" else 0)
    records = dict(line.split("=", 1) for line in output.read_text(encoding="utf-8").splitlines())
    assert records["prior"] == "value"
    if source == "published":
        assert records["eligible"] == "true"
        assert records["package"] == archive.name
        assert (handoff / archive.name).read_bytes() == archive.read_bytes()
        assert (handoff / "validation.json").read_bytes() == manifest
    else:
        assert not handoff.exists()
        assert records.get("eligible") == ("false" if source == "development" else None)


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
        asset_records=()
        if outcome == "missing-asset"
        else (ReleaseAsset(f"la-stack-{TAG}-criterion-baseline.tar.gz", 7, 100, None, "starter" if outcome == "incomplete-asset" else "uploaded"),),
        title=TAG,
    )

    def github(root: Path, repository: str, tag: str) -> release_publishing.GitHubRelease:
        assert (root, repository, tag) == (tmp_path.resolve(), "acgetchell/la-stack", TAG)
        calls.append("github")
        return release

    def visible(destination: str, package: str, version: str, *, attempts: int, interval: int) -> registry.RegistryVersion:
        assert (destination, package, version, attempts, interval) == ("crates-io", "la-stack", VERSION, 7, 10)
        calls.append("registry")
        publication = registry.AbsentVersion("crates-io") if outcome == "absent-version" else registry.PublishedCrate("a" * 64)
        return registry.RegistryVersion(package=package, version=version, status=publication)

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
