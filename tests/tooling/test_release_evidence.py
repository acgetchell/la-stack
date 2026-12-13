"""Verify consumer evidence policy through the installed release interfaces."""

import json
import subprocess
from copy import deepcopy
from typing import TYPE_CHECKING, Any

import pytest
from research_repo_tools import release_validation

from tests.tooling.support_checkout import copy_repo_files
from tests.tooling.support_evidence import (
    ARTIFACT_ENDPOINT,
    ARTIFACTS_ENDPOINT,
    COMMIT,
    CRATE,
    DIGEST,
    INVOCATION,
    JOBS_ENDPOINT,
    NATIVE_GATES,
    NATIVE_RUNNERS,
    REPOSITORY,
    RUN_ENDPOINT,
    EvidenceProvider,
)

if TYPE_CHECKING:
    from pathlib import Path


@pytest.fixture
def provider(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> EvidenceProvider:
    root = tmp_path / "checkout with spaces"
    root.mkdir()
    (root / "Cargo.toml").write_text('[package]\nname = "la-stack"\nversion = "0.5.42"\n', encoding="utf-8")
    copy_repo_files(root, "tooling/release-evidence.toml")
    result = EvidenceProvider(root)
    result.install(monkeypatch)
    for name, value in {
        "GITHUB_SHA": COMMIT,
        "GITHUB_RUN_ID": "101",
        "GITHUB_RUN_ATTEMPT": "2",
        "GITHUB_REPOSITORY": REPOSITORY,
        "GITHUB_EVENT_NAME": "push",
        "GITHUB_REF": "refs/heads/main",
    }.items():
        monkeypatch.setenv(name, value)
    return result


def test_verify_consumes_exact_main_attempt_with_bound_attestation_flags(provider: EvidenceProvider) -> None:
    selection = provider.verify()
    assert selection["run"]["id"] == 101
    assert selection["artifact"]["digest"] == DIGEST
    assert provider.api_calls.count(JOBS_ENDPOINT) == 2
    assert len(provider.downloads) == 1
    repository, artifact, directory, names = provider.downloads[0]
    assert repository == REPOSITORY
    assert artifact == {"id": 301, "name": "release-evidence-101-2", "digest": DIGEST, "size_in_bytes": 512}
    assert names == ("validation.json", "validation.sigstore.json", CRATE)
    assert provider.gh_calls == [
        (
            "attestation",
            "verify",
            str(directory / "validation.json"),
            "--bundle",
            str(directory / "validation.sigstore.json"),
            "--repo",
            REPOSITORY,
            "--signer-workflow",
            "acgetchell/la-stack/.github/workflows/ci.yml",
            "--signer-digest",
            COMMIT,
            "--source-digest",
            COMMIT,
            "--source-ref",
            "refs/heads/main",
            "--deny-self-hosted-runners",
            "--predicate-type",
            "https://slsa.dev/provenance/v1",
            "--format",
            "json",
        )
    ]
    assert not directory.exists()


def test_producer_binds_crate_bytes_and_tools_before_signing(provider: EvidenceProvider) -> None:
    provider.run.update(status="in_progress", conclusion=None)
    provider.jobs.pop()  # The sealing job cannot have completed its own upload.
    output = provider.root / "evidence" / "validation.json"
    provider.seal(output)
    assert json.loads(output.read_text(encoding="utf-8")) == provider.document
    assert provider.api_calls == [RUN_ENDPOINT, "actions/workflows/ci.yml", RUN_ENDPOINT, "actions/workflows/ci.yml"]
    assert provider.downloads == []
    assert provider.gh_calls == []
    original = output.read_bytes()
    provider.document["archive"]["tools"]["cargo"] = "altered signed claim"
    assert EvidenceProvider(provider.root).document["archive"]["tools"] == json.loads(original)["archive"]["tools"]
    provider.seal(output)  # The producer retains its independent input for the immutable retry.
    assert output.read_bytes() == original


def test_seal_rejects_environment_checkout_mismatch_before_creating_output(provider: EvidenceProvider, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("GITHUB_SHA", "c" * 40)
    output = provider.root / "evidence" / "validation.json"
    with pytest.raises(ValueError, match="exact executing trusted push/run/attempt"):
        provider.seal(output)
    assert not output.parent.exists()
    assert provider.api_calls == []


def test_seal_rechecks_the_attempt_before_publishing_the_document(provider: EvidenceProvider) -> None:
    provider.scripted[RUN_ENDPOINT] = [deepcopy(provider.run), {**provider.run, "run_attempt": 3}]
    output = provider.root / "evidence" / "validation.json"
    with pytest.raises(ValueError, match="selected run or attempt changed"):
        provider.seal(output)
    assert not output.parent.exists()
    assert provider.api_calls.count(RUN_ENDPOINT) == 2


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("event", "pull_request"),
        ("event", "workflow_dispatch"),
        ("head_branch", "release"),
        ("head_sha", "c" * 40),
        ("workflow_id", 10),
        ("path", ".github/workflows/other.yml"),
    ],
)
def test_verify_rejects_another_source_event_ref_commit_or_workflow(provider: EvidenceProvider, field: str, value: Any) -> None:
    provider.run[field] = value
    with pytest.raises(ValueError, match="exact commit's trusted main-push"):
        provider.verify()
    assert provider.downloads == []


def test_verify_rejects_a_failed_run_without_using_successful_job_fragments(provider: EvidenceProvider) -> None:
    provider.run["conclusion"] = "failure"
    with pytest.raises(ValueError, match="missing or failed main-push validation"):
        provider.verify()
    assert JOBS_ENDPOINT not in provider.api_calls
    assert provider.downloads == []


@pytest.mark.parametrize("job_index", [0, len(NATIVE_GATES)], ids=["native", "signing"])
@pytest.mark.parametrize(("field", "value"), [("run_id", 102), ("run_attempt", 1), ("head_sha", "c" * 40), ("head_branch", "release")])
def test_job_identity_must_belong_to_the_exact_run_and_attempt(provider: EvidenceProvider, job_index: int, field: str, value: Any) -> None:
    provider.jobs[job_index][field] = value
    with pytest.raises(ValueError, match="belongs to another run, attempt, ref or commit"):
        provider.verify()
    assert provider.downloads == []


@pytest.mark.parametrize("job_index", [0, len(NATIVE_GATES)], ids=["native", "signing"])
def test_failed_jobs_cannot_be_replaced_by_successful_step_fragments(provider: EvidenceProvider, job_index: int) -> None:
    provider.jobs[job_index]["conclusion"] = "failure"
    with pytest.raises(ValueError, match="expected completed/success") as failure:
        provider.verify()
    assert provider.jobs[job_index]["name"] in str(failure.value)
    assert provider.downloads == []


def test_native_job_identities_cannot_alias_one_another(provider: EvidenceProvider) -> None:
    provider.jobs[1]["id"] = provider.jobs[0]["id"]
    with pytest.raises(ValueError, match="validation job IDs are not unique"):
        provider.verify()
    assert provider.downloads == []


@pytest.mark.parametrize("name", ["native-rust (ubuntu-latest)", "release-package", "release-evidence"])
@pytest.mark.parametrize("duplicate", [False, True], ids=["missing", "ambiguous"])
def test_missing_or_duplicate_representative_jobs_are_rejected(provider: EvidenceProvider, name: str, duplicate: bool) -> None:
    job = next(job for job in provider.jobs if job["name"] == name)
    if duplicate:
        provider.jobs.append(deepcopy(job))
    else:
        provider.jobs.remove(job)
    with pytest.raises(ValueError, match="missing or ambiguous") as failure:
        provider.verify()
    assert name in str(failure.value)
    assert provider.downloads == []


@pytest.mark.parametrize(
    ("job_name", "step_name"),
    [
        ("native-rust (ubuntu-latest)", "Run native validation"),
        ("release-package", "Verify default and exact Cargo packages"),
        ("release-evidence", "Upload signed validation evidence"),
    ],
)
@pytest.mark.parametrize("conclusion", ["failure", "skipped"])
def test_required_native_package_and_signing_steps_must_succeed(provider: EvidenceProvider, job_name: str, step_name: str, conclusion: str) -> None:
    job = next(job for job in provider.jobs if job["name"] == job_name)
    step = next(step for step in job["steps"] if step["name"] == step_name)
    step["conclusion"] = conclusion
    with pytest.raises(ValueError, match="did not validate required step") as failure:
        provider.verify()
    assert step["name"] in str(failure.value)
    assert provider.downloads == []


@pytest.mark.parametrize("duplicate", [False, True], ids=["missing", "ambiguous"])
def test_required_step_names_cannot_be_substituted_or_duplicated(provider: EvidenceProvider, duplicate: bool) -> None:
    steps = provider.jobs[3]["steps"]
    if duplicate:
        steps.append(deepcopy(steps[0]))
    else:
        steps[0]["name"] = "Package check skipped"
    with pytest.raises(ValueError, match="did not validate required step Verify default and exact Cargo packages"):
        provider.verify()


@pytest.mark.parametrize(
    ("field", "value"),
    [("id", 102), ("head_sha", "c" * 40), ("head_branch", "release"), ("repository_id", 12), ("head_repository_id", 12)],
)
def test_artifact_association_must_match_the_validated_run(provider: EvidenceProvider, field: str, value: Any) -> None:
    provider.artifact["workflow_run"][field] = value
    with pytest.raises(ValueError, match="artifact is associated with another repository, ref, run or commit"):
        provider.verify()
    assert provider.downloads == []


@pytest.mark.parametrize(
    ("field", "value", "message"),
    [
        ("expired", True, "missing, expired or mismatched"),
        ("digest", None, "authoritative SHA-256 digest"),
        ("digest", "sha256:not-a-digest", "authoritative SHA-256 digest"),
        ("size_in_bytes", 0, "artifact size exceeds the release bound"),
        ("size_in_bytes", 32 * 1024 * 1024 + 1, "artifact size exceeds the release bound"),
        ("id", True, "artifact ID must be a positive integer"),
    ],
)
def test_artifact_requires_unexpired_bounded_authoritative_identity(provider: EvidenceProvider, field: str, value: Any, message: str) -> None:
    provider.artifact[field] = value
    with pytest.raises(ValueError, match=message):
        provider.verify()
    assert provider.downloads == []


@pytest.mark.parametrize("inventory", ["missing", "ambiguous", "other-attempt"])
def test_artifact_selection_does_not_fall_back_or_choose_ambiguously(provider: EvidenceProvider, inventory: str) -> None:
    variants = {
        "missing": [],
        "ambiguous": [provider.artifact, deepcopy(provider.artifact)],
        "other-attempt": [{**provider.artifact, "name": "release-evidence-101-1"}],
    }
    provider.responses[ARTIFACTS_ENDPOINT] = {"artifacts": variants[inventory]}
    with pytest.raises(ValueError, match="missing or ambiguous evidence artifact"):
        provider.verify()
    assert provider.downloads == []


def test_pinned_digest_cannot_be_replaced_by_another_valid_digest(provider: EvidenceProvider) -> None:
    identity = json.dumps(provider.verify())
    provider.downloads.clear()
    provider.artifact["digest"] = "sha256:" + "c" * 64
    with pytest.raises(ValueError, match="approved artifact identity changed"):
        provider.verify(identity)
    assert provider.downloads == []


@pytest.mark.parametrize(
    ("path", "value"),
    [
        (("schema",), 2),
        (("run", "head_sha"), "c" * 40),
        (("run", "id"), 102),
        (("run", "run_attempt"), 1),
        (("run", "repository_id"), 12),
        (("package", "version"), "0.5.41"),
        (("archive", "sha256"), "c" * 64),
    ],
)
def test_signed_manifest_must_equal_current_package_and_native_identities(provider: EvidenceProvider, path: tuple[str, ...], value: Any) -> None:
    target = provider.document
    for key in path[:-1]:
        target = target[key]
    target[path[-1]] = value
    with pytest.raises(ValueError, match="retained evidence differs from current exact source"):
        provider.verify()
    assert provider.gh_calls == []
    assert not provider.downloads[0][2].exists()


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("runInvocationURI", INVOCATION.replace("/101/", "/102/")),
        ("runInvocationURI", INVOCATION.replace("/attempts/2", "/attempts/1")),
        ("buildTrigger", "pull_request"),
        ("buildTrigger", "workflow_dispatch"),
    ],
)
def test_verified_attestation_must_name_this_push_invocation(provider: EvidenceProvider, field: str, value: str) -> None:
    provider.signature[0]["verificationResult"]["signature"]["certificate"][field] = value
    with pytest.raises(ValueError, match="attestation certificate run, attempt or expected event differs"):
        provider.verify()
    assert not provider.downloads[0][2].exists()


@pytest.mark.parametrize("source", ["pin", "manifest", "attestation"])
def test_duplicate_keys_cannot_replace_pinned_signed_or_verified_claims(provider: EvidenceProvider, source: str) -> None:
    identity = None
    if source == "pin":
        identity = '{"run": {"id": 101, "id": 101}}'
    elif source == "manifest":
        provider.document_text = json.dumps(provider.document).replace('"schema":', '"schema": 1, "schema":', 1)
    else:
        provider.signature_text = json.dumps(provider.signature).replace('"buildTrigger": "push"', '"buildTrigger": "push", "buildTrigger": "push"', 1)
    with pytest.raises(ValueError, match="duplicate JSON key"):
        provider.verify(identity)
    if source == "pin":
        assert provider.api_calls == []
    else:
        assert not provider.downloads[0][2].exists()


def test_successful_verification_rejects_a_rerun_started_during_consumption(provider: EvidenceProvider) -> None:
    provider.responses[RUN_ENDPOINT] = {**provider.run, "run_attempt": 3}
    with pytest.raises(ValueError, match="selected run or attempt changed"):
        provider.verify()
    assert len(provider.gh_calls) == 1
    assert not provider.downloads[0][2].exists()


def test_successful_verification_rechecks_immutable_artifact_identity(provider: EvidenceProvider) -> None:
    provider.responses[ARTIFACT_ENDPOINT] = {**provider.artifact, "digest": "sha256:" + "c" * 64}
    with pytest.raises(ValueError, match="artifact identity changed during verification"):
        provider.verify()
    assert provider.gh_calls == []
    assert provider.downloads == []


@pytest.mark.parametrize("binary", [False, True])
@pytest.mark.parametrize("timeout", [False, True])
def test_cli_preserves_provider_failure_diagnostics(
    provider: EvidenceProvider, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], binary: bool, timeout: bool
) -> None:
    command = ["gh", "attestation", "verify", "validation.json"]
    output = b"provider response" if binary else "provider response"
    diagnostic = b"artifact 301 expired" if binary else "artifact 301 expired"
    error = (
        subprocess.TimeoutExpired(command, 30, output=output, stderr=diagnostic)
        if timeout
        else subprocess.CalledProcessError(1, command, output=output, stderr=diagnostic)
    )

    def fail(*args: str) -> str:
        raise error

    monkeypatch.setattr(release_validation, "gh", fail)
    assert provider.cli() == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "artifact 301 expired" in captured.err
    assert "provider response" in captured.err
    assert not (provider.root / "selection.json").exists()


def test_cli_exports_verified_identity_alongside_existing_outputs(provider: EvidenceProvider) -> None:
    selection = provider.verify()
    output = provider.root / "github output"
    output.write_bytes(b"prior=value\n")
    assert provider.cli("--github-output", str(output)) == 0
    assert json.loads((provider.root / "selection.json").read_bytes()) == selection
    records = dict(line.split("=", 1) for line in output.read_text(encoding="utf-8").splitlines())
    assert records["prior"] == "value"
    assert records["commit"] == COMMIT
    assert json.loads(records["identity"]) == selection


@pytest.mark.parametrize(
    ("failure", "diagnostic"),
    [
        ("invalid-pin", "expected a release evidence object"),
        ("changed-pin", "approved artifact identity changed"),
        ("failed-job", "did not validate required step Verify default and exact Cargo packages"),
        ("signature", "attestation certificate run, attempt or expected event differs"),
        ("late-artifact-change", "artifact identity changed during verification"),
    ],
)
def test_cli_verification_failure_never_exports_identity(provider: EvidenceProvider, capsys: pytest.CaptureFixture[str], failure: str, diagnostic: str) -> None:
    selection = provider.verify()
    output = provider.root / "github output"
    original = b"prior=value\n"
    output.write_bytes(original)
    expected = provider.root / "approved.json"
    args = ["--github-output", str(output)]
    if failure in {"invalid-pin", "changed-pin"}:
        selection["artifact"]["digest"] = "sha256:" + "c" * 64
        expected.write_text("{}" if failure == "invalid-pin" else json.dumps(selection), encoding="utf-8")
        args += ["--expected", str(expected)]
    elif failure == "failed-job":
        provider.jobs[3]["steps"][0]["conclusion"] = "failure"
    elif failure == "signature":
        provider.signature[0]["verificationResult"]["signature"]["certificate"]["buildTrigger"] = "workflow_dispatch"
    else:
        provider.responses[ARTIFACT_ENDPOINT] = {**provider.artifact, "digest": "sha256:" + "c" * 64}
    assert provider.cli(*args) == 1
    assert output.read_bytes() == original
    assert not (provider.root / "selection.json").exists()
    captured = capsys.readouterr()
    assert captured.out == ""
    assert diagnostic in captured.err


@pytest.mark.parametrize("name", NATIVE_RUNNERS)
@pytest.mark.parametrize("self_hosted", [False, True])
def test_native_job_requires_its_configured_host(provider: EvidenceProvider, name: str, self_hosted: bool) -> None:
    job = next(job for job in provider.jobs if job["name"] == name)
    wrong_os = "windows-latest" if NATIVE_RUNNERS[name] == ["ubuntu-latest"] else "ubuntu-latest"
    job["labels"] = ["self-hosted"] if self_hosted else [wrong_os]
    with pytest.raises(ValueError, match="required hosted platform"):
        provider.verify()
    assert provider.downloads == []


def test_signed_manifest_retains_one_mib_limit(provider: EvidenceProvider) -> None:
    provider.document_text = " " * (1024 * 1024 + 1)
    with pytest.raises(ValueError, match=r"size|bound"):
        provider.verify()
    assert provider.gh_calls == []
