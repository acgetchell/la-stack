"""Rehearse the shared staging journal, original dispatch and immutable package selection."""

import json
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING

import pytest
import yaml
from research_repo_tools import config, registry_dispatch, release_assets, release_publishing, release_staging, release_workflow
from research_repo_tools.evidence import deterministic_json, sha256
from research_repo_tools.published_event import PublishedEventPolicy, PublishedEventSelection
from research_repo_tools.registry import RegistryVersion
from research_repo_tools.release_assets import GitHubRelease, ReleaseTarget, serialize_release_target

from tests.tooling.support_evidence import run_asset_step
from tooling import release_candidate as candidate

if TYPE_CHECKING:
    from collections.abc import Callable

ROOT = Path(__file__).resolve().parents[2]
TAG = "v0.5.42"
SHA = "a" * 40
TARGET = ReleaseTarget(candidate.REPOSITORY, TAG, 42, SHA, TAG)
CRATE = "la-stack-0.5.42.crate"
ARCHIVE = f"la-stack-{TAG}-criterion-baseline.tar.gz"
FILES = {CRATE: b"original crate", ARCHIVE: b"original archive", "policy.json": b"{}", "acceptance.json": b"original acceptance"}


def release_record(files: dict[str, bytes]) -> GitHubRelease:
    return GitHubRelease(
        candidate.REPOSITORY,
        TAG,
        42,
        draft=True,
        immutable=False,
        prerelease=False,
        assets=tuple((name, i, len(payload), sha256(payload)) for i, (name, payload) in enumerate(files.items(), 1)),
        title=TAG,
        body="Reviewed notes",
        asset_states=tuple((i, "uploaded") for i in range(1, len(files) + 1)),
        html_url=f"https://github.com/{candidate.REPOSITORY}/releases/tag/{TAG}",
    )


def test_partial_stage_resumes_same_draft_and_original_ids(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    settings = config.load(root=ROOT)
    hosted: dict[str, bytes] = {}
    posts: list[str] = []
    interrupted = False

    def observe(_root: Path, target: ReleaseTarget, **_kwargs: object) -> GitHubRelease:
        assert target == TARGET
        return release_record(hosted)

    def github(_root: Path, arguments: list[str]) -> str:
        nonlocal interrupted
        assert arguments[:3] == ["api", "--method", "POST"]
        url = arguments[3]
        name = url.split("assets?name=")[1]
        assert url.startswith(f"https://uploads.github.com/repos/{candidate.REPOSITORY}/releases/42/")
        assert name not in hosted
        if name == ARCHIVE and not interrupted:
            interrupted = True
            message = "fixture interrupted after the crate upload"
            raise OSError(message)
        hosted[name] = Path(arguments[-1]).read_bytes()
        posts.append(name)
        return ""

    def download(_root: Path, _repository: str, identifier: int, _limit: int) -> bytes:
        return tuple(hosted.values())[identifier - 1]

    monkeypatch.setattr("research_repo_tools.dependency_provenance.check_release_dependencies", lambda *_args, **_kwargs: ())
    monkeypatch.setattr(release_assets, "_gh", github)
    monkeypatch.setattr(release_assets, "_download", download)
    monkeypatch.setattr(release_assets, "_observe_release_target", observe)
    monkeypatch.setattr(release_staging, "_observe_release_target", observe)
    with pytest.raises(ValueError, match="preserve the journal"):
        release_workflow._stage_or_review(settings, "stage", tmp_path, TARGET, FILES)
    journal = json.loads((tmp_path / "staging.json").read_bytes())
    assert journal["state"] == "staging"
    assert journal["assets"][CRATE]["id"] == 1
    assert not (tmp_path / "transfer.json").exists()
    with pytest.raises(ValueError, match="original target or input bytes"):
        release_workflow._stage_or_review(settings, "stage", tmp_path, replace(TARGET, release_id=43), FILES)
    release_workflow._stage_or_review(settings, "stage", tmp_path, TARGET, FILES)
    transfer = (tmp_path / "transfer.json").read_bytes()
    assert json.loads(transfer)["assets"][CRATE] == journal["assets"][CRATE]
    assert (tmp_path / "staged-content.sha256").is_file()
    release_workflow._stage_or_review(settings, "stage", tmp_path, TARGET, FILES)
    assert posts == list(FILES)
    assert hosted == FILES
    assert (tmp_path / "transfer.json").read_bytes() == transfer


def staged_transfer() -> bytes:
    inputs = {name: {"size": len(data), "sha256": sha256(data)} for name, data in FILES.items()}
    return deterministic_json(
        {
            "schema": "research-repo-tools/release-asset-batch/v1",
            "state": "complete",
            "target": json.loads(serialize_release_target(TARGET)),
            "inputs": inputs,
            "assets": {name: {**values, "id": i} for i, (name, values) in enumerate(inputs.items(), 1)},
            "dependencies_sha256": "b" * 64,
        }
    )


@pytest.mark.parametrize("failure", ["none", "tag", "commit", "digest", "asset-id", "bytes"])
def test_checkout_free_fetch_authenticates_entire_original_transfer(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], failure: str
) -> None:
    workflow = yaml.safe_load((ROOT / ".github/workflows/release-benchmarks.yml").read_bytes())
    step = next(item for item in workflow["jobs"]["fetch"]["steps"] if item.get("name") == "Retrieve exact independently selected draft assets")
    monkeypatch.chdir(tmp_path)
    transfer = staged_transfer()
    digest = "c" * 64 if failure == "digest" else sha256(transfer)
    for key, value in {
        "RUNNER_TEMP": str(tmp_path),
        "CANDIDATE_TRANSFER": transfer.decode(),
        "TRANSFER_DIGEST": digest,
        "GITHUB_SHA": "d" * 40 if failure == "commit" else SHA,
        "RELEASE_TAG": TAG,
        "GITHUB_REF": "refs/heads/main" if failure == "tag" else f"refs/tags/{TAG}",
    }.items():
        monkeypatch.setenv(key, value)
    observed = release_record(FILES)
    if failure == "asset-id":
        observed = replace(
            observed,
            assets=tuple((name, identifier + 1, size, digest) for name, identifier, size, digest in observed.assets),
            asset_states=tuple((identifier + 1, state) for identifier, state in observed.asset_states),
        )
    monkeypatch.setattr(release_staging, "_observe_release_target", lambda *_args, **_kwargs: observed)

    def download(_root: Path, _repo: str, identifier: int, _size: int) -> bytes:
        payload = tuple(FILES.values())[identifier - 1]
        return bytes([payload[0] ^ 1]) + payload[1:] if failure == "bytes" else payload

    monkeypatch.setattr(release_staging, "_download", download)
    destination = tmp_path / "incoming-candidate"
    status = run_asset_step(
        step["run"],
        tmp_path,
        "receive",
        expected_arguments=["--target", "target.json", "--transfer", "transfer.json", "--transfer-sha256", digest, "--output", "incoming-candidate"],
    )
    if failure == "none":
        assert status == 0, capsys.readouterr().err
        assert {p.name: p.read_bytes() for p in destination.iterdir()} == FILES
    else:
        assert status != 0
        diagnostic = {
            "tag": "benchmark dispatch requires its original tag ref",
            "commit": "transfer target differs from the dispatched repository, tag or commit",
            "digest": "trusted transfer",
            "asset-id": "asset identity changed",
            "bytes": "downloaded bytes differ",
        }[failure]
        assert diagnostic in capsys.readouterr().err
        assert not destination.exists()


@pytest.mark.parametrize("outcome", ["waiting", "invalid-receipt", "published", "wrong-checksum"])
def test_registry_recovery_reuses_current_run_or_verifies_checksum(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], outcome: str
) -> None:
    settings = config.load(root=ROOT)
    transfer = staged_transfer()
    proof = {"run": 17, "attempt": 1, "artifact": 23, "digest": "sha256:" + "b" * 64}
    request = deterministic_json({"ref": TAG, "inputs": {"tag": TAG, "transfer": transfer.decode(), "proof": json.dumps(proof)}})
    (tmp_path / "transfer.json").write_bytes(transfer)
    (tmp_path / "reviewed.sha256").write_text(sha256(transfer), encoding="utf-8")
    (tmp_path / "dispatch.json").write_bytes(request)
    (tmp_path / "dispatch.run.json").write_bytes(deterministic_json({"run": 31, "request_sha256": sha256(request)}))
    published = replace(release_record(FILES), draft=False, immutable=True)
    version = RegistryVersion(
        "crates-io", "la-stack", TAG[1:], outcome in {"published", "wrong-checksum"}, "a" * 64 if outcome == "wrong-checksum" else sha256(FILES[CRATE])
    )

    def released_policy(root: Path, commit: str) -> bytes:
        assert root == ROOT
        assert commit == TARGET.commit
        return (root / "tooling/release-workflow.toml").read_bytes()

    verified: list[PublishedEventSelection] = []

    def verify_event(
        policy: PublishedEventPolicy, target: ReleaseTarget, selection: PublishedEventSelection, _read: Callable[[str], object]
    ) -> dict[str, object]:
        assert policy.validation.workflow == ".github/workflows/verify-release.yml"
        assert policy.validation.repository == candidate.REPOSITORY
        assert target == TARGET
        assert selection == PublishedEventSelection(17, 1, 23, "sha256:" + "b" * 64)
        verified.append(selection)
        if outcome == "invalid-receipt":
            message = "published event receipt differs"
            raise ValueError(message)
        return {}

    monkeypatch.setattr(release_workflow, "_released_workflow_policy", released_policy)
    monkeypatch.setattr(registry_dispatch, "lookup_version", lambda *_args: version)
    monkeypatch.setattr(registry_dispatch, "_history", lambda *_args: [{"id": 31, "run_attempt": 1, "status": "waiting", "conclusion": None}])
    monkeypatch.setattr(registry_dispatch, "verify_published_event", verify_event)
    monkeypatch.setattr(registry_dispatch, "_dispatch", lambda *_args: pytest.fail("recovery sent another dispatch"))
    monkeypatch.setattr(registry_dispatch, "verify_published_inventory", lambda *_args, **_kwargs: published)
    monkeypatch.setattr(release_staging, "verify_published_inventory", lambda *_args, **_kwargs: published)
    monkeypatch.setattr("research_repo_tools.dependency_provenance.check_release_dependencies", lambda *_args, **_kwargs: ())
    monkeypatch.setattr(release_publishing, "lookup_release", lambda *_args: published)
    monkeypatch.setattr(release_publishing, "_release_assertions", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(release_publishing, "_remote_commit", lambda *_args: SHA)
    monkeypatch.setattr(release_publishing, "wait_for_version", lambda *_args, **_kwargs: version)
    if outcome == "invalid-receipt":
        with pytest.raises(ValueError, match="published event receipt differs"):
            registry_dispatch.upload(settings, TARGET, tmp_path)
        assert "actions/runs/31" not in capsys.readouterr().out
    elif outcome == "wrong-checksum":
        with pytest.raises(ValueError, match=r"checksum|digest|SHA-256"):
            registry_dispatch.upload(settings, TARGET, tmp_path)
    else:
        registry_dispatch.upload(settings, TARGET, tmp_path)
        output = capsys.readouterr().out
        assert ("actions/runs/31" if outcome == "waiting" else "Verified the published") in output
    assert len(verified) == int(outcome in {"waiting", "invalid-receipt"})
