"""Exercise the deployed benchmark fetch step with the installed RRT consumer."""

from dataclasses import replace
from typing import TYPE_CHECKING

import pytest
from research_repo_tools import release_staging, staged_benchmark
from research_repo_tools.evidence import deterministic_json, sha256
from research_repo_tools.release_assets import GitHubRelease, ReleaseTarget

from tests.tooling.support_checkout import REPO_ROOT as ROOT
from tests.tooling.support_evidence import REPOSITORY, run_release_step, staged_transfer
from tests.tooling.support_workflow import read_workflow

if TYPE_CHECKING:
    from pathlib import Path

TAG = "v0.5.42"
SHA = "a" * 40
TARGET = ReleaseTarget(REPOSITORY, TAG, 42, SHA, TAG)
CRATE = "la-stack-0.5.42.crate"
ARCHIVE = f"la-stack-{TAG}-criterion-baseline.tar.gz"
FILES = {CRATE: b"original crate", ARCHIVE: b"original archive", "policy.json": b"{}", "acceptance.json": b"original acceptance"}


def release_record(files: dict[str, bytes]) -> GitHubRelease:
    return GitHubRelease(
        REPOSITORY,
        TAG,
        42,
        draft=True,
        immutable=False,
        prerelease=False,
        assets=tuple((name, i, len(payload), sha256(payload)) for i, (name, payload) in enumerate(files.items(), 1)),
        title=TAG,
        body="Reviewed notes",
        asset_states=tuple((i, "uploaded") for i in range(1, len(files) + 1)),
        html_url=f"https://github.com/{REPOSITORY}/releases/tag/{TAG}",
    )


@pytest.mark.parametrize(
    ("job", "failure"),
    [(job, failure) for job in ("fetch", "confirm-draft") for failure in ("none", "tag", "commit", "attempt", "digest", "asset-id")] + [("fetch", "bytes")],
)
def test_checkout_free_reads_authenticate_entire_original_transfer(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], job: str, failure: str
) -> None:
    workflow = read_workflow(ROOT / ".github/workflows/release-benchmarks.yml")
    confirm = job == "confirm-draft"
    operation = "confirm-benchmark" if confirm else "receive-benchmark"
    step = next(item for item in workflow["jobs"][job]["steps"] if item.get("id") == ("confirm" if confirm else "retrieve"))
    monkeypatch.chdir(tmp_path)
    transfer = staged_transfer(TARGET, FILES)
    digest = "c" * 64 if failure == "digest" else sha256(transfer)
    event = tmp_path / "event.json"
    event.write_bytes(deterministic_json({"inputs": {"tag": TAG, "transfer": transfer.decode(), "digest": digest}}))
    for key, value in {
        "GITHUB_REPOSITORY": REPOSITORY,
        "GITHUB_EVENT_NAME": "workflow_dispatch",
        "GITHUB_EVENT_PATH": str(event),
        "GITHUB_RUN_ATTEMPT": "2" if failure == "attempt" else "1",
        "GITHUB_SHA": "d" * 40 if failure == "commit" else SHA,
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
    monkeypatch.setattr(staged_benchmark if confirm else release_staging, "_observe_release_target", lambda *_args, **_kwargs: observed)

    def download(_root: Path, _repo: str, identifier: int, _size: int) -> bytes:
        payload = tuple(FILES.values())[identifier - 1]
        return bytes([payload[0] ^ 1]) + payload[1:] if failure == "bytes" else payload

    monkeypatch.setattr(release_staging, "_download", download)
    destination = tmp_path / "incoming-candidate"
    status = run_release_step(
        step["run"],
        tmp_path,
        ("workflow", operation),
        expected_arguments=["--repository", REPOSITORY] if confirm else ["--repository", REPOSITORY, "--directory", "incoming-candidate"],
    )
    if failure == "none":
        assert status == 0, capsys.readouterr().err
        if confirm:
            assert not destination.exists()
        else:
            assert {p.name: p.read_bytes() for p in destination.iterdir()} == FILES
    else:
        assert status != 0
        diagnostic = {
            "attempt": "original benchmark dispatch attempt",
            "tag": "benchmark dispatch differs",
            "commit": "benchmark dispatch differs",
            "digest": "trusted transfer",
            "asset-id": "release assets differ from the reviewed inventory",
            "bytes": "downloaded bytes differ",
        }[failure]
        assert diagnostic in capsys.readouterr().err
        assert not destination.exists()
