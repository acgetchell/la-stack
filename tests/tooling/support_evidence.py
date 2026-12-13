"""Independent release evidence and provider fixtures shared by consumer tests."""

import hashlib
import io
import json
import os
import shlex
import subprocess
import sys
import tarfile
from collections import ChainMap
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING, Any

from research_repo_tools import release_assets, release_evidence, release_interfaces, release_validation
from research_repo_tools.cli import main, parser
from research_repo_tools.config import load
from research_repo_tools.evidence import deterministic_json, sha256
from research_repo_tools.process import run_command
from research_repo_tools.release_assets import ReleaseTarget, serialize_release_target
from research_repo_tools.release_interfaces import load_evidence_policy

from tests.tooling.support_checkout import REPO_ROOT

if TYPE_CHECKING:
    import pytest

ISOLATED_RELEASE_PREFIX = ["-I", "-B", "-m", "research_repo_tools"]


def run_bash_fixture(source: str, cwd: Path, env: dict[str, str] | None = None) -> subprocess.CompletedProcess[str]:
    """Write a temporary script and run it in cwd without inheriting shell startup hooks."""
    combined = ChainMap(env or {}, os.environ)
    environment = {key: value for key, value in combined.items() if key not in {"BASH_ENV", "SHELLOPTS", "BASHOPTS"}}
    with TemporaryDirectory() as directory:
        script = Path(directory) / "workflow step.sh"
        script.write_text(source, encoding="utf-8", newline="\n")
        return run_command("bash", ["--noprofile", "--norc", "-eu", "-o", "pipefail", script.as_posix()], cwd=cwd, env=environment, check=False)


def artifact_api_fixture(prefix: str, *, workflow: str, event: str, ref: str) -> tuple[str, dict[str, str]]:
    """Model the GitHub API responses consumed by RRT's rendered artifact checks."""
    workflow_path = f".github/workflows/{workflow}"
    branch = ref.split("/", 2)[-1]
    repository = {"id": 42, "full_name": REPOSITORY}
    identity = {"id": 101, "head_sha": COMMIT, "head_branch": branch}
    run = {**identity, "repository": repository, "head_repository": repository, "event": event, "run_attempt": 2, "path": workflow_path}
    digest = "a" * 64
    artifact = {
        "id": 301,
        "name": f"{prefix}-101-2",
        "expired": False,
        "size_in_bytes": 256,
        "digest": f"sha256:{digest}",
        "workflow_run": {**identity, "repository_id": 42, "head_repository_id": 42},
    }
    env = {
        "GITHUB_REPOSITORY": REPOSITORY,
        "GITHUB_REPOSITORY_ID": "42",
        "GITHUB_RUN_ID": "101",
        "GITHUB_RUN_ATTEMPT": "2",
        "GITHUB_SHA": COMMIT,
        "GITHUB_REF": ref,
        "GITHUB_REF_NAME": branch,
        "GITHUB_EVENT_NAME": event,
        "GITHUB_WORKFLOW_REF": f"{REPOSITORY}/{workflow_path}@{ref}",
        "HANDOFF_ATTEMPT": "2",
        "HANDOFF_DIGEST": digest,
        "HANDOFF_ID": "301",
        "HANDOFF_PREFIX": prefix,
        "FIXTURE_RUN": json.dumps(run),
        "FIXTURE_ARTIFACT": json.dumps(artifact),
    }
    script = """gh() {
        case "$1 $2" in
          "api repos/$GITHUB_REPOSITORY/actions/runs/101") echo "$FIXTURE_RUN" ;;
          "api repos/$GITHUB_REPOSITORY/actions/artifacts/301") echo "$FIXTURE_ARTIFACT" ;;
          *) return 2 ;;
        esac
    }
    """
    return script, env


def staged_transfer(target: ReleaseTarget, files: dict[str, bytes]) -> bytes:
    """Describe the independently staged files and original asset IDs."""
    inputs = {name: {"size": len(data), "sha256": sha256(data)} for name, data in files.items()}
    return deterministic_json(
        {
            "schema": "research-repo-tools/release-asset-batch/v1",
            "state": "complete",
            "target": json.loads(serialize_release_target(target)),
            "inputs": inputs,
            "assets": {name: {**values, "id": i} for i, (name, values) in enumerate(inputs.items(), 1)},
            "dependencies_sha256": "b" * 64,
        }
    )


def recorded_arguments(stdout: str) -> list[str]:
    """Remove exactly one NUL terminator, preserving empty arguments."""
    assert stdout.endswith("\0")
    return stdout[:-1].split("\0")


def run_release_step(script: str, directory: Path, command: tuple[str, str], *, expected_arguments: list[str] | None = None) -> int:
    """Execute the workflow's Bash guards and replay its exact arguments with the installed CLI."""
    shell = "python() { printf '%s\\0' \"$@\"; }\n" + script
    result = run_bash_fixture(shell, directory)
    if result.returncode:
        assert not result.stdout, "workflow invoked the release command before rejecting its inputs"
        sys.stderr.write(result.stderr)
        return result.returncode
    arguments = recorded_arguments(result.stdout)
    assert arguments[: len(ISOLATED_RELEASE_PREFIX) + 3] == [*ISOLATED_RELEASE_PREFIX, "release", *command]
    if expected_arguments is not None:
        assert arguments[len(ISOLATED_RELEASE_PREFIX) + 3 :] == expected_arguments
    return main(["--root", str(directory), *arguments[len(ISOLATED_RELEASE_PREFIX) :]])


REPOSITORY = "acgetchell/la-stack"
COMMIT = "a" * 40
DIGEST = "sha256:" + "b" * 64
RUN_ENDPOINT = "actions/runs/101"
JOBS_ENDPOINT = "actions/runs/101/attempts/2/jobs?per_page=100&page=1"
ARTIFACTS_ENDPOINT = "actions/runs/101/artifacts?per_page=100&page=1"
ARTIFACT_ENDPOINT = "actions/artifacts/301"
RUNS_ENDPOINT = f"actions/workflows/9/runs?event=push&branch=main&head_sha={COMMIT}&per_page=100&page=1"
INVOCATION = f"https://github.com/{REPOSITORY}/actions/runs/101/attempts/2"
CRATE = "la-stack-0.5.42.crate"
TOOLS = {"cargo": "cargo 1.100.1 (fixture)", "rustc": "rustc 1.100.1 (fixture)"}
POLICY = load_evidence_policy(REPO_ROOT / "tooling/release-evidence.toml")
NATIVE_GATES = (
    ("prepare (ubuntu-latest)", ("Set up declared tools", "Run CI policy checks"), 201),
    ("prepare (macos-latest)", ("Set up declared tools", "Run CI policy checks"), 202),
    ("prepare (windows-latest)", ("Set up declared tools", "Run CI policy checks"), 203),
    (
        "release-package",
        ("Verify default and exact Cargo packages", "Prepare signing inputs from the validated package", "Retain original package and validation manifest"),
        204,
    ),
    *(
        (f"native-{stage} ({platform})", ("Set up declared tools", "Run native validation"), 206 + platform_index * 4 + stage_index)
        for platform_index, platform in enumerate(("ubuntu-latest", "macos-latest", "windows-latest"))
        for stage_index, stage in enumerate(("rust", "python", "candidate", "dependencies"))
    ),
)
NATIVE_RUNNERS = {name: [name.rsplit(" (", 1)[1].removesuffix(")")] for name, _, _ in NATIVE_GATES if name != "release-package"}
SIGNING_STEPS = (
    "Require the verified package producer",
    "Download the verified package artifact",
    "Capture successful native validation identities",
    "Require successful native jobs from this attempt",
    "Sign original main validation evidence",
    "Upload signed validation evidence",
)


def install_clean_checkout(patch: pytest.MonkeyPatch, checkout: Path, commit: str) -> None:
    """Supply read-only Git responses to the installed checkout verifier."""
    options = ("--no-pager", "--no-optional-locks", "--no-replace-objects", "-c", "core.fsmonitor=false", "-c", "diff.autoRefreshIndex=false")

    def git(executable: str | Path, args: list[str], *, cwd: Path, timeout: int, **_kwargs: object) -> subprocess.CompletedProcess[bytes]:
        assert cwd.samefile(checkout)
        assert timeout == 30
        assert Path(executable).is_absolute()
        assert tuple(args[: len(options)]) == options
        command = tuple(args[len(options) :])
        responses = {
            ("rev-parse", "HEAD"): f"{commit}\n".encode("ascii"),
            ("ls-files", "-v", "-z"): b"H Cargo.toml\0",
            ("submodule", "foreach", "--quiet", "--recursive", shlex.join((Path(executable).as_posix(), *options, "ls-files", "-v", "-z"))): b"",
            ("status", "--porcelain", "-z", "--untracked-files=all", "--ignore-submodules=none"): b"",
        }
        assert command in responses, f"unexpected read-only Git command: {command}"
        return subprocess.CompletedProcess(args, 0, stdout=responses[command], stderr=b"")

    patch.setattr(release_assets, "run_command_bytes", git)


class EvidenceProvider:
    """Keep signed inputs independent from live provider responses."""

    def __init__(self, root: Path) -> None:
        """Create independent signed and provider identities for one CI attempt."""
        self.root = root
        buffer = io.BytesIO()
        with tarfile.open(fileobj=buffer, mode="w:gz") as archive:
            for name, data in {
                "Cargo.toml": b'[package]\nname="la-stack"\nversion="0.5.42"\n',
                ".cargo_vcs_info.json": json.dumps({"git": {"sha1": COMMIT}, "path_in_vcs": ""}).encode("utf-8"),
            }.items():
                entry = tarfile.TarInfo(f"la-stack-0.5.42/{name}")
                entry.size = len(data)
                archive.addfile(entry, io.BytesIO(data))
        self.crate = buffer.getvalue()
        self.run: dict[str, Any] = {
            "id": 101,
            "run_attempt": 2,
            "workflow_id": 9,
            "path": ".github/workflows/ci.yml",
            "name": "CI",
            "event": "push",
            "head_branch": "main",
            "head_sha": COMMIT,
            "pull_requests": [],
            "repository": {"id": 11, "full_name": REPOSITORY},
            "head_repository": {"id": 11, "full_name": REPOSITORY},
            "status": "completed",
            "conclusion": "success",
        }
        gates = [*NATIVE_GATES, ("release-evidence", SIGNING_STEPS, 205)]
        self.jobs: list[dict[str, Any]] = [
            {
                "id": identifier,
                "name": name,
                "run_id": 101,
                "run_attempt": 2,
                "head_branch": "main",
                "head_sha": COMMIT,
                "status": "completed",
                "conclusion": "success",
                "labels": NATIVE_RUNNERS.get(name, ["ubuntu-latest"]).copy(),
                "steps": [{"number": number, "name": step, "status": "completed", "conclusion": "success"} for number, step in enumerate(steps, 1)],
            }
            for name, steps, identifier in gates
        ]
        self.artifact: dict[str, Any] = {
            "id": 301,
            "name": "release-evidence-101-2",
            "expired": False,
            "digest": DIGEST,
            "size_in_bytes": 512,
            "workflow_run": {"id": 101, "head_sha": COMMIT, "head_branch": "main", "repository_id": 11, "head_repository_id": 11},
        }
        self.document: dict[str, Any] = {
            "schema": "research-repo-tools/release-evidence/v1",
            "policy": {
                "repository": REPOSITORY,
                "workflow": ".github/workflows/ci.yml",
                "workflow_name": "CI",
                "ref": "refs/heads/main",
                "event": "push",
                "required_steps": {name: list(steps) for name, steps, _ in NATIVE_GATES},
                "runner_labels": deepcopy(NATIVE_RUNNERS),
                "artifact_prefix": "release-evidence",
                "guarantee": "cargo-archive",
                "signing_job": {"release-evidence": list(SIGNING_STEPS)},
                "path_in_vcs": "",
            },
            "run": {
                "id": 101,
                "run_attempt": 2,
                "head_sha": COMMIT,
                "head_branch": "main",
                "workflow_id": 9,
                "path": ".github/workflows/ci.yml",
                "name": "CI",
                "event": "push",
                "repository_id": 11,
                "head_repository_id": 11,
            },
            "archive": {"file": CRATE, "sha256": hashlib.sha256(self.crate).hexdigest(), "tools": TOOLS.copy()},
            "package": {"name": "la-stack", "version": "0.5.42"},
        }
        self.signature = [{"verificationResult": {"signature": {"certificate": {"runInvocationURI": INVOCATION, "buildTrigger": "push"}}}}]
        self.responses: dict[str, Any] = {
            "actions/workflows/ci.yml": {"id": 9, "path": ".github/workflows/ci.yml", "name": "CI", "state": "active"},
            RUNS_ENDPOINT: {"workflow_runs": [self.run]},
            RUN_ENDPOINT: self.run,
            JOBS_ENDPOINT: {"jobs": self.jobs},
            ARTIFACTS_ENDPOINT: {"artifacts": [self.artifact]},
            ARTIFACT_ENDPOINT: self.artifact,
        }
        self.scripted: dict[str, list[Any]] = {}
        self.api_calls: list[str] = []
        self.gh_calls: list[tuple[str, ...]] = []
        self.downloads: list[tuple[str, dict[str, Any], Path, tuple[str, ...]]] = []
        self.document_text: str | None = None
        self.signature_text: str | None = None

    def api(self, endpoint: str, *, repository: str) -> Any:
        """Return an isolated response while recording authenticated requests."""
        assert repository == REPOSITORY
        self.api_calls.append(endpoint)
        if endpoint in self.scripted:
            return deepcopy(self.scripted[endpoint].pop(0))
        assert endpoint in self.responses, f"unexpected authenticated request: {endpoint}"
        return deepcopy(self.responses[endpoint])

    def gh(self, *args: str) -> str:
        """Return the selected attestation response without a provider process."""
        assert args[:2] == ("attestation", "verify")
        self.gh_calls.append(args)
        return self.signature_text if self.signature_text is not None else json.dumps(self.signature)

    def download(self, repository: str, artifact: dict[str, Any], directory: Path, names: tuple[str, ...], **options: int | None) -> None:
        """Write the independently authored evidence and signature fixture."""
        # ZIP authentication and extraction are covered by the shared package.
        # Supply the manifest, signature bundle and original archived crate.
        self.downloads.append((repository, deepcopy(artifact), directory, names))
        assert names == ("validation.json", "validation.sigstore.json", CRATE)
        assert options == {"max_bytes": 32 * 1024 * 1024, "max_expanded_bytes": 32 * 1024 * 1024, "backup": None}
        directory.mkdir()
        (directory / CRATE).write_bytes(self.crate)
        payload = self.document_text if self.document_text is not None else json.dumps(self.document)
        (directory / "validation.json").write_text(payload, encoding="utf-8")
        (directory / "validation.sigstore.json").write_text('{"fixture":"signed bundle"}', encoding="utf-8")

    def verify(self, identity: str | None = None) -> dict[str, Any]:
        """Exercise the public verifier with independently authored signed data."""
        return json.loads(
            release_evidence.verify_release_evidence(
                POLICY,
                "0.5.42",
                COMMIT,
                lambda endpoint: self.api(endpoint, repository=REPOSITORY),
                expected=identity.encode() if identity is not None else None,
            )
        )

    def seal(self, output: Path) -> None:
        """Exercise the installed producer including its environment/output guards."""
        (self.root / CRATE).write_bytes(self.crate)
        (self.root / "tools.json").write_text(json.dumps(TOOLS), encoding="utf-8")
        args = parser().parse_args(
            [
                "release",
                "evidence",
                "create",
                "tooling/release-evidence.toml",
                "--checkout",
                str(self.root),
                "--commit",
                COMMIT,
                "--version",
                "0.5.42",
                "--run-id",
                "101",
                "--attempt",
                "2",
                "--output",
                str(output),
                "--archive",
                str(self.root / CRATE),
                "--tools",
                str(self.root / "tools.json"),
            ]
        )
        release_interfaces.run_evidence(args, load(root=self.root))

    def install(self, patch: pytest.MonkeyPatch) -> None:
        """Fake authenticated services and Git observations, leaving policy/CLI real."""
        patch.setattr(release_interfaces, "api", self.api)
        patch.setattr(release_validation, "gh", self.gh)
        patch.setattr(release_evidence, "download_artifact", self.download)
        install_clean_checkout(patch, self.root, COMMIT)

    def cli(self, *args: str) -> int:
        """Run the installed verifier with the fixture's exact source selection."""
        return main(
            [
                "--root",
                str(self.root),
                "release",
                "evidence",
                "verify",
                "tooling/release-evidence.toml",
                "--checkout",
                str(self.root),
                "--commit",
                COMMIT,
                "--version",
                "0.5.42",
                "--output",
                str(self.root / "selection.json"),
                *args,
            ]
        )
