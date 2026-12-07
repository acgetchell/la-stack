"""Exercise release command transport and the installed retained-draft handoff."""

import base64
import hashlib
import json
import os
import re
import runpy
import shlex
import shutil
import subprocess
import sys
import tomllib
from copy import deepcopy
from pathlib import Path
from typing import Any

import pytest
import yaml
from research_repo_tools import changelog, draft_workflow, release_assets, release_drafts, release_evidence, release_publishing, release_validation
from research_repo_tools.cli import main as shared_main, parser
from research_repo_tools.evidence import deterministic_json
from research_repo_tools.just_inspect import dry_run
from research_repo_tools.process import run_command
from research_repo_tools.release_backup import evidence_directory

from tests.tooling.support_evidence import COMMIT, ISOLATED_RELEASE_PREFIX, POLICY, REPOSITORY, EvidenceProvider, run_bash_fixture, run_release_step

ROOT = Path(__file__).resolve().parents[2]
TAG = "v0.5.42"
WORKFLOW = ROOT / ".github/workflows/prepare-release.yml"


@pytest.mark.parametrize(
    ("filename", "resource", "producer", "consumers"),
    [
        ("prepare-release.yml", "prepare-draft.yml", "verify", ("prepare",)),
        ("release-benchmarks.yml", "release-benchmarks.yml", "runtime", ("fetch", "verify")),
        ("publish-crates.yml", "publish-crates.yml", "verify", ("publish",)),
    ],
)
def test_hosted_release_jobs_install_the_runtime_recorded_from_the_lock(filename: str, resource: str, producer: str, consumers: tuple[str, ...]) -> None:
    jobs = yaml.safe_load((WORKFLOW.parent / filename).read_bytes())["jobs"]
    template = yaml.safe_load(changelog.template(resource, owner="acgetchell", repository="la-stack"))["jobs"]
    outputs = jobs[producer]["outputs"]
    for name in ("runtime-id", "runtime-digest", "runtime-policy", "runtime-uv"):
        assert outputs[name] == template[producer]["outputs"][name]
    for name in (producer, *consumers):
        actual = {step.get("name"): step for step in jobs[name]["steps"]}
        expected = {step.get("name"): step for step in template[name]["steps"]}
        names = (
            ("Record and test the minimal locked runtime", "Retain reviewed wheels and source-build evidence")
            if name == producer
            else ("Authenticate the original runtime producer", "Download the authenticated runtime bundle", "Install the producer's exact runtime wheels")
        )
        for step in names:
            observed = actual[step].copy()
            shipped = expected[step].copy()
            if filename == "prepare-release.yml" and step == "Download the authenticated runtime bundle":
                assert observed.pop("id") == "runtime-download"
                assert observed.pop("continue-on-error") is True
                retry = actual["Retry the authenticated runtime download"]
                assert retry["if"] == "steps.runtime-download.outcome == 'failure'"
                assert retry["uses"] == shipped["uses"]
                assert retry["with"] == shipped["with"]
                assert "continue-on-error" not in retry
            for definition in (observed, shipped):
                if "run" in definition:
                    # Allow wrapping of shell arguments and jq conditionals for the YAML line limit.
                    definition["run"] = re.sub(r" \\\n +|\n +(?=then error\()", " ", definition["run"])
            assert observed == shipped
        if name != producer:
            for key in ("HANDOFF_PREFIX", "HANDOFF_ID", "HANDOFF_DIGEST", "RUNTIME_DIGEST", "RUNTIME_UV"):
                assert jobs[name]["env"][key] == template[name]["env"][key]
            attempt_output = "validated-attempt" if filename == "prepare-release.yml" else "attempt"
            assert jobs[name]["env"]["HANDOFF_ATTEMPT"] == "${{ needs." + producer + ".outputs." + attempt_output + " }}"
            assert outputs[attempt_output] == "${{ github.run_attempt }}"


def test_draft_verification_handoff_uses_the_installed_cli_path_contract(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Run the workflow shell, then replay its evidence call with the real parser."""
    checkout, runner = tmp_path / "checkout with spaces", tmp_path / "runner temp"
    (checkout / "tooling").mkdir(parents=True)
    runner.mkdir()
    (checkout / "Cargo.toml").write_text('[package]\nname = "la-stack"\nversion = "0.5.42"\n', encoding="utf-8", newline="\n")
    (checkout / "pyproject.toml").write_text(
        '[tool.research-repo-tools.publishing]\nregistry = "crates-io"\npackage = "la-stack"\nrepository = "acgetchell/la-stack"\n'
        'required-checks = [{name = "build", app-id = 15368}]\n',
        encoding="utf-8",
        newline="\n",
    )
    policy = (ROOT / "tooling/release-evidence.toml").read_bytes()
    (checkout / "tooling/release-evidence.toml").write_bytes(policy)
    calls = tmp_path / "calls.jsonl"
    recorder = tmp_path / "record.py"
    recorder.write_text(
        "import json, os, pathlib, sys\n"
        'with pathlib.Path(os.environ["FIXTURE_CALLS"]).open("a", encoding="utf-8", newline="\\n") as stream:\n'
        '    stream.write(json.dumps(sys.argv[1:]) + "\\n")\n',
        encoding="utf-8",
        newline="\n",
    )
    workflow = yaml.safe_load(WORKFLOW.read_bytes())
    step = next(step for step in workflow["jobs"]["verify"]["steps"] if step.get("id") == "source")
    shell = 'git() { if [[ "$2" == rev-parse ]]; then printf "%s\\n" "$GITHUB_SHA"; else [[ "$2" == merge-base && "$3" == --is-ancestor ]]; fi; }\n' + step[
        "run"
    ].replace('"$RUNNER_TEMP/test-runtime/bin/python"', f"{shlex.quote(Path(sys.executable).as_posix())} {shlex.quote(recorder.as_posix())}")
    output = runner / "github-output"
    output.touch()
    result = run_bash_fixture(
        shell,
        checkout,
        env={
            "GITHUB_WORKSPACE": checkout.as_posix(),
            "RUNNER_TEMP": runner.as_posix(),
            "RELEASE_TAG": TAG,
            "GITHUB_EVENT_NAME": "push",
            "GITHUB_REF": f"refs/tags/{TAG}",
            "GITHUB_SHA": COMMIT,
            "GITHUB_REPOSITORY": REPOSITORY,
            "GITHUB_OUTPUT": output.as_posix(),
            "FIXTURE_CALLS": calls.as_posix(),
        },
    )
    assert result.returncode == 0, result.stderr
    invocations = [json.loads(line) for line in calls.read_text(encoding="utf-8").splitlines()]
    assert len(invocations) == 1
    assert invocations[0][: len(ISOLATED_RELEASE_PREFIX)] == ISOLATED_RELEASE_PREFIX
    arguments = invocations[0][len(ISOLATED_RELEASE_PREFIX) :]
    assert arguments[0] == "--root"
    assert Path(arguments[1]) == checkout
    assert arguments[2:5] == ["release", "assets", "plan"]
    provider = EvidenceProvider(checkout)
    provider.install(monkeypatch)
    monkeypatch.setattr(draft_workflow, "api", provider.api)

    # Source/check gates have separate installed-CLI tests. Keep the planner,
    # signed native selection and durable output transaction real here.
    def source(settings: object, tag: str, *, commit: str) -> str:
        assert tag == TAG
        assert commit == COMMIT
        return commit

    monkeypatch.setattr(draft_workflow, "check_release_source", source)
    monkeypatch.setattr(draft_workflow, "notes", lambda *_args: ("Original generated notes\r\n", "fixture"))
    assert shared_main(arguments) == 0
    assert output.read_bytes() == f"commit={COMMIT}\n".encode()
    handoff = json.loads((runner / "handoff/handoff.json").read_bytes())
    assert handoff["evidence_policy"].encode() == policy
    assert handoff["notes"] == "Original generated notes\r\n"
    selected = handoff["selection"]
    assert selected["run"]["id"] == 101
    assert selected["run"]["head_sha"] == COMMIT


@pytest.mark.parametrize(
    ("recipe", "args", "command"),
    [
        ("release-evidence", [], ["release", "evidence", "accept"]),
        ("release-preflight", [], ["release", "workflow", "preflight"]),
        ("release-stage", [], ["release", "workflow", "stage", "--approve"]),
        ("release-stage", ["--recover-draft", "77", "42"], ["release", "workflow", "stage", "--recover-draft", "77", "42", "--approve"]),
        ("release-benchmarks", [TAG], ["release", "workflow", "benchmarks", TAG]),
        ("release-benchmarks", [TAG, "--recover-run", "42"], ["release", "workflow", "benchmarks", TAG, "--recover-run", "42"]),
        ("release-inspect", [TAG], ["release", "workflow", "inspect", TAG]),
        ("release-review", [TAG], ["release", "workflow", "review", TAG]),
        ("release-review", [TAG, "--recover-draft", "77", "42"], ["release", "workflow", "review", TAG, "--recover-draft", "77", "42"]),
        ("release-publish", [TAG], ["release", "workflow", "publish", TAG, "--approve"]),
        ("release-publish", [TAG, "--recover-draft", "77", "42"], ["release", "workflow", "publish", TAG, "--recover-draft", "77", "42", "--approve"]),
        (
            "release-recover-event",
            [TAG, "--run-id", "31", "--target-dir", "cargo target"],
            ["release", "workflow", "recover-event", TAG, "--run-id", "31", "--target-dir", "cargo target"],
        ),
        ("release-upload", [TAG, "41"], ["release", "workflow", "upload", TAG, "41", "--approve"]),
        ("release-verify", [TAG], ["release", "workflow", "verify", TAG]),
        ("tag", [TAG], ["changelog", "tag", TAG]),
        ("tag-preview", [TAG, "--commit", COMMIT], ["changelog", "tag", TAG, "--commit", COMMIT, "--dry-run"]),
    ],
)
def test_shared_release_recipes_preserve_order_and_approvals(tmp_path: Path, recipe: str, args: list[str], command: list[str]) -> None:
    source = (ROOT / "justfile").read_text(encoding="utf-8")
    recorder = tmp_path / "record arguments.py"
    recorder.write_text("import json, sys\nprint(json.dumps(sys.argv[1:]))\n", encoding="utf-8", newline="\n")
    python = shlex.quote(Path(sys.executable).as_posix())
    shim = f'\n[positional-arguments]\nrelease-run +args:\n    {python} {shlex.quote(recorder.name)} "$@"\n'
    (tmp_path / "justfile").write_text("set allow-duplicate-recipes\n" + source + shim, encoding="utf-8")
    result = run_command("just", [recipe, *args], cwd=tmp_path)
    invocation = json.loads(result.stdout)
    assert invocation[0] == "--exec-uv"
    controller = Path(invocation[1])
    assert controller.parent == tmp_path.parent / "release-handoffs/.controllers"
    assert re.fullmatch(r"[0-9a-f]{64}", controller.name)
    assert invocation[2:] == [
        "run",
        "--locked",
        "--active",
        "--only-group",
        "tooling",
        "--no-python-downloads",
        "python",
        "-I",
        "-m",
        "research_repo_tools",
        "toolchain",
        "run",
        "--tool",
        "cargo",
        "--",
        "research-repo-tools",
        *command,
    ]
    parser().parse_args(command)


def test_release_status_reopens_original_commit_handoff_in_a_fresh_process(tmp_path: Path) -> None:
    checkout = tmp_path / "release checkout"
    checkout.mkdir()
    for name in ("justfile", "pyproject.toml", "uv.lock", "rust-toolchain.toml", ".python-version", "dependency-sources.toml"):
        shutil.copyfile(ROOT / name, checkout / name)
    (checkout / "Cargo.toml").write_text('[package]\nname = "la-stack"\nversion = "0.5.42"\n', encoding="utf-8")
    run_command("git", ["init", "--quiet"], cwd=checkout)
    run_command("git", ["add", "."], cwd=checkout)
    run_command(
        "git", ["-c", "commit.gpgsign=false", "-c", "user.name=Fixture", "-c", "user.email=fixture@example.invalid", "commit", "-qm", "release"], cwd=checkout
    )
    commit = run_command("git", ["--no-pager", "rev-parse", "HEAD"], cwd=checkout).stdout.strip()
    evidence = evidence_directory(checkout, REPOSITORY, TAG, commit)
    environment = {
        key: value for key, value in os.environ.items() if key not in {"RRT_RELEASE_ACQUISITION", "UV_NO_SYNC", "UV_PROJECT_ENVIRONMENT", "VIRTUAL_ENV"}
    }

    def status() -> str:
        result = run_command("just", ["release-status"], cwd=checkout, env=environment, timeout=180, check=False)
        assert result.returncode == 0, result.stderr
        return result.stdout

    empty = status()
    assert commit in empty
    assert "missing   evidence/acceptance.json" in empty
    controllers = tmp_path / "release-handoffs/.controllers"
    (installed,) = controllers.iterdir()
    assert (installed / "pyvenv.cfg").is_file()
    evidence.mkdir(parents=True)
    (evidence / "acceptance.json").write_bytes(b"original")
    resumed = status()
    assert str(evidence.parent) in resumed
    assert "retained  evidence/acceptance.json" in resumed
    assert list(controllers.iterdir()) == [installed]
    assert not (checkout / ".venv").exists()
    assert (evidence / "acceptance.json").read_bytes() == b"original"


def draft_provider(state: dict[str, Any], args: list[str]) -> bytes:
    """Serve release observations while retaining requests and exact notes."""
    assert args[0] == "api"
    if "POST" in args:
        request = json.loads(Path(args[-1]).read_bytes())
        state["posts"].append(request)
        state["release"] = {**request, "id": 42, "url": f"https://api.github.com/repos/{REPOSITORY}/releases/42", "immutable": False, "assets": []}
        return json.dumps(state["release"]).encode()
    endpoint = args[-1]
    if endpoint.endswith("releases?per_page=100"):
        release = state["release"]
        if release and state.pop("delay_visibility", False):
            release = None
        return json.dumps([[release] if release else []]).encode()
    if endpoint.endswith("releases/42"):
        return json.dumps(state["release"]).encode()
    if endpoint.endswith("releases/42/assets?per_page=100"):
        return b"[[]]"
    if endpoint.endswith(f"git/ref/tags/{TAG}"):
        return json.dumps({"ref": f"refs/tags/{TAG}", "object": {"type": "tag", "sha": "b" * 40}}).encode()
    assert endpoint.endswith("git/tags/" + "b" * 40), args
    return json.dumps({"sha": "b" * 40, "object": {"type": "commit", "sha": state.get("remote", COMMIT)}}).encode()


@pytest.fixture
def draft_handoff(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    """Keep the real evidence verifier, draft API, receipt and workflow writer."""
    provider = EvidenceProvider(tmp_path)
    provider.install(monkeypatch)
    selection = release_evidence.verify_release_evidence(POLICY, "0.5.42", COMMIT, lambda endpoint: provider.api(endpoint, repository=REPOSITORY))
    notes = b"Generated notes with `code`, $literal and CRLF\r\n"
    current = {
        "id": 77,
        "workflow_id": 9,
        "run_attempt": 1,
        "event": "push",
        "head_branch": TAG,
        "head_sha": COMMIT,
        "path": ".github/workflows/prepare-release.yml",
        "name": "Prepare GitHub release",
        "pull_requests": [],
        "repository": {"id": 11, "full_name": REPOSITORY},
        "head_repository": {"id": 11, "full_name": REPOSITORY},
        "status": "in_progress",
        "conclusion": None,
    }
    artifact = {
        "id": 88,
        "expired": False,
        "name": "draft-handoff-77-1",
        "digest": "sha256:" + "d" * 64,
        "size_in_bytes": 512,
        "workflow_run": {"id": 77, "head_branch": TAG, "head_sha": COMMIT, "repository_id": 11, "head_repository_id": 11},
    }
    state: dict[str, Any] = {"release": None, "posts": [], "current": current, "artifact": artifact, "history": [deepcopy(current)], "selection": selection}
    for key, value in {
        "GITHUB_REPOSITORY": REPOSITORY,
        "GITHUB_RUN_ID": "77",
        "GITHUB_RUN_ATTEMPT": "1",
        "GITHUB_EVENT_NAME": "push",
        "GITHUB_REF": f"refs/tags/{TAG}",
        "GITHUB_SHA": COMMIT,
        "RELEASE_TAG": TAG,
        "RELEASE_COMMIT": COMMIT,
        "HANDOFF_ID": "88",
        "HANDOFF_SHA256": "d" * 64,
        "VALIDATED_ATTEMPT": "1",
    }.items():
        monkeypatch.setenv(key, value)
    monkeypatch.chdir(tmp_path)
    workflow_bytes = WORKFLOW.read_bytes()
    workflow_source = {
        "type": "file",
        "path": ".github/workflows/prepare-release.yml",
        "encoding": "base64",
        "size": len(workflow_bytes),
        "sha": hashlib.sha1(b"blob " + str(len(workflow_bytes)).encode() + b"\0" + workflow_bytes, usedforsecurity=False).hexdigest(),
        "content": base64.b64encode(workflow_bytes).decode(),
    }
    job = {
        "id": 91,
        "name": "verify",
        "run_id": 77,
        "run_attempt": 1,
        "head_branch": TAG,
        "head_sha": COMMIT,
        "status": "completed",
        "conclusion": "success",
        "labels": ["ubuntu-latest"],
        "steps": [{"name": "Verify tagged source and freeze native evidence and notes", "number": 1, "status": "completed", "conclusion": "success"}],
    }

    responses = {
        "actions/artifacts/88": artifact,
        "actions/runs/77": current,
        "actions/workflows/9/runs?per_page=100&page=1": {"workflow_runs": state["history"]},
        "actions/workflows/prepare-release.yml": {
            "id": 9,
            "path": ".github/workflows/prepare-release.yml",
            "name": "Prepare GitHub release",
            "state": "active",
        },
        f"contents/.github/workflows/prepare-release.yml?ref={COMMIT}": workflow_source,
        "actions/runs/77/attempts/1/jobs?per_page=100&page=1": {"jobs": [job]},
    }

    def api(endpoint: str, *, repository: str) -> Any:
        assert repository == REPOSITORY
        return deepcopy(responses[endpoint]) if endpoint in responses else provider.api(endpoint, repository=repository)

    def download(repository: str, _artifact: object, destination: Path, names: tuple[str, ...], **_bounds: int) -> None:
        assert repository == REPOSITORY
        assert names == ("handoff.json",)
        destination.mkdir(exist_ok=True)
        (destination / "handoff.json").write_bytes(
            deterministic_json(
                {
                    "schema": "research-repo-tools/draft-handoff/v1",
                    "repository": REPOSITORY,
                    "source": {"ref": f"refs/tags/{TAG}", "commit": COMMIT},
                    "event": "push",
                    "title": TAG,
                    "notes": notes.decode(),
                    "evidence_policy": (ROOT / "tooling/release-evidence.toml").read_text(encoding="utf-8"),
                    "selection": json.loads(selection),
                    "checks": [{"name": "build", "app_id": 15368}],
                }
            )
        )

    def gh(_root: Path, args: list[str]) -> bytes:
        return draft_provider(state, args)

    monkeypatch.setattr(release_validation, "api", api)
    monkeypatch.setattr(release_drafts, "api", api)
    monkeypatch.setattr(draft_workflow, "api", api)
    monkeypatch.setattr(draft_workflow, "download_artifact", download)
    source_responses = {
        "": {"full_name": REPOSITORY, "default_branch": "main"},
        "branches/main": {"name": "main", "protected": True},
        f"compare/{COMMIT}...main": {"status": "identical"},
        f"commits/{COMMIT}/check-runs?filter=latest&per_page=100": [
            {
                "total_count": 1,
                "check_runs": [
                    {"id": 17, "name": "build", "head_sha": COMMIT, "app": {"id": 15368}, "status": "completed", "conclusion": "success"},
                ],
            }
        ],
    }
    monkeypatch.setattr(release_publishing, "_api", lambda _root, _repo, endpoint, **_kwargs: source_responses[endpoint])
    monkeypatch.setattr(release_drafts, "_api", lambda _root, _repo, endpoint, **_kwargs: source_responses[endpoint])
    monkeypatch.setattr(release_publishing, "_remote_commit", lambda *_args: COMMIT)
    monkeypatch.setattr(release_assets, "_gh", gh)
    monkeypatch.setattr(release_drafts, "_gh", gh)
    monkeypatch.setattr(
        "research_repo_tools.common_measurement.run_command_live", lambda *_args, **_kwargs: pytest.fail("draft preparation started acquisition")
    )
    workflow = yaml.safe_load(WORKFLOW.read_bytes())
    step = next(step for step in workflow["jobs"]["prepare"]["steps"] if "HANDOFF_POLICY" in step.get("env", {}))
    monkeypatch.setenv("HANDOFF_POLICY", step["env"]["HANDOFF_POLICY"])
    return {**state, "state": state, "provider": provider, "script": step["run"]}


@pytest.mark.parametrize("suffix", ["", "@refs/tags/" + TAG, "@" + TAG])
def test_actual_writer_creates_once_and_retains_exact_draft(
    draft_handoff: dict[str, Any], tmp_path: Path, monkeypatch: pytest.MonkeyPatch, suffix: str
) -> None:
    draft_handoff["current"]["path"] += suffix
    draft_handoff["state"]["delay_visibility"] = True
    script = draft_handoff["script"]
    receipt = tmp_path / "draft-state/draft-receipt.json"
    observed: list[bytes] = []

    def observe_receipt(_delay: float) -> None:
        observed.append(receipt.read_bytes())

    monkeypatch.setattr(release_drafts.time, "sleep", observe_receipt)
    assert run_release_step(script, tmp_path, ("assets", "prepare-authenticated")) == 0
    original = receipt.read_bytes()
    assert observed == [original]
    assert json.loads(original)["state"] == "captured"
    assert run_release_step(script, tmp_path, ("assets", "prepare-authenticated")) == 0
    assert len(draft_handoff["posts"]) == 1
    assert receipt.read_bytes() == original
    assert {path.name for path in (tmp_path / "draft-state").iterdir()} == {"producer.json", "handoff.json", "draft-receipt.json", "target.json"}
    target = release_assets.parse_release_target((tmp_path / "draft-state/target.json").read_bytes())
    assert (target.tag, target.commit, target.release_id, target.expected_title) == (TAG, COMMIT, 42, TAG)


@pytest.mark.parametrize("use_pinned_uv", [True, False])
def test_release_launcher_selects_the_manifest_uv_and_preserves_arguments(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, use_pinned_uv: bool) -> None:
    arguments = ["release-stage", "", (tmp_path / "a target's $literal.json").as_posix(), "renewed-ci"]
    script = tmp_path / "launch.py"
    script.write_text(dry_run(ROOT, "release-run", arguments, env=os.environ | {"JUST_NO_DEPS": "true"}).stderr, encoding="utf-8")
    monkeypatch.chdir(ROOT)
    monkeypatch.setattr(sys, "argv", [str(script), *arguments])
    pin = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["tool"]["uv"]["required-version"]
    monkeypatch.setenv("RRT_RELEASE_JUSTFILE", str(ROOT / "justfile"))
    for name in ("PATH", "UV", "UV_RUN_RECURSION_DEPTH", "VIRTUAL_ENV"):
        monkeypatch.setenv("RRT_RELEASE_" + name, os.environ.get(name, ""))

    def observed(args: list[str], *, text: bool) -> str:
        assert args == ["uv", "--version"]
        assert text
        return f"uv {pin[2:] if use_pinned_uv else '0.13.12'}"

    def launch(args: list[str]) -> subprocess.CompletedProcess[None]:
        prefix = [] if use_pinned_uv else ["uv", "tool", "run", "--no-config", "--isolated", "--from", f"uv{pin}", "--"]
        assert args == [*prefix, "just", "--justfile", str(ROOT / "justfile"), *arguments]
        return subprocess.CompletedProcess(args, 17)

    monkeypatch.setattr(subprocess, "check_output", observed)
    monkeypatch.setattr(subprocess, "run", launch)
    with pytest.raises(SystemExit) as failure:
        runpy.run_path(str(script), run_name="__main__")
    assert failure.value.code == 17


def test_release_launcher_explains_incompatible_bootstrap_uv(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    uv = tmp_path / "uv"
    uv.write_text('#!/bin/sh\nif [ "$1" = --version ]; then echo "uv 0.2.29"; exit 0; fi\nexit 2\n', encoding="utf-8", newline="\n")
    uv.chmod(0o755)
    monkeypatch.setenv("PATH", os.pathsep.join((str(tmp_path), os.environ["PATH"])))
    result = run_command("just", ["release-run", "--exec-uv", "", "--version"], cwd=ROOT, check=False)
    assert result.returncode != 0
    assert "Put the uv pinned in pyproject.toml on PATH" in result.stderr


@pytest.mark.parametrize(
    "failure", ["ref", "commit", "attempt", "attempt-spelling", "validated-attempt", "artifact", "digest", "expired", "history", "workflow", "native"]
)
def test_writer_rejects_changed_handoff_without_creating_a_draft(
    draft_handoff: dict[str, Any], tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], failure: str
) -> None:
    if failure in {"attempt-spelling", "validated-attempt"}:
        monkeypatch.setenv("GITHUB_RUN_ATTEMPT" if failure == "attempt-spelling" else "VALIDATED_ATTEMPT", "01")
    elif failure in {"ref", "commit", "attempt"}:
        monkeypatch.setenv({"ref": "GITHUB_REF", "commit": "GITHUB_SHA", "attempt": "GITHUB_RUN_ATTEMPT"}[failure], "changed")
        if failure == "attempt":
            monkeypatch.setenv("GITHUB_RUN_ATTEMPT", "2")
    elif failure in {"artifact", "digest", "expired"}:
        key, value = {"artifact": ("id", 89), "digest": ("digest", "sha256:" + "e" * 64), "expired": ("expired", True)}[failure]
        draft_handoff["artifact"][key] = value
    elif failure == "history":
        draft_handoff["history"].append({**draft_handoff["current"], "id": 76})
    elif failure == "workflow":
        draft_handoff["current"]["path"] = ".github/workflows/other.yml"
    else:
        draft_handoff["provider"].jobs[0]["conclusion"] = "failure"
    diagnostic = (
        "original exact tag push"
        if failure in {"ref", "commit", "attempt", "attempt-spelling", "validated-attempt"}
        else "handoff|original tag-push|artifact|workflow|did not succeed"
    )
    assert run_release_step(draft_handoff["script"], tmp_path, ("assets", "prepare-authenticated")) != 0
    assert re.search(diagnostic, capsys.readouterr().err)
    assert draft_handoff["posts"] == []
    assert not (tmp_path / "draft-state").exists()


def test_draft_workflow_keeps_the_writer_isolated_and_recovery_explicit() -> None:
    workflow = yaml.safe_load(WORKFLOW.read_bytes())
    assert workflow[True] == {"push": {"tags": ["v*"]}}
    assert workflow["concurrency"] == {"group": "release-draft-${{ github.repository }}-${{ github.ref_name }}", "cancel-in-progress": False}
    writer = workflow["jobs"]["prepare"]
    assert writer["needs"] == "verify"
    assert writer["permissions"] == {"actions": "read", "contents": "write"}
    assert all(not step.get("uses", "").startswith("./") and "checkout@" not in step.get("uses", "") for step in writer["steps"])
    step = next(step for step in writer["steps"] if "HANDOFF_POLICY" in step.get("env", {}))
    assert step["shell"] == "bash"
    assert step["working-directory"] == "${{ runner.temp }}"
    assert step["timeout-minutes"] == 20
    assert writer["timeout-minutes"] == 45
    assert writer["steps"][-1]["if"] == "always()"
    assert "draft-state/*" in writer["steps"][-1]["with"]["path"]
    assert "draft-state/draft-receipt.json" in writer["steps"][-2]["with"]["path"]
    assert all(step.get("with", {}).get("enable-cache", False) is False for step in writer["steps"])


def test_draft_runtime_retry_sets_aside_partial_download_before_install(tmp_path: Path) -> None:
    steps = yaml.safe_load(WORKFLOW.read_bytes())["jobs"]["prepare"]["steps"]
    names = [step.get("name") for step in steps]
    download = names.index("Download the authenticated runtime bundle")
    assert names[download + 1 : download + 4] == [
        "Set aside a partial runtime download",
        "Retry the authenticated runtime download",
        "Install the producer's exact runtime wheels",
    ]
    cleanup = steps[download + 1]
    assert cleanup["if"] == "steps.runtime-download.outcome == 'failure'"
    partial = tmp_path / "runtime-bundle"
    partial.mkdir()
    (partial / "partial.whl").write_bytes(b"interrupted")
    env = {"RUNNER_TEMP": tmp_path.as_posix()}
    result = run_bash_fixture(cleanup["run"], tmp_path, env)
    assert result.returncode == 0, result.stderr
    assert not partial.exists()
    assert (tmp_path / "failed-runtime-bundle" / "partial.whl").read_bytes() == b"interrupted"
    assert run_bash_fixture(cleanup["run"], tmp_path, env).returncode == 0


def test_draft_workflow_avoids_actionlint_prestart_pipe_deadlock() -> None:
    """The pinned linter writes Bash scripts before starting their pipe reader."""
    workflow = yaml.safe_load(WORKFLOW.read_bytes())
    for job in workflow["jobs"].values():
        for step in job["steps"]:
            if "run" in step and step.get("shell", "bash").split()[0] in {"bash", "sh"}:
                payload = ("set -eo pipefail\n" + step["run"] + "\n").encode("utf-8")
                assert len(payload) <= 4096, f"{step['name']} sends {len(payload)} bytes to actionlint's pre-start Windows pipe"
