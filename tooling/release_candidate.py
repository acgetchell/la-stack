"""Verify the staged la-stack draft with the installed RRT evidence APIs."""

import argparse
import hashlib
import os
from functools import partial
from pathlib import Path

from research_repo_tools.candidate_reuse import acquisition_assertion_digest, parse_candidate_policy, verify_candidate_archive, verify_candidate_release
from research_repo_tools.evidence import deterministic_json
from research_repo_tools.process import run_command
from research_repo_tools.release_assets import parse_release_target, require_release_checkout
from research_repo_tools.release_interfaces import load_evidence_policy
from research_repo_tools.release_validation import api, parse_release_json

REPOSITORY = "acgetchell/la-stack"


def archive_name(tag: str) -> str:
    """Name the configured staged Criterion archive."""
    return f"la-stack-{tag}-criterion-baseline.tar.gz"


def verify_staged(root: Path, directory: Path) -> None:
    """Revalidate the original staged archive and signed CI at the dispatched tag."""
    transfer = os.environ["CANDIDATE_TRANSFER"].encode("utf-8")
    if hashlib.sha256(transfer).hexdigest() != os.environ["TRANSFER_DIGEST"]:
        message = "staged transfer differs from the dispatch digest"
        raise ValueError(message)
    record = parse_release_json(transfer)
    target = parse_release_target(deterministic_json(record["target"]))
    tag = os.environ["RELEASE_TAG"]
    if (target.repository, target.tag, target.commit, target.expected_title) != (REPOSITORY, tag, os.environ["GITHUB_SHA"], tag) or os.environ[
        "GITHUB_REF"
    ] != f"refs/tags/{tag}":
        message = "staged transfer differs from the dispatched repository, tag or commit"
        raise ValueError(message)
    require_release_checkout(root, target.commit)
    archive = archive_name(tag)
    crate = f"la-stack-{tag.removeprefix('v')}.crate"
    names = {"acceptance.json", "policy.json", archive, crate}
    if set(record["assets"]) != names or {path.name for path in directory.iterdir()} != names:
        message = "incomplete staged release inventory"
        raise ValueError(message)
    for name in names:
        path = directory / name
        if path.is_symlink() or hashlib.sha256(path.read_bytes()).hexdigest() != record["assets"][name]["sha256"]:
            raise ValueError(f"staged asset differs from the reviewed transfer: {name}")
    policy = parse_candidate_policy((directory / "policy.json").read_bytes())
    acceptance = (directory / "acceptance.json").read_bytes()
    evidence = verify_candidate_archive(directory / archive, policy, acceptance, target=target)
    binding = parse_release_json(acceptance)["binding"]
    verify_candidate_release(
        root,
        evidence,
        policy,
        load_evidence_policy(root / "tooling/release-evidence.toml"),
        partial(api, repository=REPOSITORY),
        acquisition_sha256=acquisition_assertion_digest(policy),
        publication_receipt=deterministic_json(binding["publication"]),
        publication_sha256=binding["publication_sha256"],
        expected=acceptance,
        reproduced_archive=directory / crate,
        reproduced_tools={
            tool: run_command(tool, flags, cwd=root).stdout.strip() for tool, flags in (("cargo", ["--version"]), ("rustc", ["--version", "--verbose"]))
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("check-staged",))
    parser.add_argument("directory", type=Path)
    verify_staged(Path.cwd().resolve(), parser.parse_args().directory)
