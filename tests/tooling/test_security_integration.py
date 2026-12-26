"""Check that the consumer Gitleaks exception preserves secret detection."""

import base64
import hashlib
import json
from typing import TYPE_CHECKING

import pytest
from research_repo_tools.config import load
from research_repo_tools.security import scan_secrets

from tests.tooling.support_checkout import PYTHON_ENV_FILES, copy_repo_files, fixture_git

if TYPE_CHECKING:
    from pathlib import Path

FROZEN_RUN = "docs/performance-runs/runs/2e55909621d0aacbfa7670f678574ae750311ba29353e6e9ebb11461414876a2/run.json"
V054_RUN = "docs/performance-runs/runs/c71813e122e5fde26d26511b6a57ca21e5a24ed1b03bce2905029cf518ffd29e/run.json"
OTHER_RUN = "docs/performance-runs/other.json"


def findings(root: Path) -> list[str]:
    """Run the installed verifier against the real policy and a fixture with no trusted evidence."""
    copy_repo_files(root, *PYTHON_ENV_FILES, "rust-toolchain.toml", ".gitleaks.toml")
    fixture_git(root, "init", "--quiet")
    fixture_git(root, "commit", "--allow-empty", "-qm", "Empty scan baseline")
    status = scan_secrets(load(root=root))
    reports = root / "target/security"
    assert json.loads((reports / "gitleaks-history.json").read_bytes()) == []
    records = json.loads((reports / "gitleaks-working.json").read_bytes())
    assert status == int(bool(records))
    return [record["RuleID"] for record in records]


@pytest.mark.parametrize(
    ("relative", "credential", "expected"),
    [
        ("scripts/bench_compare.py", False, []),
        ("scripts/bench_compare.py", True, ["generic-api-key"]),
        ("scripts/other.py", False, ["generic-api-key"]),
    ],
)
def test_historical_alias_exception_is_limited_to_its_assignment_and_path(tmp_path: Path, relative: str, *, credential: bool, expected: list[str]) -> None:
    """Native scans still catch a synthetic key and the alias outside its owner."""
    source = tmp_path / relative
    source.parent.mkdir(parents=True, exist_ok=True)
    identifier = "V0_4_3_API_COMPATIBILITY"
    contents = f"_{identifier} = {identifier}\n"
    if credential:
        token = hashlib.sha256(b"public Gitleaks regression fixture").hexdigest()
        contents += "api_" + f'key = "{token}"\n'
    source.write_text(contents, encoding="utf-8")
    assert findings(tmp_path) == expected


@pytest.mark.parametrize("representation", ["direct", "chunk", "payload"])
@pytest.mark.parametrize(("relative", "credential"), [(FROZEN_RUN, False), (FROZEN_RUN, True), (V054_RUN, False), (V054_RUN, True), (OTHER_RUN, False)])
def test_unverified_statistics_never_hide_secrets(tmp_path: Path, representation: str, relative: str, *, credential: bool) -> None:
    """A known path alone cannot validate a synthetic record or suppress an adjacent key."""
    fences = b"[23.01652962024839,23.323939759650607,24.143700131389842,24.451110270792054]"
    encoded = base64.b64encode(fences).decode("ascii")
    record = {}
    if credential:
        record["api_" + "key"] = hashlib.sha256(b"public Gitleaks regression fixture").hexdigest()
    record["tukey.json"] = encoded
    if representation == "payload":
        payload = json.dumps({"raw_files": record}).encode("utf-8")
        record = {"payload": base64.b64encode(payload).decode("ascii")}
    source = tmp_path / relative
    source.parent.mkdir(parents=True, exist_ok=True)
    contents = json.dumps(record, indent=2) + "\n"
    if representation == "chunk":
        contents = contents.removesuffix('"\n}\n')
    source.write_text(contents, encoding="utf-8", newline="\n")
    assert findings(tmp_path) == ["generic-api-key"] * (2 if credential else 1)


@pytest.mark.parametrize(("relative", "frozen"), [(V054_RUN, True), (V054_RUN, False), (OTHER_RUN, True)])
def test_clipped_tukey_value_requires_verified_evidence(tmp_path: Path, relative: str, *, frozen: bool) -> None:
    """Even the original encoded fences at the original path need a complete run and envelope."""
    original = b"[11.061047972370767,11.456482165636142,12.51097334767714,12.906407540942514]"
    other = b"[23.01652962024839,23.323939759650607,24.143700131389842,24.451110270792054]"
    encoded = base64.b64encode(original if frozen else other).decode("ascii")
    source = tmp_path / relative
    source.parent.mkdir(parents=True, exist_ok=True)
    source.write_text(f'key.json": "{encoded}"\n', encoding="utf-8", newline="\n")
    assert findings(tmp_path) == ["generic-api-key"]
