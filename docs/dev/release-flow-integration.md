# Release and validation integration

This reference maps validation, cache, and release-handoff ownership.
[CONTRIBUTING.md](../../CONTRIBUTING.md#validation-workflow) owns validator
selection; [Releasing](../RELEASING.md) owns the operator procedure.
The [justfile](../../justfile) and [CI workflow](../../.github/workflows/ci.yml)
are the executable authorities.

## Local validation graph

`just ci` runs shared `python-sync` and `tools-check`, then `_ci-policy`,
then the parallel `_ci-rust` and `test-python` lanes. One Just invocation
coalesces shared prerequisites. `just --jobs 1 ci` serializes the same graph.

| Owner | Responsibility |
| --- | --- |
| Shared setup | Locked Python synchronization and declared tool verification |
| `_ci-policy` | Workflow, Markdown/spelling, version/changelog, TOML/YAML/CFF/JSON, Just, Python static, Cargo lock/format, Semgrep/fixtures, unused-dependency and shell checks |
| `_ci-rust` | Clippy, default/exact rustdoc and doctests, native Rust tests, benchmark compilation, exact benchmark test mode and examples |
| `test-python` | Complete Python consumer suite, isolated from root Cargo output |
| `publish-check` | Exact-feature Cargo dry run and RRT verification of identical default and all-feature archives |
| Acquisition | Explicit benchmark collection; never a dependency of validation |

Root Cargo output users remain sequential. Python fixture workspaces use
isolated storage. `tests/tooling/test_validation_graph.py` checks complete
validator coverage, shared setup, lane overlap, and failure propagation in
parallel and serial modes. These graph fixtures do not replace native checks.

## Hosted CI stages

Preparation jobs complete policy checks on Linux, macOS, and Windows. After
all preparation jobs succeed, independent native jobs run on each OS.

| Hosted owner | Canonical command and responsibility |
| --- | --- |
| `prepare (OS)` | Tool setup, then `just ci-policy` |
| `native-rust (OS)` | `just ci-rust`: the complete sequential Rust lane |
| `native-python (OS)` | `just ci-python`: Python tests without the `release_candidate` marker, using four workers |
| `native-candidate (OS)` | `just ci-candidate`: candidate capture/acceptance tests, using one worker |
| `native-dependencies (OS)` | `just ci-dependencies`: locked Cargo fetch, native build receipts and dependency-provenance verification |
| `build (OS)` | Aggregate required-check gate; rejects failed, skipped, cancelled or missing preparation/native results |
| `release-package` | Run uncached `just ci-dependencies` and `just release-package`. Use locked RRT to verify the uploaded crate and manifest with read-only permissions. |
| `release-evidence` | After the native gates pass, download the verified producer artifact by ID, recheck its digest and attempt, and attest the manifest in a checkout-free job. |

The hosted Python selections form a disjoint, complete partition of the local
suite. Required `build (OS)` names are Linux-hosted aggregate gates; native
evidence comes from the actual OS-specific jobs. Manual dispatch can diagnose a
commit but does not satisfy the main-push event requirement for release signing.

## Managed compilation cache

Ordinary CI caches managed Cargo compilation outputs through the absolute
`RESEARCH_REPO_TOOLS_CARGO_BUILD_HOME` override. Cache keys include OS,
architecture, Rust toolchain, tool declarations, and both locks. Exact-version
installation homes are separate and freshly verified. GitHub's cache scopes
separate PR entries from protected main entries.

Preparation populates this cache before native jobs start. Installation homes,
project outputs, and validation results are not shared between jobs. A cache
miss may rebuild tools; a hit cannot skip checks or establish provenance.
Release packaging, evidence signing, draft preparation, benchmark attachment,
and Cargo publication disable caches. Cache configuration alone is not evidence
of a measured speedup.

## Release handoffs

Under `../release-handoffs/acgetchell/la-stack/$TAG/`, RRT keeps two sets of records.

- `acquisition/` holds the original benchmark measurements. Final acceptance reads these inputs.
  A custom `RRT_RELEASE_ACQUISITION` changes only this location. Restore its original absolute path in each shell.
- `<merge-sha>/` holds the reviewed commit's `acceptance.json`, `policy.json`, signed evidence and dispatch records.
  Run `just release-status` from the release commit to locate this directory.

Tag-triggered preparation uses RRT's draft planner before passing its inert
`handoff.json` through an authenticated artifact to the shared isolated writer.
The writer installs the producer’s authenticated runtime wheels offline. The benchmark verifier and protected publisher use the same handoff procedure.
The complete `draft-state` directory retains original producer, handoff, journal
and target records for recovery. Asset staging uses the shared durable batch
journal and RRT's complete asset transfer.
Durable receipts identify the original provider run, attempt, artifact, and
draft target. Initial staging uses that target and never discovers a replacement
draft. Attachment consumes retained measurements without collecting new ones.

GitHub publication freezes the original crate and acceptance.
The published-event verifier records their identities in an attempt-one receipt.
The protected registry dispatch checks that receipt and reproduces the crate before and after approval.
The attachment and crates.io verifiers select minimal Rust/Cargo through RRT's
managed tool APIs. The locked Python environment still supplies Just and
provenance dependencies. Attachment verification has 60 minutes for cold
setup and evidence checks.
Title, generated-notes and published immutability checks live in the shared
publishing configuration, alongside the native checks and required assets.

Generic verification, draft lifecycle, and retry primitives belong to
research-repo-tools. Scientific selection, repository orchestration, and
consumer acceptance remain local. See the [tooling guide](../../tooling/README.md)
for declarations and tests, and the [development review archive](../archive/development/README.md)
for historical design evidence.
