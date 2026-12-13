# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### ⚠️ Breaking Changes

- Replace det_errbound() with det_direct_with_errbound()
  and extract the bound from the estimate. Replace solve_exact_f64() and
  solve_exact_rounded_f64() with solve_exact() followed by try_to_f64() or
  to_rounded_f64(). Replace IntervalOperand and VectorOperand imports from
  the crate root or prelude with Operand. Use Tolerance::try_new() in place
  of LaError::invalid_tolerance(). Remove allowed_abs_diff from calls to
  LaError::asymmetric() and matches on LaError::Asymmetric.

#### fix(ci): set up the recorded uv version in each benchmark job

  Share the pinned setup step with verification and draft confirmation. Check every release consumer installs the producer-selected uv before using it to
  install runtime wheels.

#### fix(ci): keep action pins updatable and isolate draft retry timing

  Share only the uv options so the Actions updater can rewrite each pin. Limit receipt observation to draft retries so subprocess waits keep their own timer.

#### fix: preserve bound overflow precedence after determinant underflow

  Evaluate the bound before withholding a finite certificate. In the existing 2x2 regression the leading product overflows both trees, so the paired API must
  report DeterminantErrorBound while the direct API reports Determinant. Cover the least subnormal and a finite control as well.

#### fix: round scaled symmetry thresholds once near overflow

  Share the ordinary row maximum and replay exact scaled sums when a norm reaches the uppermost binade. Test the threshold and its next neighbor.

  Clarify numerical roundoff names in determinant checks and benchmark diagnostics. Exercise exact zero after cancellation, padded magnitudes and formatting
  failures.

### Merged Pull Requests

- Start the public benchmark series for v0.6.0 [#373](https://github.com/acgetchell/la-stack/pull/373)
- Harden numerical checks and simplify benchmark coverage [#372](https://github.com/acgetchell/la-stack/pull/372)
- Preserve determinant range and adopt RRT 0.3.7 [#371](https://github.com/acgetchell/la-stack/pull/371)
- Share numerical kernels and simplify tooling with RRT [#369](https://github.com/acgetchell/la-stack/pull/369)
- Adopt RRT 0.3.6 and record Rust 1.100 measurements [#368](https://github.com/acgetchell/la-stack/pull/368)
- Retain release timings after Criterion calibration [#367](https://github.com/acgetchell/la-stack/pull/367)
- Adopt RRT 0.3.5 and Rust 1.100.1 [#366](https://github.com/acgetchell/la-stack/pull/366)
- Bump acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml [#364](https://github.com/acgetchell/la-stack/pull/364)
- Bump acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml [#362](https://github.com/acgetchell/la-stack/pull/362)
- Adopt the hardened RRT 0.3.0 workflow [#357](https://github.com/acgetchell/la-stack/pull/357)
- Harden evidence reuse and publication tooling [#355](https://github.com/acgetchell/la-stack/pull/355)

### Changed

- Share numerical kernels and simplify tooling with RRT [#369](https://github.com/acgetchell/la-stack/pull/369)
  [`36a7120`](https://github.com/acgetchell/la-stack/commit/36a7120678c2c93da528fdd44f87863a0ddbe02f)

#### refactor: share numerical kernels and simplify tooling with RRT

- Share range-checked determinant and interval rounding logic across factorizations.
- Strengthen numerical regressions, benchmark evidence, and public example linting.
- Reuse RRT 0.3.6 in tooling tests and document release recovery and validation.
- Verify the tooling suite on macOS (402 tests) and check Python types for Windows.

#### test: tighten the determinant tolerance for the ill-conditioned LU fixture

  Scale the absolute budget to the fixture's determinant for both row orders. The stored matrix differs from the nominal factor product by 2.3e-12 relatively.
  Preserve the existing randomized LU checks.

### Dependencies

- Bump acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml [#362](https://github.com/acgetchell/la-stack/pull/362)
  [`e54c612`](https://github.com/acgetchell/la-stack/commit/e54c612d92a4fe3a917ddf306cda8a76166a529c)

  Bumps the github-actions group with 1 update:
  [acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml](https://github.com/acgetchell/research-repo-tools).

  Updates `acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml` from 0.2.7 to 0.2.8

  - [Release notes](https://github.com/acgetchell/research-repo-tools/releases)
  - [Changelog](https://github.com/acgetchell/research-repo-tools/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/acgetchell/research-repo-tools/compare/4a8f53f684dee2abb7c5b8a4beab40ef29212b4c...b082da0b0fbd99436a418a3cc232434020558658)

- Bump acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml [#364](https://github.com/acgetchell/la-stack/pull/364)
  [`07a8081`](https://github.com/acgetchell/la-stack/commit/07a8081d00e980286aaa6f3a0bc17c26e8432d72)

  Bumps the github-actions group with 1 update:
  [acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml](https://github.com/acgetchell/research-repo-tools).

  Updates `acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml` from 0.2.8 to 0.3.1

  - [Release notes](https://github.com/acgetchell/research-repo-tools/releases)
  - [Changelog](https://github.com/acgetchell/research-repo-tools/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/acgetchell/research-repo-tools/compare/b082da0b0fbd99436a418a3cc232434020558658...cf7895b439abe7354520c226d6b90ca2dc18f106)

### Fixed

- Harden evidence reuse and publication tooling [#355](https://github.com/acgetchell/la-stack/pull/355)
  [`08b97e6`](https://github.com/acgetchell/la-stack/commit/08b97e685f8cc028125bb580b3bc9a0f1df419a8)

#### fix(release): harden evidence reuse and publication tooling

- Run release recipes with the checkout's pinned uv and fetch locked
  dependencies with managed Cargo before generating the tag annotation.
- Carry the reviewed acceptance through benchmark attachment and Cargo
  publication. Scope hosted release setup to Cargo and allow 60 minutes
  for attachment verification.
- Check the immutable GitHub release and exact crates.io version without
  repeating local release preparation.
- Retire superseded release wrappers and the legacy per-suite packaging
  path. Correct the benchmark floor and recovery commands in the guides.
- Extend the Criterion Tukey statistics exception to the exact frozen
  v0.5.4 report so its numerical data passes secret scanning.

---

- Adopt the hardened RRT 0.3.0 workflow [#357](https://github.com/acgetchell/la-stack/pull/357)
  [`b61b7d5`](https://github.com/acgetchell/la-stack/commit/b61b7d56ff2751b5a2961f6b505ff3db591faf97)
  Closes [#353](https://github.com/acgetchell/la-stack/issues/353).

#### fix(release): adopt the hardened RRT 0.3.0 workflow

- Pin the published supplier across locked and isolated release runtimes.
- Bind publication to the reviewed acceptance and captured GitHub draft.
- Use shared remote visibility checks for the exact release and crate version.
- Time scoped dependency setup separately from benchmark verification.
- Refresh uv, Rumdl, Semgrep, and the workspace dependency locks.

#### fix(release): verify retained asset IDs before publication

- Reject missing or replaced draft assets before freezing the release.
- Reuse the asset identity check during crates.io publication.

---

- [**breaking**] Preserve determinant range and adopt RRT 0.3.7 [#371](https://github.com/acgetchell/la-stack/pull/371)
  [`abaad91`](https://github.com/acgetchell/la-stack/commit/abaad919240a60f14397b04f15427147ab1b6d54)
  Closes [#370](https://github.com/acgetchell/la-stack/issues/370).

#### fix!: preserve determinant range and simplify exact conversions

- Round the exact product of stored diagonal entries once near binary64
  range limits to prevent false overflow and underflow in determinants.
- Reuse exact solutions for strict and rounded conversion. Expose certified
  determinant signs and scalar comparisons without the exact feature.
- Adopt research-repo-tools 0.3.7 for release recovery, measurement policy,
  managed toolchains and Semgrep reports. Preserve explicit scratch owners
  during benchmark capture.

---

- Harden numerical checks and simplify benchmark coverage [#372](https://github.com/acgetchell/la-stack/pull/372)
  [`a7ce9a5`](https://github.com/acgetchell/la-stack/commit/a7ce9a5413afa8138d2a8b99f658b5752c90d050)

#### fix: harden numerical checks and simplify benchmark coverage

  Guard polynomial term positions against overflow and preserve typed
  errors in examples. Exercise ill-conditioned LU against the stored
  exact system and cover range errors during interval elimination.

  Remove redundant Criterion cases, verify allocation-free extraction,
  and keep historical measurements intact. Clarify direct determinant
  bounds and the exact arithmetic paths used by benchmarks.

  Isolate test checkouts, strengthen release and benchmark fixtures,
  run embedded example tests in CI, and preserve each main push's checks.
  Update the contributor uv and dprint pins.

### Maintenance

- Adopt RRT 0.3.5 and Rust 1.100.1 [#366](https://github.com/acgetchell/la-stack/pull/366)
  [`58b64aa`](https://github.com/acgetchell/la-stack/commit/58b64aa3cc79bdb5114e1189c0c1845b28bf670a)

#### ci(release): adopt RRT 0.3.5 and Rust 1.100.1

- Follow the CDT release checklist and command arguments with shared RRT benchmark, recovery and publication workflows.
- Keep release-only exact-arithmetic and factorization properties separate from ordinary CI and published measurements.
- Bind staged assets to the signed Cargo package and frozen publication acceptance.
- Support benchmark series initialization and paired successors, and retain review of scientific reports.
- Allow named anchors and benchmark table line breaks in Markdown while flagging other inline HTML.
- Update the semver development dependency to 3.1.3.

#### fix(release): preserve configured benchmark evidence before preparation

- Check the selected acquisition owner, payload and manifest before preparing a fresh release.
- Exercise fresh successor paths and same-length checksum corruption through the consumer entry points.
- Clarify the ordinary test suite and the original receipts required for release recovery.

#### test(release): verify Windows tag files during series publication

  Match the exact series tag across LF and CRLF reference files and exercise CRLF in the candidate fixture on every platform. The installed verifier accepts
  both line endings and still rejects a different tag.

#### ci(release): isolate package verification from attestation permissions

- Verify the immutable uploaded archive and its inventory with locked RRT in the read-only producer.
- Download by the original artifact ID in the signer and recheck the digest and run attempt before attestation.
- Require the handoff steps in the evidence policy and cover missing IDs, receipt drift, and stale attempts.

---

- Adopt RRT 0.3.6 and record Rust 1.100 measurements [#368](https://github.com/acgetchell/la-stack/pull/368)
  [`c34ab3a`](https://github.com/acgetchell/la-stack/commit/c34ab3aab2251d67721b1f39742ea68882411726)

#### ci(release): adopt RRT 0.3.6 and record Rust 1.100 measurements

  Use the locked RRT supplier for release handoffs and recovery, and keep the supplier selection in sync through just update. Verify dependency provenance
  against the packages in the lockfile.

  Retain matched Rust 1.99.1 and 1.100.0 measurements, replayable inputs and the macOS sample-PGO tooling limitation.

#### fix(release): require native rerun evidence and preserve draft recovery

  Require each configured native job to succeed in the package attempt before signing. Reserve time to upload draft recovery records and describe the supported
  retry paths for recovered drafts and failed published events.

#### fix(release): recover runtime downloads and reject unusable retries

  Retry the authenticated draft runtime download inside the original tag attempt, and reject later benchmark attempts before they can report success. Diagnose
  an incompatible uv bootstrap before launching the isolated controller.

  Exercise the runtime recovery paths and assert the exact Cargo producer outputs and artifact commit identity.

### Performance

- Retain release timings after Criterion calibration [#367](https://github.com/acgetchell/la-stack/pull/367)
  [`587c7cf`](https://github.com/acgetchell/la-stack/commit/587c7cf5b4ff30ef277d9b7c1d6ce3745282c559)

  Archive the six-case calibration, raw observations, and reproducible audits. All four workload families missed the prespecified reference range, so keep the
  existing release protocol.

  Adopt the tested RRT development revision, refresh the managed dependencies, and exercise evidence recovery against the updated supplier contract.

- Start the public benchmark series for v0.6.0 [#373](https://github.com/acgetchell/la-stack/pull/373)
  [`a3a712e`](https://github.com/acgetchell/la-stack/commit/a3a712e532165c9822d9eb2a971859365829ad26)

#### perf: start a public benchmark series for v0.6.0

- Measure 1,089 current cases across seven suites with stable names and versioned metadata.

- Retire legacy solve timings and reuse independent Gaussian elimination for correctness checks.

- Restrict paired diagnostics to compatible revisions and plot current peer timings.

- Preserve archived evidence and test acquisition, recovery, and publication with synthetic samples.

  Validation

- Passed just ci, just security, and just test-slow.

- Exercised all release cases and 192 peer diagnostic cases without sampling.

## [0.5.4] - 2026-11-17

### Merged Pull Requests

- Bump the github-actions group with 3 updates [#349](https://github.com/acgetchell/la-stack/pull/349)
- Upgrade to Rust 1.100 and refresh benchmark policy [#348](https://github.com/acgetchell/la-stack/pull/348)

### Changed

- Use native paths in Actions diagnostics [`18667d5`](https://github.com/acgetchell/la-stack/commit/18667d5583b2105ffcbb4c96b4c4c91333afaa9f)

  - Assert the complete platform-native filename so Windows diagnostics pass while preserving the offline rejection and unchanged-file checks.
  - Validate with just check, all eight Actions integration cases, and Windows-targeted type checking.

### Dependencies

- Bump the github-actions group with 3 updates [#349](https://github.com/acgetchell/la-stack/pull/349)
  [`f16cb0a`](https://github.com/acgetchell/la-stack/commit/f16cb0a6a3eac1af6603e865c6fe620863aa63a3)

  Bumps the github-actions group with 3 updates: [github/codeql-action/upload-sarif](https://github.com/github/codeql-action),
  [github/codeql-action/init](https://github.com/github/codeql-action) and [github/codeql-action/analyze](https://github.com/github/codeql-action).

  Updates `github/codeql-action/upload-sarif` from 4.39.1 to 4.39.3

  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/9b3254085494b55a0f7c4c2b3d2d52cc712ce370...33d7b85da1a04171e211befe2c739303b9a4c066)

  Updates `github/codeql-action/init` from 4.39.1 to 4.39.3
  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/9b3254085494b55a0f7c4c2b3d2d52cc712ce370...33d7b85da1a04171e211befe2c739303b9a4c066)

  Updates `github/codeql-action/analyze` from 4.39.1 to 4.39.3
  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/9b3254085494b55a0f7c4c2b3d2d52cc712ce370...33d7b85da1a04171e211befe2c739303b9a4c066)

### Fixed

- Repair draft verification and refresh maintainer docs [`e7d3d5e`](https://github.com/acgetchell/la-stack/commit/e7d3d5e362b15aabf0c4364a8db751ccea99d26b)

  - Verify release evidence with the installed CLI's repository-relative policy path.
  - Exclude generated performance reports and run records from CodeRabbit review.
  - Replace obsolete release and tooling guidance with current ownership and recovery steps.
  - Archive historical benchmark reviews and clarify benchmark and API documentation.

- Pin candidate review and refresh validation tooling [`5e63bba`](https://github.com/acgetchell/la-stack/commit/5e63bba00c9fc15158f94310cd6424161aad8215)

  - Revalidate the same release commit and saved acceptance throughout staging
    and dispatch. Report successful capture after registration succeeds.
  - Consolidate LDLT pivot diagnostics and exact determinant overflow coverage.
  - Scope the frozen Criterion Gitleaks exception and strengthen scanner and
    native evidence fixtures.
  - Refresh managed Cargo tools and locked Rust and Python dependencies.

### Maintenance

- Upgrade to Rust 1.100 and refresh benchmark policy [#348](https://github.com/acgetchell/la-stack/pull/348)
  [`c620e66`](https://github.com/acgetchell/la-stack/commit/c620e66e8e3f9564c798480d9b00793d4e361f7e)

  - Align the MSRV, contributor tooling, and measurement compiler on Rust
    1.100.0, and refresh managed tool pins and dependency locks.
  - Deny Cargo manifest lints across the workspace and adopt const-compatible
    swaps, parity toggles, and fused error-coefficient expressions while
    preserving numerical behavior.
  - Require v0.5.2 or newer for new benchmark comparisons so both revisions
    provide the complete case inventory; preserve historical reports.

- Adopt RRT 0.2.9 and simplify release tooling [`b26e6d0`](https://github.com/acgetchell/la-stack/commit/b26e6d0e91f765f96bc58f1ab1ed427a98d85f00)
  Closes [#344](https://github.com/acgetchell/la-stack/issues/344).

  - Delegate candidate capture, retention, asset staging, and authenticated
    draft preparation to the published shared tooling.
  - Check coupled Actions pins offline and give each group one maintained
    update path, separate from the selected-actions allowlist.
  - Reuse shared release gates and provision only required Cargo tools for
    crates.io publication while preserving approval and evidence checks.
  - Resolve the OpenTelemetry audit finding with patched Semgrep dependencies.
  - Consolidate transfer serialization and Python test support, removing the
    retired upload fixture and redundant parameter combinations.

## [0.5.3] - 2026-11-11

### Merged Pull Requests

- Adopt research-repo-tools v0.2.8 and parallelize native CI [#343](https://github.com/acgetchell/la-stack/pull/343)
- Enforce release state invariants and macro hygiene [#342](https://github.com/acgetchell/la-stack/pull/342)
- Resume and reuse verified release benchmark acquisitions [#335](https://github.com/acgetchell/la-stack/pull/335)
- Separate benchmark timing from routine CI [#334](https://github.com/acgetchell/la-stack/pull/334)
- Bump the github-actions group with 5 updates [#332](https://github.com/acgetchell/la-stack/pull/332)

### Added

- Resume and reuse verified release benchmark acquisitions [#335](https://github.com/acgetchell/la-stack/pull/335)
  [`7c3a362`](https://github.com/acgetchell/la-stack/commit/7c3a3625220773369c089e64e568a979abc0bb7f)
  Closes [#322](https://github.com/acgetchell/la-stack/issues/322), [#336](https://github.com/acgetchell/la-stack/issues/336).

#### feat: resume and reuse verified release benchmark acquisitions

- Adopt declared API availability and shared progress while retaining the full
  scientific workload catalog and paired LU peer context.
- Add explicit checkpoint recovery and independent owner records so reports,
  README publication, and release archives reuse the original acquisition.
- Require owner-selected candidate evidence before tagging and preserve its
  full acceptance across hosted attachment and Cargo deployment approval.
- Allow explicitly reviewed native-CI renewal without replacing immutable
  benchmark assets, and keep README outside current compiler inputs.
- Pin research-repo-tools at 055353c630604b1ae3438c1eaf534ba85e067a7e for
  downstream rehearsal while enforcing published tooling at release gates.

---

- Automate release evidence reuse and parallelize CI [`4f57700`](https://github.com/acgetchell/la-stack/commit/4f577007e9753f3b0624a48525e70f05f21717be)

  - Discover the original acquisition owner and authenticated tag-push draft
    receipt automatically while retaining explicit recovery inputs.
  - Align release commands and documentation around pre-tag evidence review,
    automatic draft preparation, and retained-evidence publication dispatch.
  - Require an existing reviewed acceptance before tagging, staging, or
    publishing, and preserve exact release and artifact identities on retries.
  - Overlap independent Rust and Python validation after policy checks, retain
    a serial fallback, and cache managed Cargo compilation separately from
    verified tool installations.
  - Adopt research-repo-tools at the authorized cd8594f development revision.

### Changed

- Separate benchmark timing from routine CI [#334](https://github.com/acgetchell/la-stack/pull/334)
  [`f520e2f`](https://github.com/acgetchell/la-stack/commit/f520e2f59574774454a739c7dfa810f3d1845420)
  Closes [#317](https://github.com/acgetchell/la-stack/issues/317), [#321](https://github.com/acgetchell/la-stack/issues/321).

  - Run full exact Criterion timing on demand and retain untimed benchmark
    validation in routine CI.
  - Use research-repo-tools v0.2.6 for setup, Semgrep fixtures, and release
    tooling, and remove the temporary scanner adapter.
  - Refresh the managed tools and dependency locks while retaining the
    Intel macOS Semgrep wheel.

### Dependencies

- Bump the github-actions group with 5 updates [#332](https://github.com/acgetchell/la-stack/pull/332)
  [`ab3b8a0`](https://github.com/acgetchell/la-stack/commit/ab3b8a0f0381e239b5c89f69664584e6a0c5c217)

#### chore(deps): bump the github-actions group with 5 updates

  Bumps the github-actions group with 5 updates:

  | Package | From | To |
  | --- | --- | --- |
  | [github/codeql-action/upload-sarif](https://github.com/github/codeql-action) | `4.39.0` | `4.39.1` |
  | [astral-sh/setup-uv](https://github.com/astral-sh/setup-uv) | `10.3.0` | `10.3.2` |
  | [github/codeql-action/init](https://github.com/github/codeql-action) | `4.39.0` | `4.39.1` |
  | [github/codeql-action/analyze](https://github.com/github/codeql-action) | `4.39.0` | `4.39.1` |
  | [rust-lang/crates-io-auth-action](https://github.com/rust-lang/crates-io-auth-action) | `1.0.5` | `1.0.6` |

  Updates `github/codeql-action/upload-sarif` from 4.39.0 to 4.39.1

- [Release notes](https://github.com/github/codeql-action/releases)

- [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)

- [Commits](https://github.com/github/codeql-action/compare/6f2ac81f5cd81fe351a197ba0b00d91d03cd2aee...9b3254085494b55a0f7c4c2b3d2d52cc712ce370)

  Updates `astral-sh/setup-uv` from 10.3.0 to 10.3.2

- [Release notes](https://github.com/astral-sh/setup-uv/releases)

- [Commits](https://github.com/astral-sh/setup-uv/compare/1c37ad07a6a961277cf70c0d37d6f313000f5884...07a047e608db84b3d8c06cd9a7c7dcc9c355c18e)

  Updates `github/codeql-action/init` from 4.39.0 to 4.39.1

- [Release notes](https://github.com/github/codeql-action/releases)

- [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)

- [Commits](https://github.com/github/codeql-action/compare/6f2ac81f5cd81fe351a197ba0b00d91d03cd2aee...9b3254085494b55a0f7c4c2b3d2d52cc712ce370)

  Updates `github/codeql-action/analyze` from 4.39.0 to 4.39.1

- [Release notes](https://github.com/github/codeql-action/releases)

- [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)

- [Commits](https://github.com/github/codeql-action/compare/6f2ac81f5cd81fe351a197ba0b00d91d03cd2aee...9b3254085494b55a0f7c4c2b3d2d52cc712ce370)

  Updates `rust-lang/crates-io-auth-action` from 1.0.5 to 1.0.6

- [Release notes](https://github.com/rust-lang/crates-io-auth-action/releases)

- [Commits](https://github.com/rust-lang/crates-io-auth-action/compare/c6f97d42243bad5fab37ca0427f495c86d5b1a18...3268eb413133e2960fa4ae0e963ca76380c54cd9)

---

- Bump the github-actions group with 2 updates [`3323040`](https://github.com/acgetchell/la-stack/commit/3323040a8d9125ad0c8cd72b2a4a91f8bfef1411)

  Bumps the github-actions group with 2 updates: [actions-rust-lang/setup-rust-toolchain](https://github.com/actions-rust-lang/setup-rust-toolchain) and
  [astral-sh/setup-uv](https://github.com/astral-sh/setup-uv).

  Updates `actions-rust-lang/setup-rust-toolchain` from 2.0.0 to 2.0.1

  - [Release notes](https://github.com/actions-rust-lang/setup-rust-toolchain/releases)
  - [Changelog](https://github.com/actions-rust-lang/setup-rust-toolchain/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/actions-rust-lang/setup-rust-toolchain/compare/ecabd13d1c56bd1345c230e542e9144811ad706f...a188e68d0fd2bd36ad51dccb2b07ba6e75105f30)

  Updates `astral-sh/setup-uv` from 10.3.2 to 10.3.3
  - [Release notes](https://github.com/astral-sh/setup-uv/releases)
  - [Commits](https://github.com/astral-sh/setup-uv/compare/07a047e608db84b3d8c06cd9a7c7dcc9c355c18e...68559e99cc807c1eb7e9238fd43a15bba460eec2)

### Documentation

- Assign release validation to the release tracker [`6cb4fbc`](https://github.com/acgetchell/la-stack/commit/6cb4fbca6fa4429b0a45d90b53403a774fc80ef5)
  Closes [#330](https://github.com/acgetchell/la-stack/issues/330), [#338](https://github.com/acgetchell/la-stack/issues/338).

  - Close the completed release-flow and validation-graph implementation issues
    on merge and keep remaining release validation and readiness under #333.

- Add runnable examples and link interval proofs [`647184f`](https://github.com/acgetchell/la-stack/commit/647184f5782575620f1d8128b36fd6ee2cfc2248)
  Closes [#327](https://github.com/acgetchell/la-stack/issues/327), [#328](https://github.com/acgetchell/la-stack/issues/328).

  - Show provisional column selection, interval solution enclosures and
    fallback, and exact rational objective evaluation in runnable examples.
  - Link interval and rounding rustdoc to the scientific references and
    proofs, and update the README link inventory.
  - Include the staged itoa 1.0.19 lockfile refresh.

### Fixed

- Avoid Windows actionlint deadlock in release preparation [`6d77e15`](https://github.com/acgetchell/la-stack/commit/6d77e15be3eb3e2b3281baaf98cf56d8837037fa)
  Closes [#326](https://github.com/acgetchell/la-stack/issues/326), [#330](https://github.com/acgetchell/la-stack/issues/330),
  [#338](https://github.com/acgetchell/la-stack/issues/338).

  - Execute the draft writer from a runner-owned script through isolated Python,
    preserving the exact tag, attempt, artifact and draft identity checks.
  - Parse workflow scripts as Bash only for the applicable shell steps while
    retaining managed Zizmor execution enforcement.
  - Document automatic owner-record transfer selection and the completed
    workstream handoff to the release-validation tracker.
  - Refresh the locked bracex dependency to 3.2.2.

- Authenticate tool setup and allow Zizmor cleanup [`261bee3`](https://github.com/acgetchell/la-stack/commit/261bee3b5a8b7db2f9fff8820066a669b0e4031d)

  - Use the job token for managed binary release lookups so cold setup
    can finish when the anonymous GitHub API quota is exhausted.
  - Give Zizmor 45 minutes for cold tool installation, scanning and cache
    cleanup while preserving the existing findings gate.

- Enforce release state invariants and macro hygiene [#342](https://github.com/acgetchell/la-stack/pull/342)
  [`88d2d25`](https://github.com/acgetchell/la-stack/commit/88d2d257c185a5f1cdeb1dae06b5a0b3c8fd9c7c)

  - Represent scaled determinant products with explicit empty, nonzero,
    zero, and non-finite states while preserving arithmetic order.
  - Parse release handoffs into draft and publication variants with
    validated asset identities and fixed local transport paths.
  - Reject mismatched handoffs and malformed owner digests before effects.
  - Keep matrix dispatch error arms independent of caller-defined names.
  - Consolidate Rust imports and shorten repeated implementation paths.

- Adopt research-repo-tools v0.2.8 and parallelize native CI [#343](https://github.com/acgetchell/la-stack/pull/343)
  [`be9277b`](https://github.com/acgetchell/la-stack/commit/be9277bf04400dccbe1115da69c7fda2141c4a39)

#### fix: unblock release provenance with research-repo-tools v0.2.8

- Adopt the published supplier in the manifest, lockfile, source policy,
  isolated recipes, and release workflows; remove the development Git pin.
- Prepare authenticated native dependency builds and require their
  provenance in CI, signed release evidence, and publication workflows.
- Delegate release runtime isolation to shared RRT APIs while preserving
  consumer-owned benchmark acquisition and approval records.
- Expose the shared dependency-source transition command and document
  deliberate supplier adoption, pin-preserving updates, and release setup.
- Refresh managed tool, GitHub Action, and Cargo dependency pins.

---

- Prepare v0.5.3 with managed benchmark tooling [`2ff0bfe`](https://github.com/acgetchell/la-stack/commit/2ff0bfe300e3f20f998599398577bba5efbee289)

  - Bump package, citation, and README metadata to v0.5.3.
  - Generate the release changelog.
  - Use the managed toolchain and Cargo cache for benchmark preparation.
  - Retain v0.5.3 versus v0.5.2 benchmark evidence and refresh reports,
    README timings, and plot assets.
  - Refresh dependency locks and the rumdl pin.
  - Clarify native Python dependency builds and publishing action pins.

- Clarify benchmark snapshot and run provenance [`9ade49b`](https://github.com/acgetchell/la-stack/commit/9ade49b07388b36f74cbf6c93fb1dafb00ec1930)

  - Identify the measured working-tree snapshot by its base commit and source digest.
  - Distinguish the complete benchmark run from the selected trial used by the CSV and plot.
  - Preserve retained measurements while correcting generated README and SVG attribution.

  Refs acgetchell/research-repo-tools#229

## [0.5.2] - 2026-10-29

### Merged Pull Requests

- Add bounded polynomial determinants and release benchmarks [#318](https://github.com/acgetchell/la-stack/pull/318)
- Add outward-rounded interval division and solve enclosures [#315](https://github.com/acgetchell/la-stack/pull/315)
- Add exact dot products and rectangular column selection [#314](https://github.com/acgetchell/la-stack/pull/314)
- Export verified CI evidence through shared tooling [#312](https://github.com/acgetchell/la-stack/pull/312)
- Bump the github-actions group with 3 updates [#310](https://github.com/acgetchell/la-stack/pull/310)
- Unify Python tooling and move consumer tests [#309](https://github.com/acgetchell/la-stack/pull/309)

### Added

- Add exact dot products and rectangular column selection [#314](https://github.com/acgetchell/la-stack/pull/314)
  [`979041e`](https://github.com/acgetchell/la-stack/commit/979041ef2769301f11b49b748d4553d9f79b2d80)
  Closes [#305](https://github.com/acgetchell/la-stack/issues/305), [#306](https://github.com/acgetchell/la-stack/issues/306).

#### feat: add exact dot products and rectangular column selection

- Add borrowed RationalVector dot products and a shape-checked rational_dot
  slice adapter without a runtime dimension cap or binary64 intermediates.
- Select rectangular column bases with explicit absolute tolerances,
  deterministic partial pivoting, and provisional numerical rank.
- Document exact certification boundaries and Delaunay workflows through 6D,
  with representative benchmarks and independent rational identities.
- Validate with 1,078 Rust tests, 281 Python tests, both doctest configurations,
  and 109 diagnostic benchmark cases; complete all CI validation stages.

---

- Add outward-rounded interval division and solve enclosures [#315](https://github.com/acgetchell/la-stack/pull/315)
  [`1328f9d`](https://github.com/acgetchell/la-stack/commit/1328f9d8f852a9ff5fe9d1cc7a790cc22a90b32b)
  Closes [#307](https://github.com/acgetchell/la-stack/issues/307).

  - Add const reciprocal and direct division bounds for zero-free intervals,
    including subnormal quotients and typed finite-range failures.
  - Enclose fixed-dimension linear solutions with row pivoting and explicit
    inconclusive outcomes that preserve the caller's robust fallback.
  - Document the all-admitted-systems contract and add diagnostic solve corpora
    without changing the retained release benchmark catalog.
  - Refresh rustix and the contributor uv and cargo-nextest pins.

- Add bounded polynomial determinants and release benchmarks [#318](https://github.com/acgetchell/la-stack/pull/318)
  [`d87b10b`](https://github.com/acgetchell/la-stack/commit/d87b10b7ebfce5fa3d499681f21b53dc72266c36)
  Closes [#308](https://github.com/acgetchell/la-stack/issues/308), [#316](https://github.com/acgetchell/la-stack/issues/316).

  - Add canonical sparse rational polynomials and exact determinant evaluation
    through order eight with caller-selected work budgets and typed failures.
  - Capture all 1,403 public benchmark cases in parallel default/exact release
    suites, then verify and archive their raw samples and original provenance.
  - Adopt research-repo-tools v0.2.4 for shared updater and release commands;
    keep Semgrep setup and fixture checks in the standard Python 3.15
    environment until the tracked v0.2.5 cleanup.
  - Validate with the full Rust CI pass, final check gate, and 303 Python
    consumer tests after shared-package adoption.

### Changed

- Export verified CI evidence through shared tooling [#312](https://github.com/acgetchell/la-stack/pull/312)
  [`7320d6c`](https://github.com/acgetchell/la-stack/commit/7320d6ce1915239678066a0fa84452b72d4388e4)
  Closes [#303](https://github.com/acgetchell/la-stack/issues/303).

#### refactor(release): export verified CI evidence through shared tooling

- Append deterministic identity JSON with research-repo-tools v0.2.3 so
  normal and quiet Just execution preserve the same release evidence.
- Reject missing output destinations and export failures while retaining
  signed evidence checks and exact identity revalidation after approval.
- Forward verifier options through Just; pinned verification now uses
  `just release-evidence --identity JSON` instead of a positional identity.
- Validate with `just ci` on macOS: 269 Python tests, 1,031 Rust tests,
  doctests, examples, benchmark compilation, and repository checks pass.

#### fix(tests): preserve Windows release fixture paths and diagnostics

- Pass the fixture import path through the environment instead of embedding
  Windows backslashes in Python source across Bash and native argv parsing.
- Cover backslashes, apostrophes, and CRLF diagnostics through the real Just
  boundary while retaining exact LF command-file assertions.
- Require the verifier's actual result and rejection reason, including in
  quiet mode, so bootstrap failures cannot satisfy negative test cases.
- Document portable subprocess fixtures and validate with 271 Python tests,
  strict types, Markdown, spelling, and documentation checks on macOS.

---

- Adopt shared release orchestration [`dffae7a`](https://github.com/acgetchell/la-stack/commit/dffae7ad89e308d47719f29766f50671f7e67f76)
  Closes [#304](https://github.com/acgetchell/la-stack/issues/304).

  Replace the three release adapters with published research-repo-tools 0.2.4 commands and declarative policies. Run evidence and asset commands in isolated
  Python outside the observed checkout, preserving frozen post-approval revalidation before OIDC.

  Make performance release consume saved preparation; tag fetching is explicit and README publication remains independently retryable. Preparation positional
  tags move to the shared declaration, and evidence --identity JSON becomes --expected PATH. Retain native policy, workflow transport and scientific publication
  regressions.

### Dependencies

- Bump the github-actions group with 3 updates [#310](https://github.com/acgetchell/la-stack/pull/310)
  [`110b7e5`](https://github.com/acgetchell/la-stack/commit/110b7e5fba4a38fb856ac4509e8b094ad19442af)

  Bumps the github-actions group with 3 updates: [github/codeql-action/upload-sarif](https://github.com/github/codeql-action),
  [github/codeql-action/init](https://github.com/github/codeql-action) and [github/codeql-action/analyze](https://github.com/github/codeql-action).

  Updates `github/codeql-action/upload-sarif` from 4.38.3 to 4.39.0

  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/24c54180a607b1449ed407dd24f251e4e9147c8d...6f2ac81f5cd81fe351a197ba0b00d91d03cd2aee)

  Updates `github/codeql-action/init` from 4.38.3 to 4.39.0
  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/24c54180a607b1449ed407dd24f251e4e9147c8d...6f2ac81f5cd81fe351a197ba0b00d91d03cd2aee)

  Updates `github/codeql-action/analyze` from 4.38.3 to 4.39.0
  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/24c54180a607b1449ed407dd24f251e4e9147c8d...6f2ac81f5cd81fe351a197ba0b00d91d03cd2aee)

### Documentation

- Clarify measured working-tree provenance [`95d66b9`](https://github.com/acgetchell/la-stack/commit/95d66b9220b76f1a7d88055e8a25f2fa833e245f)

  Identify the v0.5.2 measurement as a working-tree snapshot based on b5156e2 and retain its measured source SHA-256.

### Fixed

- Preserve CI evidence for crates.io publishing [`2702cb7`](https://github.com/acgetchell/la-stack/commit/2702cb7a27e0d3ec72551a042274b5849b111ada)

  - Capture release-evidence JSON without suppressing stdout.
  - Reject empty evidence identities before exporting job outputs.
  - Update ty to 0.0.91 and Semgrep's pycparser resolution to 3.12.

- Patch Semgrep telemetry dependencies and update Ruff [`988dfc9`](https://github.com/acgetchell/la-stack/commit/988dfc92070b9f28a52a736a61198e19b0232e22)

  - Resolve GHSA-xcq7-p3pf-p88h by requiring OpenTelemetry API 1.45.1.
  - Align the telemetry SDK, OTLP exporter, and instrumentation releases.
  - Update Ruff from 0.17.1 to 0.17.2.

### Maintenance

- Unify Python tooling and move consumer tests [#309](https://github.com/acgetchell/la-stack/pull/309)
  [`8769cc4`](https://github.com/acgetchell/la-stack/commit/8769cc42831486d16175dbb7d660a8de05861133)

#### build: unify Python tooling and move consumer tests

- Run Semgrep in the root Python 3.15 environment with native wheels,
  patched dependency overrides, and the Linux stack-limit workaround.
- Inherit pytest, Ruff, and Ty versions from research-repo-tools and
  place Python consumer tests under tests/tooling with preserved scans.
- Align CI, audits, dependency automation, and contributor guidance;
  refresh cc and dprint and clarify scientific regression requirements.

#### fix: make Semgrep consumer scans portable

- Cap stack limits in the Linux scanner child for direct pytest runs.
- Compare native report paths consistently across Windows and Unix.

### Performance

- Focus release benchmark acquisition [`0d15f45`](https://github.com/acgetchell/la-stack/commit/0d15f45f7a2580626126f39843dfc8cbd7bf8126)

  - Separate full public la-stack coverage from the 16 local peer LU-and-solve
    cases, and omit peer timings from hosted release acquisition.
  - Cover construction, storage, angles, Gram matrices, interval filters,
    certified linear forms, and exact conversions with dedicated native cases.
  - Keep retained LU publication retryable, preserve historical evidence, and
    expose case budgets and elapsed runtime without reducing sampling.
  - Validate with just ci and all 1,270 selected native smoke checks.

## [0.5.1] - 2026-10-22

### Merged Pull Requests

- Reuse signed release evidence and complete shared tooling adoption [#300](https://github.com/acgetchell/la-stack/pull/300)
- Strengthen correctness checks and repository scan coverage [#294](https://github.com/acgetchell/la-stack/pull/294)
- Scale exact determinants by row [#292](https://github.com/acgetchell/la-stack/pull/292)
- Bump astral-sh/setup-uv [#291](https://github.com/acgetchell/la-stack/pull/291)
- Streamline interval determinant subset traversal [#290](https://github.com/acgetchell/la-stack/pull/290)
- Repair release recipe approval and notes output [#286](https://github.com/acgetchell/la-stack/pull/286)

### Changed

- Adopt shared README table formatting [`92ed845`](https://github.com/acgetchell/la-stack/commit/92ed84530482c2acd4d66149c06ab75cf6ec8048)

  - Use published research-repo-tools v0.2.0 table styles for dimensions,
    confidence bounds, and explicitly directed speedup ratios.
  - Retire legacy CSV conversion and pre-Just phase replay while preserving
    historical reports, assets, and evidence.
  - Retain la-stack integration coverage and consolidate package identity
    checks, leaving shared implementation matrices upstream.

- Retire historical benchmark execution [`beddc9a`](https://github.com/acgetchell/la-stack/commit/beddc9ae1c5f62c0ee2e1b7cc186e4fcdfd2e2eb)

  - Require v0.5.0 or newer on both sides of new benchmark measurements,
    rejecting unsupported releases before fetching or creating worktrees.
  - Remove legacy API and layout adapters, baseline-row exemptions, and
    the performance-github-assets recipe and assets subcommand.
  - Preserve scientific validation, archived artifacts, and offline replay
    of retained runs that use the supported benchmark contract.
  - Generalize the release guide for future releases and require uv 0.13.3.

  Refs acgetchell/research-repo-tools#115

- Retire local performance scripts [`580f5d3`](https://github.com/acgetchell/la-stack/commit/580f5d34f60abc92c8731175a657ad5c6d088542)
  Closes [#296](https://github.com/acgetchell/la-stack/issues/296).

  - Adopt published research-repo-tools v0.2.2 and its minimum-release
    acquisition contract through static measurement and publication declarations.
  - Replace local Python adapters with direct installed CLI recipes, preserve
    independent scientific inventories, and move consumer tests into tooling.
  - Require explicit source identities and input selection for publication;
    preserve historical evidence as frozen records without regeneration.
  - Document intentional tooling CLI changes, captured working-tree semantics,
    fixed measurement settings, and immutable README/archive metadata links.
  - Validate with just check and just ci: 108 Python tests, 1031 Rust tests,
    doctests, static analysis, formatting, spelling, and documentation checks.

### Dependencies

- Bump astral-sh/setup-uv [#291](https://github.com/acgetchell/la-stack/pull/291)
  [`1f84927`](https://github.com/acgetchell/la-stack/commit/1f8492786e6a047ba7263788571f42409bf0c2b1)

  Bumps the github-actions group with 1 update: [astral-sh/setup-uv](https://github.com/astral-sh/setup-uv).

  Updates `astral-sh/setup-uv` from 10.2.0 to 10.3.0

  - [Release notes](https://github.com/astral-sh/setup-uv/releases)
  - [Commits](https://github.com/astral-sh/setup-uv/compare/c18668ad3cf93ea998bef934396af7bb5c839dc7...1c37ad07a6a961277cf70c0d37d6f313000f5884)

### Documentation

- Document sparse angle benchmark replay [`f616e55`](https://github.com/acgetchell/la-stack/commit/f616e559ec77ce6be96b07b8e09090060388bf2f)

  - Add exact commands to regenerate all three retained CSV summaries.
  - Specify sample selection, median estimates, nanosecond units, and byte comparisons.
  - Validate all three summaries byte for byte; just check and just ci passed.

- Align contributor guidance with shared tooling [`2e7eec0`](https://github.com/acgetchell/la-stack/commit/2e7eec0636cae3cff4c6633558fa84c8a9a3480c)

  Correct the working-tree snapshot and declaration ownership descriptions after retiring local adapters. Validate with markdown-fix, markdown-ci, and
  doc-check.

### Fixed

- Repair release recipe approval and notes output [#286](https://github.com/acgetchell/la-stack/pull/286)
  [`b2ad940`](https://github.com/acgetchell/la-stack/commit/b2ad940bb49c77f2d56b9f8c2ff8a58cd0cdfeac)

  - Pass explicit approval when publishing a reviewed release draft.
  - Send uv prerequisite diagnostics to stderr so generated notes stay clean.
  - Update libc to 0.2.191 and the managed rumdl pin to 0.3.0 after v0.5.0.
  - Sort the README design goals lexicographically.

- Strengthen correctness checks and repository scan coverage [#294](https://github.com/acgetchell/la-stack/pull/294)
  [`f8f2153`](https://github.com/acgetchell/la-stack/commit/f8f21538ab9d82f0ebc24df6654d0d70cb8700e3)

#### fix: strengthen correctness checks and repository scan coverage

- Include ordinary Rust and Python tests in production Semgrep scans while
  keeping deliberate rule fixtures in their dedicated checks.
- Reject unexpected errors in mixed-exponent determinant properties and
  verify stale release targets cannot upload artifacts.
- Keep scanner environments out of benchmark fixtures and align test code
  with the expanded static-analysis coverage.
- Correct exact row-scaling documentation, benchmark capacity estimates,
  coverage tool ownership, and the released v0.5.0 roadmap.

#### fix: preserve scan exclusions and match upload hosts precisely

- Preserve Semgrep default exclusions while including ordinary Rust and
  Python tests in local and SARIF scan selections.
- Parse release-fixture URLs before matching GitHub's upload hostname.
- Require uv 0.13.2 and refresh the cc and find-msvc-tools lockfile entries.

---

- Align benchmark guidance with current measurement policy [`5635435`](https://github.com/acgetchell/la-stack/commit/56354352ae8fcfc42d89acb5117965a912028d87)

  - Make the v0.5.0 measurement minimum unconditional and remove the obsolete
    adoption deadline.
  - Document direct norm API calls and complete rational-input comparisons,
    while preserving the distinction for frozen historical reports.
  - Remove redundant norm scopes from the benchmark and comparison tests.
  - Validate with Markdown and spelling checks, default and exact-feature
    documentation builds, Rust formatting, and git diff --check.
  - Record that full local CI stopped at a Taplo macOS configuration panic;
    subsequent CI stages were not reached.

  Addresses review feedback on #295.

- Prepare shared updates for the Semgrep environment [`06aa6cb`](https://github.com/acgetchell/la-stack/commit/06aa6cbf3579761f4609b1d4668069e787a21f07)

  - Refresh certifi and the development-tool pins.
  - Declare the isolated Semgrep project and route Python updates through the shared workflow.
  - Require the forthcoming research-repo-tools v0.2.3 pin before merging this adoption.

- Update Semgrep and preserve its isolated dependencies [`1c0bd85`](https://github.com/acgetchell/la-stack/commit/1c0bd85e28596315b191c11bbbe8e85144653098)

  Pin Semgrep 1.182.0 in Python 3.14 while retaining the patched MCP override. Refresh its lock and current guidance, protect the override in consumer tests,
  disable network version checks in the version probe, and align updater integration expectations with the shared orchestration. Focused updater and Semgrep
  tests, Ruff and ty pass; published shared-package adoption remains pending.

- Adopt published shared updater and audit Python locks [`fae5c9e`](https://github.com/acgetchell/la-stack/commit/fae5c9ebd7826ec2450045d2e6c5c27a3c91eeb1)

  - Pin research-repo-tools 0.2.3 from PyPI and verify exact published hashes.
  - Refresh root and isolated Semgrep locks through the released updater while
    retaining Python selectors, exact tool pins, MCP override and certifi fix.
  - Align release-tool installations and docs with the actual published package.
  - Add read-only hosted OSV coverage for both Python locks while preserving the
    native Cargo audit and its narrowly scoped SARIF permission.
  - Validate 107 Python integration tests, scanner production and fixtures,
    workflow/config lint, Markdown/spelling and default/exact Rustdocs.
  - Record local OSV API HTTP 403 as an incomplete audit, not a security pass.

### Maintenance

- Include dprint update and clarify exact solve provenance [`bf39cf2`](https://github.com/acgetchell/la-stack/commit/bf39cf2c80b5a7f644952e12b6627b110c29e908)

  - Include the staged dprint 0.64.0 tool-pin update.
  - Attribute Bareiss elimination separately from the shared-denominator derivation.
  - Correct the retained study's description of the PR scope.
  - Validate with just ci and byte-for-byte benchmark summary replay.

- Reuse signed release evidence and complete shared tooling adoption [#300](https://github.com/acgetchell/la-stack/pull/300)
  [`eb6f071`](https://github.com/acgetchell/la-stack/commit/eb6f071607c058527f6cb6a9bf86bb307c93ab02)

#### ci: reuse signed release evidence and complete shared tooling adoption

- Validate default/exact Cargo packages in CI and sign successful main-push
  native and packaging results for reuse during release publication.
- Pin evidence through deployment approval and retain the existing Cargo
  upload, registry checks, scientific release assets, and approval gates.
- Adopt research-repo-tools v0.2.3 file discovery, Python checks, Cargo
  examples, coverage summaries, tool cleanup, and Actions allowlist helpers.
- Expand composite-action policy coverage, strengthen performance and
  release regressions, clarify numerical documentation, and simplify an
  equivalent exact-conversion branch.
- Preserve the staged cargo-edit 0.13.14 and bracex 3.2 updates.

### Performance

- Skip shared-zero axes in vector angles [`1392e96`](https://github.com/acgetchell/la-stack/commit/1392e96809a1731d06250c4cd58ea618289857ee)
  Closes [#287](https://github.com/acgetchell/la-stack/issues/287).

  - Skip shared-zero contributions after validation while preserving scaling,
    compensated reductions, subnormal angles, and zero allocations.
  - Align the MSRV and contributor toolchain on Rust 1.99.1.
  - Retain sparse and dense benchmark evidence and document the measured tradeoffs.
  - Add a runnable vector-angle example and link every README example from
    both GitHub and rustdoc.
  - Validate the kernel and toolchain with just ci; verify subsequent docs
    and examples with focused checks, doctests, and example execution.

- Reduce rational normalization in exact solves [`c57258c`](https://github.com/acgetchell/la-stack/commit/c57258c19790f2e75ea9a8799c0b73e297b5e158)

  - Accumulate general exact back-substitution over a minimal common
    denominator, reducing once per row and canonicalizing final outputs.
  - Preserve exact solutions, singularity metadata, and conversion semantics.
  - Document the invariant and retain reproducible performance evidence,
    including wide-input allocation costs and diagonal controls.

- Streamline interval determinant subset traversal [#290](https://github.com/acgetchell/la-stack/pull/290)
  [`6f82359`](https://github.com/acgetchell/la-stack/commit/6f823595de46238edb8ff66e42afbf4bb3eb62d9)

  - Visit active subset columns directly while preserving interval arithmetic
    order, cofactor signs, and first-error reporting.
  - Extend exact determinant coverage across independent row scales and zero rows.
  - Clarify exact-solve scaling and correct the archived benchmark replay command.

- Scale exact determinants by row [#292](https://github.com/acgetchell/la-stack/pull/292)
  [`d8bbb58`](https://github.com/acgetchell/la-stack/commit/d8bbb58f43d1f8e002b843a32a42ec6655b85d0b)

  - Reduce integer growth for mixed-exponent and near-singular inputs by
    lifting each row independently and restoring the summed binary scale.
  - Preserve exact values, sign filtering, conversion contracts, and typed
    scale-overflow errors.
  - Add exponent-spread diagnostics and archive reproducible comparisons,
    including small-control costs and conditional workload tradeoffs.

## [0.5.0] - 2026-10-17

### ⚠️ Breaking Changes

- changelog-unreleased now requires TAG DATE and leaves
  release metadata preparation separate. Replace the removed standalone
  archive-changelog, postprocess-changelog and tag-release entry points with
  research-repo-tools changelog commands. Tags must use v-prefixed SemVer;
  tagging requires today's UTC release date matching CITATION.cff.
- contributor recipes use audit, shell-fix, toml-fix,
  and test-unit. Redundant aliases and help-workflows are removed; use
  bare just to discover the canonical commands.
- la-stack now requires Rust 1.99.0 instead of Rust 1.98.1.

### Merged Pull Requests

- Allow cold setup for release benchmarks [#284](https://github.com/acgetchell/la-stack/pull/284)
- Publish reviewed GitHub releases to crates.io [#282](https://github.com/acgetchell/la-stack/pull/282)
- Record algebraic floating-point rejection [#281](https://github.com/acgetchell/la-stack/pull/281)
- Bump the github-actions group with 6 updates [#280](https://github.com/acgetchell/la-stack/pull/280)
- Bump acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml [#270](https://github.com/acgetchell/la-stack/pull/270)
- Bump the github-actions group across 1 directory with 5 updates [#267](https://github.com/acgetchell/la-stack/pull/267)

### Added

- Adopt shared CodeRabbit review commands [`c4fa23c`](https://github.com/acgetchell/la-stack/commit/c4fa23c424849a0c3ad2bf2c42e3c3e842ddaacc)
  Closes [#253](https://github.com/acgetchell/la-stack/issues/253), [#255](https://github.com/acgetchell/la-stack/issues/255).

  - Add opt-in branch and uncommitted review recipes using the pinned
    research-repo-tools CLI and repository instructions.
  - Verify the default origin/main base against the live remote, preserve
    local-base overrides, and propagate review output and failures.
  - Document external CLI prerequisites, review scopes, and explicit agent
    invocation outside routine validation gates.
  - Advance the uv pin to 0.12.21 and refresh locked glam and python-dotenv
    dependencies.

- Add stable unsigned vector angles [`09020aa`](https://github.com/acgetchell/la-stack/commit/09020aa18a2b233831a8975b343095d2de1670eb)

  - Add allocation-free borrowed-slice and fixed-vector angle APIs with typed
    shape, zero-vector, and non-finite operand errors.
  - Preserve extreme scales and tiny separations with power-of-two scaling,
    compensated exterior products, and full-angle atan2 evaluation.
  - Add independent numerical regressions and properties, allocation checks,
    stable benchmark comparisons, and retained measurement provenance.
  - Document rounded semantics and the quadratic-time, constant-space tradeoff.
  - Permit Git mutations in agent guidance when explicitly approved by the user.
  - Validate with full just ci: 955 Rust tests, 502 Python tests, default/exact
    doctests, lint checks, benchmark compilation, and examples.

### Changed

- [**breaking**] Adopt pinned shared changelog commands [`ce72843`](https://github.com/acgetchell/la-stack/commit/ce72843d3c7e5c2ed6d97955ed6ce3707acb784f)

  - Delegate generation, normalization, minor archiving, release notes and
    local tag preparation to the published research-repo-tools 0.1.7 CLI.
  - Preserve retained release history and dependency-note links while moving
    completed series to docs/archives/changelog.
  - Keep the historical git-cliff policy as a documented consumer exception
    and validate published changelog links alongside the shared checks.

- Stabilize disposable consumer fixtures [`2372f81`](https://github.com/acgetchell/la-stack/commit/2372f81639838b4f3a767ff021c3ca766aaba63e)

  - Pin the synthetic Cargo identity independently of the checkout's release
    version while retaining the real consumer configuration and policy.
  - Disable inherited commit and tag signing only inside disposable repositories
    so fixture operations do not require user signing keys.

- Adopt common template and draft reviews [`1572957`](https://github.com/acgetchell/la-stack/commit/1572957a4ada1f8fba900ac18f9378e9e0366ba0)

  - Use the shared 0.1.7 changelog format with a bounded exception for historical deps-dev release-note bodies.
  - Preserve literal Rust code during generation and retain complete release history, dates and links.
  - Enable automatic CodeRabbit draft reviews and align zizmor-action with the existing scanner pin.

- Complete shared maintenance adoption [`8551e70`](https://github.com/acgetchell/la-stack/commit/8551e7046c725eca7e415031f09ad61c1859460a)
  Closes [#254](https://github.com/acgetchell/la-stack/issues/254).

  - Route setup, managed execution, dependency updates, release metadata,
    and documentation and fixture checks through pinned research-repo-tools.
  - Declare managed Cargo and security tools centrally and reuse shared setup
    in hosted CI while preserving uncached release benchmark jobs.
  - Remove duplicate maintenance helpers and their dedicated tests, retaining
    scientific scripts, benchmark evidence, and consumer policy adapters.
  - Add shared OSV and Gitleaks recipes, upgrade PyJWT with crypto support,
    and narrowly allow a historical compatibility identifier false positive.
  - Document the current shared setup contract and deliberate update policies.

- Adopt shared benchmark primitives [`1c9c66d`](https://github.com/acgetchell/la-stack/commit/1c9c66d75e9c8e46c520372ca35db5435b225600)

  - Delegate Criterion parsing and comparisons, digest verification, archive
    extraction, and README section replacement to research-repo-tools.
  - Publish complete report, evidence, plot, and retained-summary output groups
    through shared transactions while preserving historical schemas and hashes.
  - Report invalid timings and publication failures with context, preserving
    existing artifacts when an operation fails.
  - Remove duplicate tooling and Semgrep rules, refresh subprocess policy,
    and update the Ruff and Semgrep pins.
  - Accept the benchmark-only paste maintenance advisory until January 1, 2027,
    while retaining checks for all other advisories.

- Cover numerical edge cases and preserve benchmark evidence [`1858b5e`](https://github.com/acgetchell/la-stack/commit/1858b5ed11d5c6c1c3c0a3779bc3ada0559016bd)

  - Cover exact zero subtraction, tight square bounds, smallest interval
    determinants, and certified proof loss after underflow or range exhaustion.
  - Check independently derived scalar benchmark endpoint bits before timing.
  - Isolate each benchmark reproduction run's raw Criterion data and logs,
    resolve relative input paths, and document the export workflow.
  - Refresh development-tool pins and synchronize Cargo and Python locks.

- Cover retained report promotion paths [`73dd02f`](https://github.com/acgetchell/la-stack/commit/73dd02f64773f9727236d7a0b095db3fe6e0f186)

  Verify that absent and empty retained-output mappings leave reports
  unchanged, and reject retained summaries that alias the current report
  with the complete path-collision diagnostic before mutation.

- Expose borrowed vector angles through an extension trait [`9b18f05`](https://github.com/acgetchell/la-stack/commit/9b18f05c8ac317edef4df13d94b7e7a1858c3061)

  - Replace the unreleased angle_between function with VectorAngle::angle on
    coordinate slices, retaining Vector::angle and root/prelude exports.
  - Require validated Vector inputs at the internal finite-angle boundary.
  - Expand independent rational-reference and typed error-path coverage.
  - Replace the angle benchmark study with fresh measurements and provenance
    for the extension API, and update API documentation and examples.
  - Refresh locked Rust/Python dependencies and the cargo-nextest tool pin.

- Adopt shared performance and changelog workflows [`279dbdf`](https://github.com/acgetchell/la-stack/commit/279dbdfd073bdbf677dbbc37fa56b47a023b1f25)

  Pin published research-repo-tools 0.1.8 and replace the copied changelog template with the supported dependency-body policy. Delegate common-harness
  measurement, complete run retention, worktrees and transactional publication while retaining la-stack scientific selection and legacy evidence readers.

- Replace Python adapters with shared tooling [`6decbf8`](https://github.com/acgetchell/la-stack/commit/6decbf8e30c5e151738ea148caa8d10797a3a285)

  - Move benchmark commands, measurement inputs, provenance settings, and
    report paths into tooling configuration.
  - Use shared process, Criterion, and Just inspection APIs and remove
    duplicate local adapters and generic tests.
  - Preserve scientific report contracts, historical evidence replay, and
    configurable retained-history selection.
  - Refresh the uv pin and locked tooling dependencies with just update.

- Compare archive symlink targets by filesystem identity [`0d3532d`](https://github.com/acgetchell/la-stack/commit/0d3532d16bc308fd32cc64619bfd0455b448e743)

  - Preserve the observed link target across rejected report publication.
  - Cover absolute and relative symlinks without assuming Windows readlink
    returns the same path representation used when creating the link.

- Standardize complete performance reports [`1f33f14`](https://github.com/acgetchell/la-stack/commit/1f33f14631d95d525a36563f2d1813481a241b9a)

  - Use shared rendering and configured publication for complete-run reports.
  - Preserve dimension plots, historical report bytes, and immutable evidence.
  - Align report guidance with retained provenance and make the Cargo shell
    fixture use LF on Windows.

- Adopt shared performance tooling and Python 3.15 [`e64ff30`](https://github.com/acgetchell/la-stack/commit/e64ff30fdacfef0a3f5ebee8ffe598c928cb72a5)
  Closes [#276](https://github.com/acgetchell/la-stack/issues/276).

  - Replace six Python helpers and local packaging with research-repo-tools
    0.1.9 and declarative tooling configuration.
  - Retain only scientific policy and release adapters, with typed catalog
    parsing and source/harness publication checks.
  - Share benchmark discovery, baseline verification, reporting, plotting,
    and release publication while preserving historical artifacts.
  - Retire local console entry points and partial raw-Criterion plotting
    in favor of documented just recipes and complete-run evidence.
  - Target Python 3.15 while isolating Semgrep on locked Python 3.14 for
    local scans, fixtures, and SARIF.
  - Refresh development dependencies and document the migration.

### Dependencies

- Bump development tools and refresh dependency locks [`8a06208`](https://github.com/acgetchell/la-stack/commit/8a06208337a1e5f9d0ad638c45be478ae17e8200)

  - Advance Cargo CLI pins and align the uv pin with version 0.12.19.
  - Upgrade actionlint-py, Ruff, Semgrep, and Ty development requirements.
  - Refresh Cargo and Python locked dependencies while retaining the research-repo-tools 0.1.7 pin.

- Bump the github-actions group across 1 directory with 5 updates [#267](https://github.com/acgetchell/la-stack/pull/267)
  [`6e5a1f0`](https://github.com/acgetchell/la-stack/commit/6e5a1f02297a683f837081464f9c6be881bdcb8d)

  Bumps the github-actions group with 5 updates in the / directory:

  | Package | From | To |
  | --- | --- | --- |
  | [actions-rust-lang/setup-rust-toolchain](https://github.com/actions-rust-lang/setup-rust-toolchain) | `1.17.0` | `2.0.0` |
  | [github/codeql-action/upload-sarif](https://github.com/github/codeql-action) | `4.37.9` | `4.38.2` |
  | [codecov/codecov-action](https://github.com/codecov/codecov-action) | `7.0.0` | `7.1.1` |
  | [github/codeql-action/init](https://github.com/github/codeql-action) | `4.37.9` | `4.38.2` |
  | [github/codeql-action/analyze](https://github.com/github/codeql-action) | `4.37.9` | `4.38.2` |

  Updates `actions-rust-lang/setup-rust-toolchain` from 1.17.0 to 2.0.0

  - [Release notes](https://github.com/actions-rust-lang/setup-rust-toolchain/releases)
  - [Changelog](https://github.com/actions-rust-lang/setup-rust-toolchain/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/actions-rust-lang/setup-rust-toolchain/compare/166cdcfd11aee3cb47222f9ddb555ce30ddb9659...ecabd13d1c56bd1345c230e542e9144811ad706f)

  Updates `github/codeql-action/upload-sarif` from 4.37.9 to 4.38.2
  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/cdf488f595d80d6e07e03d4674febd5ab45fa938...2892aa5e19bbd11bc0cff5427e3b750a04d9e3c2)

  Updates `codecov/codecov-action` from 7.0.0 to 7.1.1
  - [Release notes](https://github.com/codecov/codecov-action/releases)
  - [Changelog](https://github.com/codecov/codecov-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/codecov/codecov-action/compare/fb8b3582c8e4def4969c97caa2f19720cb33a72f...303a32d7a59b442fa8d48b6a1cc6825c09c847a5)

  Updates `github/codeql-action/init` from 4.37.9 to 4.38.2
  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/cdf488f595d80d6e07e03d4674febd5ab45fa938...2892aa5e19bbd11bc0cff5427e3b750a04d9e3c2)

  Updates `github/codeql-action/analyze` from 4.37.9 to 4.38.2
  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/cdf488f595d80d6e07e03d4674febd5ab45fa938...2892aa5e19bbd11bc0cff5427e3b750a04d9e3c2)

- Bump acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml [#270](https://github.com/acgetchell/la-stack/pull/270)
  [`1615b1b`](https://github.com/acgetchell/la-stack/commit/1615b1bcad80a209ced1116e81ffd545e26d85b3)

  Bumps the github-actions group with 1 update:
  [acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml](https://github.com/acgetchell/research-repo-tools).

  Updates `acgetchell/research-repo-tools/.github/workflows/dependabot-approve.yml` from cbb2ea6dee8866b3f0547bca935aef48fdd71707 to
  b972cbfd717319abaa68d9b1373711ad6f163294

  - [Release notes](https://github.com/acgetchell/research-repo-tools/releases)
  - [Changelog](https://github.com/acgetchell/research-repo-tools/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/acgetchell/research-repo-tools/compare/cbb2ea6dee8866b3f0547bca935aef48fdd71707...b972cbfd717319abaa68d9b1373711ad6f163294)

- Bump the github-actions group with 6 updates [#280](https://github.com/acgetchell/la-stack/pull/280)
  [`d1f85bb`](https://github.com/acgetchell/la-stack/commit/d1f85bb606735d5213a2fa5bd2692e5685a9adc4)

  Bumps the github-actions group with 6 updates:

  | Package | From | To |
  | --- | --- | --- |
  | [github/codeql-action/upload-sarif](https://github.com/github/codeql-action) | `4.38.2` | `4.38.3` |
  | [actions/upload-artifact](https://github.com/actions/upload-artifact) | `7.0.1` | `7.0.2` |
  | [actions/download-artifact](https://github.com/actions/download-artifact) | `8.0.1` | `8.0.2` |
  | [github/codeql-action/init](https://github.com/github/codeql-action) | `4.38.2` | `4.38.3` |
  | [github/codeql-action/analyze](https://github.com/github/codeql-action) | `4.38.2` | `4.38.3` |
  | [astral-sh/setup-uv](https://github.com/astral-sh/setup-uv) | `10.0.1` | `10.2.0` |

  Updates `github/codeql-action/upload-sarif` from 4.38.2 to 4.38.3

  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/2892aa5e19bbd11bc0cff5427e3b750a04d9e3c2...24c54180a607b1449ed407dd24f251e4e9147c8d)

  Updates `actions/upload-artifact` from 7.0.1 to 7.0.2
  - [Release notes](https://github.com/actions/upload-artifact/releases)
  - [Commits](https://github.com/actions/upload-artifact/compare/043fb46d1a93c77aae656e7c1c64a875d1fc6a0a...cf430e030ddbb5b0abf93d22962f4752f3646cd9)

  Updates `actions/download-artifact` from 8.0.1 to 8.0.2
  - [Release notes](https://github.com/actions/download-artifact/releases)
  - [Commits](https://github.com/actions/download-artifact/compare/3e5f45b2cfb9172054b4087a40e8e0b5a5461e7c...9000827ccba6bdab643e8b6fd33ac0654aef8333)

  Updates `github/codeql-action/init` from 4.38.2 to 4.38.3
  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/2892aa5e19bbd11bc0cff5427e3b750a04d9e3c2...24c54180a607b1449ed407dd24f251e4e9147c8d)

  Updates `github/codeql-action/analyze` from 4.38.2 to 4.38.3
  - [Release notes](https://github.com/github/codeql-action/releases)
  - [Changelog](https://github.com/github/codeql-action/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/github/codeql-action/compare/2892aa5e19bbd11bc0cff5427e3b750a04d9e3c2...24c54180a607b1449ed407dd24f251e4e9147c8d)

  Updates `astral-sh/setup-uv` from 10.0.1 to 10.2.0
  - [Release notes](https://github.com/astral-sh/setup-uv/releases)
  - [Commits](https://github.com/astral-sh/setup-uv/compare/20cfd1bf945f4377ade1205e4dbc17946fc9a30d...c18668ad3cf93ea998bef934396af7bb5c839dc7)

### Documentation

- Expose all configured workflow badges [`6933c15`](https://github.com/acgetchell/la-stack/commit/6933c15bb2abb1a53b994b6624128ff0b559e1cb)

  - Show CodeQL, zizmor, repository-rule analysis, coverage execution,
    benchmark, release-benchmark, and Dependabot approval status in the README.
  - Keep package metadata and workflow status in separate badge groups.

- Align release roadmap and benchmark descriptions [`fb25684`](https://github.com/acgetchell/la-stack/commit/fb25684ff06612977f1bb2ad86241bb5bfe4ee01)

  - Plan the stable-Rust v0.5.0 release sequence and conditional algebraic
    floating-point adoption, with compatible follow-up work in v0.5.1.
  - Defer expanded const generics until the required Generic Const Arguments
    capabilities are stable.
  - Clarify that research-repo-tools is a contributor development dependency.
  - Describe dense benchmark controls as row-permuted while preserving
    measured inputs and retained performance evidence.

- Record algebraic floating-point rejection [#281](https://github.com/acgetchell/la-stack/pull/281)
  [`a275ddf`](https://github.com/acgetchell/la-stack/commit/a275ddffcd1669eaadc64756ed2bfae60ad879ec)
  Closes [#250](https://github.com/acgetchell/la-stack/issues/250).

  - Retain strict arithmetic after the norm reduction prototype hid required overflow errors despite local timing gains.
  - Preserve the numerical counterexample, measurements, provenance, and reproducible experimental evidence.
  - Map floating-point, certified, interval, and exact arithmetic contracts to validation evidence and record closure of the remaining prototype work.
  - Update documentation navigation, release planning, and the reviewed README link inventory.

### Fixed

- Preserve consumer command and release contracts [`cb8c471`](https://github.com/acgetchell/la-stack/commit/cb8c471511bf4f7f5f50cdfe3d7a0296e3357f14)

  - Forward preview options to the shared CLI and keep generated archives under
    the dedicated changelog formatter and final link check.
  - Accept valid included dependency groups while advancing only direct dev
    pins, leaving the shared tooling dependency under its own upgrade policy.
  - Keep declared release dates valid after a later merge and include canonical
    changelog archives in the release staging guidance.

- Preserve zizmor failures and discard invalid SARIF [`477acf1`](https://github.com/acgetchell/la-stack/commit/477acf1882cbf49782c81f7a4ca732c171d5f9df)

  - Preserve the scanner exit status while checking its report before upload.
  - Remove empty or malformed SARIF output so failed scans cannot publish
    an unusable report; retain valid reports containing findings.

- [**breaking**] Adopt shared approvals and generated command help
  [`fec147b`](https://github.com/acgetchell/la-stack/commit/fec147b5d9a385a609ff51720d790378e95fc786)
  Closes [#260](https://github.com/acgetchell/la-stack/issues/260).

  - Replace owner-issued CodeRabbit requests with the pinned MCMC
    Dependabot approval workflow and document the repository settings.
  - Fail workflow security checks on findings before exporting SARIF.
  - Generate sorted Just help and keep usage, contributor guidance, and
    active documentation navigation with their respective owners.
  - Replace duplicate process and zizmor implementations with the
    published research-repo-tools APIs.

- Honor inline Semgrep suppressions in uploaded SARIF [`c314554`](https://github.com/acgetchell/la-stack/commit/c314554327bf1521473f2535af4f001f0c27fb24)

  - Remove in-source-suppressed results before GitHub code scanning
    ingests the report so reviewed inline exceptions stay effective.
  - Preserve unsuppressed findings, their metadata, and the scanner's
    original exit status for the blocking security gate.

- Preserve fixture line endings on Windows [`f748db0`](https://github.com/acgetchell/la-stack/commit/f748db0dbc1683184d5e16ee5bd3c00ad07f87e3)

  - Declare LF and CRLF benchmark snapshot inputs explicitly instead of
    inheriting the host's text-write behavior.
  - Check exact worktree bytes and staged contents against the selected
    line ending while preserving tracked-file and index guarantees.

- Require a working Semgrep wheel on Windows [`0e74cc3`](https://github.com/acgetchell/la-stack/commit/0e74cc3d267a3fc48a3c3893911deccc3afddd7c)

  - Restore Semgrep 1.178.0, whose Windows wheel includes semgrep-core.exe.
  - Disable Semgrep source builds so missing platform wheels fail during
    installation instead of leaving an unusable scanner in the environment.

- Restore Python checks with ty 0.0.85 [`0b97b4b`](https://github.com/acgetchell/la-stack/commit/0b97b4be8df4f87ab230be4f836b897e5499e9e8)

  Use Generator annotations for context managers and explicitly distinguish
  absent optional values in performance tooling. Preserve empty baseline
  names and retained-output mappings without suppressing diagnostics.

- Preserve subnormal vector angles on Windows [`7ee4bde`](https://github.com/acgetchell/la-stack/commit/7ee4bdee0855aa7381ba6ace17f847feb37fa3ce)

  - Use the direct exterior/dot ratio for sufficiently small positive angles,
    with a documented arctangent approximation bound, avoiding platform atan2
    underflow observed by the Windows CI regression tests.
  - Test the small-angle transition and normal/subnormal boundary across
    dimensions 2 through 6, 8, and 64 without relaxing existing tiny-angle tests.
  - Verify that exact-conversion error formatting propagates writer failures.
  - Retain the defensive non-finite-result guard without artificial coverage
    tests, exclusions, or coverage-threshold changes.
  - Refresh all 80 benchmark records and retain the original measurements by
    commit for a documented before/after comparison.
  - Validate with just check, just coverage-ci (876 tests), and isolated just ci
    (963 Rust tests, 502 Python tests, doctests, lints, benchmarks, and examples).

- Preserve explicit same-version local comparisons [`25cd362`](https://github.com/acgetchell/la-stack/commit/25cd362ea19e47e711d3e96c4997f64dc894bc8c)

  Keep the consumer-only local comparison exception while release promotion still requires distinct labels and sources remain independently identified. Cover
  explicit selection and current-phase gate failure before either timing phase.

- Retain report test collection and release guidance [`deaecbc`](https://github.com/acgetchell/la-stack/commit/deaecbc81ba0acb575f73b4b93a0bdcdb3aba44b)

  Restore the peer-context test prefix and describe complete-run README inputs, staged retention files, and the supported changelog dependency-body policy.

- Harden shared performance publication and Windows fixtures [`0ef7b78`](https://github.com/acgetchell/la-stack/commit/0ef7b782b9f8fa4f65efc8a4e51797beab93b301)

  - Exclude unsupported norm cases from historical baseline inventories.
  - Preserve prior reports on archive conflicts and reject ambiguous identities.
  - Protect complete-run inputs during README publication and honor configured
    archive locations and equivalent input paths.
  - Keep immutable generated reports outside Markdown formatting and render
    curated provenance with valid list structure.
  - Compare command fixture directories by filesystem identity across Windows
    and POSIX shells, and align the managed rumdl pin to 0.2.79.

- Preserve benchmark publication identity and diagnostics [`86a2cf8`](https://github.com/acgetchell/la-stack/commit/86a2cf82fec9f29a398cb6431f7f0d4aec23882e)

  - Keep README asset provenance tied to validated retained runs across
    scratch cleanup while preserving input freshness checks.
  - Reject non-canonical storage paths for release-report benchmarks.
  - Handle Git execution failures through the plotting CLI diagnostic.
  - Derive the minimum supported release diagnostic from the parsed policy.

### Maintenance

- [**breaking**] Require Rust 1.99.0 [`78c289a`](https://github.com/acgetchell/la-stack/commit/78c289a913360422a6665219f6d5a3fcbebde0a2)
  Closes [#251](https://github.com/acgetchell/la-stack/issues/251).

  - Align the library, comparison workspace, contributor toolchain, and Clippy
    baseline with Rust 1.99.0 and LLVM 23.
  - Resolve new lint diagnostics without changing strict floating-point,
    exact-arithmetic, interval, or certified-error contracts.
  - Record paired compiler measurements, code-generation findings, and retained
    evidence as the strict-f64 baseline for future optimization work.
  - Update uv, Semgrep, dprint, and locked Rust/Python dependencies.

- Publish reviewed GitHub releases to crates.io [#282](https://github.com/acgetchell/la-stack/pull/282)
  [`51868ea`](https://github.com/acgetchell/la-stack/commit/51868ea4725c1a4790bba4c59341d2113b18b2bb)

#### ci: publish reviewed GitHub releases to crates.io

- Gate root-crate publication on immutable release identity, exact-commit
  native checks, release notes, benchmark evidence, and deployment approval.
- Use short-lived OIDC credentials, serialize uploads, and verify registry
  visibility without blindly retrying a potentially successful upload.
- Leave benchmark-equipped release drafts for maintainer review and document
  the publishing setup, release sequence, and recovery procedure.
- Keep publishing action updates under manual review so their pins stay
  aligned with the selected-actions policy.

---

- Allow cold setup for release benchmarks [#284](https://github.com/acgetchell/la-stack/pull/284)
  [`5d8f5b4`](https://github.com/acgetchell/la-stack/commit/5d8f5b4ea1c0bd708cd748b86f426960b7597ab7)

  - Budget uncached tools and both suite inventories before release measurements.
  - Preserve full comparative and exact sampling within the hosted job limit.
  - Document draft-tag recovery after a workflow correction.

### Performance

- Reduce interval and certified reduction overhead [`dd909a7`](https://github.com/acgetchell/la-stack/commit/dd909a7ee9e8c7471211c88a2139c98895486305)

  - Reuse singleton interval arithmetic, select only needed sum endpoints,
    and size determinant workspaces to the compile-time dimension.
  - Use exact FMA residuals above the proved underflow threshold while
    preserving integer product comparison for smaller products.
  - Compact scalar certificates and reduce magnitude-accumulation overhead
    while preserving ordered estimates, finite endpoints, and signed zero.
  - Certify single normal unit products with zero error, including MAX.
  - Retain reproducible upstream and downstream performance evidence,
    adoption patches, rejected candidates, and measured tradeoffs.

- Accelerate triangular rational solves [`5921577`](https://github.com/acgetchell/la-stack/commit/5921577b94410c24a7565d530755c284cb2f6f89)
  Closes [#246](https://github.com/acgetchell/la-stack/issues/246).

  - Recognize upper and lower triangular systems through row permutations
    and solve by exact substitution with one reduction per component.
  - Preserve the general Bareiss path, canonical rational inputs, and typed
    singularity diagnostics without changing the public API.
  - Add permanent structured benchmarks and retain Rust 1.99 measurements:
    11.15x faster prepared solves and 4.26x faster full adapters at D=8
    on the reproduced triangular family.
  - Refresh the staged cc, syn, uv, Ruff, and Ty dependency/tooling pins.
  - Validation: just ci passes, including 1,002 Rust tests, 371 Python
    tests, doctests, examples, and benchmark compilation.

## Archives

Older releases are archived by minor series:

- [0.4.x](docs/archives/changelog/0.4.md)
- [0.3.x](docs/archives/changelog/0.3.md)
- [0.2.x](docs/archives/changelog/0.2.md)
- [0.1.x](docs/archives/changelog/0.1.md)

[Unreleased]: https://github.com/acgetchell/la-stack/compare/v0.5.4...HEAD
[0.5.4]: https://github.com/acgetchell/la-stack/compare/v0.5.3...v0.5.4
[0.5.3]: https://github.com/acgetchell/la-stack/compare/v0.5.2...v0.5.3
[0.5.2]: https://github.com/acgetchell/la-stack/compare/v0.5.1...v0.5.2
[0.5.1]: https://github.com/acgetchell/la-stack/compare/v0.5.0...v0.5.1
[0.5.0]: https://github.com/acgetchell/la-stack/compare/v0.4.6...v0.5.0
