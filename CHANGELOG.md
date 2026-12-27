# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.6.1] - 2026-12-27

### ⚠️ Breaking Changes

- The direct determinant APIs no longer return Ok(None) for D=5. They return a finite result or a typed overflow error. The size cutoff moves to D=6.
  Matrix::det() can differ from the previous LU evaluation in the low bits at D=5.

### Merged Pull Requests

- Add correctly rounded compile-time linear solves through D=5 [#388](https://github.com/acgetchell/la-stack/pull/388)
- Support 5×5 direct determinants and expose slice norm factors [#384](https://github.com/acgetchell/la-stack/pull/384)
- Bump actions-rust-lang/setup-rust-toolchain [#381](https://github.com/acgetchell/la-stack/pull/381)
- Adopt RRT 0.3.8 and optimize exact arithmetic on Rust 1.101 [#380](https://github.com/acgetchell/la-stack/pull/380)

### Added

- [**breaking**] Support 5×5 direct determinants and expose slice norm factors [#384](https://github.com/acgetchell/la-stack/pull/384)
  [`7896e56`](https://github.com/acgetchell/la-stack/commit/7896e56eab5f56dc6ce7f534f4ab2e92a7b8b2d7)
  Closes [#375](https://github.com/acgetchell/la-stack/issues/375), [#377](https://github.com/acgetchell/la-stack/issues/377),
  [#379](https://github.com/acgetchell/la-stack/issues/379), [#383](https://github.com/acgetchell/la-stack/issues/383).

#### feat!: support 5×5 direct determinants and expose slice norm factors

- Extend const determinant evaluation and certified sign filtering through D=5. Replay uncertain direct results exactly and keep pivoted LU as the runtime
  fallback.
- Speed up dense 3×3 determinants and share determinant products with LU and LDLT.
- Expose scale and scaled norm for borrowed coordinates without forming the full length.
- Document v0.6.x migration and release recovery, and track direct 5×5 benchmarks.

---

- Add correctly rounded compile-time linear solves through D=5 [#388](https://github.com/acgetchell/la-stack/pull/388)
  [`c2e8f6d`](https://github.com/acgetchell/la-stack/commit/c2e8f6d5879824a9c0458b3fb1ec4b777722375d)
  Closes [#382](https://github.com/acgetchell/la-stack/issues/382).

  - Add Matrix::solve_direct with exact determinant ratios and one rounding per component, including typed singularity and overflow errors.
  - Add Matrix::solve for runtime systems and retain pivoted LU at every measured dimension.
  - Document the 5×5 const example, timing study and release benchmark selection. Preserve the v0.6.0 peer diagnostic.
  - Verify numerical boundaries, zero allocations, release compatibility and benchmark history.

  Validation passed with just review, just security, just ci and just check.

### Dependencies

- Bump actions-rust-lang/setup-rust-toolchain [#381](https://github.com/acgetchell/la-stack/pull/381)
  [`4218fd5`](https://github.com/acgetchell/la-stack/commit/4218fd51a7ba708431a001ea09db6e509f97a0d9)

  Bumps the github-actions group with 1 update: [actions-rust-lang/setup-rust-toolchain](https://github.com/actions-rust-lang/setup-rust-toolchain).

  Updates `actions-rust-lang/setup-rust-toolchain` from 2.0.1 to 2.0.2

  - [Release notes](https://github.com/actions-rust-lang/setup-rust-toolchain/releases)
  - [Changelog](https://github.com/actions-rust-lang/setup-rust-toolchain/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/actions-rust-lang/setup-rust-toolchain/compare/a188e68d0fd2bd36ad51dccb2b07ba6e75105f30...3f76200202540b8520e0c156f4476e06c333d410)

### Performance

- Adopt RRT 0.3.8 and optimize exact arithmetic on Rust 1.101 [#380](https://github.com/acgetchell/la-stack/pull/380)
  [`85a890d`](https://github.com/acgetchell/la-stack/commit/85a890d264d83e7a9bd9fe675bde28cbd52b7d3e)

#### perf: adopt RRT 0.3.8 and optimize exact arithmetic on Rust 1.101

- Align Rust and development tooling with research-repo-tools 0.3.8.

- Keep current-release measurements separate from paired diagnostics.

- Share exact reduction and verified integer solves across input domains.

- Organize exact and rational modules by responsibility.

- Preserve library coverage under path trimming and extend boundary tests.

  Validation passed with just review, just security, just ci, just check,
  just test-slow and just coverage-ci.

#### docs: clarify exact solver dispatch and the Bareiss fallback

- Distinguish triangular substitution and two-equation solves from the general integer solver.

- Describe verified modular reconstruction for wide coefficients and Bareiss elimination for the fallback.

- Align the binary64 decomposition reference with the shared solver.

  Validation passed with just review, just security, just ci and just check.

## [0.6.0] - 2026-12-13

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

- Rebuild changelogs and refresh documentation before v0.6.0 [#374](https://github.com/acgetchell/la-stack/pull/374)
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

---

- Rebuild changelogs and refresh documentation before v0.6.0 [#374](https://github.com/acgetchell/la-stack/pull/374)
  [`76e4e43`](https://github.com/acgetchell/la-stack/commit/76e4e43977dd00bc4c2fd6b6efcf867ee7015da0)

#### chore: rebuild changelogs with the current RRT renderer

  Restore commit details and issue links from Git history so normal changelog generation can validate the retained 0.4 series. Preserve the declared release
  dates.

#### docs: clarify numerical errors and changelog recovery

- Distinguish the published API from the upcoming 0.6 feature set.

- Explain exact singularity, rounding failures and vector error locations.

- Document archived note recovery and refresh the numerical logging example.

- Refresh the formatter pin and the Rust and Python dependency locks.

  Validation passed with just ci, just security, just test-slow and
  just ci-dependencies. The local CodeRabbit review found no issues.

#### docs: bring existing release branches up to date after maintenance

- Preserve prepared changes before switching branches.

- Verify main is an ancestor of the release branch before resuming.

- Regenerate release notes against the rebuilt history.

  Validation passed with just markdown-ci, just doc-check, just ci,
  just security and a fresh local CodeRabbit review.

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

## Archives

Older releases are archived by minor series:

- [0.5.x](docs/archives/changelog/0.5.md)
- [0.4.x](docs/archives/changelog/0.4.md)
- [0.3.x](docs/archives/changelog/0.3.md)
- [0.2.x](docs/archives/changelog/0.2.md)
- [0.1.x](docs/archives/changelog/0.1.md)

[0.6.1]: https://github.com/acgetchell/la-stack/compare/v0.6.0...v0.6.1
[0.6.0]: https://github.com/acgetchell/la-stack/compare/v0.5.4...v0.6.0
