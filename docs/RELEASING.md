# Releasing la-stack

Run `just update` in a maintenance PR and merge it **before release preparation**. Use the reviewed dependencies, lockfiles and pinned `uv` through
crates.io verification. [Recover after an unintended update](RECOVERING_RELEASES.md#recover-after-an-unintended-update).

## Contents

| [Step 1. Prepare the release PR](#step-1-prepare-the-release-pr) | [Step 2. Publish after merge](#step-2-publish-after-the-pr-is-merged) |
| --- | --- |
| [1.1 Prepare the environment](#11-prepare-the-environment) | [2.1 Check out the release commit](#21-check-out-the-release-commit) |
| [1.2 Create the release branch](#12-create-the-release-branch) | [2.2 Wait for CI on the merge commit](#22-wait-for-ci-on-the-merge-commit) |
| [1.3 Update the release metadata](#13-update-the-release-metadata) | [2.3 Accept the signed evidence](#23-accept-the-signed-evidence) |
| [1.4 Generate the release notes](#14-generate-the-release-notes) | [2.4 Back up the accepted evidence](#24-back-up-the-accepted-evidence) |
| [1.5 Build dependency receipts](#15-build-the-dependency-receipts) | [2.5 Create the annotated tag](#25-create-the-annotated-tag) |
| [1.6 Verify the published dependencies](#16-verify-the-published-dependencies) | [2.6 Push the annotated tag](#26-push-the-annotated-tag) |
| [1.7 Check the release version and date](#17-check-the-release-version-and-date) | [2.7 Wait for draft preparation](#27-wait-for-draft-preparation) |
| [1.8 Run the ordinary tests](#18-run-the-ordinary-tests) | [2.8 Stage the crate and benchmark archive](#28-stage-the-crate-and-benchmark-archive) |
| [1.9 Run the extended property tests](#19-run-the-extended-property-tests) | [2.9 Verify the staged benchmarks](#29-verify-the-staged-benchmarks) |
| [1.10 Acquire release benchmarks](#110-acquire-release-benchmarks) | [2.10 Inspect the draft](#210-inspect-the-draft) |
| [1.11 Update the README](#111-update-the-readme-from-the-benchmark-report) | [2.11 Record the draft review](#211-record-the-draft-review) |
| [1.12 Stage and commit the candidate](#112-stage-and-commit-the-candidate) | [2.12 Publish the GitHub Release](#212-publish-the-github-release) |
| [1.13 Verify benchmark evidence](#113-verify-the-benchmark-evidence) | [2.13 Verify the published event](#213-verify-the-published-github-release) |
| [1.14 Dry-run Cargo publication](#114-dry-run-cargo-publication) | [2.14 Confirm Trusted Publishing](#214-confirm-trusted-publishing) |
| [1.15 Run the security checks](#115-run-the-security-checks) | [2.15 Dispatch the crates.io workflow](#215-dispatch-the-cratesio-workflow) |
| [1.16 Run local CI](#116-run-local-ci) | [2.16 Approve the crates.io deployment](#216-approve-the-cratesio-deployment) |
| [1.17 Review the outgoing changes](#117-review-the-outgoing-changes) | [2.17 Wait for the crate upload](#217-wait-for-the-crate-upload) |
| [1.18 Push the release branch](#118-push-the-release-branch) | [2.18 Verify the registry checksum](#218-verify-the-registry-checksum) |
| [1.19 Open the release PR](#119-open-the-release-pr) | [2.19 Test the published crate](#219-test-the-published-crate) |
| [1.20 Merge the release PR](#120-merge-the-release-pr) | [2.20 Verify Zenodo and close the tracker](#220-verify-zenodo-and-close-the-tracker) |

[Reusable CI evidence](#reusable-ci-evidence)

## Step 1: Prepare the release PR

### 1.1 Prepare the environment

Start on a clean, current `main` with the [development tools](../CONTRIBUTING.md#getting-started). In Bash or zsh, set the release tag and check access.

```bash
TAG=vX.Y.Z
just setup && just tools-check && gh auth status
just shared-python-workflows-check
```

Confirm that the project and isolated release jobs use the same published RRT version. Identify the scientific acceptance criteria in the milestone’s
[release tracker][release-issues] and check the claims against the [mathematical basis](mathematical_basis.md) and [roadmap](roadmap.md).
[Recover the release environment](RECOVERING_RELEASES.md#recover-the-release-environment).

### 1.2 Create the release branch

```bash
git switch -c "release/$TAG"
```

[Check an existing release branch](RECOVERING_RELEASES.md#recover-metadata-and-notes).

### 1.3 Update the release metadata

```bash
just update-version "$TAG"
```

Review the Cargo version and lockfile, installation examples and citation date.
[Recover metadata changes](RECOVERING_RELEASES.md#recover-metadata-and-notes).

### 1.4 Generate the release notes

```bash
just changelog-release "$TAG"
```

Review the generated notes and any rotated changelog archives. The changelog uses the release date in `CITATION.cff`.
[Recover the changelog](RECOVERING_RELEASES.md#recover-metadata-and-notes).

### 1.5 Build the dependency receipts

```bash
just release-dependency-builds
```

[Recover a missing build receipt](RECOVERING_RELEASES.md#recover-the-release-checks).

### 1.6 Verify the published dependencies

```bash
just release-dependencies
```

[Recover dependency verification](RECOVERING_RELEASES.md#recover-the-release-checks).

### 1.7 Check the release version and date

```bash
just release-version-check
```

Confirm that the package metadata and dated changelog agree.
[Recover the release checks](RECOVERING_RELEASES.md#recover-the-release-checks).

### 1.8 Run the ordinary tests

If `just ci` already passed on this exact clean commit, continue to the extended property tests. Otherwise, run the ordinary suite.

```bash
just test-all
```

[Recover the ordinary tests](RECOVERING_RELEASES.md#recover-the-ordinary-tests).

### 1.9 Run the extended property tests

After the ordinary suite passes, run the extended exact-arithmetic and factorization tests on the prepared tree.

```bash
just test-slow
```

[Recover the slow scientific test](RECOVERING_RELEASES.md#recover-the-slow-scientific-test).

### 1.10 Acquire release benchmarks

```bash
just performance-release
```

Review the workloads, host, compiler and uncertainty in the promoted report. Each release verifies the published series history and reports
absolute timings for the current candidate. Use paired diagnostics separately for cross-release comparisons.
Record the absolute acquisition path and back up the directory with its acquisition and publication digests. The default is
`../release-handoffs/acgetchell/la-stack/$TAG/acquisition/`. For a custom location, restore `RRT_RELEASE_ACQUISITION` to the recorded path in each new shell.
[Release acquisition policy](BENCHMARKING.md#release-acquisition-policy).
[Resume an interrupted acquisition or promotion](RECOVERING_RELEASES.md#resume-benchmarks-or-report-promotion).

### 1.11 Update the README from the benchmark report

Preview the changes with `just performance-readme --preview`. When they match the promoted report and raw records, apply them.

```bash
just performance-readme
```

[Resume the README update](RECOVERING_RELEASES.md#resume-the-readme-update).

### 1.12 Stage and commit the candidate

From the repository root, list every changed and untracked file. Check the release metadata, changelog and any rotated archives, README, benchmark report
and new run records against the outputs you reviewed.

```bash
git --no-pager status --short --untracked-files=all
```

If other work is present, pause before staging. Preserve it and
[reconcile the candidate with the acquisition](RECOVERING_RELEASES.md#correct-the-candidate-after-acquisition).
When every listed change belongs to this release and matches the reviewed inputs and outputs, stage the complete candidate.

```bash
git add -A -- .
```

Check exactly what will be committed, including new files and deletions.

```bash
git --no-pager diff --cached --check && git --no-pager diff --cached
```

Once the staged diff matches the candidate, commit it with the subject used by the changelog generator to skip release-preparation commits.

```bash
git commit -m "chore(release): prepare $TAG"
```

[Recover the candidate commit](RECOVERING_RELEASES.md#recover-the-candidate-commit).

### 1.13 Verify the benchmark evidence

From the clean release commit, check the original benchmark acquisition against the candidate.

```bash
just release-preflight
```

[Recover the preflight check](RECOVERING_RELEASES.md#recover-the-release-commit-checks).

### 1.14 Dry-run Cargo publication

Check the package with default features, `exact` and all features. RRT compares the default and all-feature archives.

```bash
just publish-check
```

[Recover the Cargo package check](RECOVERING_RELEASES.md#recover-the-release-commit-checks).

### 1.15 Run the security checks

Run this check, local CI and local review on the same final changes, including the benchmark report and README.

```bash
just security
```

[Recover the security check](RECOVERING_RELEASES.md#recover-the-push-gates).

### 1.16 Run local CI

```bash
just ci
```

[Recover local CI](RECOVERING_RELEASES.md#recover-the-push-gates).

### 1.17 Review the outgoing changes

```bash
just review origin/main
```

[Recover local review](RECOVERING_RELEASES.md#recover-the-push-gates).

### 1.18 Push the release branch

Once all three push gates pass, push the reviewed commit.

```bash
git push -u origin "release/$TAG"
```

[Reconcile a branch push](RECOVERING_RELEASES.md#recover-the-release-pr).

### 1.19 Open the release PR

```bash
gh pr create --base main --head "release/$TAG" --title "chore(release): release $TAG"
```

Link the release tracker and local validation results in the PR. For each scientific acceptance criterion, cite the passing test or generated report
for the candidate, including the preflight that ties any retained measurements to that commit.
[Find an existing release PR](RECOVERING_RELEASES.md#recover-the-release-pr).

### 1.20 Merge the release PR

Wait for the required hosted checks and CodeRabbit review to pass on the final commit. Merge the PR and keep its number and merge commit SHA.

[Recover the release PR](RECOVERING_RELEASES.md#recover-the-release-pr).

## Step 2: Publish after the PR is merged

### 2.1 Check out the release commit

From a clean checkout, update `main` and match the printed SHA to the release PR’s merge commit.

```bash
git switch main && git pull --ff-only origin main && git --no-pager rev-parse HEAD
```

[Check out the merge commit if main has advanced](RECOVERING_RELEASES.md#check-out-the-release-commit).
Set `RELEASE_COMMIT` to the reviewed full SHA for the tag check in step 2.5.

### 2.2 Wait for CI on the merge commit

In **Actions → CI**, open the **push to main** for that SHA. Wait for a complete successful attempt, including Linux, macOS and Windows validation,
Cargo packaging and signing. Check the OSV, CodeQL, Clippy SARIF, repository-rule SARIF and workflow security results on the same commit.
Run `just security-secrets` from the clean merge commit and retain its Gitleaks reports with the SHA.

[Recover the original CI run](RECOVERING_RELEASES.md#recover-signed-ci-evidence).

### 2.3 Accept the signed evidence

```bash
just release-evidence
```

Check the commit, CI run and attempt, crate checksum in the signed validation manifest, and benchmark acquisition.
[Recover signed CI evidence](RECOVERING_RELEASES.md#recover-signed-ci-evidence).

### 2.4 Back up the accepted evidence

Back up the entire commit directory printed by `just release-status` outside the handoff, preserving its layout. Keep the candidate’s `policy.json` and
`acceptance.json` alongside the native `evidence/` directory, including its ZIP, `selection.json` and separate `acceptance.json`. Verify the ZIP
against `artifact.digest` in `evidence/selection.json` before tagging. Set `HANDOFF` to the original commit directory containing the candidate’s
top-level `acceptance.json`.

[Preserve the original signed evidence](RECOVERING_RELEASES.md#preserve-the-original-signed-evidence).

### 2.5 Create the annotated tag

```bash
just tag "$TAG" --commit "$RELEASE_COMMIT" --acceptance "$HANDOFF/acceptance.json"
```

Inspect the local tag’s annotation and commit.
[Reconcile an existing tag](RECOVERING_RELEASES.md#reconcile-the-tag-push).

### 2.6 Push the annotated tag

```bash
git push origin "refs/tags/$TAG"
```

The tag push starts **Prepare GitHub release**.
[Reconcile the tag push](RECOVERING_RELEASES.md#reconcile-the-tag-push).

### 2.7 Wait for draft preparation

Wait for **Prepare GitHub release** to succeed on the original tag push. Keep its draft receipt and identity for staging.

[Recover draft preparation](RECOVERING_RELEASES.md#recover-draft-preparation).

### 2.8 Stage the crate and benchmark archive

```bash
just release-stage
```

Keep the printed draft URL and the handoff for this commit.
[Recover staging](RECOVERING_RELEASES.md#recover-staging-and-inspect-the-draft).

### 2.9 Verify the staged benchmarks

```bash
just release-benchmarks "$TAG"
```

Wait for **Release Benchmarks** to verify the staged transfer and confirm the live draft inventory.
[Recover the benchmark dispatch](RECOVERING_RELEASES.md#recover-the-benchmark-dispatch).

### 2.10 Inspect the draft

```bash
just release-inspect "$TAG"
```

Open the printed draft URL. Check its release ID, tag and commit. Read the title and notes against the changelog. Compare asset IDs, sizes and SHA-256
digests with the crate checksum in the signed manifest and the retained benchmark archive, policy and acceptance records.
[Inspect the draft asset digests](RECOVERING_RELEASES.md#inspect-the-draft-asset-digests).

### 2.11 Record the draft review

Once all draft-writing jobs finish, keep exclusive control of the draft and its assets through publication confirmation. Record approval from that session.

```bash
just release-review "$TAG"
```

Check the reviewed inventory against the draft you inspected. The receipt also identifies the original benchmark verification run, attempt and job.
[Recover draft review](RECOVERING_RELEASES.md#recover-github-publication).

### 2.12 Publish the GitHub Release

When you accept the reviewed inventory, publish from the same session.

```bash
just release-publish "$TAG"
```

Publication makes the reviewed draft public and immutable.
[Reconcile GitHub publication](RECOVERING_RELEASES.md#recover-github-publication).

### 2.13 Verify the published GitHub release

Wait for **Verify published GitHub release** to succeed on the original published event and retain its receipt before dispatching to crates.io.

[Recover the original published-event receipt](RECOVERING_RELEASES.md#recover-the-published-event-receipt).

### 2.14 Confirm Trusted Publishing

In the crate’s settings, confirm the Trusted Publishing registration names `acgetchell/la-stack`, workflow `publish-crates.yml` and environment `crates-io`.

[Configure or verify Trusted Publishing](RECOVERING_RELEASES.md#configure-or-verify-trusted-publishing).

### 2.15 Dispatch the crates.io workflow

```bash
just release-upload "$TAG"
```

Open the indicated **Publish to crates.io** run for the reviewed tag and commit.
[Recover the registry dispatch](RECOVERING_RELEASES.md#recover-cratesio-publication).

### 2.16 Approve the crates.io deployment

Wait for `verify` to pass in that run. Choose **Review deployments**, select **crates-io**, then choose **Approve and deploy**.

[Reopen a pending deployment](RECOVERING_RELEASES.md#recover-cratesio-publication).

### 2.17 Wait for the crate upload

Wait for the approved run’s `publish` job to succeed. The job verifies the crate again before requesting the upload token.

[Reconcile an interrupted upload](RECOVERING_RELEASES.md#recover-cratesio-publication).

### 2.18 Verify the registry checksum

```bash
just release-verify "$TAG"
```

Confirm the crates.io checksum matches the immutable GitHub crate asset.
[Recover registry verification](RECOVERING_RELEASES.md#recover-cratesio-publication).

### 2.19 Test the published crate

From the release checkout, use its pinned Cargo to check that a fresh project resolves and compiles the exact published version with default features
and then with `exact`.

```bash
dependency="la-stack@=${TAG#v}"
consumer=$(mktemp -d) &&
  just tools-run --tool cargo -- cargo new --quiet --vcs none --name la_stack_release_smoke "$consumer/consumer" &&
  just tools-run --tool cargo -- cargo add --manifest-path "$consumer/consumer/Cargo.toml" "$dependency" &&
  just tools-run --tool cargo -- cargo check --locked --manifest-path "$consumer/consumer/Cargo.toml" &&
  just tools-run --tool cargo -- cargo add --manifest-path "$consumer/consumer/Cargo.toml" "$dependency" --features exact &&
  just tools-run --tool cargo -- cargo check --locked --manifest-path "$consumer/consumer/Cargo.toml"
```

[Recover the consumer check](RECOVERING_RELEASES.md#recover-downstream-verification).

### 2.20 Verify Zenodo and close the tracker

Follow the concept DOI in `CITATION.cff` and verify the version-specific Zenodo record. Record the checksum, publishing run and attempt, and consumer results
in the tracker. Close it once its publication and verification criteria pass.

[Recover downstream verification](RECOVERING_RELEASES.md#recover-downstream-verification).

## Reusable CI evidence

After all three native platforms pass, the main-push CI attempt signs `validation.json`, which records the release commit and the crate’s SHA-256.
Tagging, draft review and crates.io publication use that manifest, the matching crate and the original benchmark acquisition.
The registry workflow reproduces the crate before and after deployment approval.
[Release and validation integration](dev/release-flow-integration.md#release-handoffs).

[release-issues]: https://github.com/acgetchell/la-stack/issues?q=is%3Aissue+label%3Arelease
