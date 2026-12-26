# Releasing la-stack

Run `just update` in a separate maintenance PR and merge it **before release preparation**.
Keep the reviewed dependencies, lockfiles and pinned `uv` through crates.io verification.
If a step fails or its outcome is uncertain, [recover the original release](RECOVERING_RELEASES.md) before retrying.

## Contents

| [Step 1. Prepare the release PR](#step-1-prepare-the-release-pr) | [Step 2. Publish after merge](#step-2-publish-after-the-pr-is-merged) |
| --- | --- |
| [1.1 Start the release branch](#11-start-the-release-branch) | [2.1 Check CI and run Gitleaks](#21-check-ci-and-gitleaks-before-accepting-signed-evidence) |
| [1.2 Verify metadata and dependencies](#12-verify-metadata-and-dependencies) | [2.2 Tag the reviewed commit](#22-tag-the-reviewed-commit) |
| [1.3 Acquire and back up benchmarks](#13-acquire-and-back-up-benchmarks) | [2.3 Verify the original draft](#23-verify-the-original-draft) |
| [1.4 Review and commit the candidate](#14-review-and-commit-the-candidate) | [2.4 Stage and verify the assets](#24-stage-and-verify-the-assets) |
| [1.5 Run the push gates](#15-run-the-push-gates) | [2.5 Review and publish on GitHub](#25-review-and-publish-on-github) |
| [1.6 Open and merge the release PR](#16-open-and-merge-the-release-pr) | [2.6 Request registry publication](#26-request-registry-publication) |
| | [2.7 Approve and watch the upload](#27-approve-and-watch-the-upload) |
| | [2.8 Check the published package](#28-check-the-published-package) |
| | [2.9 Complete the release](#29-complete-the-release) |

## Step 1: Prepare the release PR

### 1.1 Start the release branch

<a id="11-prepare-the-environment"></a>
Start on a clean, current `main` with the [development tools](../CONTRIBUTING.md#getting-started).
In Bash or zsh, set the intended tag and check access.

```bash
TAG=vX.Y.Z
just setup && just tools-check && gh auth status
just shared-python-workflows-check
```

<a id="12-create-the-release-branch"></a>
Confirm the project and isolated release jobs use the same published research-repo-tools (RRT) version.
Check the [release tracker][release-issues] against the [mathematical basis](mathematical_basis.md) and [roadmap](roadmap.md).
Then create the branch with `git switch -c "release/$TAG"`.

[Recover step 1.1](RECOVERING_RELEASES.md#11-start-the-release-branch)

### 1.2 Verify metadata and dependencies

Run these commands in order. Resolve any failure before continuing.

| Command | What to check |
| --- | --- |
| <a id="13-update-the-release-metadata"></a>`just update-version "$TAG"` | Review the Cargo version, lockfile, installation examples and citation date. |
| <a id="14-generate-the-release-notes"></a>`just changelog-release "$TAG"` | Check the notes and rotated archives against the release and citation date. |
| <a id="15-build-the-dependency-receipts"></a>`just release-dependency-builds` | Fetch locked Cargo dependencies and build receipts for the reviewed sources. |
| <a id="16-verify-the-published-dependencies"></a>`just release-dependencies` | Verify the published dependencies against those receipts. |
| <a id="17-check-the-release-version-and-date"></a>`just release-version-check` | Confirm the metadata and dated changelog agree. |
| <a id="18-run-the-ordinary-tests"></a>`just test-all` | Run the ordinary suite unless `just ci` already passed on this exact clean commit. |
| <a id="19-run-the-extended-property-tests"></a>`just test-slow` | After ordinary tests pass, run the extended exact-arithmetic and factorization properties. |

[Recover step 1.2](RECOVERING_RELEASES.md#12-verify-metadata-and-dependencies)

### 1.3 Acquire and back up benchmarks

<a id="110-acquire-release-benchmarks"></a>
Finalize source and harness inputs, then run `just performance-release`. Check the workloads, host, compiler, absolute timings and uncertainty
against the raw samples and [acquisition policy](BENCHMARKING.md#release-acquisition-policy).

Record the absolute acquisition path (default `../release-handoffs/acgetchell/la-stack/$TAG/acquisition/`).
Back up the checkpoint, acquisition, raw samples and both acquisition and publication digests independently. Verify the backup.
For a custom path, restore `RRT_RELEASE_ACQUISITION` in each new shell.

<a id="111-update-the-readme-from-the-benchmark-report"></a>
Compare `just performance-readme --preview` with the promoted report. Apply it with `just performance-readme` and check the diff.

[Recover step 1.3](RECOVERING_RELEASES.md#13-acquire-and-back-up-benchmarks)

### 1.4 Review and commit the candidate

<a id="112-stage-and-commit-the-candidate"></a>
From the repository root, inspect all changes, including deletions and the contents of new files.

```bash
git --no-pager status --short --untracked-files=all
git --no-pager diff
```

Stage only reviewed paths with `git add -- PATH...`. Include metadata, changelog and rotated archives, README, benchmark report and run records.
If unrelated work appears, [reconcile the candidate](RECOVERING_RELEASES.md#correct-the-candidate-after-acquisition) first.

```bash
git --no-pager diff --cached --check && git --no-pager diff --cached
```

Once the index matches the reviewed inventory, use the subject the changelog generator recognizes.

```bash
git commit -m "chore(release): prepare $TAG"
```

For a correction before the first push, see [Amend an unpushed candidate](RECOVERING_RELEASES.md#amend-an-unpushed-candidate).

<a id="113-verify-the-benchmark-evidence"></a>
Run `just release-preflight` on the clean commit to verify it against the original acquisition.

[Recover step 1.4](RECOVERING_RELEASES.md#14-review-and-commit-the-candidate)

### 1.5 Run the push gates

<a id="114-dry-run-cargo-publication"></a>
Run `just publish-check` to dry-run Cargo publication with default, `exact` and all features.
RRT compares the default and all-feature archives.

Run all three gates on the same final changes before every push. Follow the [local review guidance](../CONTRIBUTING.md#coderabbit-review)
for archived benchmark data.

1. <a id="115-run-the-security-checks"></a>`just security`
2. <a id="116-run-local-ci"></a>`just ci`
3. <a id="117-review-the-outgoing-changes"></a>`just review origin/main`

[Recover step 1.5](RECOVERING_RELEASES.md#15-run-the-push-gates)

### 1.6 Open and merge the release PR

<a id="118-push-the-release-branch"></a>
After all three gates pass, push the reviewed commit with `git push -u origin "release/$TAG"`.

<a id="119-open-the-release-pr"></a>
Link the tracker and gate results in the PR. Cite the candidate’s passing tests or reports for each scientific criterion and include the preflight result.

```bash
gh pr create --base main --head "release/$TAG" --title "chore(release): release $TAG"
```

<a id="120-merge-the-release-pr"></a>
Wait for required hosted checks and reviews, including CodeRabbit, and resolve all threads on the final head.
After merge into `main`, record the PR number, reviewed head SHA and full `mergeCommit.oid`. Set `RELEASE_COMMIT` to that merge SHA.

[Recover step 1.6](RECOVERING_RELEASES.md#16-open-and-merge-the-release-pr)

## Step 2: Publish after the PR is merged

### 2.1 Check CI and Gitleaks before accepting signed evidence

<a id="21-check-out-the-release-commit"></a>
Synchronize a clean checkout. Require an empty status and `HEAD` equal to `RELEASE_COMMIT`.
If `main` advanced, [select the merge commit](RECOVERING_RELEASES.md#check-out-the-release-commit).

```bash
git switch main && git pull --ff-only origin main
git --no-pager rev-parse HEAD
git --no-pager status --short --untracked-files=all
```

<a id="22-wait-for-ci-on-the-merge-commit"></a>
In **Actions → CI**, find the **push to main** for that SHA. Require one successful attempt covering Linux, macOS, Windows, Cargo packaging
and signing. Check OSV, CodeQL, Clippy SARIF, repository-rule SARIF and workflow security results on the same SHA.
Run Gitleaks locally on that clean merge commit.

```bash
just security-secrets
```

Save the redacted history and working-tree reports (JSON and SARIF) from `target/security/` with the full merge SHA.
If the scan fails or stops, [recover the scan](RECOVERING_RELEASES.md#recover-the-merge-commit-scan) before continuing.

<a id="23-accept-the-signed-evidence"></a>
<a id="reusable-ci-evidence"></a>
Run `just release-evidence` only after hosted CI and local Gitleaks both pass on that SHA.
Verify the commit, CI run and attempt, signer, crate SHA-256 in the signed `validation.json`
and original benchmark acquisition. Tagging and publication reuse this [evidence](dev/release-flow-integration.md#release-handoffs).

<a id="24-back-up-the-accepted-evidence"></a>
Set `HANDOFF` to the commit directory printed by `just release-status`.
[Back it up independently](RECOVERING_RELEASES.md#preserve-the-original-signed-evidence), preserving the top-level candidate
`policy.json` and `acceptance.json` and the entire native `evidence/` directory.
Verify the ZIP against `artifact.digest` in `evidence/selection.json` before tagging.

[Recover step 2.1](RECOVERING_RELEASES.md#21-check-ci-and-gitleaks-before-accepting-signed-evidence)

### 2.2 Tag the reviewed commit

<a id="25-create-the-annotated-tag"></a>
Use the candidate acceptance at the root of the original handoff.

```bash
just tag "$TAG" --commit "$RELEASE_COMMIT" --acceptance "$HANDOFF/acceptance.json"
```

<a id="26-push-the-annotated-tag"></a>
Check the local annotation and peeled commit against the reviewed release. If both match, push only that tag.

```bash
git push origin "refs/tags/$TAG"
```

[Recover step 2.2](RECOVERING_RELEASES.md#22-tag-the-reviewed-commit)

### 2.3 Verify the original draft

<a id="27-wait-for-draft-preparation"></a>
Open **Prepare GitHub release** for the original tag push. Match the tag and commit, wait for `verify` and `prepare` to pass on attempt one,
and keep the draft receipt and run ID.

[Recover step 2.3](RECOVERING_RELEASES.md#23-verify-the-original-draft)

### 2.4 Stage and verify the assets

<a id="28-stage-the-crate-and-benchmark-archive"></a>
Run `just release-stage` to attach the crate and benchmark archive. Keep the draft URL and complete handoff.

<a id="29-verify-the-staged-benchmarks"></a>
After staging succeeds, run `just release-benchmarks "$TAG"`. In **Release Benchmarks**, wait for `verify` and `confirm-draft` to pass
on the same attempt for this transfer. Save the run ID and attempt.

[Recover step 2.4](RECOVERING_RELEASES.md#24-stage-and-verify-the-assets)

### 2.5 Review and publish on GitHub

1. <a id="210-inspect-the-draft"></a>Run `just release-inspect "$TAG"` and open the draft URL. Check the release ID, tag, commit, title and notes
   against the reviewed release and changelog. Compare asset IDs, sizes and SHA-256 digests with the signed crate and retained benchmark archive,
   policy and acceptance.
2. <a id="211-record-the-draft-review"></a>Once all writers finish, keep exclusive control of the draft and assets through publication verification.
   Run `just release-review "$TAG"` and match the reviewed inventory and benchmark verification attempt to your records.
3. <a id="212-publish-the-github-release"></a>From the same session, run `just release-publish "$TAG"`. This makes the release public and immutable.
4. <a id="213-verify-the-published-github-release"></a>Wait for **Verify published GitHub release** to pass on the original `release.published` event.
   Retain the attempt-one receipt for this release ID, tag and commit before registry dispatch.

[Recover step 2.5](RECOVERING_RELEASES.md#25-review-and-publish-on-github)

### 2.6 Request registry publication

<a id="214-confirm-trusted-publishing"></a>
[Verify Trusted Publishing](RECOVERING_RELEASES.md#configure-or-verify-trusted-publishing) for `acgetchell/la-stack`,
workflow `publish-crates.yml` and environment `crates-io`.

<a id="215-dispatch-the-cratesio-workflow"></a>
Run `just release-upload "$TAG"`. If it verifies an existing publication, [check the package](#28-check-the-published-package).
Otherwise open the returned **Publish to crates.io** run and match the tag, commit and event receipt. Record the run ID and attempt.

[Recover step 2.6](RECOVERING_RELEASES.md#26-request-registry-publication)

### 2.7 Approve and watch the upload

<a id="216-approve-the-cratesio-deployment"></a>
Wait for `verify` to pass. Recheck the attempt, commit and pending environment. Choose **Review deployments**,
select **crates-io**, then choose **Approve and deploy** once.

<a id="217-wait-for-the-crate-upload"></a>
Wait for `publish` to reproduce the crate and complete the upload on that same attempt. Check registry visibility before any retry.

[Recover step 2.7](RECOVERING_RELEASES.md#27-approve-and-watch-the-upload)

### 2.8 Check the published package

<a id="218-verify-the-registry-checksum"></a>

```bash
just release-verify "$TAG"
```

Confirm the immutable GitHub release ID and assets match the review. The crates.io checksum must match the crate asset.

<a id="219-test-the-published-crate"></a>
Then [build a fresh consumer](RECOVERING_RELEASES.md#test-the-published-crate-in-a-fresh-consumer) of that exact version
with default features and then with `exact`.

[Recover step 2.8](RECOVERING_RELEASES.md#28-check-the-published-package)

### 2.9 Complete the release

<a id="220-verify-zenodo-and-close-the-tracker"></a>
Follow the concept DOI in `CITATION.cff` and check the version-specific Zenodo record.
Record the immutable release URL, checksum, publishing run and attempt, and consumer results in the tracker.
Close it once all acceptance criteria pass.

[Recover step 2.9](RECOVERING_RELEASES.md#29-complete-the-release)

[release-issues]: https://github.com/acgetchell/la-stack/issues?q=is%3Aissue+label%3Arelease
