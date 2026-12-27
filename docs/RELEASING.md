# Releasing la-stack

Use [Step 1](#step-1-prepare-the-release-pr) to prepare one release PR.
Start [Step 2](#step-2-publish-after-the-pr-is-merged) only after it merges into `main`.

Run commands from the repository root in Bash or zsh. Run one block at a time and check its result before continuing.
If a command fails or you lose the response, use the matching step in [Recovering an unfinished release](RECOVERING_RELEASES.md)
before repeating a write.

Run `just update` in a separate maintenance PR and merge it **before release preparation**.
Keep the reviewed dependencies, lockfiles and pinned `uv` through crates.io verification.
[Recover after an unintended update](RECOVERING_RELEASES.md#recover-after-an-unintended-update).

## Contents

| [Step 1. Prepare the release PR](#step-1-prepare-the-release-pr) | [Step 2. Publish after the PR is merged](#step-2-publish-after-the-pr-is-merged) |
| --- | --- |
| [1.1 Start the release branch](#11-start-the-release-branch) | [2.1 Check CI and run Gitleaks](#21-check-ci-and-run-gitleaks) |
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

Start from a clean, current `main` with the [development tools](../CONTRIBUTING.md#getting-started).
Replace `vX.Y.Z` with the intended stable tag. Keep `TAG` set through publication.

```bash
TAG=vX.Y.Z
export GH_PAGER=cat
git --no-pager status --short --branch --untracked-files=all
gh auth status
```

Confirm the branch and account. Preserve any pending work before switching branches.

```bash
git pull --ff-only origin main
just setup
just tools-check
just shared-python-workflows-check
```

Confirm the manifest, lockfile and isolated release workflows use the same published research-repo-tools (RRT) version.
Check the [release tracker][release-issues] against the [mathematical basis](mathematical_basis.md) and [roadmap](roadmap.md).

<a id="12-create-the-release-branch"></a>

```bash
git switch -c "release/$TAG"
```

Bring any reviewed changes scheduled for this release onto the branch before testing and benchmarking.

[Recover step 1.1](RECOVERING_RELEASES.md#11-start-the-release-branch).

### 1.2 Verify metadata and dependencies

<a id="13-update-the-release-metadata"></a>

```bash
just update-version "$TAG"
git --no-pager diff HEAD -- Cargo.toml Cargo.lock CITATION.cff README.md
```

Check the crate version, lockfile, installation examples and citation date. The changelog uses the date in `CITATION.cff`.

<a id="14-generate-the-release-notes"></a>

```bash
just changelog-release "$TAG"
just release-notes "$TAG"
```

Review the entry against the changes shipping in this release. Check any rotated archives under `docs/archives/changelog/`.

<a id="15-build-the-dependency-receipts"></a>

Fetch the locked Cargo dependencies and build this machine's dependency receipts.

```bash
just release-dependency-builds
```

<a id="16-verify-the-published-dependencies"></a>

Verify the installed dependencies against the published sources and receipts.

```bash
just release-dependencies
```

<a id="17-check-the-release-version-and-date"></a>

Confirm the package metadata, citation and dated changelog agree.

```bash
just release-version-check
```

<a id="18-run-the-ordinary-tests"></a>

Run the ordinary Rust tests, doctests and Python integration tests. Skip this block only if `just ci` already passed on this exact clean commit.

```bash
just test-all
```

<a id="19-run-the-extended-property-tests"></a>

After the ordinary suite passes, run the release-only properties with the expanded sample count.

```bash
just test-slow
```

[Recover step 1.2](RECOVERING_RELEASES.md#12-verify-metadata-and-dependencies).

### 1.3 Acquire and back up benchmarks

<a id="110-acquire-release-benchmarks"></a>

Finalize the source, tests, dependencies and benchmark harness. Stop other builds and benchmarks on the measurement host.
For a new acquisition, run the release suites once and promote the report.

```bash
just performance-release
```

If interrupted, [resume from the original checkpoint](RECOVERING_RELEASES.md#resume-benchmarks-or-report-promotion).
Record the absolute acquisition path. The default is `../release-handoffs/acgetchell/la-stack/$TAG/acquisition/`.
If you set `RRT_RELEASE_ACQUISITION`, restore that same absolute path in each new shell.

Back up the acquisition directory, checkpoint (`target/bench-reports/public/checkpoint` by default), raw samples and
independent acquisition and publication digests outside the checkout. Verify the backup before continuing.

Check [the promoted report](performance.md) against the [acquisition policy](BENCHMARKING.md#release-acquisition-policy).
Match the source identity, host, compiler, workload inventory, timings and confidence intervals to the retained records.

<a id="111-update-the-readme-from-the-benchmark-report"></a>

Preview the README from that acquisition.

```bash
just performance-readme --preview
```

Check that Table 1 and the runtime chart use the same 24 solve measurements as the report.
Table 2 uses [separate compile-time measurements](BENCHMARKING.md#compile-time-solves) and should stay unchanged.
If the preview matches, apply it and inspect the generated files.

```bash
just performance-readme
git --no-pager diff -- README.md
git --no-pager status --short --untracked-files=all -- docs/assets/bench docs/performance-runs
```

[Recover step 1.3](RECOVERING_RELEASES.md#13-acquire-and-back-up-benchmarks).

### 1.4 Review and commit the candidate

<a id="112-stage-and-commit-the-candidate"></a>

List every changed path. Inspect both diffs and open each untracked file separately.

```bash
git --no-pager status --short --untracked-files=all
git --no-pager diff
git --no-pager diff --cached
```

Stage only paths you reviewed. This example assumes all changes in these six files belong to the release.

```bash
git add -- Cargo.toml Cargo.lock CITATION.cff CHANGELOG.md README.md docs/performance.md
```

Repeat `git add --` with the exact paths of the remaining reviewed changes, including new and deleted changelog archives,
benchmark indexes, run records, CSV and SVG files. [Reconcile unexpected changes](RECOVERING_RELEASES.md#correct-the-candidate-after-acquisition)
before committing.

```bash
git --no-pager diff --cached --check
git --no-pager diff --cached
git --no-pager status --short --untracked-files=all
```

<a id="118-commit-the-candidate"></a>

When the index matches the reviewed inventory, commit with the subject the changelog generator recognizes.

```bash
git commit -m "chore(release): prepare $TAG"
git --no-pager status --short --untracked-files=all
```

Require an empty status. For a correction before the first push, see [Amend an unpushed candidate](RECOVERING_RELEASES.md#amend-an-unpushed-candidate).

<a id="113-verify-the-benchmark-evidence"></a>

Verify the clean commit against the original acquisition and retain the preflight result.

```bash
just release-preflight
```

[Recover step 1.4](RECOVERING_RELEASES.md#14-review-and-commit-the-candidate).

### 1.5 Run the push gates

<a id="114-dry-run-cargo-publication"></a>

Dry-run Cargo publication with default, `exact` and all features. RRT also compares the default and all-feature archives.

```bash
just publish-check
```

<a id="117-review-the-outgoing-changes"></a>

Run the three gates below on the same final changes before every push. Start with the [local CodeRabbit review](../CONTRIBUTING.md#coderabbit-review).
The default base is `origin/main`. Follow the linked procedure for a large archived payload covered by offline preflight.

```bash
just review
```

<a id="115-run-the-security-checks"></a>

Resolve valid findings before the longer checks. After any correction, repeat preflight, the package check and all three gates.

```bash
just security
```

<a id="116-run-local-ci"></a>

```bash
just ci
```

[Recover step 1.5](RECOVERING_RELEASES.md#15-run-the-push-gates).

### 1.6 Open and merge the release PR

<a id="118-push-the-release-branch"></a>

After all three gates pass, push the reviewed commit.

```bash
git push -u origin "release/$TAG"
```

<a id="119-open-the-release-pr"></a>

Include the tracker link, preflight result, local gate results and evidence for each scientific criterion in the PR description.
Keep the tracker open through publication.

```bash
gh pr create --base main --head "release/$TAG" --title "chore(release): release $TAG"
```

<a id="120-merge-the-release-pr"></a>

Set `PR_NUMBER` to the number at the end of the returned URL. Verify the base is `main` and `headRefOid` matches the reviewed commit.

```bash
git --no-pager rev-parse HEAD
gh pr view "$PR_NUMBER" --json baseRefName,headRefOid,state,reviewDecision
```

For a ready PR, enable auto-merge on GitHub while required checks are pending. Watch the reviewed head.

```bash
gh pr checks "$PR_NUMBER" --watch
```

Wait for all required checks, separate security results and reviews to pass on that head.
Confirm CodeRabbit completed its review, inspect patch coverage and resolve outstanding threads.
A changed head needs fresh gates and reviews.

Once GitHub merges the reviewed PR, confirm the result by number, even if GitHub deleted the branch.

```bash
gh pr view "$PR_NUMBER" --json state,baseRefName,headRefOid,mergeCommit
```

Require `MERGED` into `main` with the reviewed `headRefOid`. Save the PR number and both full SHAs in the tracker.
Use the PR head for branch cleanup and the merge commit for every release operation.

```bash
MERGED_PR_HEAD=$(gh pr view "$PR_NUMBER" --json headRefOid --jq '.headRefOid')
MERGE_SHA=$(gh pr view "$PR_NUMBER" --json mergeCommit --jq '.mergeCommit.oid')
```

[Recover step 1.6](RECOVERING_RELEASES.md#16-open-and-merge-the-release-pr).

## Step 2: Publish after the PR is merged

<a id="21-check-ci-and-gitleaks-before-accepting-signed-evidence"></a>

### 2.1 Check CI and run Gitleaks

<a id="21-check-out-the-release-commit"></a>

From a clean checkout, synchronize `main`. If already detached at the verified merge commit, skip the first line.

```bash
git switch main && git pull --ff-only origin main
git --no-pager rev-parse HEAD
git --no-pager status --short --untracked-files=all
```

Require an empty status and `HEAD` equal to `MERGE_SHA` from [step 1.6](#16-open-and-merge-the-release-pr).
If `main` advanced, [check out the release commit](RECOVERING_RELEASES.md#check-out-the-release-commit).

<a id="22-wait-for-ci-on-the-merge-commit"></a>

Find the **CI** run triggered by the push to `main`. Only that event can supply the signed release evidence.

```bash
gh run list --workflow ci.yml --event push --branch main --commit "$MERGE_SHA" \
  --json workflowName,databaseId,attempt,status,conclusion,url
```

Set `CI_RUN_ID` to the matching `databaseId` and `CI_ATTEMPT` to its `attempt`.

```bash
gh run view "$CI_RUN_ID" --attempt "$CI_ATTEMPT" --json headSha,attempt,status,conclusion,jobs
gh run list --event push --branch main --commit "$MERGE_SHA" --json workflowName,status,conclusion,url
```

Wait for one successful CI attempt covering Linux, macOS, Windows, `release-package` and `release-evidence`.
Check the [required jobs and signer](../tooling/release-evidence.toml) and inspect the OSV, CodeQL, Clippy SARIF,
repository-rule SARIF and workflow security results for the same SHA. Stop on a missing signature or mixed attempts.

Run Gitleaks locally on that clean merge commit.

```bash
just security-secrets
```

Save the redacted history and working-tree JSON and SARIF reports from `target/security/` with the full merge SHA.
If the scan fails or stops, [recover the scan](RECOVERING_RELEASES.md#recover-the-merge-commit-scan).

<a id="23-accept-the-signed-evidence"></a>
<a id="23-accept-the-release-evidence"></a>
<a id="reusable-ci-evidence"></a>

Accept evidence only after hosted CI and local Gitleaks pass on the same SHA.
Tagging and publication reuse this [signed evidence](dev/release-flow-integration.md#release-handoffs).

```bash
just release-evidence
```

Match the accepted commit, CI run, attempt and signer to your records. Verify the crate SHA-256 in the signed `validation.json`
and confirm that the candidate acceptance identifies the original [benchmark acquisition](#13-acquire-and-back-up-benchmarks).

<a id="24-back-up-the-accepted-evidence"></a>

Locate the commit directory and compare it with the default path below.

```bash
just release-status
HANDOFF="$(cd .. && pwd -P)/release-handoffs/acgetchell/la-stack/$TAG/$MERGE_SHA"
printf '%s\n' "$HANDOFF"
```

Require `HANDOFF` to match the directory printed by `just release-status`.
[Back up the whole directory](RECOVERING_RELEASES.md#preserve-the-original-signed-evidence) independently.
Preserve the top-level `policy.json` and `acceptance.json` and the complete `evidence/` directory.

```bash
jq '.artifact | {id, digest}' "$HANDOFF/evidence/selection.json"
shasum -a 256 "$HANDOFF"/evidence/*.zip
```

Match the ZIP filename to the artifact ID and the SHA-256 to `artifact.digest`. Verify the backup before tagging.

[Recover step 2.1](RECOVERING_RELEASES.md#21-check-ci-and-run-gitleaks).

### 2.2 Tag the reviewed commit

<a id="25-create-the-annotated-tag"></a>

Use the top-level candidate acceptance. The separate `evidence/acceptance.json` records the native CI backup.

```bash
just tag "$TAG" --commit "$MERGE_SHA" --acceptance "$HANDOFF/acceptance.json"
```

Inspect the annotation and the commit the tag points to.

```bash
git --no-pager show --no-patch "refs/tags/$TAG"
git --no-pager rev-parse "refs/tags/$TAG^{}"
```

<a id="26-push-the-annotated-tag"></a>

If the annotation matches the release and the peeled SHA equals `MERGE_SHA`, push only that tag.

```bash
git push origin "refs/tags/$TAG"
```

[Recover step 2.2](RECOVERING_RELEASES.md#22-tag-the-reviewed-commit).

### 2.3 Verify the original draft

<a id="27-wait-for-draft-preparation"></a>

Find **Prepare GitHub release** for the original tag push. Set `WRITER_RUN_ID` to the matching `databaseId`.

```bash
gh run list --workflow prepare-release.yml --event push --branch "$TAG" --commit "$MERGE_SHA" \
  --json databaseId,attempt,status,conclusion,url
```

Inspect attempt one.

```bash
gh run view "$WRITER_RUN_ID" --attempt 1 --json headBranch,headSha,attempt,status,conclusion,jobs
```

Wait for `verify` and `prepare` to succeed on attempt 1. Match the tag and merge SHA, then retain the original draft receipt and run ID.
While pending, recheck the same run. If missing, ambiguous or failed, [reconcile the original draft](RECOVERING_RELEASES.md#recover-draft-preparation)
before staging. Never push the tag again to trigger another run.

[Recover step 2.3](RECOVERING_RELEASES.md#23-verify-the-original-draft).

### 2.4 Stage and verify the assets

<a id="28-stage-the-crate-and-benchmark-archive"></a>

Attach the signed crate, Criterion archive, policy and acceptance to the verified draft.

```bash
just release-stage
```

Keep the draft URL and the complete transfer record in the original handoff.

<a id="29-verify-the-staged-benchmarks"></a>

After staging succeeds, dispatch **Release Benchmarks** once.

```bash
just release-benchmarks "$TAG"
```

Set `BENCHMARK_RUN_ID` from the returned URL. Set `BENCHMARK_ATTEMPT` to 1 for a new run or to the attempt confirmed during
[benchmark recovery](RECOVERING_RELEASES.md#recover-the-benchmark-dispatch).

```bash
gh run watch "$BENCHMARK_RUN_ID" --exit-status
gh run view "$BENCHMARK_RUN_ID" --attempt "$BENCHMARK_ATTEMPT" --json headBranch,headSha,attempt,status,conclusion,jobs
```

Wait until `verify` and `confirm-draft` both succeed on the same attempt for this tag, commit and transfer.
Save the run ID and attempt. While pending, watch that run without dispatching again.

[Recover step 2.4](RECOVERING_RELEASES.md#24-stage-and-verify-the-assets).

### 2.5 Review and publish on GitHub

<a id="210-inspect-the-draft"></a>

```bash
just release-inspect "$TAG"
```

Open the draft URL. Check the release ID, tag, commit, title and notes against the reviewed release and changelog.
Compare each asset's ID, size and SHA-256 with the staged transfer. Check the crate against the signed selection and the benchmark archive
against the retained acquisition, policy and acceptance.

<a id="211-record-the-draft-review"></a>

Once all writers finish, keep exclusive control of the draft and assets through publication verification.
Record the review only when the inventory matches.

```bash
just release-review "$TAG"
```

Confirm the release ID, asset IDs, sizes, digests and benchmark verification attempt match your records.

<a id="212-publish-the-github-release"></a>

**This makes the GitHub release public and immutable.** Publish the reviewed draft from the same session.

```bash
just release-publish "$TAG"
```

<a id="213-verify-the-published-github-release"></a>

Find **Verify published GitHub release** for the original `release.published` event.

```bash
gh run list --workflow verify-release.yml --event release --branch "$TAG" --commit "$MERGE_SHA" \
  --json databaseId,attempt,status,conclusion,url
```

Set `PUBLISHED_EVENT_RUN` to the matching `databaseId`.

```bash
gh run view "$PUBLISHED_EVENT_RUN" --attempt 1 --json headBranch,headSha,attempt,status,conclusion,jobs
```

Wait for `published-release` to succeed on attempt 1. Keep the verified receipt for this release ID, tag and commit.
If the original receipt is missing, [recover the published event](RECOVERING_RELEASES.md#recover-the-published-event-receipt)
before requesting a crates.io upload.

[Recover step 2.5](RECOVERING_RELEASES.md#25-review-and-publish-on-github).

### 2.6 Request registry publication

<a id="214-confirm-trusted-publishing"></a>

[Verify Trusted Publishing](RECOVERING_RELEASES.md#configure-or-verify-trusted-publishing) on crates.io for
`acgetchell/la-stack`, workflow [`publish-crates.yml`](../.github/workflows/publish-crates.yml) and protected environment `crates-io`.

<a id="215-dispatch-the-cratesio-workflow"></a>

```bash
just release-upload "$TAG"
```

If the command verified an existing publication, go to [step 2.8](#28-check-the-published-package).
Otherwise set `REGISTRY_RUN_ID` from the returned **Publish to crates.io** URL, including for an existing pending deployment.

```bash
gh run view "$REGISTRY_RUN_ID" --json workflowName,event,headBranch,headSha,attempt,status,conclusion,jobs
```

Match `workflow_dispatch`, workflow, tag, merge SHA, reviewed transfer and published-event receipt.
Save the attempt as `REGISTRY_ATTEMPT`. Wait for `verify` to succeed on that attempt before approving deployment.

[Recover step 2.6](RECOVERING_RELEASES.md#26-request-registry-publication).

### 2.7 Approve and watch the upload

<a id="216-approve-the-cratesio-deployment"></a>

Immediately before approval, recheck the run and its pending environments.

```bash
gh run view "$REGISTRY_RUN_ID" --json headBranch,headSha,attempt,status,conclusion,jobs
gh api "repos/{owner}/{repo}/actions/runs/$REGISTRY_RUN_ID/pending_deployments" --jq '.[].environment.name'
```

Require the selected attempt, the reviewed commit, a successful `verify` job and a pending `crates-io` deployment.
On that run, choose **Review deployments**, select **crates-io**, then choose **Approve and deploy** once.
If already approved or publishing, watch the existing run. Stop if the attempt, commit or environment differs.

<a id="217-wait-for-the-crate-upload"></a>

```bash
gh run watch "$REGISTRY_RUN_ID" --exit-status
gh run view "$REGISTRY_RUN_ID" --attempt "$REGISTRY_ATTEMPT" --json headSha,attempt,status,conclusion,jobs
```

Wait until `verify` and `publish` both succeed on the same attempt. Confirm that `publish` reproduced and uploaded the reviewed crate.
Retain the run ID and attempt with the handoff.
After a failure or uncertain upload, check registry visibility before any retry.

[Recover step 2.7](RECOVERING_RELEASES.md#27-approve-and-watch-the-upload).

### 2.8 Check the published package

<a id="218-verify-the-registry-checksum"></a>

```bash
just release-verify "$TAG"
```

Confirm the immutable GitHub release ID and assets match the review. The crates.io checksum must match the signed crate asset.

<a id="219-test-the-published-crate"></a>

From the release checkout, create a fresh consumer outside the repository. Resolve the exact published version from crates.io
and build with default features first.

```bash
dependency="la-stack@=${TAG#v}"
consumer=$(mktemp -d) &&
  just tools-run --tool cargo -- cargo new --quiet --vcs none --name la_stack_release_smoke "$consumer/consumer" &&
  just tools-run --tool cargo -- cargo add --manifest-path "$consumer/consumer/Cargo.toml" "$dependency" &&
  just tools-run --tool cargo -- cargo check --locked --manifest-path "$consumer/consumer/Cargo.toml"
```

After the default build passes, enable `exact` for the same crate version.

```bash
just tools-run --tool cargo -- cargo add --manifest-path "$consumer/consumer/Cargo.toml" "$dependency" --features exact &&
  just tools-run --tool cargo -- cargo check --locked --manifest-path "$consumer/consumer/Cargo.toml"
```

[Recover step 2.8](RECOVERING_RELEASES.md#28-check-the-published-package).

### 2.9 Complete the release

<a id="220-verify-zenodo-and-close-the-tracker"></a>

Check the immutable release URL and asset digests. Follow the concept DOI in `CITATION.cff` to the version-specific Zenodo record.

```bash
gh release view "$TAG" --json url,tagName,isImmutable,assets --jq '{url, tagName, isImmutable, assets: [.assets[] | {name, digest}]}'
cat CITATION.cff
```

Check the version, date, authors, ORCIDs and license. Record the version-specific DOI, immutable release URL, verified filenames and digests,
publishing run and attempt, and both consumer results in the tracker. Close it only when all acceptance criteria pass.

**Optional branch cleanup.** Switch to `main` and compare both branch tips with `MERGED_PR_HEAD` from step 1.6.

```bash
git switch main
git --no-pager branch -v --no-abbrev
git --no-pager ls-remote --heads origin "refs/heads/release/$TAG"
```

Skip absent branches. Preserve any changed tip for review. Delete the local branch only if its tip matches.

```bash
git branch -d "release/$TAG"
```

If Git refuses, leave the branch for review. If GitHub retained a matching remote branch, the following lease permits deletion
only while its tip still equals the reviewed PR head.

```bash
release_ref="refs/heads/release/${TAG:?}"
git push --force-with-lease="$release_ref:${MERGED_PR_HEAD:?}" origin ":$release_ref"
```

[Recover step 2.9](RECOVERING_RELEASES.md#29-complete-the-release).

[release-issues]: https://github.com/acgetchell/la-stack/issues?q=is%3Aissue+label%3Arelease
