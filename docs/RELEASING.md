# Releasing la-stack

Use [Step 1](#step-1-prepare-the-release-pr) to prepare one release PR.
Start [Step 2](#step-2-publish-after-the-pr-is-merged) only after it merges into `main`.

Run each command from the repository root in Bash or zsh. Follow the workflow links below to watch GitHub Actions.
Use the tag and commit to identify the run. Different workflows can share a title.
If a command fails or its response is lost, use the matching [recovery step](RECOVERING_RELEASES.md) before repeating a write.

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
Record the absolute acquisition path. The default is `../release-handoffs/acgetchell/la-stack/$TAG/acquisition/`.
If you set `RRT_RELEASE_ACQUISITION`, restore that same absolute path in each new shell.

**For a new run**, the acquisition directory must not exist and `target/bench-reports/public/` must have no
previous `run.json`, `evidence.json` or `checkpoint/`. If any exist, [identify the prior run](RECOVERING_RELEASES.md#prepare-for-a-new-acquisition)
before continuing. For an interrupted run, [resume from the original checkpoint](RECOVERING_RELEASES.md#resume-benchmarks-or-report-promotion).

Run the release suites once and promote the report.

```bash
just performance-release
```

**Before cleaning `target/` or continuing**, copy the acquisition directory, raw samples, independent acquisition and publication digests
and the original checkpoint to separate storage outside the checkout. The default checkpoint is `target/bench-reports/public/checkpoint`.
Verify the copies and record the backup location and result in the release tracker. The Criterion archive alone cannot restore the checkpoint.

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
```

[Recover step 1.3](RECOVERING_RELEASES.md#13-acquire-and-back-up-benchmarks).

### 1.4 Review and commit the candidate

<a id="112-stage-and-commit-the-candidate"></a>

Review the staged, unstaged and untracked files in your Git client. Stage only the changes you intend to release.
Include the metadata, changelog and any rotated archives, README, benchmark report, run records, indexes, CSV and SVG files.
[Reconcile unexpected changes](RECOVERING_RELEASES.md#correct-the-candidate-after-acquisition) before committing.

```bash
git --no-pager diff --cached --check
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

Push the reviewed commit after all three local gates pass.

```bash
git push -u origin "release/$TAG"
```

<a id="119-open-the-release-pr"></a>

Open a PR from `release/$TAG` into `main`. Include the tracker link, preflight and local gate results, and evidence for each scientific criterion.
Keep the tracker open through publication.

```bash
gh pr create --base main --head "release/$TAG" --title "chore(release): release $TAG"
```

<a id="120-merge-the-release-pr"></a>

**On the PR**, confirm the head matches the reviewed commit. Watch the checks on GitHub and enable auto-merge when ready.
Review CodeRabbit feedback, patch coverage and security findings. Resolve outstanding threads.
A changed head needs fresh local gates and reviews.

After the PR merges into `main`, record the PR link, final reviewed head SHA and full merge SHA in the tracker.
Use the merge SHA for every release step. Keep the PR head SHA for branch cleanup.

[Recover step 1.6](RECOVERING_RELEASES.md#16-open-and-merge-the-release-pr).

## Step 2: Publish after the PR is merged

<a id="21-check-ci-and-gitleaks-before-accepting-signed-evidence"></a>

### 2.1 Check CI and run Gitleaks

<a id="21-check-out-the-release-commit"></a>

The merge starts [**CI**][ci] on `main`. While it runs, switch to the clean release commit.
Skip the switch and pull if already detached at that commit.

```bash
git switch main && git pull --ff-only origin main
git --no-pager rev-parse HEAD
git --no-pager status --short --untracked-files=all
```

Require an empty status and the exact merge SHA from [step 1.6](#16-open-and-merge-the-release-pr).
If `main` advanced, [check out the release commit](RECOVERING_RELEASES.md#check-out-the-release-commit).

<a id="22-wait-for-ci-on-the-merge-commit"></a>

Run Gitleaks locally on that commit. Save the redacted JSON and SARIF reports for history and the working tree
from `target/security/` with the full merge SHA.

```bash
just security-secrets
```

**Wait for the push to `main` in [CI][ci].** The PR run cannot supply signed release evidence.
Require the Linux, macOS and Windows builds, `release-package` and `release-evidence` to pass in one attempt.
Check the [required jobs and signer](../tooling/release-evidence.toml). Review the results for the same commit in Audit dependencies,
Clippy Security Analysis, Codecov, CodeQL, Repository Rule SARIF and zizmor.

<a id="23-accept-the-signed-evidence"></a>
<a id="23-accept-the-release-evidence"></a>
<a id="reusable-ci-evidence"></a>

Once both local and hosted checks pass, accept the [signed evidence](dev/release-flow-integration.md#release-handoffs).

```bash
just release-evidence
```

Verify the accepted commit, CI attempt, signer and signed crate checksum. Confirm that the candidate uses the
[original benchmark acquisition](#13-acquire-and-back-up-benchmarks). Stop if any evidence is missing or inconsistent.

<a id="24-back-up-the-accepted-evidence"></a>

Find the saved handoff directory for this commit.

```bash
just release-status
```

[Copy and verify the complete handoff](RECOVERING_RELEASES.md#preserve-the-original-signed-evidence) before tagging.
Include the top-level policy and acceptance, the signed ZIP and its selection and acceptance records.

[Recover step 2.1](RECOVERING_RELEASES.md#21-check-ci-and-run-gitleaks).

### 2.2 Tag the reviewed commit

<a id="25-create-the-annotated-tag"></a>

RRT uses the checked-out commit and rechecks the saved CI and benchmark evidence before creating the local annotated tag.

```bash
just tag "$TAG"
```

Inspect the annotation and confirm the tag points to the exact merge SHA from step 1.6.

```bash
git --no-pager show --no-patch "refs/tags/$TAG"
git --no-pager rev-parse "refs/tags/$TAG^{}"
```

<a id="26-push-the-annotated-tag"></a>

Push only the verified tag. This starts [**Prepare GitHub release**][prepare].

```bash
git push origin "refs/tags/$TAG"
```

[Recover step 2.2](RECOVERING_RELEASES.md#22-tag-the-reviewed-commit).

### 2.3 Verify the original draft

<a id="27-wait-for-draft-preparation"></a>

**Wait for [Prepare GitHub release][prepare]** on the tag you just pushed. Check the merge SHA.
Both `verify` and `prepare` must pass on attempt 1. Keep the run link. Step 2.4 retrieves and verifies the original draft receipt.

If the run is missing, ambiguous or failed, [recover the draft](RECOVERING_RELEASES.md#recover-draft-preparation).
Never push the tag again to trigger another run.

### 2.4 Stage and verify the assets

<a id="28-stage-the-crate-and-benchmark-archive"></a>

Stage the signed crate, Criterion archive, policy and acceptance on the verified draft. Save the draft link and keep the transfer record.

```bash
just release-stage
```

<a id="29-verify-the-staged-benchmarks"></a>

Start [**Release Benchmarks**][benchmarks] once. This checks the staged archive without measuring again.
If you already requested a run, [recover the dispatch](RECOVERING_RELEASES.md#recover-the-benchmark-dispatch) instead.

```bash
just release-benchmarks "$TAG"
```

**Open the run link printed by the command.** Wait for `runtime`, `fetch`, `verify` and `confirm-draft` to pass on the same attempt
for this tag, commit and transfer. Keep the run link, attempt and dispatch records with the handoff.

[Recover step 2.4](RECOVERING_RELEASES.md#24-stage-and-verify-the-assets).

### 2.5 Review and publish on GitHub

<a id="210-inspect-the-draft"></a>

Inspect the draft against the changelog and staged inventory.

```bash
just release-inspect "$TAG"
```

Open the draft link. Confirm the release ID, tag, commit, title and notes. Every asset must match its staged ID, size and SHA-256.
Resolve any discrepancy before recording approval.

<a id="211-record-the-draft-review"></a>

Once all writers finish, keep exclusive control of the draft and assets through publication verification.
Record your review. RRT checks the files against the signed crate and benchmark evidence and records the verified attempt.

```bash
just release-review "$TAG"
```

<a id="212-publish-the-github-release"></a>

**This makes the GitHub release public and immutable.** Publish the reviewed draft from the same session.
Publication starts [**Verify published GitHub release**][verify].

```bash
just release-publish "$TAG"
```

<a id="213-verify-the-published-github-release"></a>

**Wait for [Verify published GitHub release][verify].** Open the run titled `Verify published release <tag> (release <id>)`
for this release. The GitHub release can already be public while the `published-release` job is still running.
Continue only after that job succeeds on attempt 1 and saves its receipt.

If verification fails or the receipt is missing, [recover the original event](RECOVERING_RELEASES.md#recover-the-published-event-receipt).
Do not publish again.

[Recover step 2.5](RECOVERING_RELEASES.md#25-review-and-publish-on-github).

### 2.6 Request registry publication

<a id="214-confirm-trusted-publishing"></a>

[Verify Trusted Publishing](RECOVERING_RELEASES.md#configure-or-verify-trusted-publishing) on crates.io for
`acgetchell/la-stack`, workflow [`publish-crates.yml`](../.github/workflows/publish-crates.yml) and protected environment `crates-io`.

<a id="215-dispatch-the-cratesio-workflow"></a>

Request [**Publish to crates.io**][publish]. RRT checks the immutable release and the original publication receipt before dispatch.

```bash
just release-upload "$TAG"
```

- **Already published.** If the command verifies an existing package, go to [step 2.8](#28-check-the-published-package).
- **New or pending deployment.** Open the returned run link for `Publish <tag> to crates.io`. Continue to [step 2.7](#27-approve-and-watch-the-upload).
- **Waiting for the published event.** If [verification](#213-verify-the-published-github-release) is running, retry once it succeeds.
  If it already succeeded, [check the original receipt](RECOVERING_RELEASES.md#recover-the-published-event-receipt) before retrying.

[Recover step 2.6](RECOVERING_RELEASES.md#26-request-registry-publication).

### 2.7 Approve and watch the upload

<a id="216-approve-the-cratesio-deployment"></a>

**In [Publish to crates.io][publish]**, use the run from step 2.6. Check the tag, merge SHA and attempt.
Wait for `verify` to pass and `publish` to request approval for `crates-io`.

Choose **Review deployments**, select **crates-io**, then **Approve and deploy** once.
If already approved, follow the existing run. Stop if the attempt, commit or environment differs.

<a id="217-wait-for-the-crate-upload"></a>

Wait for `publish` to succeed on the same attempt as `verify`. Record the run link and attempt with the handoff.
If the outcome is uncertain, [check registry visibility](RECOVERING_RELEASES.md#27-approve-and-watch-the-upload) before any retry.

[Recover step 2.7](RECOVERING_RELEASES.md#27-approve-and-watch-the-upload).

### 2.8 Check the published package

<a id="218-verify-the-registry-checksum"></a>

Verify the immutable GitHub inventory and the crates.io checksum against the signed crate.

```bash
just release-verify "$TAG"
```

<a id="219-test-the-published-crate"></a>

Use a fresh consumer outside the repository. From the release checkout, build against the exact published version with default features.

```bash
dependency="la-stack@=${TAG#v}"
consumer=$(mktemp -d) &&
  just tools-run --tool cargo -- cargo new --quiet --vcs none --name la_stack_release_smoke "$consumer/consumer" &&
  just tools-run --tool cargo -- cargo add --manifest-path "$consumer/consumer/Cargo.toml" "$dependency" &&
  just tools-run --tool cargo -- cargo check --locked --manifest-path "$consumer/consumer/Cargo.toml"
```

Enable `exact` on the same version and build again.

```bash
just tools-run --tool cargo -- cargo add --manifest-path "$consumer/consumer/Cargo.toml" "$dependency" --features exact &&
  just tools-run --tool cargo -- cargo check --locked --manifest-path "$consumer/consumer/Cargo.toml"
```

[Recover step 2.8](RECOVERING_RELEASES.md#28-check-the-published-package).

### 2.9 Complete the release

<a id="220-verify-zenodo-and-close-the-tracker"></a>

Open the [GitHub release](https://github.com/acgetchell/la-stack/releases) and follow the concept DOI in [CITATION.cff](../CITATION.cff)
to the version-specific Zenodo record. Check the version, date, authors, ORCIDs and license.

Record the version-specific DOI, immutable release URL, verified asset filenames and digests from step 2.5,
publication run link and attempt, and both consumer results in the [release tracker][release-issues].
Close the tracker only when all acceptance criteria pass.

**Optional cleanup.** Switch to `main`. Delete a release branch only if its tip still matches the reviewed PR head from step 1.6.
Skip branches GitHub already deleted and preserve any branch with new commits.

[Recover step 2.9](RECOVERING_RELEASES.md#29-complete-the-release).

[ci]: https://github.com/acgetchell/la-stack/actions/workflows/ci.yml
[prepare]: https://github.com/acgetchell/la-stack/actions/workflows/prepare-release.yml
[benchmarks]: https://github.com/acgetchell/la-stack/actions/workflows/release-benchmarks.yml
[verify]: https://github.com/acgetchell/la-stack/actions/workflows/verify-release.yml
[publish]: https://github.com/acgetchell/la-stack/actions/workflows/publish-crates.yml
[release-issues]: https://github.com/acgetchell/la-stack/issues?q=is%3Aissue+label%3Arelease
