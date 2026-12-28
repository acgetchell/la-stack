# Recovering an unfinished release

<a id="choose-a-recovery-path"></a>
Use the same step number as in [Releasing](RELEASING.md). Restore the original checkout and `TAG`.
Keep the checkpoint, evidence, tag and draft. Run `just release-status` to locate the commit’s records.
Check GitHub and crates.io before repeating an uncertain write.

Use the workflow links in step 2 to find the original run by event, tag or branch, and commit.
If a recovery command needs a run ID, use the number after `/actions/runs/` in that run's URL.
An attempt number identifies a retry within the same run. Stop if the original run is ambiguous.

The default acquisition is in `../release-handoffs/acgetchell/la-stack/$TAG/acquisition/`.
For a custom location, restore the original absolute path in `RRT_RELEASE_ACQUISITION`.

For quick access, see [Amend an unpushed candidate](#amend-an-unpushed-candidate) and
[Recover the merge commit scan](#recover-the-merge-commit-scan).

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

[Return to 1.1](RELEASING.md#11-start-the-release-branch)

#### Recover the release environment

Follow [development setup](../CONTRIBUTING.md#getting-started), reopen the shell if `PATH` changed and run `just tools-check`.
Restore the maintainer account’s access if `gh auth status` fails. Confirm the checkout and `TAG` before
[creating the branch](RELEASING.md#12-create-the-release-branch). If the branch already exists, [check its base and metadata](#recover-metadata-and-notes).

#### Recover after an unintended update

If `uv` changed or `just update` ran during preparation, pause and inspect both staged and unstaged changes.

```bash
uv --version
git --no-pager status --short
git --no-pager diff HEAD -- Cargo.toml Cargo.lock pyproject.toml uv.lock dependency-sources.toml
```

Restore the reviewed dependencies, locks and tool pins while preserving prepared version changes.
Put the [exact uv version][uv-install] from the reviewed `pyproject.toml` on `PATH` so the isolated release launcher can bootstrap.
Confirm `uv --version`, run `just setup` if needed, then `just tools-check`.
[Reconcile changed acquisition inputs](#correct-the-candidate-after-acquisition) before resuming.

[uv-install]: https://docs.astral.sh/uv/getting-started/installation/#standalone-installer

### 1.2 Verify metadata and dependencies

[Return to 1.2](RELEASING.md#12-verify-metadata-and-dependencies)

#### Recover metadata and notes

Confirm `release/$TAG` belongs to this release. If absent, [create it](RELEASING.md#12-create-the-release-branch).
After a maintenance merge, [update the branch](#resume-after-a-maintenance-merge).
Inspect the staged and unstaged changes and reconcile partial edits with the backup before repeating a command.

- For incomplete metadata, [update the version](RELEASING.md#13-update-the-release-metadata). For offline preparation,
  use `just update-version "$TAG" --previous-release "$PREVIOUS_TAG"` with the independently confirmed stable tag.
  To change the citation date deliberately, use `just update-version "$TAG" --date YYYY-MM-DD`.
- Once the versions agree, [generate the notes](RELEASING.md#14-generate-the-release-notes) with the prepared date.
  When the notes and archives match, continue with [dependency receipts](RELEASING.md#15-build-the-dependency-receipts).

##### Resolve a conflict with archived notes

If generation reports a conflicting retained release, compare the archived entry with the original commits.
Before leaving the release branch, back up all prepared changes, including staged and untracked files. Verify the backup and leave the working tree clean.
For a renderer change, preview the rebuild on a clean maintenance branch off `main` with full Git history and all tags available.
Leave off `--tag` so the preview keeps pending changes under `Unreleased`.

```bash
just tools-run -- research-repo-tools changelog rebuild
```

Review every affected release, including dates, links and any removed text. If published wording must stay unchanged, follow
[RRT's published-history instructions][rrt-notes] and skip the rebuild. To adopt the new formatting, apply the reviewed rebuild with the same inputs.

```bash
just tools-run -- research-repo-tools changelog rebuild --apply
just tools-run -- research-repo-tools changelog rebuild
just changelog-check
just changelog-preview
```

Before committing a rebuild, confirm that the second preview shows no diff and ordinary generation succeeds.
The maintenance commit itself will appear under `Unreleased` in the next preview.

##### Resume after a maintenance merge

If benchmark acquisition has started, follow [candidate correction](#correct-the-candidate-after-acquisition) before changing the checkout.
Otherwise, confirm that any prepared work is backed up and the working tree is clean before switching branches.

[Prepare the environment](RELEASING.md#11-prepare-the-environment) on current `main` and confirm it contains the maintenance PR's merge commit.
If `release/$TAG` is absent, [create it from main](RELEASING.md#12-create-the-release-branch). For an existing release branch, try a fast-forward first.

```bash
git switch "release/$TAG" && git merge --ff-only main
```

If the branches have diverged, review the release-only commits and merge `main` into the release branch, resolving any conflicts before continuing.
On `release/$TAG`, verify that `git --no-pager merge-base --is-ancestor main HEAD` succeeds. Reconcile the saved edits with the updated files.
Keep the rebuilt changelogs and reviewed dependency updates. [Update the metadata](RELEASING.md#13-update-the-release-metadata) if needed,
then [regenerate the notes](RELEASING.md#14-generate-the-release-notes).

#### Recover the release checks

- Restore any missing build prerequisite and [rebuild receipts](RELEASING.md#15-build-the-dependency-receipts) for the prepared graph.
- If `just release-dependencies` fails, check the supplier version, lock and failing receipt. Restore registry access or the receipt,
  then [verify dependencies](RELEASING.md#16-verify-the-published-dependencies). Land any required update in a separate maintenance PR first.
- For a mismatch, [reconcile metadata and notes](#recover-metadata-and-notes),
  then [repeat the version check](RELEASING.md#17-check-the-release-version-and-date).

#### Recover the ordinary tests

Resolve failures and repeat any affected checks before [running the ordinary suite](RELEASING.md#18-run-the-ordinary-tests).
Once it passes, [run the extended properties](RELEASING.md#19-run-the-extended-property-tests).

#### Recover the slow scientific test

For a failed property, keep its name and minimized input or persisted proptest seed.
Replay it with the original expected behavior on the corrected candidate and repeat affected [release checks](#recover-the-release-checks).
After a correction or interruption, rerun `just test-slow`. Once it passes, [acquire benchmarks](RELEASING.md#110-acquire-release-benchmarks).

### 1.3 Acquire and back up benchmarks

[Return to 1.3](RELEASING.md#13-acquire-and-back-up-benchmarks)

#### Prepare for a new acquisition

Check which candidate produced the files in `target/bench-reports/public/` and the external acquisition directory.
If the inputs still match, [resume the run or recover the completed measurements](#resume-benchmarks-or-report-promotion).
If you cannot identify the run, leave the files in place until you can verify their origin.

For a different release or changed inputs, preserve the previous acquisition and verify its
[backup](RELEASING.md#13-acquire-and-back-up-benchmarks), including the raw samples and checkpoint.
If `target/bench-reports/public/` exists, move it intact to separate storage outside the checkout.
If the acquisition directory already exists, set `RRT_RELEASE_ACQUISITION` to an absolute path outside the checkout that does not yet exist.
Changing that path alone leaves the old scratch files in place. [Start the new run](RELEASING.md#110-acquire-release-benchmarks).

<a id="recover-the-benchmark-acquisition"></a>

#### Resume benchmarks or report promotion

If measurement stopped, check the original acquisition directory before resuming.
For a legacy acquisition containing only preparation and a checkpoint reference, preserve both and verify them against the original checkout.
Set `RRT_RELEASE_ACQUISITION` to a fresh, unused absolute path outside the checkout. Keep that path for later steps.
For an ordinary interrupted run, keep the original acquisition path.

Resume from the same checkout with the original checkpoint intact.

```bash
just performance-resume
```

For a custom checkpoint, use `just performance-resume "$CHECKPOINT"` instead.

If measurement finished, check which records survived before repeating any work.

- **Raw payload and envelope ready.** Run `just performance-capture --promote` to retain both and finish the report. Omit `--promote` to capture only.
- **Missing scratch files.** Restore the original `run.json`, `evidence.json` and `preparation.json` to the payload, manifest and preparation paths
  in `tooling/performance-release.toml`. Compare existing files before restoring.

Retain the original run, envelope, policy, publication receipt and both SHA-256 assertions.
Changed workload or source inputs require a [new acquisition](#prepare-for-a-new-acquisition).

#### Resume the README update

Use the original promoted report and raw records.
[Preview and apply the README update](RELEASING.md#111-update-the-readme-from-the-benchmark-report) from those inputs.
Once the README matches the report, [stage and commit the candidate](RELEASING.md#112-stage-and-commit-the-candidate).

### 1.4 Review and commit the candidate

[Return to 1.4](RELEASING.md#14-review-and-commit-the-candidate)

<a id="recover-the-candidate-commit"></a>

#### Recover the committed candidate

Inspect `git --no-pager status --short` and the latest commit before retrying.

- If the commit succeeded and the candidate is clean, [verify the benchmark evidence](RELEASING.md#113-verify-the-benchmark-evidence).
- For a preparation correction before the first push, [amend the unpushed candidate](#amend-an-unpushed-candidate).
- If the commit was rejected, resolve the whitespace or hook failure, [recheck the evidence](#correct-the-candidate-after-acquisition)
  and [review the index again](RELEASING.md#112-stage-and-commit-the-candidate).

##### Amend an unpushed candidate

Confirm that `release/$TAG` is checked out at the reviewed `chore(release): prepare $TAG` commit. Record its full SHA.

```bash
git --no-pager status --short --branch --untracked-files=all
git --no-pager show --stat --format='%H %s' HEAD
git --no-pager ls-remote --heads origin "refs/heads/release/$TAG"
gh pr list --head "release/$TAG" --state all --json number,state,headRefOid
```

Both remote queries must succeed and find no matches. Confirm from the release history that the branch was never pushed.
A deleted branch can also appear absent. If already pushed or uncertain, stop here.
[Reconcile the release PR](#recover-the-release-pr) and use a follow-up commit for corrections.

Stage only reviewed corrections to [outputs declared](../benchmark-series/public.toml) at acquisition.
This example assumes the entire `README.md` change belongs to the candidate.

```bash
git add -- README.md
git --no-pager diff --cached --check
git --no-pager diff --cached
```

Stop on diagnostics or unexpected changes. Check the complete staged diff against the frozen policy.
If measured source, the harness or another bound input changed, [acquire fresh evidence](#correct-the-candidate-after-acquisition).
For an eligible correction, preserve the release subject so the changelog generator skips the preparation commit.

```bash
git commit --amend --no-edit
git --no-pager rev-parse HEAD
git --no-pager log -1 --format='%s'
git --no-pager status --short --untracked-files=all
```

Record the new SHA and require the original subject and an empty status. Check [RRT's evidence reuse rules][rrt-reuse].
With the original acquisition, policy and independent digests, verify the amended commit.

```bash
just release-preflight
```

Reuse the measurements only if preflight passes on the new SHA.
If it fails, [recover the release commit checks](#recover-the-release-commit-checks) before proceeding.

Run [`just publish-check`](RELEASING.md#114-dry-run-cargo-publication), then [repeat the push gates](RELEASING.md#15-run-the-push-gates) on the amended commit.
Require `just review`, `just security` and `just ci` to pass before [pushing](RELEASING.md#118-push-the-release-branch).

[rrt-reuse]: https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/docs/REUSING_BENCHMARKS.md#release-recovery-decisions

#### Correct the candidate after acquisition

- **Only declared generated outputs changed.** [Regenerate them](#resume-benchmarks-or-report-promotion) from the original checkout and records.
  Review and commit the corrections, then [repeat preflight](RELEASING.md#113-verify-the-benchmark-evidence).
- **Source, harness or another measured input changed.** Preserve the original checkout and acquisition.
  [Restart preparation](RELEASING.md#step-1-prepare-the-release-pr) with the corrections.
  At step 1.3, [prepare fresh scratch storage and a new acquisition directory](#prepare-for-a-new-acquisition).

#### Recover the release commit checks

If preflight cannot find the acquisition, restore the original path and any `RRT_RELEASE_ACQUISITION` override.
Use `just release-status` to locate the commit directory, restore missing records from backup and verify their digests.
[Reconcile discrepancies](#correct-the-candidate-after-acquisition) before repeating [preflight](RELEASING.md#113-verify-the-benchmark-evidence).

### 1.5 Run the push gates

[Return to 1.5](RELEASING.md#15-run-the-push-gates)

Compare the checkout, candidate and review base with the ones used for the last successful check.

```bash
git --no-pager status --short --branch --untracked-files=all
git --no-pager rev-parse HEAD origin/main
```

For a failed `just publish-check`, inspect the Cargo diagnostic and confirm the commit is clean. Restore the prerequisite or
[correct the candidate](#correct-the-candidate-after-acquisition). If the commit changed, repeat
[preflight](RELEASING.md#113-verify-the-benchmark-evidence) before the [Cargo dry run](RELEASING.md#114-dry-run-cargo-publication).

#### Recover the push gates

Resolve the failed scan or test. For an incomplete review, check the [review base, authentication and result](../CONTRIBUTING.md#coderabbit-review).
For a transient failure on the same commit and base, resume at the failed gate. After a correction,
[reconcile the acquisition](#correct-the-candidate-after-acquisition) and repeat all three gates before
[pushing](RELEASING.md#118-push-the-release-branch).

### 1.6 Open and merge the release PR

[Return to 1.6](RELEASING.md#16-open-and-merge-the-release-pr)

#### Recover the release PR

If a push or PR command was interrupted, compare the remote branch with the reviewed local SHA, then look for an existing PR for that branch and commit.

```bash
git --no-pager rev-parse HEAD
git --no-pager ls-remote origin "refs/heads/release/$TAG" &&
  GH_PAGER=cat gh pr list --head "release/$TAG" --base main --state all --json number,state,headRefOid,mergeCommit,url
```

- If the branch and PR are absent, [push the release branch](RELEASING.md#118-push-the-release-branch).
- If the branch matches and the PR is absent, [open the release PR](RELEASING.md#119-open-the-release-pr).
- If the matching PR is open, [wait for required checks and review before merging](RELEASING.md#120-merge-the-release-pr). For a correction,
  inspect the failure and follow [candidate correction](#correct-the-candidate-after-acquisition) and [push-gate recovery](#recover-the-push-gates).
- If the matching PR is merged, use its `mergeCommit.oid` to [check out the release commit](RELEASING.md#21-check-out-the-release-commit).

If a lookup fails, the branch points at an unexpected commit, or the matching PR was closed without merging, inspect the existing state before another write.

## Step 2: Publish after the PR is merged

<a id="21-check-ci-and-gitleaks-before-accepting-signed-evidence"></a>

### 2.1 Check CI and run Gitleaks

[Return to 2.1](RELEASING.md#21-check-ci-and-run-gitleaks)

#### Check out the release commit

If a switch or fast-forward fails, inspect the checkout against `origin/main`. Preserve local edits and commits.
If `main` has advanced, restore `MERGE_SHA` from the [merged PR](RELEASING.md#16-open-and-merge-the-release-pr).
From a clean checkout, select that commit.

```bash
git switch --detach "$MERGE_SHA"
git --no-pager rev-parse HEAD
git --no-pager status --short --untracked-files=all
```

Confirm that `HEAD` matches the full merge SHA and status is empty before [checking main CI](RELEASING.md#22-wait-for-ci-on-the-merge-commit).

#### Recover the merge commit scan

If Gitleaks fails or stops, hold evidence acceptance. Investigate findings privately and resolve scanner errors.
Confirm a clean checkout at `MERGE_SHA`, then [return to CI and Gitleaks](RELEASING.md#22-wait-for-ci-on-the-merge-commit)
and rerun `just security-secrets`. A source correction needs a reviewed PR and fresh checks on its merge commit.
Keep the redacted history and working-tree reports with the SHA.
[Accept the evidence](RELEASING.md#23-accept-the-signed-evidence) only after hosted CI and the local scan pass on that same SHA.

#### Recover signed CI evidence

In [CI](https://github.com/acgetchell/la-stack/actions/workflows/ci.yml), open the push to `main` for the merge commit shown on the release PR.
Inspect the original run and its exact attempt.

Restore missing local receipts with `just release-dependency-builds`. Let any pending run finish.
Only a complete push-to-`main` attempt qualifies. GitHub retains the signed Cargo artifact for 30 days.

- **No `evidence/acceptance.json`.** If CI failed, use **Re-run all jobs** on the original run. Check the signer, run, new attempt,
  artifact ID and digests before [accepting evidence](RELEASING.md#23-accept-the-signed-evidence). A matching checksum alone cannot identify the attempt.
  If the run cannot finish, use a newly reviewed commit, [recheck the benchmark inputs](#correct-the-candidate-after-acquisition)
  and [wait for main CI](RELEASING.md#22-wait-for-ci-on-the-merge-commit) on that SHA.
- **Native evidence accepted, top-level `acceptance.json` missing.** Preserve the native selection, restore the original benchmark acquisition
  or missing prerequisite, then retry `just release-evidence` against the same attempt.
- **Both acceptances present.** Keep the [complete handoff](#preserve-the-original-signed-evidence), receipts, tag and draft together.
  The release commands recheck the hosted attempt and artifact. If either changed or became unavailable, pause for maintainer reconciliation.
  Resume only when the accepted attempt verifies.

#### Preserve the original signed evidence

Use the ZIP retained by `just release-evidence`. For a fresh copy, open the accepted CI run and download `release-evidence-<run>-<attempt>` from **Artifacts**.
The ZIP contains the `.crate`, the signed `validation.json` manifest with the crate checksum, and `validation.sigstore.json`.
Compare the ZIP’s SHA-256 with `artifact.digest` in `evidence/selection.json`.
If download or checksum verification fails, [inspect the original artifact and attempt](#recover-signed-ci-evidence) before tagging.

Copy the complete commit directory printed by `just release-status` to independent storage. Preserve its relative paths, including the native ZIP,
`evidence/selection.json`, `evidence/acceptance.json`, and the candidate’s top-level `acceptance.json` and `policy.json`.
Keep the original benchmark acquisition, raw samples, and acquisition and publication digests with their own provenance.

Once the [independent backup](RELEASING.md#24-back-up-the-accepted-evidence) verifies, [create the annotated tag](RELEASING.md#25-create-the-annotated-tag).
If a tag already exists, [reconcile it](#reconcile-the-tag-push) first.

### 2.2 Tag the reviewed commit

[Return to 2.2](RELEASING.md#22-tag-the-reviewed-commit)

#### Reconcile the tag push

If tagging fails while revalidating the acceptance, [recover the signed CI evidence](#recover-signed-ci-evidence). If the tag may already exist, compare
the remote annotated tag object and its peeled commit with the local tag and reviewed SHA.

```bash
git --no-pager rev-parse "refs/tags/$TAG" "refs/tags/$TAG^{}"
git --no-pager ls-remote origin "refs/tags/$TAG" "refs/tags/$TAG^{}"
```

If the remote tag matches the local annotated tag and accepted commit, [wait for the original draft preparation](RELEASING.md#27-wait-for-draft-preparation).
If the remote lookup confirms absence, [push the correct local tag](RELEASING.md#26-push-the-annotated-tag).
If it is also absent locally, [create it first](RELEASING.md#25-create-the-annotated-tag).
Hold for reconciliation if the lookup fails or the identities differ.

### 2.3 Verify the original draft

[Return to 2.3](RELEASING.md#23-verify-the-original-draft)

#### Recover draft preparation

In [Prepare GitHub release](https://github.com/acgetchell/la-stack/actions/workflows/prepare-release.yml),
open attempt 1 of the original tag push for the reviewed merge commit. Use its run ID for `WRITER_RUN_ID` if writer recovery is needed.

The `prepare` job retries downloads of the same authenticated artifact on attempt one.
If setup fails before the writer starts, keep the tag, run ID, runtime and handoff artifact IDs, digests and logs.
Check attempt one and the repository audit history for any writer or draft. Hold creation for manual reconciliation.

For a failed writer, preserve its original handoff, journal and target. After an uncertain write,
[identify the existing draft][draft-recovery] by its exact release ID. Use that ID for `ORIGINAL_RELEASE_ID`.

- If the original tag-push attempt succeeded and its receipt verifies, [stage the assets](RELEASING.md#28-stage-the-crate-and-benchmark-archive).
- If the original writer lost the creation response, independently confirm the original draft ID and retain the original successful verification,
  handoff and writer journal. Run `just release-stage --recover-draft "$WRITER_RUN_ID" "$ORIGINAL_RELEASE_ID"`,
  then [verify the staged benchmarks](RELEASING.md#29-verify-the-staged-benchmarks).
  After benchmark verification, pass the same `--recover-draft` arguments to `release-review` and `release-publish`.
  Hold staging if the original provider records or draft identity cannot be verified.

### 2.4 Stage and verify the assets

[Return to 2.4](RELEASING.md#24-stage-and-verify-the-assets)

<a id="recover-staging"></a>

#### Recover staging and inspect the draft

From the original checkout and handoff, rerun `just release-stage`. For a recovered draft, use
`just release-stage --recover-draft "$WRITER_RUN_ID" "$ORIGINAL_RELEASE_ID"` with the same IDs.
The journal reuses verified assets and resumes missing attachments.

If the controller reports a changed dependency digest, verify the original dependencies and pinned `uv` before retrying.
For conflicting bytes or a different draft ID, preserve the receipt, journal and draft for [reconciliation][draft-recovery].
Once the inventory matches, [verify the staged benchmarks](RELEASING.md#29-verify-the-staged-benchmarks).

#### Recover the benchmark dispatch

Use `just release-status` to locate the commit directory. Check it for the request journal `benchmark-dispatch.json`
and receipt `benchmark-dispatch.run.json`. **If both are missing, `just release-benchmarks "$TAG"` can start a second run.**

- **Journal missing.** Stop and restore the original journal from backup. If unavailable, keep the draft unpublished
  and reconcile the transfer with the original GitHub run. A backup made before tagging predates the dispatch.
- **Journal and receipt present.** Open the saved run link or use `just release-benchmarks "$TAG"` to reopen it.
- **Journal present, receipt missing.** Find the unique attempt-one run for the tag and commit in
  [Release Benchmarks](https://github.com/acgetchell/la-stack/actions/workflows/release-benchmarks.yml).
  If there is no unique match, stop. Otherwise set `BENCHMARK_RUN_ID` to its ID and run
  `just release-benchmarks "$TAG" --recover-run "$BENCHMARK_RUN_ID"` to verify the original inputs and restore the receipt.

If `fetch` or `confirm-draft` failed solely because GitHub read retries were exhausted, set `BENCHMARK_RUN_ID` to the run ID in the receipt.

```bash
just release-benchmarks "$TAG" --resume-fetch "$BENCHMARK_RUN_ID"
```

RRT checks the original transfer and every failed attempt before requesting a full rerun of the same workflow run.
Open the attempt in RRT's confirmation or inspection URL. GitHub can still show the previous failed attempt under the same run ID.
Wait for `verify` and `confirm-draft` to succeed on the requested attempt.
Avoid manual reruns and new dispatches. If proof is missing, the outcome is uncertain or another gate failed, keep the draft unpublished
and reconcile the original run, transfer and receipt.
After the original transfer verifies, [inspect the captured draft](RELEASING.md#210-inspect-the-draft).

### 2.5 Review and publish on GitHub

[Return to 2.5](RELEASING.md#25-review-and-publish-on-github)

#### Inspect the draft asset digests

Run `just release-inspect "$TAG"` to compare the draft with the retained transfer. For a direct GitHub check,
set `RELEASE_ID` to the numeric release ID in the captured `target.json`. Compare the numeric REST asset IDs, upload states, sizes, and digests
with the retained transfer and evidence records.

```bash
gh api --paginate "repos/{owner}/{repo}/releases/$RELEASE_ID/assets" \
  --jq '.[] | [.id, .name, .state, .size, .digest] | @tsv'
```

If an asset differs, keep the draft unpublished and [recover staging](#recover-staging-and-inspect-the-draft) against the original target and journal.
When the title, notes and assets match the retained records and all draft writers have finished,
[record the draft review](RELEASING.md#211-record-the-draft-review).

#### Recover GitHub publication

If `just release-review` or `just release-publish` reports a failed prerequisite, follow the diagnostic to the
[required checks on the release SHA](RELEASING.md#22-wait-for-ci-on-the-merge-commit), [signed evidence](#recover-signed-ci-evidence), or
[staged assets](#inspect-the-draft-asset-digests). If approval is pending,
[record the draft review](RELEASING.md#211-record-the-draft-review). Otherwise,
[publish the GitHub Release](RELEASING.md#212-publish-the-github-release) if the recorded approval matches.

If publication disconnected or returned an uncertain result, set `RELEASE_ID` to the numeric ID in the captured `target.json`. Inspect that release's
state, title (`name`), notes, and asset digests against the reviewed inventory before another write.

```bash
gh api "repos/{owner}/{repo}/releases/$RELEASE_ID" \
  --jq '{id, tag_name, name, draft, prerelease, immutable, body, assets: [.assets[] | {id, name, state, size, digest}]}'
```

- If the original mutable draft is intact, return to [review the draft](RELEASING.md#210-inspect-the-draft) before repeating publication.
- If the original release is immutable and matches the reviewed inventory, inspect the
  [published-event verifier](RELEASING.md#213-verify-the-published-github-release).
  If attempt one failed or its receipt is missing, preserve the event run ID, logs, release ID, asset inventory and frozen
  acceptance. [Check the original event and receipt](#recover-the-published-event-receipt) before proceeding.
  After successful verification, [confirm the publisher registration](RELEASING.md#214-confirm-trusted-publishing) before dispatching.
  If a dispatch already exists,
  [inspect that dispatch](#recover-cratesio-publication) to resume from its current state.
- If the release ID or inventory conflicts, preserve the records and hold for maintainer reconciliation.

#### Recover the published-event receipt

Open [Verify published GitHub release](https://github.com/acgetchell/la-stack/actions/workflows/verify-release.yml)
for the original tag, release ID and merge SHA.
Wait for attempt 1 to finish. Do not rerun the workflow or republish the release.

**Attempt 1 succeeded.** Check **Artifacts** on the run page for `published-release-<run-id>-1`.
If GitHub is still updating, wait for the receipt to appear. Once exactly one run and one matching receipt are visible,
[return to step 2.6](RELEASING.md#26-request-registry-publication) to confirm Trusted Publishing and request the upload.
If either is missing or ambiguous, or RRT still cannot select them, hold the upload. Save the run links, release ID,
logs and available artifact details with the handoff for maintainer review. A successful run is ineligible for `release-recover-event`.

**Attempt 1 failed.** Reproduce the crate only if the run concluded with `failure` in one of two ways.

- Setup failed before **Verify published release**. Both verification and **Retain published release receipt** were skipped and no receipt artifact exists.
- **Verify published release** succeeded and only **Retain published release receipt** failed.
  RRT authenticates any surviving receipt against the original event.

Reconcile cancellations, timeouts and other outcomes with the original provider records.

When these conditions hold, use the exact tagged checkout on a host matching the original `release-package` job, which currently runs on `ubuntu-24.04`.
On the matching host, [set up the release environment](#recover-the-release-environment) and restore the
[commit-specific handoff](#preserve-the-original-signed-evidence) if it lives on another machine.
Compare the pinned toolchain’s `cargo --version` and full `rustc --version --verbose` output, including the host triple, with `archive.tools` in the signed
`validation.json`. RRT checks both tool identities and the crate SHA-256.
Set `PUBLISHED_EVENT_RUN` to the original run ID. Create an empty target outside the checkout for this reproduction.

```bash
TARGET_DIR=$(mktemp -d) &&
  just tools-run --tool cargo -- cargo package --locked --no-verify --package la-stack --target-dir "$TARGET_DIR" &&
  just release-recover-event "$TAG" --run-id "$PUBLISHED_EVENT_RUN" --target-dir "$TARGET_DIR"
```

If you switch back to the original machine, copy `recovered-event.json` into the same commit-specific handoff.
Once RRT authenticates the original event, immutable release and reproduced crate,
[confirm the Trusted Publishing registration](RELEASING.md#214-confirm-trusted-publishing).
A failure during verification itself requires reconciliation. Preserve the frozen acceptance and the exact release crate.
If the receipt, accepted native evidence or immutable asset identities differ, hold the upload. A later CI run cannot replace that acceptance.

### 2.6 Request registry publication

[Return to 2.6](RELEASING.md#26-request-registry-publication)

#### Recover crates.io publication

For missing publication or event evidence, [check the original GitHub release and receipt in step 2.5](RELEASING.md#25-review-and-publish-on-github).
In [Publish to crates.io](https://github.com/acgetchell/la-stack/actions/workflows/publish-crates.yml),
look for an existing dispatch for the reviewed tag and commit before requesting another.

Check the result against the local request journal. An empty list alone cannot rule out a pending dispatch.

- **No dispatch.** Once the original event receipt and publisher registration verify, [dispatch the workflow](RELEASING.md#215-dispatch-the-cratesio-workflow).
- **Dispatch response lost.** Use the request journal in the commit-specific handoff. The first request uses `dispatch.json`. A replacement after
  failed verification uses `dispatch-after-<failed-run-id>.json`. Match the attempt-one `publish-crates` run and its registry dispatch input artifact
  to that request, then resume with `just release-upload "$TAG"`. Hold for reconciliation if the match is ambiguous.
- **Deployment exists.** [Check the pending approval or upload](#27-approve-and-watch-the-upload) before retrying.

#### Configure or verify Trusted Publishing

As the crate owner, check **Settings → Trusted Publishing** on crates.io against the following values.
[Register the publisher](https://crates.io/docs/trusted-publishing) if missing.

| Repository | Workflow | Protected environment |
| --- | --- | --- |
| `acgetchell/la-stack` | [`publish-crates.yml`](../.github/workflows/publish-crates.yml) | `crates-io` |

Check live GitHub settings before each release and record the results in the tracker or PR.
The files in `.github/settings/` are snapshots. Recheck live settings before changing them.

- Require maintainer approval, disable administrator bypass and allow only `v*` tags. The environment snapshot names `acgetchell` and permits self-review.
  Preventing self-review requires another eligible reviewer. Stable-tag and commit checks still apply after approval.
- Check permissions and the selected-action allowlist. Preserve newer entries when adding the workflow’s `rust-lang/crates-io-auth-action` pin.
  Update the pin and allowlist together. Require maintainer review for CI signing, draft preparation, published-event and publisher dependency changes.
  Never add a long-lived `CARGO_REGISTRY_TOKEN`.
- Validate configuration changes with `just lint-config`, `just python-ci`, `just markdown-ci` and `just doc-check`.
  PR tests simulate providers. Record native CI and approved publication separately.

Once registration and the environment match, [dispatch the workflow](RELEASING.md#215-dispatch-the-cratesio-workflow).

### 2.7 Approve and watch the upload

[Return to 2.7](RELEASING.md#27-approve-and-watch-the-upload)

If the run link is missing, [recover the original request](#recover-cratesio-publication).
Open the latest attempt of the original run on GitHub. Confirm the tag, merge commit and jobs before acting.

- **Pending approval.** Run `just release-upload "$TAG"` to reopen the original deployment, then
  [approve the verified attempt](RELEASING.md#216-approve-the-cratesio-deployment).
- **Upload in progress.** [Wait for the approved run to finish](RELEASING.md#217-wait-for-the-crate-upload).
- **Uncertain upload.** Run `just release-registry "$TAG" --expect present`. If present,
  [verify the registry checksum](RELEASING.md#218-verify-the-registry-checksum).
  A match completes verification without a second upload. A mismatch requires reconciliation.
- **Stopped publisher.** Run `just release-registry "$TAG" --expect absent`. Only if it confirms absence, choose **Re-run all jobs** on the original run.
  Verification and deployment approval must belong to the same attempt.
- **Verification failed and publishing was skipped on every attempt.** Set `FAILED_RUN_ID` to the failed run's ID.
  After restoring the prerequisites, run `just release-upload "$TAG" "$FAILED_RUN_ID"`.
  RRT checks registry absence and the complete run history before permitting a new dispatch.

### 2.8 Check the published package

[Return to 2.8](RELEASING.md#28-check-the-published-package)

#### Recover downstream verification

From the original checkout and handoff, repeat verification for the same tag.

```bash
just release-verify "$TAG"
```

Reconcile any difference between the reviewed GitHub inventory and the published assets or registry checksum before continuing.

#### Test the published crate in a fresh consumer

Repeat [both fresh consumer checks](RELEASING.md#219-test-the-published-crate) using the exact published version.

If the build fails, retain the diagnostic and confirm the toolchain and version. After resolving a local setup or registry access failure,
retry in a fresh project. If the verified crate fails in a supported consumer, prepare the correction under a new version.

### 2.9 Complete the release

[Return to 2.9](RELEASING.md#29-complete-the-release)

Recover the release URL and compare the published tag with the citation.

```bash
gh release view "$TAG" --json url,tagName,isImmutable
cat CITATION.cff
```

Keep the checksum and consumer results. Follow the concept DOI in `CITATION.cff` and leave the tracker open while the version record is missing
or incorrect. Once the record matches, [complete the tracker](RELEASING.md#220-verify-zenodo-and-close-the-tracker).

[draft-recovery]: https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/docs/PREPARING_DRAFTS.md#retry-and-recovery
[rrt-notes]: https://github.com/acgetchell/research-repo-tools/blob/v0.3.8/docs/GENERATING_CHANGELOGS.md#preserving-published-notes-when-changing-renderers
