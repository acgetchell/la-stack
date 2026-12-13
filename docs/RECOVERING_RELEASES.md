# Recovering an unfinished release

Follow the [release guide](RELEASING.md) for the normal procedure. To resume, use the original prepared checkout and set `TAG` again. Keep the original
checkpoint, evidence, tag, and draft while you determine where the run stopped.

## Choose a recovery path

```bash
just release-status
```

The default acquisition is in `../release-handoffs/acgetchell/la-stack/$TAG/acquisition/`. If acquisition used `RRT_RELEASE_ACQUISITION`, restore that
same absolute path. `release-status` lists retained records for the exact commit. Check GitHub and crates.io separately after an uncertain operation.

| Observed state | Recovery procedure |
| --- | --- |
| Setup or GitHub CLI access failed | [Recover the release environment](#recover-the-release-environment) |
| `uv` changed or `just update` ran during the release | [Recover after an unintended update](#recover-after-an-unintended-update) |
| Release branch already exists or metadata and notes are incomplete | [Recover metadata and notes](#recover-metadata-and-notes) |
| Dependency or version checks failed | [Recover the release checks](#recover-the-release-checks) |
| Ordinary test suite failed or stopped | [Recover the ordinary tests](#recover-the-ordinary-tests) |
| Slow scientific test failed or stopped | [Recover the slow scientific test](#recover-the-slow-scientific-test) |
| Benchmark acquisition or report promotion stopped | [Resume benchmarks or report promotion](#resume-benchmarks-or-report-promotion) |
| README update stopped | [Resume the README update](#resume-the-readme-update) |
| Staged diff check or candidate commit failed | [Recover the candidate commit](#recover-the-candidate-commit) |
| Preflight or review found a difference after acquisition | [Correct the candidate after acquisition](#correct-the-candidate-after-acquisition) |
| Preflight or Cargo packaging failed on the release commit | [Recover the release commit checks](#recover-the-release-commit-checks) |
| Security, CI, or local review is incomplete | [Recover the push gates](#recover-the-push-gates) |
| Release branch push, PR creation, or merge was interrupted | [Recover the release PR](#recover-the-release-pr) |
| Synchronizing `main` failed or `main` has advanced | [Check out the release commit](#check-out-the-release-commit) |
| Main CI is pending, ambiguous, or missing its signed artifact | [Recover signed CI evidence](#recover-signed-ci-evidence) |
| Tag creation failed or push was interrupted | [Reconcile the tag push](#reconcile-the-tag-push) |
| Draft preparation stopped | [Recover draft preparation](#recover-draft-preparation) |
| Original benchmark dispatch or receipt is uncertain | [Recover the benchmark dispatch](#recover-the-benchmark-dispatch) |
| Staging stopped or draft assets differ | [Recover staging and inspect the draft](#recover-staging-and-inspect-the-draft) |
| GitHub review or publication is incomplete | [Recover GitHub publication](#recover-github-publication) |
| Published-event verification or its receipt is missing | [Recover the published-event receipt](#recover-the-published-event-receipt) |
| Registry approval, dispatch, upload, or verification stopped | [Recover crates.io publication](#recover-cratesio-publication) |
| Registry checksum agrees, but the consumer check or Zenodo record is pending | [Recover downstream verification](#recover-downstream-verification) |

## Recover the release environment

For missing tools or a version mismatch, follow [development setup](../CONTRIBUTING.md#getting-started), open a new shell if setup changed `PATH`, and run
`just tools-check`. If `gh auth status` fails, restore the maintainer account's GitHub CLI access and repeat that check. Preserve any existing edits and
prepare a clean checkout for the release.

If tools or dependencies changed during an active release, [restore the reviewed environment](#recover-after-an-unintended-update).

Resume at [prepare the environment](RELEASING.md#11-prepare-the-environment) to confirm the checkout and `TAG`. If both are ready, continue at
[create the release branch](RELEASING.md#12-create-the-release-branch).

## Recover after an unintended update

Pause the release and inspect the installed `uv` version and changes to the checkout.
The launcher checks that the bootstrap `uv` can run an isolated script outside the project and invoke an isolated `uv tool run`.
If that check fails, put the `uv` version pinned in `pyproject.toml` on `PATH` before retrying the release command.

```bash
uv --version
git --no-pager status --short
git --no-pager diff HEAD -- Cargo.toml Cargo.lock pyproject.toml uv.lock
```

Reconcile any changes against the intended release state, including prepared version metadata. Restore the reviewed dependency requirements, lockfiles,
and tool pins if the updater changed them. Use the exact `uv` version from `required-version` in the reviewed `pyproject.toml` on `PATH`.
[Version-specific uv installation](https://docs.astral.sh/uv/getting-started/installation/#standalone-installer)

Confirm the restored `uv --version`, synchronize the pinned environment with `just setup` if needed, then run `just tools-check`. If the restored inputs
differ from the recorded acquisition, [reconcile the candidate against the retained evidence](#correct-the-candidate-after-acquisition).

Once the environment and candidate verify, resume at the first unfinished substep in [PR preparation](RELEASING.md#step-1-prepare-the-release-pr) or
[publication](RELEASING.md#step-2-publish-after-the-pr-is-merged). If an operation's outcome is uncertain, [choose a recovery path](#choose-a-recovery-path)
for that operation before retrying it.

## Recover metadata and notes

If `release/$TAG` is absent, [create the release branch](RELEASING.md#12-create-the-release-branch). If it already exists, confirm it belongs to this release.
After a maintenance merge, [bring the existing release branch up to date](#resume-after-a-maintenance-merge) before continuing.
On the intended branch, resume at [update the metadata](RELEASING.md#13-update-the-release-metadata) or, once the versions agree,
[generate the notes](RELEASING.md#14-generate-the-release-notes).

After a partial edit, inspect the working tree and staged diff. Restore a backup or repeat preparation after reconciling the edits. For offline metadata
preparation, pass the independently confirmed stable tag to `just update-version "$TAG" --previous-release "$PREVIOUS_TAG"`. To deliberately change the
citation date, use `just update-version "$TAG" --date YYYY-MM-DD`. If the metadata is ready, rerun `just changelog-release "$TAG"` from the prepared branch.
Once the metadata and generated notes agree, continue with the [release checks](RELEASING.md#15-build-the-dependency-receipts).

### Resolve a conflict with archived notes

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

### Resume after a maintenance merge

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

## Recover the release checks

- If a build fails, restore its prerequisite and [rebuild the dependency receipts](RELEASING.md#15-build-the-dependency-receipts) for the prepared graph.
- If `just release-dependencies` fails, check the locked dependency and supplier versions and the failing receipt. Restore registry access or the receipt as
  appropriate, then [verify the published dependencies](RELEASING.md#16-verify-the-published-dependencies).
  Land any required dependency update before restarting release preparation.
- For a version mismatch, [reconcile the metadata and notes](#recover-metadata-and-notes), then
  [repeat the version check](RELEASING.md#17-check-the-release-version-and-date).

Repeat any earlier checks affected by a correction. Once the dependency and version checks pass,
[run the ordinary tests](RELEASING.md#18-run-the-ordinary-tests).

## Recover the ordinary tests

For a failed or interrupted suite, resolve the failure and [resume the ordinary tests](RELEASING.md#18-run-the-ordinary-tests) on the prepared candidate.
Once they pass, [run the extended property tests](RELEASING.md#19-run-the-extended-property-tests).

## Recover the slow scientific test

For an interrupted run, rerun `just test-slow` on the prepared working tree. For a failed property, retain its name and minimized input or
persisted proptest regression seed. Replay that case on the corrected candidate with its original expected behavior.
Repeat any affected [release checks](RELEASING.md#15-build-the-dependency-receipts) and rerun
[the slow test](RELEASING.md#19-run-the-extended-property-tests) on the corrected candidate.

Once it passes, continue at [acquire release benchmarks](RELEASING.md#110-acquire-release-benchmarks).

## Resume benchmarks or report promotion

For an interrupted measurement with an intact checkpoint, resume the same acquisition.

```bash
just performance-resume
```

For a custom checkpoint, use `just performance-resume "$CHECKPOINT"`. If you selected a custom acquisition owner, restore its absolute path in
`RRT_RELEASE_ACQUISITION`. When the raw payload and envelope already exist in the configured scratch directory, run `just performance-capture --promote`
to freeze them and finish the report. Omit `--promote` to capture only.
Retain the original run, envelope, policy, publication receipt and both SHA-256 assertions.
If scratch is missing, restore the owner's unchanged `run.json`, `evidence.json` and `preparation.json` to the payload,
manifest and preparation paths in `tooling/performance-release.toml`. Compare existing files before restoring.
For a legacy owner containing only the preparation and checkpoint reference, preserve it and verify both against the original checkout.
Set `RRT_RELEASE_ACQUISITION` to a fresh absolute directory before resuming the original checkpoint, and keep that selection for later steps.
Changed workload or source inputs require a newly reviewed acquisition.
[Measurement and retry policy](BENCHMARKING.md#release-acquisition-policy)

Once the recovered report verifies, [update the README from the report](RELEASING.md#111-update-the-readme-from-the-benchmark-report).

### Resume the README update

Use the original promoted report and raw records.
[Preview and apply the README update](RELEASING.md#111-update-the-readme-from-the-benchmark-report) from those inputs.
Once the README matches the report, [stage and commit the candidate](RELEASING.md#112-stage-and-commit-the-candidate).

## Recover the candidate commit

Inspect `git --no-pager status --short` and the latest commit before retrying an interrupted commit. If the candidate commit exists with the intended
files and the working tree is clean, continue at [verify the benchmark evidence](RELEASING.md#113-verify-the-benchmark-evidence).

If the commit was rejected, inspect the staged diff and the reported whitespace or hook failure. For a tracked correction, follow
[candidate correction](#correct-the-candidate-after-acquisition) to determine whether the benchmark evidence can be reused. Stage the reviewed result and
return to the staged diff checks in [stage and commit the candidate](RELEASING.md#112-stage-and-commit-the-candidate).

## Correct the candidate after acquisition

Inspect the paths named by preflight or review. For a correction limited to declared generated outputs, use the original acquisition checkout and retained
records to [regenerate the outputs](#resume-benchmarks-or-report-promotion). Review and commit the corrections, then resume at
[verify the benchmark evidence](RELEASING.md#113-verify-the-benchmark-evidence) on the clean candidate.

For a change to measured source, the harness, or another input bound to the acquisition, preserve the original checkout and owner. Prepare a fresh checkout
with the intended corrections and a fresh external `RRT_RELEASE_ACQUISITION`. Resume at [prepare the release PR](RELEASING.md#step-1-prepare-the-release-pr)
and acquire new benchmark evidence for the corrected inputs.

## Recover the release commit checks

If `just release-preflight` cannot find the acquisition records, check the recorded acquisition path and restore any `RRT_RELEASE_ACQUISITION` override.
Use `just release-status` to locate the handoff for the checked-out commit. Restore missing records from the independent backup and verify their digests.
If preflight reports a difference,
[reconcile the candidate](#correct-the-candidate-after-acquisition).

If `just publish-check` fails, inspect the Cargo diagnostic and confirm the release commit is clean. Restore the failed prerequisite or follow
[candidate correction](#correct-the-candidate-after-acquisition) if the package needs a tracked change.

Resume at the failed check, either [benchmark preflight](RELEASING.md#113-verify-the-benchmark-evidence) or
[the Cargo dry run](RELEASING.md#114-dry-run-cargo-publication). Rerun both checks if the commit changed.
Once both pass for the final commit, continue at [run the security checks](RELEASING.md#115-run-the-security-checks).

## Recover the push gates

For a failure in `just security` or `just ci`, inspect the failing scan or test and resolve the cause. For an incomplete `just review origin/main`, use the
[local CodeRabbit review guidance](../CONTRIBUTING.md#coderabbit-review) to diagnose the base, authentication, or review result.

If a correction changes tracked files, [reconcile the candidate against the acquisition](#correct-the-candidate-after-acquisition), repeat validation,
then run all three gates on the corrected commit. For a transient failure on the same candidate and review base, resume at the affected gate:

- [Security checks](RELEASING.md#115-run-the-security-checks)
- [Local CI](RELEASING.md#116-run-local-ci)
- [Local CodeRabbit review](RELEASING.md#117-review-the-outgoing-changes)

Once all three pass on the final outgoing changes, [push the reviewed branch](RELEASING.md#118-push-the-release-branch).

## Recover the release PR

If a push or PR command was interrupted, compare the remote branch with the reviewed local SHA, then look for an existing PR for that branch and commit.

```bash
git --no-pager rev-parse HEAD
git --no-pager ls-remote origin "refs/heads/release/$TAG"
gh pr list --head "release/$TAG" --base main --state all --json number,state,headRefOid,mergeCommit,url | cat
```

- If the branch and PR are absent, [push the release branch](RELEASING.md#118-push-the-release-branch).
- If the branch matches and the PR is absent, [open the release PR](RELEASING.md#119-open-the-release-pr).
- If the matching PR is open, [wait for required checks and review before merging](RELEASING.md#120-merge-the-release-pr). For a correction,
  inspect the failure and follow [candidate correction](#correct-the-candidate-after-acquisition) and [push-gate recovery](#recover-the-push-gates).
- If the matching PR is merged, use its `mergeCommit.oid` to [check out the release commit](RELEASING.md#21-check-out-the-release-commit).

If a lookup fails, the branch points at an unexpected commit, or the matching PR was closed without merging, inspect the existing state before another write.

## Check out the release commit

If a switch or fast-forward fails, inspect the local checkout and its relationship to `origin/main`. Preserve local edits and commits and use a clean
checkout with access to the reviewed merge commit. If `main` has advanced, set `RELEASE_COMMIT` to the full merge SHA shown on the release PR and switch
to that commit. If GitHub access fails, [restore the release environment](#recover-the-release-environment) first.

```bash
git switch --detach "$RELEASE_COMMIT"
```

With that SHA checked out, resume at the GitHub Actions check in [wait for main CI](RELEASING.md#22-wait-for-ci-on-the-merge-commit).

## Recover signed CI evidence

Set `RELEASE_COMMIT` to the full merge commit SHA shown on the release PR. Inspect the original main-push run and its exact attempt.

```bash
gh run list --workflow ci.yml --event push --branch main --commit "$RELEASE_COMMIT" --json databaseId,attempt,status,conclusion,url | cat
```

Run `just release-dependency-builds` to restore missing local dependency proofs in a fresh checkout.
GitHub retains the signed Cargo artifact for 30 days. Let an eligible pending run finish. A PR run, manual dispatch, or failed-jobs-only rerun cannot supply
complete main-push evidence.

A complete CI rerun produces a new build record. Reuse the retained benchmark acquisition while its provenance still verifies for the candidate.

- **Before native evidence acceptance.** Check the commit-specific handoff for `evidence/acceptance.json` before rerunning CI.
  If no native selection has been saved and the original main-push run can be rerun, use **Re-run all jobs**. Wait for the complete attempt on the same SHA.
  Review the signer, run, attempt, artifact ID and digests in the new evidence. A matching crate checksum establishes that the bytes match.
  The attempt and attestation still have their own identities. Resume at [accept the evidence](RELEASING.md#23-accept-the-signed-evidence).
- **Native evidence accepted, benchmark acceptance pending.** If `evidence/acceptance.json` exists but the top-level `acceptance.json` is missing,
  preserve the native evidence. Restore the original benchmark acquisition or other failed prerequisite, then retry `just release-evidence`
  against the same CI attempt.
- **After both acceptances.** Preserve the [complete commit handoff](#preserve-the-original-signed-evidence) and any later receipts.
  The release recipes recheck the selected attempt and artifact against GitHub. A backup preserves the evidence for audit.
  If the original hosted evidence is unavailable or the attempt
  has changed, pause at the affected release substep for maintainer reconciliation. Keep any existing tag and draft with the original selection. If access
  is restored and the accepted attempt verifies, return to the interrupted substep in [publish after merge](RELEASING.md#step-2-publish-after-the-pr-is-merged).

If the original run can no longer be completed and no evidence has been accepted, use a newly reviewed release commit and follow
[candidate correction](#correct-the-candidate-after-acquisition) for any effects on the benchmark inputs. Resume at
[wait for main CI](RELEASING.md#22-wait-for-ci-on-the-merge-commit) for the new merge SHA.

### Preserve the original signed evidence

Use the ZIP retained by `just release-evidence`. For a fresh copy, open the accepted CI run and download `release-evidence-<run>-<attempt>` from **Artifacts**.
The ZIP contains the `.crate`, the signed `validation.json` manifest with the crate checksum, and `validation.sigstore.json`.
Compare the ZIP’s SHA-256 with `artifact.digest` in `evidence/selection.json`.
If download or checksum verification fails, [inspect the original artifact and attempt](#recover-signed-ci-evidence) before tagging.

Copy the complete commit directory printed by `just release-status` to independent storage. Preserve its relative paths, including the native ZIP,
`evidence/selection.json`, `evidence/acceptance.json`, and the candidate’s top-level `acceptance.json` and `policy.json`.
Keep the original benchmark acquisition, raw samples, and acquisition and publication digests with their own provenance.

Once the [independent backup](RELEASING.md#24-back-up-the-accepted-evidence) verifies, [create the annotated tag](RELEASING.md#25-create-the-annotated-tag).
If a tag already exists, [reconcile it](#reconcile-the-tag-push) first.

## Reconcile the tag push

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

## Recover draft preparation

Set `RELEASE_COMMIT` to the full reviewed merge SHA. Locate the original tag-push run by its workflow, tag, and commit.

```bash
gh run list --workflow prepare-release.yml --event push --branch "$TAG" --commit "$RELEASE_COMMIT" --json databaseId,attempt,status,conclusion,url | cat
```

If the runtime download fails, the original `prepare` job sets aside partial files and retries the same authenticated artifact ID and digest.
A successful retry continues with the verified handoff in attempt one. If setup still fails before the writer starts, keep the original tag, run ID,
runtime and handoff artifact IDs and digests, and job logs. Check the attempt-one steps and repository audit history for any writer or draft for that tag.
Hold creation for manual reconciliation. RRT requires the original writer journal for later same-tag recovery.
[Original writer recovery contract][draft-recovery]

For a failed writer, retain the original handoff, journal and captured target. Inspect the exact release ID after any uncertain write. Use the
[authenticated draft recovery procedure][draft-recovery] to identify the existing draft.

- If the original tag-push attempt succeeded and its receipt verifies, [stage the assets](RELEASING.md#28-stage-the-crate-and-benchmark-archive).
- If the original writer lost the creation response, independently confirm the original draft ID and retain the original successful verification,
  handoff and writer journal. Run `just release-stage --recover-draft "$WRITER_RUN_ID" "$ORIGINAL_RELEASE_ID"`, then `just release-benchmarks "$TAG"`.
  After benchmark verification, pass the same `--recover-draft` arguments to `release-review` and `release-publish`.
  Hold staging if the original provider records or draft identity cannot be verified.

## Recover staging and inspect the draft

Retry staging from the original checkout and handoff. If the original writer succeeded, run `just release-stage`.
For a recovered draft, repeat `just release-stage --recover-draft "$WRITER_RUN_ID" "$ORIGINAL_RELEASE_ID"` with the same IDs.
The journal reuses verified assets by their original IDs and resumes missing attachments.
The launcher selects the checkout's pinned uv and reopens its locked controller under `../release-handoffs/.controllers/` in each new shell.
If the dependency digest differs, preserve the original journal and draft. Verify the dependency identities before retrying.
Conflicting asset bytes or a different draft ID require reconciliation. Preserve the original preparation receipt and journal after an uncertain draft creation.
[Authenticated draft recovery][draft-recovery]

Once the staged inventory matches, [verify the staged benchmarks](RELEASING.md#29-verify-the-staged-benchmarks).

### Recover the benchmark dispatch

For an interrupted benchmark dispatch, reopen the original run with `just release-benchmarks "$TAG"`.
If the response was lost, identify the original attempt-one run and complete `just release-benchmarks "$TAG" --recover-run "$RUN_ID"`.
Its retained input record must match the local journal.

If `fetch` or `confirm-draft` failed solely because GitHub read retries were exhausted, use the ID from that receipt.

```bash
just release-benchmarks "$TAG" --resume-fetch "$RUN_ID"
```

RRT checks the original transfer and every failed attempt before requesting a full rerun of the same workflow run.
Set `ATTEMPT` to the attempt number in RRT's confirmation or inspection URL. GitHub can still show the previous failed attempt under the same run ID.

```bash
gh run view "$RUN_ID" --repo acgetchell/la-stack --attempt "$ATTEMPT" --json attempt,status,conclusion
```

If the requested attempt is still pending or not yet visible, wait and repeat only the status query.
Continue only when that attempt reports `completed` and `success`.
Avoid manual reruns and new dispatches. If proof is missing, the outcome is uncertain or another gate failed, keep the draft unpublished
and reconcile the original run, transfer and receipt.
After the original transfer verifies, [inspect the captured draft](RELEASING.md#210-inspect-the-draft).

### Inspect the draft asset digests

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

## Recover GitHub publication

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
  acceptance. For a setup failure or failed receipt upload, use the [original event recovery procedure](#recover-the-published-event-receipt).
  After successful verification, [confirm the publisher registration](RELEASING.md#214-confirm-trusted-publishing) before dispatching.
  If a dispatch already exists,
  [inspect that dispatch](#recover-cratesio-publication) to resume from its current state.
- If the release ID or inventory conflicts, preserve the records and hold for maintainer reconciliation.

## Recover the published-event receipt

Inspect attempt one before reproducing the crate. The run must have completed with conclusion `failure` in one of two ways.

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

## Recover crates.io publication

RRT 0.3.7 diagnostics about a missing publication or published-event receipt refer to “Step 2.5”.
In this guide, [publish the GitHub release in step 2.12](RELEASING.md#212-publish-the-github-release) and
[verify its event receipt in step 2.13](RELEASING.md#213-verify-the-published-github-release).

- **No dispatch.** Once the original event receipt and publisher registration verify, [dispatch the workflow](RELEASING.md#215-dispatch-the-cratesio-workflow).
- **Dispatch response lost.** Use the request journal in the commit-specific handoff. The first request uses `dispatch.json`. A replacement after
  failed verification uses `dispatch-after-<failed-run-id>.json`. Match the attempt-one `publish-crates` run and its registry dispatch input artifact
  to that request, then resume with `just release-upload "$TAG"`. Hold for reconciliation if the match is ambiguous.
- **Pending approval.** Run `just release-upload "$TAG"` to reopen the original deployment, then
  [approve the verified attempt](RELEASING.md#216-approve-the-cratesio-deployment).
- **Upload in progress.** [Wait for the approved run to finish](RELEASING.md#217-wait-for-the-crate-upload).
- **Uncertain upload.** Run `just release-registry "$TAG" --expect present`. If present,
  [verify the registry checksum](RELEASING.md#218-verify-the-registry-checksum).
  A match completes verification without a second upload. A mismatch requires reconciliation.
- **Stopped publisher, confirmed absent.** Check the original run, then use `just release-registry "$TAG" --expect absent && gh run rerun "$REGISTRY_RUN_ID"`.
  Rerun all jobs so verification and deployment approval belong to the same attempt.
- **Verification failed and publishing was skipped on every attempt.** After restoring the prerequisites, run `just release-upload "$TAG" "$FAILED_RUN_ID"`.
  RRT checks registry absence and the complete run history before permitting a new dispatch.

## Recover downstream verification

If the registry checksum agrees and the fresh consumer check failed, keep the diagnostic and verify the exact crate pin and supported Rust toolchain.
After resolving a local tool or registry access failure, resume at the fresh Cargo consumer commands in
[test the published crate](RELEASING.md#219-test-the-published-crate). If the verified package fails in a supported fresh consumer, retain the diagnostic
and prepare the correction under a new version.

If the consumer check already passed, keep its result and [verify the Zenodo record](RELEASING.md#220-verify-zenodo-and-close-the-tracker).
Check for the version under the concept DOI in `CITATION.cff`. Leave the release tracker open while the version record is missing or incorrect.

## Configure or verify Trusted Publishing

Follow the current [crates.io setup requirements](https://crates.io/docs/trusted-publishing).
Trusted Publishing requires an already-published crate and crate ownership;
initial publication uses an API token. `la-stack` already exists, so no throwaway
version or initial upload is needed. As its owner, verify this exact identity
under the crate's Settings → Trusted Publishing and register it if missing:

| Field | Value |
| --- | --- |
| Repository owner | `acgetchell` |
| Repository name | `la-stack` |
| Workflow filename | `publish-crates.yml` |
| Environment | `crates-io` |

For initial setup, create GitHub's `crates-io` environment with required maintainer reviewers,
administrator bypass disabled, and selected deployment tags matching `v*` only
(no branches). The `.github/settings/crates-io-environment.json` payload names
`acgetchell` (user ID 434849) as the required reviewer and permits that maintainer
to approve their own deployment; self-review prevention needs another eligible
reviewer. `.github/settings/crates-io-tags.json` declares the tag restriction.
The stable-tag and reviewed-commit
gates still apply after deployment approval. Add the `rust-lang/crates-io-auth-action`
commit pin used by [`publish-crates.yml`](../.github/workflows/publish-crates.yml)
from `.github/settings/actions-selected.json` to the live selected-action
allowlist, preserving newer entries. Update the pin through a reviewed dependency
PR and reconcile the allowlist together. The CI signer, draft preparation, published-event verifier and registry publisher
all require maintainer review for dependency changes. Do not add a long-lived
`CARGO_REGISTRY_TOKEN` secret.

Workflow YAML and settings payloads do not apply account configuration. Before each release,
verify the actual crates.io publisher identity and GitHub environment reviewers/tag
policy, allowlist and permissions. Record that evidence in the current release's
tracking issue or release PR. Re-read live settings before changing them.
Validate the source with `just lint-config`, `just python-ci`, `just markdown-ci`
and `just doc-check`; PR tests use simulated providers and never upload crates.
Native CI and successful approved publication remain separate rollout evidence.
Once the registration and environment are correct, [dispatch the crates.io workflow](RELEASING.md#215-dispatch-the-cratesio-workflow).

[draft-recovery]: https://github.com/acgetchell/research-repo-tools/blob/v0.3.7/docs/PREPARING_DRAFTS.md#retry-and-recovery
[rrt-notes]: https://github.com/acgetchell/research-repo-tools/blob/v0.3.7/docs/GENERATING_CHANGELOGS.md#preserving-published-notes-when-changing-renderers
