---
name: run-agent-lanes
description: Coordinate several agents working in parallel on this repository - one worktree and branch per lane, a BRIEF and per-lane STATE/REPORT files, what every brief must forbid (pushing, changelog edits, pattern kills, full batteries), the joint review when lanes return, and model-quota fallback. Use when splitting a task across subagents or when resuming someone else's lanes after a restart.
---

# Run agent lanes

## Layout

```
<work-root>/<topic>/BRIEF.md            # the shared brief: goal, base commit, what each lane owns, the guards
<work-root>/<topic>/<lane>/wt           # that lane's worktree (prepare-worktree), branch <topic>-<lane>
<work-root>/<topic>/<lane>/STATE.md     # kept current by the lane; a restart starts here
<work-root>/<topic>/<lane>/REPORT.md    # the lane's final report, saved by the coordinator too
```

Work roots live on the scratch disk, never on the input-data disk (the site's local notes name
both). Scratch is wiped from time to time, so anything worth keeping is a commit on a branch or a
patch file, not a note in a worktree (`git worktree remove --force` deletes untracked files).

## The brief must say

- The base commit, and that each lane works in **its own worktree and branch** and never commits
  to the release branch (`prepare-worktree`).
- **No `git push`**; a push request from the owner covers only what it names.
- **Do not touch `docs/CHANGELOG.md`** (`write-changelog`); the coordinator strips such hunks.
- **Kill only PIDs you started** (keep a pid file); never `pkill -f` a pattern
  (`wait-for-background-jobs`).
- GPU: take the lock, cap `-N`, nothing heavy while a battery runs (`share-gpu`).
- Validation scope: `battery.py --only`/smoke only, no full run, no REFMAC check, never the
  held-out set (`run-battery`).
- For work on methods other programs implement: the policy in AGENTS.md "Other programs".
- No sample identities in code, comments, commits, branch names or reports that leave the machine;
  private-arm names stay in the lane directory.
- Report format: short, top-3 selections per goal, metrics in the order of `judge-battery-results`;
  never report a negative result of a test that did not run.
- Keep redundancy: when a specialist lane is added, do not strip the topic from the others. Keep
  the coordinator a coordinator - lanes do the work, the coordinator integrates.

## When lanes return

1. Collect **every** report first; one joint review (likely benefit vs unlikely, Ockham's razor:
   complexity without matching gain is rejected) before any follow-up lane or merge.
2. Integrate on one integration branch, build it, run the pooled validation once.
3. Report "ready to push: <commits>" and wait.

## Quotas and restarts

- If an agent stops on a usage limit, respawn it on another model with its branch, worktree and
  STATE/REPORT paths, and say so in the next update.
- Estimate in **agent hours**; the limits are build time, the GPU queue and validation runs, not
  typing.
- After a restart, read every lane's STATE.md before redoing anything.
