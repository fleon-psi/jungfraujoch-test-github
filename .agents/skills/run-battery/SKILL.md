---
name: run-battery
description: Run the rugnux validation battery on a code change - which sets or tier to run, how to build the binary it needs, how to compare against the persisted baseline, and what must not run while a battery is running. Use before claiming a rugnux change is validated, or when asked to "run the battery", "smoke tier", "--only", or "compare runs".
---

# Run the battery

The canonical runner is `tools/battery/battery.py`; its guide is `tools/battery/README.md`
(arms, tiers, site config, run directory, `results.json`, report, protocol). This skill is the
short path through it plus its traps. Do not write or revive ad-hoc runners.

## 1. Decide the scope before anything runs

- A change that plausibly moves merged results gets the sets it touches (`--only a,b,c`) plus the
  smoke tier. Nothing else, unless the owner asks.
- A **full run** (no `--only`/`--tier`) and the REFMAC check (`--model-check`) need the owner's
  explicit go-ahead. The held-out battery belongs to the instance assigned to it and is, by
  design, not run from a development machine or by any agent of a development session
  (`docs/HELDOUT_TEST_DATA.md`).
- Check nothing is already running: a timed battery on the box makes both its timings and yours
  meaningless. While one runs, only light read-only work; builds, runs, tests, copies wait for its
  done marker (see `share-gpu`).

## 2. Build the binary the battery will run

- The CLI binary is `build*/rugnux/rugnux`. Any `build*/tools/rugnux` is a stale leftover of an old
  layout; delete it or never point at it.
- Build with the CI flags (`-march=x86-64-v3` on x86 Linux, see AGENTS.md "Build") when the run will
  be compared with a baseline built that way; a plain Release build can flip marginal decisions.
- After the build, confirm the binary really changed (mtime newer than the source, or a string you
  added) before trusting any "identical" result.
- In an agent worktree, build with `prepare-worktree`; never relink a binary a running battery uses
  (`ETXTBSY`).

## 3. Run

```
B=tools/battery/battery.py; R=build/rugnux/rugnux
$B run --rugnux $R --only <set,set>            # named sets
$B run --rugnux $R --tier smoke                # readers, symmetry classes, known hard cases
$B run --rugnux $R --tier ci                   # the regression tier CI runs
$B run --rugnux $R --gpulock                   # when others share the GPU (timing then not a reference)
$B list                                        # runs, state, baselines
```

Every run is a persisted, read-only directory with the binary copy, manifest and `results.json`;
`$B table RUN` reprints its table. The site config (`--site`, default documented in the README)
names the data roots, the runs root, the GPU lock command and the baselines.

## 4. Compare, never remember

```
$B compare BASELINE RUN                        # rows that moved beyond the noise thresholds
$B compare BASELINE RUN --rerun-changed        # rerun changed sets with the baseline's saved binary
```

- Compare against the **persisted baseline** named in the site config, never against a number from
  an earlier session or chat.
- `--rerun-changed` separates a real change from nondeterminism: a set that moves again under the
  same binary is noise.
- Keep the manifests unchanged between the two runs you compare; a manifest change is its own
  commit and a re-run of the baseline.
- Pool fixes: one full run on a branch carrying several fixes, not one per fix.

Then read the result with `judge-battery-results`. For a timing question, `docs/RUGNUX_BENCHMARKING.md`
"Taking timings that mean something" is the rule book: a battery's total time is not a performance
signal.

## Private arm

Its names, paths and values never enter the repository, a commit message, or a public report.
