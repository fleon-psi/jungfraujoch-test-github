---
name: bisect-rugnux-regression
description: Find which commit or setting caused a rugnux quality or speed regression between two builds - interleaved build ladders, the CPU-only `--mode scale` re-merge instrument, binary fingerprinting, and the traps (stale RUGNUX_GIT hash, page cache, -march flags, rsync mtimes, --no-merge) that produce false culprits. Use when a battery compare, a timing or a user report says "it got worse since".
---

# Bisect a rugnux regression

## 0. Is it real?

- **Quality:** `battery.py compare A B --rerun-changed` first (`run-battery`). A set that moves
  again under A's own binary is noise, not a regression. Then `judge-battery-results` for the
  single-set traps (bistable two-pass loop, last-shell CC1/2).
- **Speed:** a battery total is not a timing. Follow `docs/RUGNUX_BENCHMARKING.md` "Taking timings
  that mean something": ABAB interleaved on 2-3 sets, quiet machine, cache state stated. The page
  cache alone can nearly double a battery's total with identical results. The free diagnostic: a cold
  read slows only the first pass, a real regression slows both passes (compare the two
  `Integration` steps in the log).

## 1. Pick the cheapest instrument that can see the change

| question is about | instrument |
|---|---|
| scaling, merging, surfaces, error model, outliers, partiality divisor | `CUDA_VISIBLE_DEVICES="" rugnux --mode scale <set>_process.h5 -S <sg> --report-resolution <lo>,<hi>`: re-runs the whole scale/merge on CPU in 5-100 s per set, no GPU lock, reproduces the full run's merge to a handful of observations. **Pin `-S` and the resolution** or it merges in P1 and the numbers mean nothing. It cannot re-run the space-group search, indexing, geometry or the two-pass loop. |
| indexing, lattice, beam centre, geometry, spot finding, space-group search | full `rugnux` runs on the affected sets (`--only`) |
| one kernel's speed | the `[benchmark]`-tagged `jfjoch_test` cases (cache-independent) |

Both passes' files are available: `<set>_process.h5` (refined geometry) and `<set>_01_process.h5`
(header geometry).

## 2. Build the ladder honestly

- One build directory per commit or **fingerprint every binary** (`md5sum`, size) before timing or
  scoring. Two ladder points that come out byte-identical are one point.
- `RUGNUX_GIT` in `p_report.txt` is set at **configure** time, so two arms built in the same build
  dir carry the same stale hash. Verify an arm by a behavioural diff on shared sets, not by the hash.
- Syncing sources with `rsync -a` gives files the commit's old mtime and `make` rebuilds nothing;
  use `--checksum` without `-t`, or separate worktrees (`prepare-worktree`).
- Build every arm with the **same flags**, and the CI flags (`-march=x86-64-v3`) when comparing
  with a battery baseline: a plain Release build and a v3 build flip marginal rows (a decision that
  flips with the flags is itself a defect to fix at the core, not to average away).
- Interleave and order-alternate the runs, 2-3 reps, record exit codes: a crashed run otherwise
  enters the table as a fast one.

## 3. Interpret

- Attribute by the ladder, never by a profile of two unmatched runs; only structural facts
  (a symbol present in one arm, absent in the other) survive an unmatched profile.
- `--no-merge` switches off scaling **and** the geometry post-refinement; "post-refinement committed
  no geometry change" under it means nothing ran. Trim output with `--no-export-unmerged` instead.
- For stills, add a two-run / dark-dark consistency or difference-map check; single-merge R-free
  does not see a loss of difference signal.
- Report the culprit commit, the measured size of the effect with its noise floor, and what was
  ruled out.
