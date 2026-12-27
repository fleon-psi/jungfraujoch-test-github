---
name: heldout-battery
description: Run the rugnux held-out battery (1,428 public PDB datasets kept apart from development) on a release candidate, branch, tag or commit, and report the number of RIGHT sets. Only the instance assigned to it, on the machine that holds the data, runs or reads it; this separation from development is the design of the test, so no other session runs, polls or reads it. Use when the maintainer asks to run, resume, stop, check or report the held-out battery or held-out set. Not for the normal battery (run-battery).
---

# Held-out battery

`docs/HELDOUT_TEST_DATA.md` says what the collection is and why there are no per-dataset results.

**The protocol.** No per-dataset information reaches development. Only when this instance finds a
serious problem does it write a general brief about it; a development instance reproduces the problem
in simulation and fixes it there (clean room). The one fix made here is to a format reader. The battery
is run rarely, which is a further protection against tuning to it.

**Are you the assigned instance?** The separation from development is what makes this a held-out
test, so the data, the set list, the pinned harness and `run_heldout.sh` exist on one machine only and
are not in the repository; their folder is in that site's local notes. A session without them is not
the assigned instance and stops here: it does not look for them, reach them over SSH or through another
agent, or ask for a subset to be rerun. A development session that wants a held-out run asks the
maintainer, who names a commit that is already on origin; what comes back is the RIGHT count only.

## Running it

```
run_heldout.sh <branch of origin | tag | commit>
run_heldout.sh stop
```

It fetches origin, builds that commit in its own worktree (CUDA, `-march=x86-64-v3`), runs the whole
list with one shard per card, and ends with one line, also kept in `results/<commit>.txt`:

```
rugnux <version> <commit>, <date>: RIGHT <n> / 1428 (<share> %); <m> run(s) timed out
```

- **Start it only when the maintainer asks for a held-out run**, on the commit they name. It takes every
  card for about half a day, and CI shares the machine: check `nvidia-smi` and for a running CI job first.
- The work is detached. The display can be ended at any time; the same command shows it again. From an
  agent, start it with a short timeout, then wait for `results/<commit>.txt` or a FAILED line in
  `log/current` (`wait-for-background-jobs`).
- The same command after a stop or a reboot runs only the missing sets of that commit. If the branch has
  moved since, give the commit hash, or it starts a new run.
- Sets that ran out of GPU memory are run again by the script (up to three attempts), as CI may have held
  the card. One that still fails on idle cards is a result of rugnux and is not RIGHT. A timeout (1 h) is
  not run again.
- INCOMPLETE means some sets have no result: start the script again. Never quote a count from an
  incomplete run.

## Reporting it

- **Report the RIGHT count and the total, nothing else**, next to the count of an earlier run when a
  comparison is wanted. The published reference is in `docs/HELDOUT_TEST_DATA.md`.
- Which sets failed, or moved between two runs, stays on that machine with the per-set files: it goes
  into no reply, commit, memory or message to another session, not even as a hint.
- Never run a subset of the list to check a fix. Test the script itself on the public standard sets only.
- Look into the failures only when the maintainer asks, and report in general terms only:
  mechanisms with counts, never a set, a code location, a threshold or a fix. A serious problem goes to
  development as such a general brief, never as a fix made here.
- **Format readers are the exception.** When rugnux fails to read an input, this instance may fix the
  reader itself. Every other rule on this page holds for that work too: no subset rerun of the list, and
  nothing about which sets were affected leaves the machine.

## What must stay fixed

Counts compare only while these do not change. Change them only when the maintainer asks, and say that
older counts no longer compare:

- the list of scored sets (never take a set out because rugnux fails on it), and the manifest with their
  inputs and deposited references;
- the pinned harness, which is not the one of the commit under test;
- the options in `run_heldout.sh` (`--model`, `--no-refine`, `-N 12`, the REFMAC 0-cycle check) and the
  definition of RIGHT: the harness verdict is pass, and REFMAC's R-free against our data, on the depositor's
  free set, is at most 0.02 above the one against the deposited data.
