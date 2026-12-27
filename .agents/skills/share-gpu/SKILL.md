---
name: share-gpu
description: Run rugnux, CUDA tests or benchmarks on a workstation whose GPU is shared with other agents and with running batteries - the GPU lock, CPU-only runs that need no lock, thread caps, how to tell who holds the lock, what an out-of-memory run does, and what must wait for a battery's done marker. Use before launching any GPU job, when CUDA reports out of memory, or when a run seems to bypass the lock.
---

# Share the GPU

## Before launching

1. **Is a battery or timing run going?** Check the runs root (`battery.py list`, the site's
   `night*.sh`-style drivers, `nvidia-smi`). While one runs, only light read-only work is allowed;
   builds, rugnux runs, tests, heavy copies wait for its done marker, and anything you schedule
   starts after that marker (`wait-for-background-jobs`).
2. **Does the job need the card?** Scale/merge questions do not: `CUDA_VISIBLE_DEVICES="" rugnux
   --mode scale <set>_process.h5 -S <sg> --report-resolution <lo>,<hi>` re-runs the whole
   scale/merge on CPU in seconds to minutes with no lock (`bisect-rugnux-regression`). Without the
   empty device list `--mode scale` on rotation data runs on the GPU like everything else.
3. **Take the lock** for any GPU run: the site's wrapper (`gpulock` in the battery site config,
   typically `flock <gpu lock file> <command>`; `battery.py run --gpulock` takes it per set).
   CPU-build or `CUDA_VISIBLE_DEVICES=""` runs take the site's CPU lock instead, never the GPU one,
   which would queue GPU jobs behind them. The lock files are named in the site's local notes. One run per hold; for an ABAB timing
   session hold the lock once around the whole session (`docs/RUGNUX_BENCHMARKING.md` "The GPU lock").
4. **Cap the footprint**: GPU memory scales with `-N`; with several agents active keep `-N <= 6`
   and builds at `-j <= 8`.

## Out of memory

- Current binaries fail fast on a CUDA allocation fault; a dead job is a capacity problem of the
  shared card, not someone's rule violation. Requeue behind the lock with fewer concurrent jobs.
- Never answer a user's GPU OOM with `--no-gpu`: the fix is the memory policy (fewer slots, budget
  decided up front, automatic CPU fallback only when the footprint clearly exceeds the card), CPU
  is the last resort, and host-memory spill is never acceptable.

## Who holds the lock?

The wrapper `exec`s the program, so `ps` shows a running rugnux with its driver script as parent,
never the lock. Look at the open file descriptors instead: `ls -l /proc/<pid>/fd | grep lock`.
Verify before acting on a reading that implies someone else broke a rule. The slot count of the lock is shared
infrastructure: ask before changing it.

## Kill only what you started

Record PIDs you launch; never `pkill -f <pattern>` (it matches other lanes' processes and the
caller's own shell). See `wait-for-background-jobs`.
