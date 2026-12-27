---
name: wait-for-background-jobs
description: Wait for, poll and clean up long-running jobs (builds, batteries, rugnux runs) from an agent shell without leaking stuck loops or killing the wrong process - marker files instead of pgrep patterns, scripts instead of inline bash -c, PID-only kills, and the exit-code and cwd traps. Use before writing any wait loop, poller or kill command.
---

# Wait for background jobs

The rules are short; apply them before writing the wait, not after.

## Rule 1: never wait on a process pattern

```bash
# WRONG - the waiter's own command line contains the pattern, so pgrep -f always matches
until ! pgrep -f "cmake --build build" >/dev/null; do sleep 15; done

# RIGHT - wait on a FILE the finished job writes
while [ ! -f "$WORK/DONE" ]; do sleep 60; done
```

- Make each step write a marker (`DONE`, `results.json`, a last log line) and wait on that.
- Put queues in a **script file**, not an inline `bash -c '...'`: the script's cmdline is just its
  path. Make each step **skip-if-done** so a killed queue can simply be relaunched.
- If a process wait is unavoidable, wait on a **PID captured at launch** (`kill -0 "$pid"`), or on
  the real workers (`pgrep -x cc1plus`), never on a string that is also in your own command.

## Rule 2: a backgrounded job needs no poller

A job launched in the background re-invokes the agent when it exits; that notification is the
wake-up. A `sleep N; tail log` turn per poll buys nothing and leaks a shell and a timer each time.
If a progress peek is wanted, take one cheap `tail` in a turn already being spent.

## Rule 3: kill by PID only

- Keep a pid file for everything you start; kill those PIDs. `pkill -f <pattern>`
  also matches other lanes' processes and the calling shell itself (its argv contains the pattern).
- A cleanup loop over `/proc/*/cmdline` must skip `$$` and `$PPID`, or it kills itself mid-script.
- Anything that must outlive the shell: `setsid ... &` + `disown`.

## Reading process state correctly

- `/proc/<pid>/cmdline` is NUL-separated: `tr '\0' ' ' < /proc/$p/cmdline` before grepping. `ps`
  truncates long `eval` bodies, hiding the very pattern you look for.
- `ps` shows the whole compound command, including parts that finished; a shell that looks like a
  stuck `until` may be running a live job. Check for live children before calling anything stuck,
  and read the script it names. "Childless" is not "idle": a sleeping timer has a `sleep` child.
- A real leak looks like `eval 'sleep N; tail ...'` with no work after it, belonging to an agent
  that already delivered. Those are safe to kill, by PID.

## Two more traps

- `cmd > log 2>&1; echo EXIT=$?; tail log` in the background reports the **tail's** exit code
  (0). Read the log for the failure, not the notification's status.
- The shell's cwd can drift between tool calls (or be reset). Use absolute paths for builds and
  runs, and verify the artefact (object newer than source, binary mtime) rather than trusting that
  the command "ran".
