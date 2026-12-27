---
name: prepare-worktree
description: Give an agent or a side branch its own git worktree and build tree without breaking the main build or anyone else's - dependency reuse that is safe, the CUDA host-compiler toolset, build parallelism on a shared box, and the stale-object trap after copying a build. Use whenever work needs a second checkout or a second build directory, or when "No rule to make target _deps/..." or a C++17 error inside a .cu file appears.
---

# Build in a worktree

## Rule

When more than one agent changes or builds code, each one takes **its own worktree and its own
branch** off the base the coordinator names, and commits only there. A shared checkout's index is
shared too: `git add <path>` + `git commit` commits everything anyone else staged. Never commit to
the release branch itself; the coordinator merges.

```
git worktree add <work-root>/<topic>/wt -b <branch> <base>
```

Work roots are site-specific: a scratch disk, never the input-data disk; the site's local notes
name it. A measure-only task needs no worktree at all.

## Configure and build

`scripts/build_wt.sh <worktree> [target]` does the safe thing; read it before changing it. The
points it encodes:

1. **Private dependency tree, shared sources.** `-DFETCHCONTENT_BASE_DIR=<wt>/build/_deps` plus one
   `-DFETCHCONTENT_SOURCE_DIR_<NAME>=<main build>/_deps/<name>-src` per already-downloaded
   dependency (name upper-cased, `-` -> `_`; Ceres' abseil is nested inside `ceres-src`). Never
   point `FETCHCONTENT_BASE_DIR` at another build's `_deps`: the configure rewrites that tree's
   build rules and every later build there dies with `No rule to make target '_deps/...'`; the
   repair is a full dependency rebuild.
2. **CI flags**: `-DCMAKE_CXX_FLAGS=-march=x86-64-v3 -DCMAKE_C_FLAGS=-march=x86-64-v3` on x86
   Linux, so the binary is comparable with batteries and CI (AGENTS.md "Build").
3. **CUDA host compiler.** With `JFJOCH_USE_CUDA=ON` the SCL toolset the build was configured for
   must be active **in the same shell command** as the build (`bash -c 'source
   /opt/rh/gcc-toolset-13/enable && cmake --build ...'`); tool shells do not keep state between
   calls. Symptom when it is missing: any `.cu` compile failing over the C++ dialect or a C++17
   feature (`std::optional`, `is_signed_v`, "CUB requires at least C++17"). Incremental builds hide
   it until a reconfigure or a touched CUDA-reachable header forces the `.cu` units to rebuild.
4. **Parallelism**: `-j 2..4` (at most 8) and `nice` when others build or measure on the box; two
   concurrent `cmake --build` in the **same** build dir corrupt each other.

## Traps

- **Seeding by copying a build tree** (`cp -a other/build wt/build`) pins `CMAKE_HOME_DIRECTORY`,
  `CMAKE_CACHEFILE_DIR` and every `_deps/*-subbuild` cache to the old paths; `make` then quietly
  relinks nothing and the "new" binary carries the old code. If you must copy, rewrite the old path
  in every `CMakeCache.txt` under the copy and reconfigure; then **prove the binary changed**
  (mtime after the source, or a string you added) before trusting any result from it.
- Do not relink a binary a running battery or benchmark is executing (`ETXTBSY`, or worse, a
  half-written binary).
- A backgrounded `cmake --build ... ; echo EXIT=$?; tail log` reports the **tail's** exit code.
  Read the log, not the notification (`wait-for-background-jobs`).
- A newly added `broker/gen/model` source needs `cmake .` (directory scan at configure time).
- `git worktree remove --force` deletes untracked files - copy notes and patches out first.

## Clean up

Remove the worktree and its build when the branch has landed or been dropped; report the branch
name and hash to the coordinator, never push.
