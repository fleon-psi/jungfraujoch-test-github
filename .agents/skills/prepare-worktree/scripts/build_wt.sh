#!/bin/bash
# Build a target in a git worktree WITHOUT touching the main build tree.
#
# Why not -DFETCHCONTENT_BASE_DIR=<main>/_deps: that does not merely share the downloaded
# sources, it makes the worktree's configure regenerate the BUILD RULES inside the main tree's
# _deps, pointing them at the worktree. The main build then dies with
#     gmake[3]: *** No rule to make target '_deps/spdlog-build/CMakeFiles/spdlog.dir/depend'
# and everyone on the box is blocked until it is reconfigured (a full dependency rebuild).
#
# The safe saving: a PRIVATE base dir (own build rules) and FETCHCONTENT_SOURCE_DIR_<NAME> for every
# dependency the main build already downloaded, so nothing is re-fetched and nothing outside this
# worktree is written.
#
# Usage: build_wt.sh <worktree-dir> [target]        (default target: rugnux)
# Env:   JFJOCH_MAIN_BUILD  build dir whose _deps/*-src are reused (default: <repo>/build)
#        JFJOCH_TOOLSET     SCL enable script to source first (default: /opt/rh/gcc-toolset-13/enable if present)
#        JFJOCH_JOBS        parallelism (default 4; keep <= 8 on a shared box)
#        JFJOCH_CMAKE_EXTRA extra configure args (e.g. -DJFJOCH_USE_CUDA=OFF)
set -e

W=${1:?usage: build_wt.sh <worktree-dir> [target]}
TARGET=${2:-rugnux}
JOBS=${JFJOCH_JOBS:-4}
MAIN_BUILD=${JFJOCH_MAIN_BUILD:-$(git -C "$W" rev-parse --path-format=absolute --git-common-dir | xargs dirname)/build}
TOOLSET=${JFJOCH_TOOLSET:-/opt/rh/gcc-toolset-13/enable}
[ -r "$TOOLSET" ] && source "$TOOLSET"

SRC_ARGS=()
for d in "$MAIN_BUILD"/_deps/*-src; do
    [ -d "$d" ] || continue
    name=$(basename "$d" -src)
    upper=$(echo "$name" | tr '[:lower:]-' '[:upper:]_')
    SRC_ARGS+=("-DFETCHCONTENT_SOURCE_DIR_${upper}=$d")
done
# Ceres populates abseil INSIDE its source dir; point at the copy the main build has, so a
# worktree configure does not extract into the shared ceres-src (two configures would collide).
if [ -d "$MAIN_BUILD/_deps/ceres-src/third_party/abseil-cpp" ]; then
    SRC_ARGS+=("-DFETCHCONTENT_SOURCE_DIR_ABSEIL=$MAIN_BUILD/_deps/ceres-src/third_party/abseil-cpp")
fi

mkdir -p "$W/build"
cd "$W/build"
cmake -DCMAKE_BUILD_TYPE=Release \
      -DFETCHCONTENT_BASE_DIR="$W/build/_deps" \
      "${SRC_ARGS[@]}" \
      -DCMAKE_CXX_FLAGS="-march=x86-64-v3" -DCMAKE_C_FLAGS="-march=x86-64-v3" \
      ${JFJOCH_CMAKE_EXTRA:-} \
      "$W" > cmake.log 2>&1
echo "CONFIGURED $W/build"
nice cmake --build . --target "$TARGET" -j "$JOBS" > build.log 2>&1
echo "BUILT $TARGET -> $(ls -la --time-style=+%F_%T "$W/build/$TARGET/$TARGET" 2>/dev/null || echo 'see build.log')"
