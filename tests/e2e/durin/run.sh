#!/bin/bash
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
#
# Do the XDS read plugins - Durin and our own - return what the Jungfraujoch writer put in the file?
# No XDS is involved: check_plugin calls the plugin the way XDS does. Every pixel of every frame and the
# header are compared. Exit code 0 when every case ends as listed below, 1 otherwise.
#
#   run.sh <build dir> [work dir]      (work dir: about 760 MB, default <build dir>/tests/durin_test)
#
# The build needs the targets jfjoch_plugin_test_files and jfjoch_xds_plugin; the machine git, make, g++
# and HDF5 (Ubuntu: libhdf5-dev), for Durin.
set -uo pipefail

[ $# -ge 1 ] || { echo "Usage: $0 <build dir> [work dir]"; exit 2; }
HERE=$(cd "$(dirname "$0")" && pwd)
BUILD=$(cd "$1" && pwd) || exit 2
WORK=${2:-$BUILD/tests/durin_test}
mkdir -p "$WORK" && cd "$WORK" || exit 2
WORK=$PWD

WRITE=$BUILD/tests/jfjoch_plugin_test_files
JFJOCH=$BUILD/xds-plugin/libjfjoch_xds_plugin.so
DURIN=$WORK/durin/durin-plugin.so
for f in "$WRITE" "$JFJOCH"; do
    [ -e "$f" ] || { echo "$f is missing: build jfjoch_plugin_test_files and jfjoch_xds_plugin"; exit 2; }
done

"$HERE/build_durin.sh" "$WORK/durin" > build_durin.log 2>&1 || { tail -20 build_durin.log; echo "Durin did not build"; exit 2; }
g++ -std=c++20 -O2 -pthread "$HERE/check_plugin.cpp" -o check_plugin -ldl || exit 2

THREADS=4
if ! h5cc -showconfig | grep -qi 'threadsafety: yes'; then
    echo "WARNING: this HDF5 is not thread-safe, Durin is read from one thread only (XDS uses several)"
    THREADS=1
fi

bad=0
OPTION=      # of write_files, for the cases that follow
result() { printf '%-6s %-13s %-7s %s\n' "$@"; }

check() { # <plugin> <name> <case...>: compare the files <name>_*.h5 with the case
    local plugin=$1 name=$2 so=$DURIN threads=$THREADS; shift 2
    [ "$plugin" = jfjoch ] && { so=$JFJOCH; threads=4; }
    timeout 120 ./check_plugin "$plugin" "$so" "${name}_master.h5" "$threads" "$@" > "$name.$plugin.log" 2>&1
    local rc=$?
    [ $rc -eq 124 ] && echo "FAIL ${name}_master.h5: the plugin did not finish in 120 s" >> "$name.$plugin.log"
    return $rc
}

show() { grep -ha '^FAIL' "$1" | sort -u | head -4 | sed 's/^/         /'; }

# expect <pass|known> <plugin,...> <name> <case...>
#   known: a fault that is understood and not ours to fix here (reason in the comment above the case). The
#   check stays in, and the day it passes the run turns red, so that the case is moved to "pass".
expect() {
    local want=$1 plugins=$2 name=$3; shift 3
    "$WRITE" "$name" "$@" $OPTION > "$name.write.log" 2>&1 || { result ERROR "$name" writer "$*"; tail -3 "$name.write.log"; bad=1; return; }
    for plugin in ${plugins//,/ }; do
        if check "$plugin" "$name" "$@"; then
            if [ "$want" = pass ]; then
                result PASS "$name" "$plugin" "$*"
                [ "$plugin" = jfjoch ] && grep -a 'KNOWN FAULT' "$name.$plugin.log" && bad=1
            else
                result FIXED "$name" "$plugin" "$* - no longer fails: expect it to pass in run.sh"; bad=1
            fi
        elif [ "$want" = known ]; then
            result KNOWN "$name" "$plugin" "$* - fails, as known:"; show "$name.$plugin.log"
        else
            result FAIL "$name" "$plugin" "$*"; show "$name.$plugin.log"; bad=1
        fi
    done
}

# planted <fault> <what the failure has to say>: a file with a fault in it has to be noticed
planted() {
    local fault=$1 message=$2 name=fault_$1 case=(u16 lz4 legacy 1031 515 25 10 raw -) arg=$1
    case $fault in byte|missing) arg= ;; esac
    "$WRITE" "$name" "${case[@]}" $arg > "$name.write.log" 2>&1 || { result ERROR "$name" writer; bad=1; return; }
    case $fault in
        byte)    printf 'XDS' | dd of="${name}_data_000001.h5" bs=1 seek=3000000 conv=notrunc 2>/dev/null ;;
        missing) mv "${name}_data_000003.h5" "${name}_data_moved_away.h5" ;;
    esac
    for plugin in durin jfjoch; do
        if ! check "$plugin" "$name" "${case[@]}" && grep -aq "^FAIL.*$message" "$name.$plugin.log"; then
            result PASS "$name" "$plugin" "noticed: $(grep -a "^FAIL.*$message" "$name.$plugin.log" | head -1 | cut -d: -f2- | cut -c1-110)"
        else
            result FAIL "$name" "$plugin" "the planted fault was not noticed"; bad=1
        fi
    done
}

ALL=durin,jfjoch

echo "===== NXmxLegacy, as written by default (bitshuffle/LZ4): every pixel type"
# Not a round size: the number of pixels is odd, so the last compression block is short and has a tail.
# 25 frames in files of 10, 10 and 5.
for type in u8 i8 u16 i16 u32 i32; do
    expect pass $ALL "legacy_$type" $type lz4 legacy 1031 515 25 10 raw -
done
echo "===== NXmxLegacy: other shapes of a dataset"
expect pass $ALL no_compress  u16 none legacy 1031 515 25 10 raw -
expect pass $ALL one_file     i16 lz4 legacy 1031 515 7 10 raw -
expect pass $ALL full_files   i16 lz4 legacy 1031 515 20 10 raw -
expect pass $ALL frame_a_file u16 lz4 legacy 1031 515 12 1 raw -
expect pass $ALL mask_applied u16 lz4 legacy 1031 515 25 10 applied -
expect pass $ALL lost_middle  u16 lz4 legacy 1031 515 25 10 raw 5
expect pass $ALL jf4m         i16 lz4 legacy 2068 2164 5 3 raw -
expect pass $ALL eiger16m     u32 lz4 legacy 4150 4371 3 2 raw -

echo "===== The other two layouts (Durin only with the bitshuffle filter compiled in, see build_durin.sh)"
expect pass $ALL vds          i16 lz4 vds 1031 515 25 10 raw -
expect pass $ALL integrated   i16 lz4 integrated 1031 515 25 10 raw -

echo "===== Zstandard: valid files that Durin cannot read"
# Durin takes whatever is not LZ4 for uncompressed bitshuffle (bslz4_decompress in its src/filters.c): it
# reads beyond the chunk and returns noise without an error, or crashes.
for c in zstd zstd_rle zstd_huff; do
    expect known durin  "$c" u16 $c legacy 1031 515 25 10 raw -
    expect pass  jfjoch "$c" u16 $c legacy 1031 515 25 10 raw -
done
# Here the HDF5 filter is asked, which reports the error
expect known durin  zstd_vds u16 zstd vds 1031 515 25 10 raw -
expect pass  jfjoch zstd_vds u16 zstd vds 1031 515 25 10 raw -

echo "===== Images lost at the end of a data file, at its start, and a whole data file of them"
# Every data file keeps its full length, so every other frame keeps its number. This needs a build whose
# writer does that: with one of Jungfraujoch 1.0.2 or earlier these cases fail in the legacy layout.
for layout in legacy vds integrated; do
    expect pass $ALL "lost_end_$layout"   u16 lz4 $layout 1031 515 25 10 raw 10
    expect pass $ALL "lost_start_$layout" u16 lz4 $layout 1031 515 25 10 raw 1,11
    expect pass $ALL "lost_file_$layout"  u16 lz4 $layout 1031 515 25 5 raw 6,7,8,9,10
    expect pass $ALL "lost_first_$layout" u16 lz4 $layout 1031 515 25 5 raw 1,2,3,4,5
done
OPTION=old_layout
# Files written by Jungfraujoch up to 1.0.2: a data file ends at the last image that arrived, and is not there
# if none did. image_nr_low of each data file says where its images belong; Durin does not read it, and
# takes every later frame for an earlier one, or fails on the link to the missing file.
for lost in end:10:10 file:5:6,7,8,9,10 first:5:1,2,3,4,5; do
    IFS=: read -r what per_file frames <<< "$lost"
    expect known durin  "old_lost_$what" u16 lz4 legacy 1031 515 25 "$per_file" raw "$frames"
    expect pass  jfjoch "old_lost_$what" u16 lz4 legacy 1031 515 25 "$per_file" raw "$frames"
done
OPTION=

echo "===== Planted faults: the check has to fail"
planted pixel      'frame 25: 1 of .* x=1030 y=514'
planted swap       'frame 10: .* it is the image of frame 11'
planted mask       'frame 1: 1 of .* pixels differ'
planted pixel_size 'header: qy'
planted byte       'frame [0-9]*: '
planted missing    'header'

if grep -qa 'KNOWN FAULT' legacy_u16.durin.log; then
    echo "===== Durin, all files with raw values under the mask (docs/SOFTWARE_INTEGRATION.md):"
    grep -ah 'KNOWN FAULT' legacy_u16.durin.log
fi
echo
[ "$bad" -eq 0 ] && echo "OK: every case ended as expected" || echo "FAILED: see above; logs in $WORK"
exit "$bad"
