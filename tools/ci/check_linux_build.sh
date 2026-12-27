#!/usr/bin/env bash
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
#
# Checks what the full Linux build made, after cpack: which shared libraries the programs need, the oldest glibc
# they run on, and what is in the archives.
#
#   tools/ci/check_linux_build.sh <build directory>
#
# The greps read files and not pipes: `grep -q` ends at the first match, the program before it in a pipe then
# dies of SIGPIPE, and pipefail makes that a failure.
set -euo pipefail

cd "$1"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
fail() { echo "ERROR: $*"; exit 1; }

# Everything but the C and C++ runtime is linked statically; the viewer takes the fonts from the system
system='ld-linux-x86-64|libc|libm|libmvec|libdl|libpthread|librt|libstdc\+\+|libgcc_s'
check() {   # check <program> <libraries it may need>
    readelf -d "$1" | sed -n 's/.*(NEEDED).*\[\(.*\)\]/\1/p' > "$tmp/needed"
    if grep -vE "^($2)\.so" "$tmp/needed"; then fail "$1 needs the libraries above"; fi
    objdump -T "$1" | grep -oE 'GLIBC_[0-9.]+' | sort -uV | tail -1 > "$tmp/glibc"
    [ "$(sort -V "$tmp/glibc" <(echo GLIBC_2.28) | tail -1)" = GLIBC_2.28 ] || fail "$1 needs $(cat "$tmp/glibc"), RHEL 8 has 2.28"
    echo "$1: only system libraries, $(cat "$tmp/glibc")"
}
check broker/jfjoch_broker "$system"
for library in detector_control/libjfjoch_sls*.so; do check "$library" "$system"; done
check writer/jfjoch_writer "$system"
check rugnux/rugnux "$system"
check viewer/jfjoch_viewer "$system|libfontconfig|libfreetype"

# Left out in viewer/CMakeLists.txt
strings viewer/jfjoch_viewer > "$tmp/strings"
if grep -E 'QJpegHandler|QTiffHandler' "$tmp/strings"; then fail "a Qt JPEG/TIFF plugin is linked into the viewer"; fi

# rugnux's usage points at the HTML documentation in its archive
tar tzf rugnux-*.tgz > "$tmp/rugnux"
grep -q 'share/doc/jfjoch_rugnux/html/RUGNUX_CLI.html' "$tmp/rugnux" || fail "no HTML documentation in the rugnux archive"

# XDS loads the plugin into its own process: it exports the four plugin_* functions only, and carries its licences
mkdir "$tmp/xds" && tar xzf jfjoch_xds_plugin-*.tgz -C "$tmp/xds"
nm -D --defined-only "$(find "$tmp/xds" -name 'libjfjoch_xds_plugin.so.*' -type f)" | awk '{print $3}' > "$tmp/exports"
if grep -v '^plugin_' "$tmp/exports"; then fail "the XDS plugin exports more than plugin_*"; fi
[ -s "$tmp/xds/share/doc/jfjoch_xds_plugin/licenses/hdf5.txt" ] || fail "no licences in the XDS plugin archive"
