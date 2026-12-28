#!/bin/bash
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
#
# Fetches the Global Phasing fork of Durin at a fixed commit and builds <dir>/durin-plugin.so.
# Needs git, make, a C compiler and HDF5 with its high-level library and h5cc (Ubuntu: libhdf5-dev).
# XDS reads from several threads, so that HDF5 must be a thread-safe build: Ubuntu's is, EL8's is not.
#
# To move to a newer Durin, put the new commit of https://github.com/CV-GPhL/durin (branch master) here
# and run run.sh; when it reports a difference, see Expected() in check_plugin.cpp.
set -euo pipefail

DURIN_COMMIT=2bcd3074cc5fed0bda36c3f8e6f8220d961c7e00   # 2026-02-04
# The HDF5 filter Durin registers for what it does not decode itself (the virtual dataset and single-file
# layouts, a compressed pixel mask); its Makefile expects it beside the source. Not used for NXmxLegacy.
BITSHUFFLE_COMMIT=52aec3b80d05606c090956aecfe868489d96b95c   # 0.5.2

[ $# -eq 1 ] || { echo "Usage: $0 <directory to build in>"; exit 2; }
mkdir -p "$1"
cd "$1"
fetch() { # <directory> <repository> <commit>
    git init -q "$1"
    git -C "$1" fetch -q --depth 1 "$2" "$3"
    git -C "$1" checkout -q -f FETCH_HEAD
}
if [ "$(cat commits 2>/dev/null)" != "$DURIN_COMMIT $BITSHUFFLE_COMMIT" ]; then
    fetch durin-src https://github.com/CV-GPhL/durin "$DURIN_COMMIT"
    fetch bitshuffle-master https://github.com/kiyo-masui/bitshuffle "$BITSHUFFLE_COMMIT"
    # Durin links HDF5 statically, which needs an HDF5 built with -fPIC; a distribution's is not. Take the
    # shared library instead - the sources are untouched.
    sed -i 's/ -noshlib//' durin-src/Makefile
    make -C durin-src -B plugin use_BITSHUFFLE=yes
    cp durin-src/build/durin-plugin.so .
    echo "$DURIN_COMMIT $BITSHUFFLE_COMMIT" > commits
fi
h5cc -showconfig | grep -i threadsafety
