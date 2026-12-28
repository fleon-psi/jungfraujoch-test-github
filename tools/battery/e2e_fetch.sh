#!/bin/bash
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
#
# e2e_fetch.sh DEST [FILE...] - the images of the end-to-end test (battery.py e2e), from Zenodo into DEST.
#
# Fetches the files of e2e_data.md5 (or only those named), each checked against its md5: a file that is
# there and right is kept, a broken download goes on where it stopped. CI runs it when its cache has no
# data; the cache key is the hash of e2e_data.md5. All 19 files (10.8 GB) serve both sets of the test;
# the default one, the first 800 images, needs only the master file and data files 1-4 (2.4 GB).
set -euo pipefail
RECORD=https://zenodo.org/records/18652652/files      # PDB 9ZLO, doi:10.5281/zenodo.18652652
LIST=$(cd "$(dirname "$0")" && pwd)/e2e_data.md5
DEST=${1:?usage: e2e_fetch.sh DEST [FILE...]}
shift
mkdir -p "$DEST"
cd "$DEST"

fetch() {
    local want=$1 name=$2
    if echo "$want  $name" | md5sum --check --status 2>/dev/null; then
        echo "$name: there"
        return
    fi
    for _ in 1 2 3 4 5; do
        curl --fail --location --silent --show-error --continue-at - --output "$name.part" \
             "$RECORD/$name?download=1" && break
        sleep 10
    done
    mv "$name.part" "$name"
    echo "$want  $name" | md5sum --check || { rm "$name"; return 1; }
}

jobs=()
while read -r want name; do
    if [ $# -gt 0 ] && [[ " $* " != *" $name "* ]]; then
        continue
    fi
    fetch "$want" "$name" &
    jobs+=($!)
done < "$LIST"
for j in "${jobs[@]}"; do
    wait "$j"
done
