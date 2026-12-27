#!/usr/bin/env bash
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
#
# What the macOS build needs beside Xcode, into a directory of its own: CMake 3.31.8 and Qt 6.11.1, from the
# archives of their makers. Nothing is installed on the machine.
#
#   docker/macos-tools.sh ci-tools
#
# gives ci-tools/CMake.app/Contents/bin (PATH) and ci-tools/qt (CMAKE_PREFIX_PATH).
set -euo pipefail

mkdir -p "$1/qt"
cd "$1"

get() {   # get <sha256> <url>, as the file "archive"
    curl -fsSL --retry 3 -o archive "$2"
    echo "$1  archive" | shasum -a 256 -c -
}

get d1449f969c54d5c00886d5b643340d493dfb3c81cb39ee29b35453395c11ebf7 \
    https://github.com/Kitware/CMake/releases/download/v3.31.8/cmake-3.31.8-macos-universal.tar.gz
tar xzf archive --strip-components=1

while read -r sha256 package module; do
    get "$sha256" "https://download.qt.io/online/qtsdkrepository/mac_x64/desktop/qt6_6111/qt6_6111/$package.clang_64/6.11.1-0-202605090526$module-MacOS-MacOS_15-Clang-MacOS-MacOS_15-X86_64-ARM64.7z"
    (cd qt && ../CMake.app/Contents/bin/cmake -E tar xf ../archive)
done <<'EOF'
a116552ad5b6660562308e8341ce25f3c81b857ca293fb67727a9f1fcfb1fded qt.qt6.6111 qtbase
e380ff67d701187ef76754cd9c14b955aff665f524ba7f064dc124406936ffa7 qt.qt6.6111 qtsvg
9db0742ae9ba77d8bc8c8992f0c0b12547f3d89966c7196812183b58f8e93a0f qt.qt6.6111 qttools
e0123d643a25517c829215d4c1adb6c05e165a805f75c36f88ff036ac1ad18fa qt.qt6.6111 qttranslations
100306c209da3168c6499ae73908917c3fa59b73a6d88e9d78283d162b35267e qt.qt6.6111.addons.qtcharts qtcharts
EOF
rm archive
