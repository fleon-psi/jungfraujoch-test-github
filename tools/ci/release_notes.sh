#!/bin/bash
# The text of a GitHub release: which file is for whom, then the version's entry of the changelog.
# release_notes.sh <version> <address of the repository> <directory with the files>
# Fails if a file the text links to is not among them.
set -euo pipefail
version=$1
url=$2/releases/download/$version
files=$3

# link <text> <file name>
link() {
    if [[ -z $(find "$files" -name "$2") ]]; then echo "release_notes.sh: no $2" >&2; exit 1; fi
    link="[$1]($url/$2)"
}

link .exe "jfjoch-viewer-$version-win64-cuda13.exe";        viewer_windows=$link
link .dmg "jfjoch-viewer-$version-macos-arm64.dmg";         viewer_macos=$link
link .rpm "jfjoch-viewer-$version-1.el8.x86_64.rpm";        viewer_rpm=$link
link .deb "jfjoch-viewer_${version}_amd64.deb";             viewer_deb=$link
link .tgz "jfjoch_viewer-$version-linux-cuda12.tgz";        viewer_tgz=$link
link .zip "rugnux-$version-win64-cuda13.zip";               rugnux_windows=$link
link .tgz "rugnux-$version-macos-arm64-cpu.tgz";            rugnux_macos=$link
link .rpm "rugnux-$version-1.el8.x86_64.rpm";               rugnux_rpm=$link
link .deb "rugnux_${version}_amd64.deb";                    rugnux_deb=$link
link "x86-64 .tgz" "rugnux-$version-linux-x86_64-cuda12.tgz";   rugnux_x86=$link
link "ARM64 .tgz" "rugnux-$version-linux-aarch64-cuda12.tgz";   rugnux_arm=$link
link .rpm "jfjoch-$version-1.el8.x86_64.rpm";               server_rpm=$link
link .deb "jfjoch_${version}_amd64.deb";                    server_deb=$link
link .rpm "jfjoch-writer-$version-1.el8.x86_64.rpm";        writer_rpm=$link
link .deb "jfjoch-writer_${version}_amd64.deb";             writer_deb=$link
link .rpm "jfjoch-driver-dkms-$version-1.el8.noarch.rpm";   driver_rpm=$link
link .deb "jfjoch-driver-dkms_${version}_all.deb";          driver_deb=$link
link .tgz "jfjoch_xds_plugin-$version-linux-x86_64.tgz";    xds_tgz=$link

cat <<END
## Downloads

### Viewing and processing data

| | Windows | macOS (Apple Silicon) | Red Hat, Rocky, Alma | Debian, Ubuntu | Linux without installing |
|---|---|---|---|---|---|
| **Jungfraujoch Viewer**: look at images and process them | $viewer_windows | $viewer_macos | $viewer_rpm | $viewer_deb | $viewer_tgz |
| **rugnux**: process data on the command line | $rugnux_windows | $rugnux_macos | $rugnux_rpm | $rugnux_deb | $rugnux_x86, $rugnux_arm |
| **XDS plugin**: read HDF5 files with XDS | | | | | $xds_tgz |

### At the beamline

| | Red Hat, Rocky, Alma | Debian, Ubuntu |
|---|---|---|
| **Jungfraujoch server** | $server_rpm | $server_deb |
| **File writer** | $writer_rpm | $writer_deb |
| **Driver for the FPGA card** | $driver_rpm | $driver_deb |

Python client: \`pip install jfjoch-client\`

[What each file contains and needs](https://jungfraujoch.readthedocs.io/en/latest/RELEASE_CONTENTS.html)
END

changes=$(awk -v h="### $version" '/^##/ {p = ($0 == h); next} p' "$(dirname "$0")/../../docs/CHANGELOG.md")
if [[ -n $changes ]]; then
    printf '\n## What is new\n%s\n' "$changes"
fi
