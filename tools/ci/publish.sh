#!/usr/bin/env bash
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
#
# Publishes the version in VERSION from the artifacts of a CI run: the Gitea release, the package repositories, the
# Python clients and the documentation sites. Run by the "publish" job, which holds the tokens.
#
#   tools/ci/publish.sh <directory with the artifacts>
#
# A version 0.0.x is a test of the release itself: it goes to Gitea only, and leaves pypi.org and the documentation
# sites alone. Delete the release, its tag and the packages in Gitea by hand afterwards.
#
# If it fails on the way, run the job again: what is there already is left as it is.
set -euo pipefail

artifacts=$1
v=$(cat VERSION)

# Everything docs/RELEASE_CONTENTS.md promises. Before the first upload, so that a missing file does not leave half
# a release.
release=(
    "$artifacts"/linux/{jfjoch_viewer-$v-linux-cuda12.tgz,rugnux-$v-linux-x86_64-cuda12.tgz,jfjoch_xds_plugin-$v-linux-x86_64.tgz}
    "$artifacts"/linux/jfjoch-writer[-_]*.{rpm,deb}
    "$artifacts"/linux-aarch64/rugnux-$v-linux-aarch64-cuda12.tgz
    "$artifacts"/windows/{jfjoch-viewer-$v-win64-cuda13.exe,rugnux-$v-win64-cuda13.zip}
    "$artifacts"/macos/{jfjoch-viewer-$v-macos-arm64.dmg,rugnux-$v-macos-arm64-cpu.tgz}
)
ls -l "${release[@]}" "$artifacts"/linux/*.rpm "$artifacts"/linux/*.deb "$artifacts"/prerequisites/python-clients/jfjoch_client-* \
    "$artifacts"/prerequisites/docs_html/index.html

python3 gitea_create_release.py
for file in "${release[@]}"; do python3 gitea_upload_file.py "$file"; done

# docs/REPOSITORIES.md describes the addresses
upload() {   # upload <address> <files...>
    local url=https://gitea.psi.ch/api/packages/mx/$1; shift
    for file in "$@"; do
        echo "$file -> $url"
        status=$(curl -sS --retry 3 --user "__token__:$PACKAGES_TOKEN" -o /dev/stderr -w '%{http_code}' --upload-file "$file" "$url")
        case $status in 201|409) ;; *) echo "failed: $status"; exit 1;; esac   # 409: there already
    done
}
upload 'rpm/centos/el8/slsdet8-cuda12/upload?sign=true' "$artifacts"/linux/*.rpm
upload 'rpm/centos/el8/slsdet9-cuda12/upload?sign=true' "$artifacts"/linux/*.rpm
upload debian/pool/ubuntu/cuda12/upload "$artifacts"/linux/*.deb

export TWINE_USERNAME=__token__
TWINE_PASSWORD=$PACKAGES_TOKEN twine upload --skip-existing --repository-url https://gitea.psi.ch/api/packages/mx/pypi "$artifacts"/prerequisites/python-clients/*

if [[ $v == 0.0.* ]]; then exit 0; fi

TWINE_PASSWORD=$PYPI_TOKEN twine upload --skip-existing "$artifacts"/prerequisites/python-clients/jfjoch_client-*
# jfjoch-client-async is a new pypi.org project, which only an account-wide token can create; whether PYPI_TOKEN is
# one is not known. So this may fail.
TWINE_PASSWORD=$PYPI_TOKEN twine upload --skip-existing "$artifacts"/prerequisites/python-clients/jfjoch?client?async-* || echo "no async client on pypi.org"

# The same HTML on two sites, the gitea-pages branch of this repository and of rugnux/gitea-pages. Each is one
# commit that replaces the last.
cd "$artifacts"/prerequisites/docs_html
git init -q
git checkout -q -b gitea-pages
git config user.email "filip.leonarski@psi.ch"
git config user.name "Filip Leonarski (Gitea)"
git add .
git commit -q -m "Deploy site from ${GITHUB_REF_NAME} ${GITHUB_SHA::9}"
git push -f "https://$TOKEN@gitea.psi.ch/$GITHUB_REPOSITORY.git" gitea-pages
git push -f "https://$RUGNUX_PAGES_TOKEN@gitea.psi.ch/rugnux/gitea-pages.git" gitea-pages
