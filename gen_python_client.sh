#!/bin/bash
# SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

# usage: gen_python_client.sh [sync|async] - one client, or both without an argument.
# CI builds them in separate steps, so a failing async build never holds back the sync client.

set -e

mkdir -p dist

VERSION=$(<VERSION)

# Maven Central refuses a download now and then (429), above all from the shared addresses of CI machines
WGET="wget --tries=20 --waitretry=30 --retry-on-http-error=429,502,503"

if [ "$1" != "async" ]; then
OPENAPI_VERSION=7.20.0
$WGET https://repo1.maven.org/maven2/org/openapitools/openapi-generator-cli/${OPENAPI_VERSION}/openapi-generator-cli-${OPENAPI_VERSION}.jar -O openapi-generator-cli.jar

java -jar openapi-generator-cli.jar generate -i broker/jfjoch_api.yaml -o python-client/ -g python --git-host=gitea.psi.ch --git-repo-id jungfraujoch --git-user-id mx --additional-properties=packageName=jfjoch_client,packageVersion=$VERSION
cd python-client
sed -i s/"NAME = \"jfjoch-client\""/"NAME = \"jfjoch_client\""/ setup.py
python3 setup.py sdist bdist_wheel
mv dist/* ../dist
cd ..
fi

if [ "$1" != "sync" ]; then
# The asyncio client (jfjoch-client-async, import jfjoch_client_async): the same YAML through the
# python generator's httpx2 library. httpx2 is Pydantic's maintained continuation of httpx; the
# generator supports it from 7.28.0 on, hence a second, newer generator just for this client.
OPENAPI_ASYNC_VERSION=7.28.0
$WGET https://repo1.maven.org/maven2/org/openapitools/openapi-generator-cli/${OPENAPI_ASYNC_VERSION}/openapi-generator-cli-${OPENAPI_ASYNC_VERSION}.jar -O openapi-generator-cli-async.jar
rm -rf python-client-async
java -jar openapi-generator-cli-async.jar generate -i broker/jfjoch_api.yaml -o python-client-async/ -g python --library httpx2 --git-host=gitea.psi.ch --git-repo-id jungfraujoch --git-user-id mx --additional-properties=packageName=jfjoch_client_async,projectName=jfjoch-client-async,packageVersion=$VERSION
cd python-client-async
python3 setup.py sdist bdist_wheel
mv dist/* ../dist
cd ..
fi
