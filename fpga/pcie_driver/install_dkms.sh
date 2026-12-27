#!/bin/bash

# SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-2.0-or-later

VERSION=1.0.2

mkdir -p /usr/src/jfjoch-${VERSION}/src
cp dkms.conf /usr/src/jfjoch-${VERSION}
cp *.c *.h Makefile LICENSE /usr/src/jfjoch-${VERSION}/src

dkms add -m jfjoch -v ${VERSION}
dkms install -m jfjoch -v ${VERSION}
