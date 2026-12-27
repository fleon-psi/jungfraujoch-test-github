#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
#
# The failed and the slowest cases of a JUnit report of jfjoch_test, as messages on the page of a GitHub run.
#
#   tools/ci/junit_summary.py report.xml
import sys
import xml.etree.ElementTree as ET

cases = {}   # a case has one entry per section
for entry in ET.parse(sys.argv[1]).iter("testcase"):
    name = entry.get("name").split("/")[0]
    seconds, failed = cases.get(name, (0.0, False))
    failed = failed or entry.find("failure") is not None or entry.find("error") is not None
    cases[name] = (seconds + float(entry.get("time")), failed)

failed = [name for name, (_, f) in cases.items() if f]
slowest = sorted(cases.items(), key=lambda case: -case[1][0])[:10]


def message(kind, title, lines):
    print(f"::{kind} title={title}::" + "%0A".join(lines))


if failed:
    message("error", f"{len(failed)} failed", failed)
message("notice", f"{len(cases)} cases, {sum(s for s, _ in cases.values()):.0f} s",
        [f"{seconds:.0f} s {name}" for name, (seconds, _) in slowest])
