# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

import pytest

import harness

passed = pytest.StashKey[bool]()


@pytest.fixture
def start_broker(tmp_path):
    """Starts a broker with the given parts of the configuration replaced, and initializes it."""
    started = []

    def start(**config):
        started.append(harness.Broker(tmp_path, **config))
        started[-1].initialize()
        return started[-1]

    yield start
    for broker in started:
        broker.stop()


unused_brokers = []


@pytest.fixture
def broker(request, tmp_path_factory):
    """A broker in Idle with the settings of harness.py. After a good test it is reset and serves the next one,
    because starting one takes longer than most tests; after a failed one a new broker is started."""
    if unused_brokers:
        broker = unused_brokers.pop()
    else:
        broker = harness.Broker(tmp_path_factory.mktemp("broker"))
        broker.initialize()
        broker.remember_settings()
    yield broker
    if request.node.stash.get(passed, False):
        broker.reset()
        unused_brokers.append(broker)
    else:
        broker.stop()


@pytest.fixture(scope="module")
def shared_broker(tmp_path_factory):
    """One broker for all tests of a file: only for tests that leave it as they found it."""
    broker = harness.Broker(tmp_path_factory.mktemp("shared"))
    broker.initialize()
    yield broker
    broker.stop()


@pytest.hookimpl(wrapper=True)
def pytest_runtest_makereport(item, call):
    report = yield
    if report.when == "call":
        item.stash[passed] = report.passed
    if report.failed:
        for program in harness.programs:
            report.sections.append((f"Captured stdout of {program.log.stem}", program.log.read_text()[-20000:]))
    return report


def pytest_runtest_logfinish():
    harness.programs[:] = [program for program in harness.programs if program.running()]


@pytest.fixture(scope="session", autouse=True)
def end_of_all_programs():
    yield
    try:
        for broker in unused_brokers:
            broker.stop()
    finally:  # what a failed test left behind
        for program in harness.programs:
            program.kill()
