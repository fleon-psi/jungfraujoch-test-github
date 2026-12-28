# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""The states of the broker as a client sees them, and what is refused in each. The way into the Error state and
out of it is in test_dectris.py: the mock card has none."""

import resource
import signal
import time

import h5py
import pytest

import harness
from harness import dataset, known_defect
from images import random_module_images

LONG = 1_000_000  # images: far more than are taken before the test cancels


def test_a_collection_from_start_to_end(tmp_path):
    broker = harness.Broker(tmp_path)
    assert broker.state() == "Inactive"
    broker.initialize()
    status = broker.api.status_get()
    assert (status.state, status.message_severity, status.gpu_count) == ("Idle", "success", 0)

    broker.api.start_post(dataset(images_per_trigger=LONG))
    broker.api.wait_until_running_post(timeout=10)
    assert broker.state() == "Measuring"
    broker.api.cancel_post()
    broker.api.wait_till_done_post(timeout=10)
    assert broker.state() == "Idle"

    broker.api.deactivate_post()
    assert broker.state() == "Inactive"
    broker.initialize()
    broker.stop()


def test_nothing_is_measured_before_initialization(tmp_path):
    broker = harness.Broker(tmp_path)
    for request, body in (("/start", dataset().to_dict()), ("/pedestal", None)):
        answer = broker.raw("POST", request, body)
        assert (answer.status, answer.json()["reason"]) == (500, "WrongDAQState")
    assert broker.raw("PUT", "/config/internal_generator_image", bytes(2 * 1024 * 1024)).status == 500
    assert broker.raw("POST", "/wait_till_done?timeout=0").status == 502
    assert broker.raw("POST", "/wait_until_running?timeout=0").status == 502
    assert broker.raw("POST", "/trigger").status == 200  # does nothing
    assert broker.raw("POST", "/cancel").status == 200
    assert broker.state() == "Inactive"

    broker.initialize()  # and all this does no harm
    broker.collect(file_prefix="run", images_per_trigger=1)
    broker.stop()


def test_while_measuring(broker):
    """Everything that would disturb the collection is refused and has no effect; the rest works."""
    groups = ["detector", "instrument", "file_writer", "image_format", "roi", "azim_int", "indexing",
              "bragg_integration", "dark_mask", "rugnux", "spot_finding", "zeromq_preview", "zeromq_metadata"]
    settings = {group: broker.raw("GET", f"/config/{group}").json() for group in groups}
    broker.api.start_post(dataset(images_per_trigger=LONG))
    broker.api.wait_until_running_post(timeout=10)

    refused = [("POST", "/start", dataset().to_dict()), ("POST", "/pedestal", None), ("POST", "/initialize", None),
               ("POST", "/deactivate", None), ("POST", "/image_buffer/clear", None),
               ("PUT", "/config/select_detector", {"id": 0}), ("PUT", "/config/user_mask", bytes(4 * 1030 * 1064)),
               ("PUT", "/config/internal_generator_image", bytes(2 * 1024 * 1024)),
               ("POST", "/config/image_format/raw", None), ("POST", "/config/image_format/conversion", None)]
    allowed_groups = []
    for method, path, body in refused:
        answer = broker.raw(method, path, body)
        assert (answer.status, answer.json()["reason"]) == (500, "WrongDAQState"), path
    for group in groups:
        if broker.raw("PUT", f"/config/{group}", settings[group]).status == 200:
            allowed_groups.append(group)
    assert allowed_groups == ["spot_finding", "zeromq_preview", "zeromq_metadata"]

    assert broker.raw("POST", "/wait_till_done?timeout=0").status == 504
    start = time.monotonic()
    assert broker.raw("POST", "/wait_till_done?timeout=1").status == 504
    assert 0.9 < time.monotonic() - start < 5
    status = broker.api.status_get()
    assert status.state == "Measuring" and 0 <= status.progress < 1
    assert broker.api.image_buffer_status_get().total_slots > 0

    start = time.monotonic()
    broker.api.cancel_post()
    broker.api.wait_till_done_post(timeout=10)
    assert time.monotonic() - start < 5


def test_a_cancelled_collection_leaves_a_valid_file(broker):
    broker.api.start_post(dataset(file_prefix="cancelled", images_per_trigger=LONG))
    broker.api.wait_until_running_post(timeout=10)
    harness.wait_for(lambda: broker.api.image_buffer_status_get().image_numbers, "no image arrives")
    broker.api.cancel_post()
    broker.api.wait_till_done_post(timeout=10)
    assert broker.api.status_get().message == "Data collection cancelled"
    statistics = broker.api.statistics_data_collection_get()
    assert statistics.cancelled and 0 < statistics.images_collected < LONG
    with h5py.File(broker.work / "cancelled_master.h5") as f:
        assert len(f["/entry/data/data"]) == statistics.images_written

    with h5py.File(broker.collect(file_prefix="next", images_per_trigger=3)) as f:
        assert len(f["/entry/data/data"]) == 3
    assert not broker.api.statistics_data_collection_get().cancelled


def test_existing_file_is_not_overwritten(broker):
    broker.collect(file_prefix="run", images_per_trigger=2)
    contents = {f.name: f.read_bytes() for f in broker.work.glob("*.h5")}
    answer = broker.raw("POST", "/start", dataset(file_prefix="run", images_per_trigger=3).to_dict())
    assert answer.status == 500 and "exist" in answer.json()["msg"]
    assert broker.state() == "Idle"
    assert {f.name: f.read_bytes() for f in broker.work.glob("*.h5")} == contents

    broker.collect(file_prefix="other", images_per_trigger=1)  # a refused start does not hinder the next one
    broker.configure("file_writer", overwrite=True)
    with h5py.File(broker.collect(file_prefix="run", images_per_trigger=3)) as f:
        assert len(f["/entry/data/data"]) == 3


def test_start_that_does_not_wait(broker):
    broker.api.start_post(dataset(file_prefix="run", images_per_trigger=3, async_start=True))
    broker.api.wait_till_done_post(timeout=20)
    with h5py.File(broker.work / "run_master.h5") as f:
        assert len(f["/entry/data/data"]) == 3


def test_a_full_disk_ends_the_collection_with_an_error(tmp_path, broker_with_full_disk):
    broker = broker_with_full_disk
    broker.raw("POST", "/start", dataset(file_prefix="run", images_per_trigger=8).to_dict())
    answer = broker.raw("POST", "/wait_till_done?timeout=20")
    assert answer.status == 500 and "HDF5 error" in answer.json()["msg"]
    assert not (tmp_path / "run_master.h5").exists()


@known_defect("after a file could not be written, no collection starts until the broker is restarted: "
                          "'There are unfinished preview/sending jobs in the buffer', also after /initialize")
def test_collection_after_the_disk_was_full(broker_with_full_disk):
    broker = broker_with_full_disk
    broker.raw("POST", "/start", dataset(file_prefix="run", images_per_trigger=8).to_dict())
    broker.raw("POST", "/wait_till_done?timeout=20")
    set_largest_file(broker, resource.RLIM_INFINITY)
    broker.initialize()
    assert broker.raw("POST", "/start", dataset(file_prefix="next", images_per_trigger=1).to_dict()).status == 200


def set_largest_file(broker, size):
    resource.prlimit(broker.process.pid, resource.RLIMIT_FSIZE, (size, resource.RLIM_INFINITY))


@pytest.fixture
def broker_with_full_disk(start_broker):
    """Writing beyond 3 MiB of a file fails. The signal that comes with it is ignored, which a new process inherits."""
    before = signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
    broker = start_broker()
    signal.signal(signal.SIGXFSZ, before)
    broker.upload(random_module_images(1, 2))
    set_largest_file(broker, 3 * 1024 * 1024)
    return broker
