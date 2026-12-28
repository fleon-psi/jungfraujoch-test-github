# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""The broker sends the images to a jfjoch_writer, as in production, over ZeroMQ and over TCP."""

import time

import h5py
import hdf5plugin  # noqa: F401 - the filters for h5py
import numpy as np
import pytest

from harness import HOST, SMALL_DETECTOR, WRITER, Writer, dataset, free_port, wait_for
from images import assemble, random_module_images

pytestmark = pytest.mark.skipif(not WRITER, reason="no path to jfjoch_writer was given")


class Setup:
    def __init__(self, transport, start_broker, work):
        self.work = work / "writer"
        self.work.mkdir()
        self.address = f"tcp://{HOST}:{free_port()}"
        self.options = ["-T"] if transport == "TCP" else []
        if transport == "TCP":
            config = {"tcp": {"image_socket": self.address, "nwriters": 1,
                              "peer_liveness_timeout_ms": 2000, "max_backpressure_timeout_ms": 2000}}
        else:
            config = {"zeromq": {"image_socket": [self.address], "writer_notification_socket": f"tcp://{HOST}:{free_port()}"}}
        self.broker = start_broker(image_pusher=transport, **config)

    def start_writer(self):
        self.writer = Writer(self.work, self.address, *self.options)

    def collect(self, prefix, n_images):
        """Repeats the start until the writer has connected."""
        body = dataset(file_prefix=prefix, images_per_trigger=n_images).to_dict()
        wait_for(lambda: self.broker.raw("POST", "/start", body).status == 200, "the writer does not connect")
        self.broker.api.wait_till_done_post(timeout=30)
        return self.work / f"{prefix}_master.h5"


@pytest.fixture(params=["ZeroMQ", "TCP"])
def setup(request, start_broker, tmp_path):
    return Setup(request.param, start_broker, tmp_path)


def test_images_reach_the_file_of_the_writer(setup):
    setup.start_writer()
    uploaded = random_module_images(3, 2)
    setup.broker.upload(uploaded)
    for prefix in ("first", "folder/second"):
        with h5py.File(setup.collect(prefix, 7)) as f:
            images = f["/entry/data/data"][()]
            assert f["/entry/instrument/detector/distance"][()] == pytest.approx(0.1)
        np.testing.assert_array_equal(images, [assemble(uploaded[i % 3], SMALL_DETECTOR, -32768) for i in range(7)])
        statistics = setup.broker.api.statistics_data_collection_get()
        assert (statistics.images_collected, statistics.images_sent, statistics.images_written) == (7, 7, 7)
        assert setup.broker.api.image_pusher_status_get().images_written == 7
    setup.writer.stop()


def test_start_without_a_writer(setup):
    """Refused at once, and the broker is ready as soon as there is a writer."""
    start = time.monotonic()
    answer = setup.broker.raw("POST", "/start", dataset(file_prefix="run", images_per_trigger=1).to_dict())
    assert answer.status in (400, 500) and setup.address in answer.data.decode()
    assert time.monotonic() - start < 5
    assert setup.broker.state() == "Idle"

    setup.start_writer()
    assert setup.collect("run", 1).exists()
    setup.writer.stop()


@pytest.mark.parametrize("setup", ["TCP"], indirect=True)  # over ZeroMQ the broker waits 60 s for the dead writer
def test_writer_that_dies(setup):
    setup.start_writer()
    setup.collect("before", 1)
    broker = setup.broker
    broker.api.start_post(dataset(file_prefix="run", images_per_trigger=500))
    wait_for(lambda: broker.api.image_buffer_status_get().image_numbers, "no image arrives")
    setup.writer.kill()
    start = time.monotonic()
    answer = broker.raw("POST", "/wait_till_done?timeout=30")
    assert answer.status == 500 and "written data may be incomplete" in answer.json()["msg"]
    assert time.monotonic() - start < 15
    assert not (setup.work / "run_master.h5").exists()

    setup.start_writer()
    assert setup.collect("after", 1).exists()
    setup.writer.stop()
