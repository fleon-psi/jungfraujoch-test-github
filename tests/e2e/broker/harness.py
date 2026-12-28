# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""The programs under test: jfjoch_broker (with the generated Python client connected to it) and jfjoch_writer."""

import json
import os
import socket
import subprocess
import time
from pathlib import Path

import jfjoch_client
import pytest
import urllib3

from images import as_uploaded

SOURCE = Path(__file__).resolve().parents[3]
BROKER = os.environ["JFJOCH_BROKER"]
WRITER = os.environ.get("JFJOCH_WRITER")

# A loopback address of our own, made of the process number: runs side by side cannot take each other's ports.
HOST = "127.{}.{}.{}".format(*os.getpid().to_bytes(3, "big"))

# The detector of most tests: two JUNGFRAU modules one above the other, 1030 x 1064 pixels.
SMALL_DETECTOR = {
    "description": "JUNGFRAU 1M", "serial_number": "TEST1", "type": "JUNGFRAU", "mirror_y": True,
    "standard_geometry": {"nmodules": 2, "modules_in_row": 1, "gap_x": 8, "gap_y": 36},
}

# The programs started so far; their logs are shown with a failed test (conftest.py).
programs = []

# (method, path, status) of every request a test made; test_zz_operations.py compares it with the API definition.
requests_made = []


def known_defect(reason):
    """Marks a test of the right behaviour that the broker does not show yet. Once it does, the test fails until
    the mark is removed."""
    return pytest.mark.xfail(reason=reason, raises=AssertionError, strict=True)


ports_given = set()


def free_port():
    """A port nobody listens on, never the same one twice: the system may offer one again before it is used."""
    while True:
        with socket.socket() as s:
            s.bind((HOST, 0))
            port = s.getsockname()[1]
        if port not in ports_given:
            ports_given.add(port)
            return port


def wait_for(condition, what, timeout=10):
    """Polls until condition() is true; the only way these tests wait for something."""
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if condition():
            return
        time.sleep(0.01)
    raise AssertionError(f"timeout after {timeout} s: {what}")


class RecordingClient(jfjoch_client.ApiClient):
    """The generated client, noting each request in requests_made."""

    def call_api(self, method, url, *args, _request_timeout=None, **kwargs):
        response = super().call_api(method, url, *args, _request_timeout=_request_timeout or 60, **kwargs)
        requests_made.append((method, url.removeprefix(self.configuration.host).split("?")[0], response.status))
        return response


class Program:
    """A process with its output in a log file. stop() fails the test if it crashed or does not end."""

    def __init__(self, name, command, cwd):
        self.log = Path(cwd) / f"{name}.log"
        # No GPU: the tests give the same result on every machine
        env = os.environ | {"CUDA_VISIBLE_DEVICES": ""}
        with open(self.log, "w") as f:
            self.process = subprocess.Popen(command, cwd=cwd, stdout=f, stderr=subprocess.STDOUT, env=env,
                                            restore_signals=False)
        self.killed = False
        programs.append(self)

    def running(self):
        return self.process.poll() is None

    def stop(self):
        if self.killed:
            return
        crashed = not self.running()
        self.process.terminate()
        try:
            code = self.process.wait(timeout=20)
        except subprocess.TimeoutExpired:
            self.kill()
            raise AssertionError(f"{self.log.stem} did not end within 20 s of SIGTERM")
        assert not crashed, f"{self.log.stem} ended by itself with code {code}"

    def kill(self):
        self.killed = True
        self.process.kill()
        self.process.wait()


class Broker(Program):
    """jfjoch_broker on its mock card, in its own directory: it writes the files there.

    `api` is the generated client; `raw()` sends what the client would refuse to send."""

    def __init__(self, work, **config):
        self.work = Path(work)
        self.config = json.loads((SOURCE / "etc/broker_local.json").read_text())
        self.config["detector"] = [SMALL_DETECTOR]
        self.config["frontend_directory"] = str(work)
        for stream in ("zeromq_preview", "zeromq_metadata"):
            self.config[stream] = {"socket_address": f"tcp://{HOST}:{free_port()}", "enabled": True, "period_ms": 1000}
        self.config["image_buffer_MiB"] = 256
        self.config |= config
        (self.work / "broker.json").write_text(json.dumps(self.config, indent=2))
        address = f"{HOST}:{free_port()}"
        self.url = f"http://{address}"
        self.api = self.client()
        super().__init__("broker", [BROKER, "broker.json", address], work)
        wait_for(self.answers, "the broker does not answer")

    def client(self, token=None):
        return jfjoch_client.DefaultApi(RecordingClient(jfjoch_client.Configuration(host=self.url, access_token=token)))

    def answers(self):
        assert self.running(), "the broker did not start"
        try:
            return self.api.version_get()
        except urllib3.exceptions.HTTPError:
            return False

    def raw(self, method, path, body=None, **headers):
        """A request as plain HTTP; body: bytes, text, or anything else to be sent as JSON."""
        if body is not None and not isinstance(body, (bytes, str)):
            body = json.dumps(body)
        response = urllib3.request(method, self.url + path, body=body, headers=headers, timeout=60, retries=False)
        requests_made.append((method, path.split("?")[0], response.status))
        return response

    def state(self):
        return self.api.status_get().state

    def initialize(self):
        self.api.initialize_post()
        self.api.wait_till_done_post(timeout=30)
        assert self.state() == "Idle"

    def configure(self, group, **change):
        """Changes some of a group of settings and leaves the rest as it is."""
        settings = getattr(self.api, f"config_{group}_get")()
        for field, value in change.items():
            setattr(settings, field, value)
        getattr(self.api, f"config_{group}_put")(settings)
        if group == "detector":  # a change starts a calibration
            self.api.wait_till_done_post(timeout=30)

    def upload(self, images):
        """Gives the mock card the images of a collection (as random_module_images() makes them); it repeats them."""
        self.configure("detector", internal_frame_generator_images=len(images))
        for i, image in enumerate(images):
            self.api.config_internal_generator_image_put(id=i, body=as_uploaded(image))

    def remember_settings(self):
        self.settings = {path: self.raw("GET", path).json() for path in (
            "/config/azim_int", "/config/bragg_integration", "/config/dark_mask", "/config/detector", "/config/file_writer",
            "/config/image_format", "/config/indexing", "/config/instrument", "/config/roi", "/config/rugnux",
            "/config/spot_finding", "/config/zeromq_metadata", "/config/zeromq_preview")}

    def reset(self):
        """Back to how the broker was at remember_settings(), and its files are removed."""
        self.initialize()
        for path, settings in self.settings.items():
            assert self.raw("PUT", path, settings).status == 200
        self.api.wait_till_done_post(timeout=30)
        self.api.config_user_mask_put(bytes(4 * 1030 * 1064))
        self.api.config_internal_generator_image_put(id=0, body=bytes(2 * 2 * 512 * 1024))
        for file in self.work.rglob("*.h5*"):
            file.unlink()

    def collect(self, **settings):
        """A whole collection; returns the path of its master file."""
        self.api.start_post(dataset(**settings))
        self.api.wait_till_done_post(timeout=30)
        return self.work / f"{settings.get('file_prefix')}_master.h5"


class Writer(Program):
    def __init__(self, work, address, *options):
        super().__init__("writer", [WRITER, "-m", "256", *options, address], work)


def dataset(**settings):
    """The settings every /start needs, and those of the test."""
    required = dict(beam_x_pxl=500, beam_y_pxl=520, detector_distance_mm=100, incident_energy_ke_v=12.4)
    return jfjoch_client.DatasetSettings(**required | settings)
