# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""A stand-in for a DECTRIS detector: tools/fake_simplon.py answers the control interface, and the images are sent
from here, as the stream2 of the detector does. The broker takes the control interface on port 80 only."""

import sys

import cbor2
import urllib3
import zmq

from harness import HOST, SOURCE, Program, wait_for
from images import to_cbor_array

WIDTH, HEIGHT = 600, 500


class Detector(Program):
    def __init__(self, work):
        super().__init__("simplon", [sys.executable, str(SOURCE / "tools/fake_simplon.py"), "--width", str(WIDTH),
                                     "--height", str(HEIGHT), "--pixel-size", "75e-6"], work)
        self.context = zmq.Context()
        self.stream = self.context.socket(zmq.PUSH)
        self.stream.bind(f"tcp://{HOST}:31001")

    def stop(self):
        self.context.destroy(linger=0)
        super().stop()

    def setting(self, name):
        return urllib3.request("GET", f"http://{HOST}/detector/api/1.8.0/config/{name}").json()["value"]

    def send(self, images, **start):
        """A whole series: the start message, the images and the end message; `start` changes the start message.
        A detector sends once it is armed: the last thing it is told before is the number of images."""
        wait_for(lambda: self.setting("nimages") == len(images), "the detector is not armed")
        series = {"series_id": 1, "series_unique_id": "series"}
        start = {
            "type": "start", "number_of_images": len(images), "channels": ["default"],
            "image_size_x": WIDTH, "image_size_y": HEIGHT, "image_dtype": str(images.dtype), "saturation_value": 65534,
            "beam_center_x": 300.0, "beam_center_y": 250.0, "pixel_size_x": 75e-6, "pixel_size_y": 75e-6,
            "sensor_material": "Si", "sensor_thickness": 320e-6,
            "detector_description": "Replayed detector", "detector_serial_number": "replay-1",
        } | start
        for message in [start, *[{"type": "image", "image_id": i, "start_time": [i, 1000], "stop_time": [i + 1, 1000],
                                  "real_time": [1, 1000], "data": {"default": to_cbor_array(image)}}
                                 for i, image in enumerate(images)], {"type": "end"}]:
            self.stream.send(cbor2.dumps(cbor2.CBORTag(55799, message | series)))
