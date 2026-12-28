# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""Requests that must be refused with a 4xx answer and leave the broker as it was. The values for the first tests
come from broker/jfjoch_api.yaml, so a new setting is tested as soon as it is defined."""

import json

import numpy as np
import pytest

from api_definition import JSON_REQUESTS, resolve
from harness import known_defect
from images import write_tiff

START = {"beam_x_pxl": 500, "beam_y_pxl": 520, "detector_distance_mm": 100, "incident_energy_keV": 12.4}
MIB = 1024 * 1024

JSON_PATHS = pytest.mark.parametrize("method, path", JSON_REQUESTS, ids=[path for _, path in JSON_REQUESTS])


def settings(broker, path):
    """What the broker answers for the settings of this path; it must be the same after a refusal."""
    if path == "/start":
        return broker.state()
    return broker.raw("GET", path).json()


def valid_body(broker, path):
    return {"/start": START, "/config/select_detector": {"id": 0}}.get(path) or settings(broker, path)


def not_refused(broker, method, path, bodies):
    """Sends every body; returns those that were not refused with 400 or that changed the settings."""
    before, wrong = settings(broker, path), []
    for name, body in bodies.items():
        status = broker.raw(method, path, body).status
        after = settings(broker, path)
        if status != 400 or after != before:
            wrong.append((name, status))
        if after != before:  # not refused: undo it, so that the other values are judged on their own
            broker.raw("POST", "/wait_till_done")
            if path != "/start":
                broker.raw(method, path, before)
                broker.raw("POST", "/wait_till_done")
    return wrong


@JSON_PATHS
def test_values_outside_the_definition(shared_broker, method, path):
    schema, valid = JSON_REQUESTS[method, path], valid_body(shared_broker, path)
    bodies = {"malformed": '{"a":', "empty": "", "a list": "[]", "a number": "3", "null": "null", "nested": '{"a":' * 1000}
    for name in schema.get("required", []):
        bodies[f"no {name}"] = {k: v for k, v in valid.items() if k != name}
    for name, field in schema["properties"].items():
        field = resolve(field)
        if name in ("header_appendix", "image_appendix"):  # any JSON is allowed
            continue
        bodies[f"{name} is null"] = valid | {name: None}
        if "minimum" in field:
            bodies[f"{name} too small"] = valid | {name: float(field["minimum"]) - 1 if field["type"] == "number" else field["minimum"] - 1}
        if "maximum" in field:
            bodies[f"{name} too large"] = valid | {name: float(field["maximum"]) + 1 if field["type"] == "number" else field["maximum"] + 1}
        if field.get("type") in ("number", "integer", "boolean"):
            bodies[f"{name} is a text"] = valid | {name: "text"}
        elif "type" in field:
            bodies[f"{name} is a number"] = valid | {name: 17}
    assert not_refused(shared_broker, method, path, bodies) == [(name, 200) for name in KNOWN_DEFECTS.get(path, [])]


# Accepted although the definition says otherwise. To be emptied: the test fails as soon as one is refused.
KNOWN_DEFECTS = {
    "/config/rugnux": ["a list", "a number", "null"],
    "/config/roi": ["box is null", "box is a number", "azim is null", "azim is a number"],
}


@known_defect("answers 500 instead of 400")
@pytest.mark.parametrize("path, name", [(path, name) for (_, path), schema in JSON_REQUESTS.items()
                                        for name, field in schema["properties"].items()
                                        if resolve(field).get("type") == "string" and "enum" in resolve(field)
                                        and path != "/start"])
def test_unknown_name_in_a_list_of_choices(shared_broker, path, name):
    assert not_refused(shared_broker, "PUT", path, {name: valid_body(shared_broker, path) | {name: "nonsense"}}) == []


def test_unknown_compression(shared_broker):
    assert not_refused(shared_broker, "POST", "/start", {"compression": START | {"compression": "gzip"}}) == []


@known_defect("1.5 is accepted for an integer and cut to 1")
def test_fraction_for_an_integer(shared_broker):
    assert not_refused(shared_broker, "PUT", "/config/bragg_integration", {"max_hkl": {"integration_model": "BoxSum", "max_hkl": 1.5}}) == []


@pytest.mark.parametrize("path, change", [
    ("/config/azim_int", {"q_bins": 10}),  # and a spacing
    ("/config/azim_int", {"q_binning": "log10"}),  # with a spacing
    ("/config/azim_int", {"high_q_recipA": 0.05}),  # below the lower limit
    ("/config/detector", {"frame_time_us": 1}),
    ("/config/detector", {"count_time_us": 2}),
    ("/config/detector", {"eiger_bit_depth": 12}),
    ("/config/image_format", {"bit_depth_image": 12}),
    ("/config/file_writer", {"format": "CBF"}),
    ("/config/file_writer", {"format": "TIFF"}),
    ("/config/spot_finding", {"min_pix_per_spot": 10, "max_pix_per_spot": 5}),
    ("/config/spot_finding", {"high_resolution_limit": 50, "low_resolution_limit": 2}),
], ids=str)
def test_settings_that_contradict_each_other(shared_broker, path, change):
    assert not_refused(shared_broker, "PUT", path, {"both": settings(shared_broker, path) | change}) == []


BOX = {"name": "x", "min_x_pxl": 1, "max_x_pxl": 2, "min_y_pxl": 1, "max_y_pxl": 2}


@pytest.mark.parametrize("path, change", [
    pytest.param(path, change, marks=known_defect(reason), id=name) for name, path, change, reason in [
        ("negative preview period", "/config/zeromq_preview", {"period_ms": -5},
         "accepted; the next collection ends after 30 s with an error, and no other can start until the broker is restarted"),
        ("two regions of one name", "/config/roi", {"box": {"rois": [BOX, BOX | {"max_x_pxl": 3}]}},
         "accepted; then no collection starts: 'Cannot create HDF5 dataset bit_index'"),
        ("slash in the name of a region", "/config/roi", {"box": {"rois": [BOX | {"name": "a/b"}]}},
         "accepted; then no collection starts: 'Cannot open/create HDF5 group a/b'"),
        ("box with its limits exchanged", "/config/roi", {"box": {"rois": [BOX | {"min_x_pxl": 9}]}}, "accepted"),
        ("negative resolution", "/config/spot_finding", {"high_resolution_limit": -1}, "accepted"),
        ("count time above the frame time", "/config/detector", {"count_time_us": 1500}, "accepted"),
    ]])
def test_settings_that_make_no_sense(shared_broker, path, change):
    assert not_refused(shared_broker, "PUT", path, {"both": settings(shared_broker, path) | change}) == []


@pytest.mark.parametrize("change", [
    {"file_prefix": "../x"}, {"file_prefix": "/tmp/x"}, {"file_prefix": "a/../../x"},
    {"detector_distance_mm": 0}, {"images_per_trigger": 10 ** 8}, {"ntrigger": 10 ** 8},
    {"image_time_us": 1500}, {"image_time_us": 500},  # not a multiple of the frame time
    {"tokens": [""]},
    {"goniometer": {"step": 0.1, "vector": [0, 0, 0]}}, {"goniometer": {"step": 0.1, "vector": [1, 0]}},
    {"grid_scan": {"n_fast": 0, "step_x_um": 1, "step_y_um": 1}},
    {"grid_scan": {"n_fast": 3, "step_x_um": 0, "step_y_um": 1}},
    {"xray_fluorescence_spectrum": {"energy_eV": [1, 2], "data": [1]}},
    {"smargon": {}},
    {"space_group_number": 96, "unit_cell": {"a": 79, "b": 38, "c": 79, "alpha": 90, "beta": 90, "gamma": 90}},
], ids=str)
def test_start_that_makes_no_sense(shared_broker, change):
    assert not_refused(shared_broker, "POST", "/start", {"start": START | change}) == []


@known_defect("answers 200 and fails later; the broker then needs a restart, see test_states.py")
def test_file_name_with_a_zero_byte(broker):
    assert broker.raw("POST", "/start", START | {"file_prefix": "a\0b"}).status == 400


@known_defect("answers 500, 'filesystem error: status: File name too long'")
def test_file_name_that_is_too_long(shared_broker):
    assert shared_broker.raw("POST", "/start", START | {"file_prefix": "a" * 300}).status == 400


@pytest.mark.parametrize("method, path, body, status", [
    ("GET", "/nowhere", None, 404),
    ("GET", "/start", None, 404),
    ("DELETE", "/status", None, 404),
    ("PUT", "/config/rugnux/model", b"", 400),
    ("PUT", "/config/rugnux/model", b"not a model", 400),
    ("PUT", "/config/rugnux/model", b" " * 65 * MIB, 413),
    ("PUT", "/config/internal_generator_image", b"", 400),
    ("PUT", "/config/internal_generator_image", b"\0" * 100, 400),
    ("PUT", "/config/internal_generator_image?id=-1", b"\0" * 2 * MIB, 400),
    ("PUT", "/config/internal_generator_image?id=1", b"\0" * 2 * MIB, 400),  # there is one image
    ("PUT", "/config/internal_generator_image?id=128", b"\0" * 2 * MIB, 400),
    ("PUT", "/config/user_mask", b"", 400),
    ("PUT", "/config/user_mask", b"\0" * 400, 400),
    ("GET", "/preview/pedestal.tiff", None, 400),
    ("GET", "/preview/pedestal.tiff?gain_level=3", None, 400),
    ("GET", "/preview/plot", None, 400),
    ("GET", "/preview/plot?type=nonsense", None, 400),
    ("GET", "/preview/plot?type=azint&binning=-1", None, 400),
    ("GET", "/rugnux/model.cif", None, 404),
    ("GET", "/rugnux/map.ccp4", None, 404),
    ("GET", "/rugnux/map.ccp4?type=nonsense", None, 400),
    ("GET", "/image_buffer/image.cbor", None, 404),
    ("GET", "/image_buffer/image.tiff", None, 404),
    ("GET", "/image_buffer/image.jpeg", None, 404),
    ("GET", "/image_buffer/start.cbor", None, 404),
    ("GET", "/result/scan", None, 404),
    ("GET", "/xfel/pulse_id", None, 404),
    ("GET", "/xfel/event_code", None, 404),
    ("GET", "/detector/status", None, 404),
    ("GET", "/frontend/../broker.json", None, 404),
    ("POST", "/wait_till_done?timeout=-1", None, 400),
    ("POST", "/wait_till_done?timeout=3601", None, 400),
    ("POST", "/wait_until_running?timeout=-1", None, 400),
])
def test_other_requests(shared_broker, method, path, body, status):
    assert shared_broker.raw(method, path, body).status == status
    assert shared_broker.state() == "Idle"


@known_defect("see the reason of each")
@pytest.mark.parametrize("method, path, body, status", [
    pytest.param(*request, id=reason) for *request, reason in [
        ("PUT", "/config/select_detector", {"id": 99}, 400, "unknown detector answers 500"),
        ("PUT", "/config/user_mask.tiff", b"not a TIFF", 400, "bad mask TIFF answers 500"),
        ("PUT", "/config/internal_generator_image.tiff", b"not a TIFF", 400, "bad generator TIFF answers 500"),
        ("PUT", "/config/internal_generator_image.tiff?id=1", write_tiff(np.zeros((1024, 1024), np.uint16)), 400,
         "TIFF for an image the generator does not have is accepted"),
        ("POST", "/wait_till_done?timeout=abc", None, 400, "timeout that is not a number is ignored"),
        ("PUT", "/config/internal_generator_image?id=abc", b"\0" * 2 * MIB, 400, "image number that is not a number is taken as 0"),
        ("GET", "/preview/plot?type=azint&azint_unit=nonsense", None, 400, "unknown unit is ignored"),
        ("GET", "/statistics/data_collection", None, 404, "answers a collection of 0 images before the first one"),
    ]])
def test_other_requests_with_a_wrong_answer(shared_broker, method, path, body, status):
    assert shared_broker.raw(method, path, body).status == status


@known_defect("answers null; the definition says an array")
def test_calibration_statistics_without_a_calibration(broker):
    broker.api.deactivate_post()
    assert broker.raw("GET", "/statistics/calibration").json() == []
