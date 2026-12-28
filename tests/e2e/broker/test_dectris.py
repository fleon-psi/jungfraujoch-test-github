# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""Collections from a DECTRIS detector, played by dectris.py. Here the broker analyses the images itself, so the
numbers it answers can be compared with numpy."""

import socket

import h5py
import hdf5plugin  # noqa: F401 - the filters for h5py
import numpy as np
import pytest

import jfjoch_client as jf
from dectris import HEIGHT, WIDTH, Detector
from harness import HOST, Broker, dataset, known_defect, wait_for
from images import HC

Y, X = np.mgrid[:HEIGHT, :WIDTH]
SPOTS = [(x, y) for x in (100, 200, 400, 500) for y in (60, 130, 200, 300, 370, 440)]


def images_with_spots(n_images):
    """Background of 5 counts and spots of 3 x 3 pixels: i + 10 spots in image i."""
    images = np.random.default_rng(20261228).poisson(5, (n_images, HEIGHT, WIDTH)).astype(np.uint16)
    for i, image in enumerate(images):
        for x, y in SPOTS[:10 + i]:
            image[y - 1:y + 2, x - 1:x + 2] += 500
    return images


@pytest.fixture
def detector(tmp_path):
    try:
        with socket.create_server((HOST, 80)):
            pass
    except PermissionError:
        pytest.skip("port 80 is not allowed: run as root, or where 'unshare -rn' works")
    detector = Detector(tmp_path)
    yield detector
    detector.stop()


@pytest.fixture
def broker(detector, tmp_path):
    broker = Broker(
        tmp_path, detector=[{"description": "DECTRIS", "serial_number": "-", "type": "DECTRIS", "hostname": [HOST]}],
        detector_settings={"frame_time_us": 1000, "internal_frame_generator": False},
        dark_mask={"detector_threshold_keV": 4, "frame_time_us": 1000, "number_of_frames": 0,  # none
                   "max_allowed_pixel_count": 1, "max_frames_with_signal": 10})
    wait_for(lambda: detector.running() and connects(80), "the stand-in for the detector does not answer")
    yield broker
    broker.stop()


def connects(port):
    with socket.socket() as s:
        return s.connect_ex((HOST, port)) == 0


def collect(broker, detector, images, **settings):
    broker.api.start_post(dataset(file_prefix="run", beam_x_pxl=300, beam_y_pxl=250, images_per_trigger=len(images),
                                  image_time_us=1000, **settings))
    detector.send(images)
    broker.api.wait_till_done_post(timeout=30)
    return broker.work / "run_master.h5"


def test_images_and_their_analysis(broker, detector):
    broker.initialize()
    assert broker.api.detector_status_get().state == "Idle"
    selected = broker.api.config_select_detector_get().detectors[0]
    assert (selected.description, selected.width, selected.height) == ("Replayed detector", WIDTH, HEIGHT)

    broker.configure("azim_int", polarization_corr=False, solid_angle_corr=False, low_q_recip_a=0.5, high_q_recip_a=1.5,
                     q_spacing=0.125)
    broker.api.config_roi_put(jf.RoiDefinitions(
        box=jf.RoiBoxList(rois=[jf.RoiBox(name="box", min_x_pxl=90, max_x_pxl=120, min_y_pxl=50, max_y_pxl=65)]),
        circle=jf.RoiCircleList(rois=[jf.RoiCircle(name="circle", center_x_pxl=300, center_y_pxl=250, radius_pxl=12)]),
        azim=jf.RoiAzimList(rois=[jf.RoiAzimuthal(name="ring", q_min_recip_a=1, q_max_recip_a=1.5)])))
    broker.configure("spot_finding", photon_count_threshold=100)
    images = images_with_spots(4)
    master = collect(broker, detector, images)

    q = 4 * np.pi * np.sin(np.arctan(np.hypot(X - 300, Y - 250) * 0.075 / 100) / 2) * 12.4 / HC
    regions = {"box": (X >= 90) & (X <= 120) & (Y >= 50) & (Y <= 65),
               "circle": (X - 300) ** 2 + (Y - 250) ** 2 <= 144,
               "ring": (q >= 1) & (q < 1.5)}
    with h5py.File(master) as f:
        np.testing.assert_array_equal(f["/entry/data/data"][()], images)
        np.testing.assert_array_equal(f["/entry/image/pixel_sum"][()], images.sum(axis=(1, 2)))
        np.testing.assert_array_equal(f["/entry/image/max_value"][()], images.max(axis=(1, 2)))
        for name, region in regions.items():
            result, pixels = f[f"/entry/roi/{name}"], images[:, region].astype(float)
            assert result["npixel"][()].tolist() == [region.sum()] * 4, name
            np.testing.assert_array_equal(result["sum"][()], pixels.sum(axis=1), name)
            np.testing.assert_array_equal(result["sum_sq"][()], (pixels ** 2).sum(axis=1), name)
            np.testing.assert_array_equal(result["max"][()], pixels.max(axis=1), name)
            np.testing.assert_allclose(result["x"][()], (pixels * X[region]).sum(axis=1) / pixels.sum(axis=1), rtol=1e-5)
        bins = np.where((q >= 0.5) & (q < 1.5), (q - 0.5) // 0.125, -1)
        means = [[image[bins == i].mean() for i in range(8)] for image in images]
        np.testing.assert_allclose(f["/entry/azint/image"][:, 0], means, rtol=1e-3)
        for i in range(4):
            found = zip(f["/entry/MX/peakXPosRaw"][i], f["/entry/MX/peakYPosRaw"][i], f["/entry/MX/peakTotalIntensity"][i])
            found = sorted((round(float(x)), round(float(y))) for x, y, counts in found if counts)
            assert found == sorted(SPOTS[:10 + i])

    scan = broker.api.result_scan_get().images
    assert [image.pixel_sum for image in scan] == images.sum(axis=(1, 2)).tolist()
    assert [image.spots for image in scan] == [10, 11, 12, 13]
    plots = {plot.title: plot.y for plot in broker.api.preview_plot_get(type="roi_sum", binning=1).plot}
    for name, region in regions.items():
        assert plots[name] == images[:, region].sum(axis=1).tolist()
        raw = np.frombuffer(broker.api.preview_plot_bin_get(type="roi_sum", roi=name), np.float32)
        assert raw.tolist() == plots[name]


@known_defect("the setting is ignored for a DECTRIS detector: the spots are searched and saved")
def test_without_spot_finding(broker, detector):
    broker.initialize()
    collect(broker, detector, images_with_spots(2), spot_finding=False)
    assert [image.spots for image in broker.api.result_scan_get().images] == [0, 0]


def test_dark_images_give_the_mask(broker, detector):
    """20 dark images; a pixel is bad if more than 5 of them have more than 3 counts."""
    broker.configure("dark_mask", number_of_frames=20, max_allowed_pixel_count=3, max_frames_with_signal=5)
    dark = np.zeros((20, HEIGHT, WIDTH), np.uint16)
    dark[:6, 100, 200] = 4  # bad
    dark[:5, 101, 200] = 4  # too seldom
    dark[:, 102, 200] = 3  # too few
    broker.api.initialize_post()
    detector.send(dark)
    broker.api.wait_till_done_post(timeout=20)
    assert broker.state() == "Idle"
    mask = np.frombuffer(broker.api.config_mask_get(), np.uint32).reshape(HEIGHT, WIDTH)
    assert np.argwhere(mask).tolist() == [[100, 200]]

    images = np.full((1, HEIGHT, WIDTH), 1, np.uint16)
    collect(broker, detector, images)
    assert broker.api.result_scan_get().images[0].pixel_sum == HEIGHT * WIDTH - 1


def test_error_and_the_way_out_of_it(broker, detector):
    """Dark images of another detector: the initialization fails, nothing can be started, the next one is good."""
    broker.configure("dark_mask", number_of_frames=20, max_allowed_pixel_count=3, max_frames_with_signal=5)
    dark = np.zeros((20, HEIGHT, WIDTH), np.uint16)
    broker.api.initialize_post()
    detector.send(dark, pixel_size_x=100e-6)
    answer = broker.raw("POST", "/wait_till_done?timeout=20")
    assert answer.status == 500 and "pixel size" in answer.json()["msg"]
    status = broker.api.status_get()
    assert (status.state, status.message_severity) == ("Error", "error")
    assert broker.raw("POST", "/start", dataset().to_dict()).status == 500
    assert broker.raw("POST", "/wait_until_running?timeout=0").status == 500

    broker.configure("dark_mask", number_of_frames=21)
    broker.api.initialize_post()
    detector.send(np.zeros((21, HEIGHT, WIDTH), np.uint16))
    broker.api.wait_till_done_post(timeout=20)
    assert broker.state() == "Idle"


def test_detector_that_does_not_answer(broker, detector):
    detector.kill()
    broker.api.initialize_post()
    answer = broker.raw("POST", "/wait_till_done?timeout=20")
    assert answer.status == 500 and "not connected" in answer.json()["msg"]
    assert broker.state() == "Error"


def test_cancel_while_no_image_comes(broker, detector):
    broker.initialize()
    broker.api.start_post(dataset(images_per_trigger=10, image_time_us=1000))
    broker.api.cancel_post()
    broker.api.wait_till_done_post(timeout=20)
    assert broker.api.status_get().message == "Data collection cancelled"
