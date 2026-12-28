# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""Collections with uploaded images: the files and the answers of the broker must hold these images, pixel by pixel,
and the settings that were sent. The mock card hands on the images but computes nothing: spots, regions of interest
and pixel sums of a collection are in test_dectris.py."""

import io
import json

import cbor2
import h5py
import hdf5plugin  # noqa: F401 - the filters for h5py
import numpy as np
import pytest
import zmq
from PIL import Image

import jfjoch_client as jf
from harness import SMALL_DETECTOR, known_defect
from images import HC, assemble, cbor_array, random_module_images, read_tiff, write_tiff

DETECTOR = "/entry/instrument/detector/"
ERROR = -32768  # the value of a pixel that is masked or between the modules, 16 bit


def expected(uploaded, n_images, gap=ERROR, detector=SMALL_DETECTOR):
    return np.stack([assemble(uploaded[i % len(uploaded)], detector, gap) for i in range(n_images)])


@pytest.mark.parametrize("layout, compression, dtype, depth, signed", [
    ("NXmxVDS", "bslz4", np.int16, None, None),
    ("NXmxLegacy", "bszstd", np.uint16, 16, False),
    ("NXmxIntegrated", "bszstd_rle", np.int32, 32, True),
    ("NXmxVDS", "bszstd_rlehuf", np.uint8, 8, False),
    ("NXmxLegacy", "none", np.uint32, 32, False),
    ("NXmxIntegrated", "bslz4", np.int8, 8, True),
])
def test_images_are_those_uploaded(broker, layout, compression, dtype, depth, signed):
    uploaded = random_module_images(4, 2, dtype, 0, np.iinfo(dtype).max // 2)
    if dtype().itemsize == 4:
        uploaded[:, :, 256:] = 0  # see as_uploaded()
    broker.api.config_file_writer_put(jf.FileWriterSettings(format=layout))
    broker.configure("image_format", bit_depth_image=depth, signed_output=signed)
    broker.upload(uploaded)
    master = broker.collect(file_prefix="run", images_per_trigger=7, images_per_file=3, compression=compression)

    files = {"NXmxIntegrated": ["run_master.h5"]}.get(
        layout, ["run_data_000001.h5", "run_data_000002.h5", "run_data_000003.h5", "run_master.h5"])
    assert sorted(f.name for f in broker.work.glob("*.h5*")) == files
    with h5py.File(master) as f:
        data = f["/entry/data"]
        if layout == "NXmxLegacy":
            assert sorted(data) == ["data_000001", "data_000002", "data_000003"]
            images = np.concatenate([data[name][()] for name in sorted(data)])
        else:
            assert data["data"].is_virtual == (layout == "NXmxVDS")
            images = data["data"][()]
        assert images.dtype == dtype
        gap = f[DETECTOR + "error_value"][()]
        assert gap == (np.iinfo(dtype).min if np.iinfo(dtype).min < 0 else np.iinfo(dtype).max)
    np.testing.assert_array_equal(images, expected(uploaded, 7, gap))

    # The same images as the broker answers them
    assert broker.api.image_buffer_status_get().image_numbers == list(range(7))
    for i in (0, 6):
        message = cbor2.loads(broker.api.image_buffer_image_cbor_get(id=i))
        assert (message["type"], message["image_id"]) == ("image", i)
        np.testing.assert_array_equal(cbor_array(message["data"]["default"]), images[i])
        np.testing.assert_array_equal(read_tiff(broker.api.image_buffer_image_tiff_get(id=i)), images[i])


def test_modules_go_where_the_detector_has_them(start_broker):
    """Five modules, three of them rotated: the 2.5M of the example configuration."""
    broker = start_broker(detector=[CUSTOM_DETECTOR])
    uploaded = random_module_images(2, 5)
    broker.upload(uploaded)
    with h5py.File(broker.collect(file_prefix="run", images_per_trigger=2)) as f:
        np.testing.assert_array_equal(f["/entry/data/data"][()], expected(uploaded, 2, detector=CUSTOM_DETECTOR))


CUSTOM_DETECTOR = {
    "description": "Rotated modules", "serial_number": "TEST2", "type": "JUNGFRAU", "udp_interface_count": 1,
    "mirror_y": False,
    "custom_geometry": [{"x0": 292, "y0": 0, "fast_axis": "Xp", "slow_axis": "Yp"},
                        {"x0": 513, "y0": 535, "fast_axis": "Yp", "slow_axis": "Xn"},
                        {"x0": 1062, "y0": 535, "fast_axis": "Yp", "slow_axis": "Xn"},
                        {"x0": 1611, "y0": 535, "fast_axis": "Yp", "slow_axis": "Xn"},
                        {"x0": 292, "y0": 1587, "fast_axis": "Xp", "slow_axis": "Yp"}]}


def placement(y0, x_shift=0, y_shift=0):
    """A module of the small detector as it lies in the image: its first line is y0, the image is upside down."""
    return dict(x0=0, y0=y0, fast_axis="Xp", slow_axis="Yn", x0_plane=x_shift, y0_plane=y0 + y_shift, fast_step=[1, 0], slow_step=[0, -1])


def test_measured_module_positions_are_in_the_file(broker):
    measured = [placement(1063, 0.25, 0.5), placement(513, -0.5, 1)]
    with h5py.File(broker.collect(file_prefix="run", images_per_trigger=1, module_placement=measured)) as f:
        for module, first_line, x, y in ((0, 550, 0.25, 550.5), (1, 0, -0.5, 1)):
            group = f[DETECTOR + f"module_{module}"]
            assert group["data_origin"][()].tolist() == [first_line, 0]
            offset = group["module_offset"][()] * group["module_offset"].attrs["vector"]
            np.testing.assert_allclose(offset, [-x * 75e-6, -y * 75e-6, 0], atol=1e-9)  # NeXus axes point the other way


@pytest.mark.parametrize("modules", [[513], [513, 513], [513, 1062]], ids=["missing", "twice", "elsewhere"])
def test_module_positions_of_another_detector_are_refused(shared_broker, modules):
    start = dict(beam_x_pxl=500, beam_y_pxl=520, detector_distance_mm=100, incident_energy_keV=12.4,
                 module_placement=[placement(y0) for y0 in modules])
    assert shared_broker.raw("POST", "/start", start).status == 400
    assert shared_broker.state() == "Idle"


def test_settings_of_the_dataset_are_in_the_master_file(broker):
    broker.api.config_instrument_put(jf.InstrumentMetadata(
        source_name="A source", source_type="Free-Electron Laser", instrument_name="An instrument"))
    master = broker.collect(
        file_prefix="folder/run", beam_x_pxl=510.5, beam_y_pxl=530, detector_distance_mm=150, incident_energy_ke_v=11,
        images_per_trigger=5, ntrigger=2, image_time_us=3000, sample_name="A sample", space_group_number=19,
        unit_cell=jf.UnitCell(a=40, b=50, c=60, alpha=90, beta=90, gamma=90), sample_temperature_k=100,
        total_flux=1e12, transmission=0.25, beam_size_x_um=20, beam_size_y_um=10, ring_current_m_a=400,
        poni_rot1_rad=0.01, poni_rot2_rad=0.02,
        header_appendix={"hdf5": {"number": 1.5, "text": "abc"}, "other": 1})
    with h5py.File(master) as f:
        assert f["/entry/data/data"].shape == (10, 1064, 1030)
        for path, value in {
            "instrument/detector/distance": 0.15,
            "instrument/detector/detector_distance": 0.15,
            "instrument/detector/beam_center_x": 510.5,
            "instrument/detector/beam_center_y": 530,
            "instrument/detector/x_pixel_size": 75e-6,
            "instrument/detector/y_pixel_size": 75e-6,
            "instrument/detector/frame_time": 3e-3,
            "instrument/detector/number_of_cycles": 3,
            "instrument/detector/detectorSpecific/nimages": 5,
            "instrument/detector/detectorSpecific/ntrigger": 2,
            "instrument/detector/detectorSpecific/nimages_collected": 10,
            "instrument/detector/detectorSpecific/x_pixels_in_detector": 1030,
            "instrument/detector/detectorSpecific/y_pixels_in_detector": 1064,
            "instrument/detector/transformations/rot1": 0.01,
            "instrument/detector/transformations/rot2": 0.02,
            "instrument/beam/incident_wavelength": HC / 11,
            "instrument/beam/total_flux": 1e12,
            "instrument/beam/incident_beam_size": [20e-6, 10e-6],
            "instrument/attenuator/attenuator_transmission": 0.25,
            "source/current": 0.4,
            "sample/unit_cell": [40, 50, 60, 90, 90, 90],
            "sample/space_group_number": 19,
            "sample/temperature": 100,
            "user/number": 1.5,
        }.items():
            np.testing.assert_allclose(f["/entry/" + path][()], value, rtol=1e-6, err_msg=path)
        for path, value in {
            "definition": "NXmx",
            "instrument/name": "An instrument",
            "source/name": "A source",
            "source/type": "Free-Electron Laser",
            "instrument/detector/description": "JUNGFRAU 1M",
            "instrument/detector/serial_number": "TEST1",
            "sample/name": "A sample",
            "user/text": "abc",
        }.items():
            assert f["/entry/" + path][()].decode() == value, path
        assert "other" not in f["/entry/user"]


def test_rotation_is_in_the_file_and_the_scan_result(broker):
    master = broker.collect(file_prefix="run", images_per_trigger=4, smargon=jf.DatasetSettingsSmargon(phi_deg=5, chi_deg=6),
                            goniometer=jf.RotationAxis(name="omega", step=0.5, start=10, vector=[-1, 0, 0]))
    with h5py.File(master) as f:
        axes = f["/entry/sample/goniometer"]
        np.testing.assert_allclose(axes["omega"], [10, 10.5, 11, 11.5])
        np.testing.assert_allclose(axes["omega_end"], [10.5, 11, 11.5, 12])
        np.testing.assert_allclose(axes["omega"].attrs["vector"], [-1, 0, 0])
        np.testing.assert_allclose(axes["phi"], 5)
        np.testing.assert_allclose(axes["chi"], 6)
        chain, axis = [], f["/entry/sample/depends_on"][()].decode()
        while axis != ".":
            chain.append(axis.split("/")[-1])
            axis = f[axis].attrs["depends_on"].decode()
        assert chain == ["phi", "chi", "omega"]
    assert [image.angle for image in broker.api.result_scan_get().images] == [10, 10.5, 11, 11.5]


def test_grid_scan_places_every_image(broker):
    """The axes stand still; chi is a zero as an encoder reads it."""
    master = broker.collect(file_prefix="run", images_per_trigger=5,
                            grid_scan=jf.GridScan(n_fast=3, step_x_um=5, step_y_um=10, snake=True),
                            goniometer=jf.RotationAxis(name="omega", step=0, start=90, vector=[-1, 0, 0]),
                            smargon=jf.DatasetSettingsSmargon(phi_deg=5, chi_deg=-1e-7))
    # The second line runs backwards; a line that is not complete is accepted
    assert {i.number: (i.nx, i.ny) for i in broker.api.result_scan_get().images} == {
        0: (0, 0), 1: (1, 0), 2: (2, 0), 3: (2, 1), 4: (1, 1)}
    with h5py.File(master) as f:
        np.testing.assert_allclose(f["/entry/sample/goniometer/omega"], 90)
        np.testing.assert_allclose(f["/entry/sample/goniometer/chi"], 0, atol=1e-6)


def test_long_images_are_summed(broker):
    """257 frames, a prime number the card cannot sum: the broker does it. Signed numbers, so they also cancel."""
    uploaded = random_module_images(1, 2, np.int16, -100, 100)
    broker.upload(uploaded)
    with h5py.File(broker.collect(file_prefix="run", images_per_trigger=1, image_time_us=257_000)) as f:
        assert f["/entry/data/data"].dtype == np.int32
        np.testing.assert_array_equal(f["/entry/data/data"][()], expected(257 * uploaded.astype(np.int32), 1, -2 ** 31))
        assert f[DETECTOR + "number_of_cycles"][()] == 257


def test_images_as_read_out(broker):
    """Raw image format: the modules one below the other, no pixel changed; conversion brings the image back."""
    uploaded = random_module_images(1, 2, np.uint16, 0, 60000)
    broker.upload(uploaded)
    broker.api.config_image_format_raw_post()
    with h5py.File(broker.collect(file_prefix="raw", images_per_trigger=1)) as f:
        np.testing.assert_array_equal(f["/entry/data/data"][()], uploaded.reshape(1, 1024, 1024))
        assert not f[DETECTOR + "geometry_transformation_applied"][()]
        assert not f[DETECTOR + "jungfrau_conversion_applied"][()]
    broker.api.config_image_format_conversion_post()
    broker.upload(uploaded // 4)
    with h5py.File(broker.collect(file_prefix="converted", images_per_trigger=1)) as f:
        np.testing.assert_array_equal(f["/entry/data/data"][()], expected((uploaded // 4).astype(np.int16), 1))


def test_masked_pixels(broker):
    """The user mask reaches the mask of the broker and of the file. (With apply_mask the card sets the pixels, not the mock.)"""
    uploaded = random_module_images(1, 2)
    broker.upload(uploaded)
    user_mask = np.zeros((1064, 1030), np.uint32)
    user_mask[100:103, 200:205] = 1
    broker.api.config_user_mask_put(user_mask.tobytes())

    def mask(answer):
        return np.frombuffer(answer, np.uint32).reshape(1064, 1030)

    np.testing.assert_array_equal(mask(broker.api.config_user_mask_get()), user_mask)
    np.testing.assert_array_equal(read_tiff(broker.api.config_user_mask_tiff_get()), user_mask)
    full = mask(broker.api.config_mask_get())
    np.testing.assert_array_equal(read_tiff(broker.api.config_mask_tiff_get()), full)
    assert broker.api.statistics_get().pixel_mask.user_mask == 15
    image = expected(uploaded, 1)
    np.testing.assert_array_equal(full & 1 != 0, image[0] == ERROR)  # bit 0: between the modules
    np.testing.assert_array_equal(full & 256 != 0, user_mask != 0)  # bit 8: the user's
    edge = np.zeros((514, 1030), bool)
    edge[[0, -1]] = edge[:, [0, -1]] = True
    chips = np.zeros((514, 1030), bool)
    chips[[255, 256, 257, 258]] = True
    chips[:, [255, 256, 257, 258, 513, 514, 515, 516, 771, 772, 773, 774]] = True
    for y0 in (0, 550):  # the image is the same upside down
        np.testing.assert_array_equal((full[y0:y0 + 514] >> 30) & 1, edge)
        np.testing.assert_array_equal(full[y0:y0 + 514] >> 31, chips)

    with h5py.File(broker.collect(file_prefix="run", images_per_trigger=1)) as f:
        np.testing.assert_array_equal(f[DETECTOR + "detectorSpecific/pixel_mask"][()], full)
        np.testing.assert_array_equal(f["/entry/data/data"][()], image)
        assert not f[DETECTOR + "pixel_mask_applied"][()]


def test_user_mask_as_tiff(shared_broker):
    user_mask = np.zeros((1064, 1030), np.uint32)
    user_mask[5, 6] = 1
    shared_broker.api.config_user_mask_tiff_put(write_tiff(user_mask))
    received = np.frombuffer(shared_broker.api.config_user_mask_get(), np.uint32).reshape(1064, 1030)
    shared_broker.api.config_user_mask_put(np.zeros_like(user_mask).tobytes())
    np.testing.assert_array_equal(received, user_mask)


def test_generator_image_as_tiff(broker):
    uploaded = random_module_images(1, 2, np.uint16)
    broker.api.config_internal_generator_image_tiff_put(body=write_tiff(uploaded.reshape(1024, 1024)))
    with h5py.File(broker.collect(file_prefix="run", images_per_trigger=1)) as f:
        np.testing.assert_array_equal(f["/entry/data/data"][()], expected(uploaded.astype(np.int16), 1))


def test_pedestal_is_the_mean_of_the_dark_images(broker):
    """All dark frames are the same image, so the pedestal is this image."""
    dark = random_module_images(1, 2, np.uint16, 0, 3000)
    broker.upload(dark)
    broker.configure("detector", jungfrau_pedestal_g0_frames=200)
    for _ in range(2):  # as part of the change of settings, and asked for
        np.testing.assert_array_equal(read_tiff(broker.api.preview_pedestal_tiff_get(gain_level=0)), dark.reshape(1024, 1024))
        statistics = broker.api.statistics_calibration_get()
        assert [(s.module_number, s.storage_cell_number, s.masked_pixels) for s in statistics] == [(0, 0, 0), (1, 0, 0)]
        np.testing.assert_allclose([s.pedestal_g0_mean for s in statistics], dark[0].mean(axis=(1, 2)), atol=1)
        broker.api.pedestal_post()
        broker.api.wait_till_done_post()
    with h5py.File(broker.collect(file_prefix="run", images_per_trigger=1, save_calibration=True)) as f:
        np.testing.assert_array_equal(f[DETECTOR + "calibration/pedestal_g0"][()], dark.reshape(1024, 1024))
        # Zero, but the variance is worked out in 32 bits from two numbers of up to 3000 squared
        assert f[DETECTOR + "calibration/pedestal_rms_g0"][()].max() <= 2


def test_pixels_in_a_wrong_gain_are_masked(broker):
    """Dark images with the two gain bits of a pixel in G2: no pedestal of G0, and the pixel is marked bad."""
    dark = random_module_images(1, 2, np.uint16, 0, 3000)
    dark[0, 1, 10, 20] |= 0xC000
    broker.upload(dark)
    broker.configure("detector", jungfrau_pedestal_g0_frames=200)
    mask = np.frombuffer(broker.api.config_mask_get(), np.uint32).reshape(1064, 1030)
    # The second module is in the upper half after the image was turned upside down
    assert np.argwhere(mask & 2).tolist() == [[513 - 10, 20]]
    assert broker.api.statistics_get().pixel_mask.wrong_gain == 1
    assert [s.masked_pixels for s in broker.api.statistics_calibration_get()] == [0, 1]


def test_azimuthal_integration(broker):
    """Without corrections a bin is the mean of its pixels; the same in the file, the plot and the stream."""
    uploaded = random_module_images(2, 2, high=1000)
    broker.upload(uploaded)
    broker.configure("azim_int", solid_angle_corr=False, polarization_corr=False, force_cpu=True,
                     low_q_recip_a=0.5, high_q_recip_a=3, q_spacing=0.125)
    y, x = np.mgrid[:1064, :1030]
    theta = np.arctan(np.hypot(x - 500, y - 520) * 0.075 / 100) / 2
    q = 4 * np.pi * np.sin(theta) * 12.4 / HC
    images = expected(uploaded, 2).astype(float)
    mask = np.frombuffer(broker.api.config_mask_get(), np.uint32).reshape(1064, 1030)
    bins = np.where((mask == 0) & (q >= 0.5) & (q < 3), (q - 0.5) // 0.125, -1)
    means = np.array([[image[bins == i].mean() for i in range(20)] for image in images])

    with h5py.File(broker.collect(file_prefix="run", images_per_trigger=2)) as f:
        azint = f["/entry/azint"]
        np.testing.assert_allclose(azint["bin_to_q"][0], 0.5625 + 0.125 * np.arange(20), rtol=1e-6)
        np.testing.assert_allclose(azint["image"][:, 0], means, rtol=1e-3)
        np.testing.assert_allclose(azint["dataset"][0], means.mean(axis=0), rtol=1e-3)
    plot = broker.api.preview_plot_get(type="azint", azint_unit="Q_recipA").plot[0]
    np.testing.assert_allclose(plot.x, 0.5625 + 0.125 * np.arange(20), rtol=1e-6)
    np.testing.assert_allclose(plot.y, means.mean(axis=0), rtol=1e-3)
    message = cbor2.loads(broker.api.image_buffer_image_cbor_get(id=1))
    np.testing.assert_allclose(cbor_array(message["az_int_profile"]).ravel(), means[1], rtol=1e-3)


def test_answers_agree_with_the_collection(broker):
    broker.upload(random_module_images(2, 2))
    broker.collect(file_prefix="run", images_per_trigger=6, run_number=17, run_name="a name", experiment_group="p12345", sample_name="x",
                   image_appendix={"text": "abc"},
                   unit_cell=jf.UnitCell(a=40, b=50, c=60, alpha=90, beta=90, gamma=90))
    api = broker.api
    statistics = api.statistics_data_collection_get()
    assert (statistics.file_prefix, statistics.run_number, statistics.experiment_group) == ("run", 17, "p12345")
    assert (statistics.images_expected, statistics.images_collected, statistics.images_sent, statistics.images_written) == (6,) * 4
    assert (statistics.detector_width, statistics.detector_height, statistics.detector_pixel_depth) == (1030, 1064, 2)
    assert (statistics.cancelled, statistics.collection_efficiency) == (False, 1)
    assert api.statistics_get().measurement == statistics

    scan = api.result_scan_get()
    assert scan.file_prefix == "run"
    assert [(i.number, i.efficiency) for i in scan.images] == [(i, 1) for i in range(6)]

    efficiency = api.preview_plot_get(type="image_collection_efficiency", binning=1).plot[0]
    assert (efficiency.x, efficiency.y) == (list(range(6)), [1] * 6)
    raw = np.frombuffer(api.preview_plot_bin_get(type="image_collection_efficiency"), np.float32)
    assert raw.tolist() == [1] * 6

    start = cbor2.loads(api.image_buffer_start_cbor_get())
    assert (start["type"], start["number_of_images"], start["series_id"], start["series_unique_id"]) == ("start", 6, 17, "a name")
    assert (start["image_size_x"], start["image_size_y"], start["image_dtype"]) == (1030, 1064, "int16")

    assert json.loads(cbor2.loads(api.image_buffer_image_cbor_get(id=0))["user_data"]) == {"text": "abc"}

    assert api.image_pusher_status_get().pusher_type == "HDF5"
    api.image_buffer_clear_post()
    assert broker.raw("GET", "/image_buffer/image.cbor?id=0").status == 404


def test_jpeg_shows_the_image(broker):
    """A module with counts and one without: colours differ between them, not within."""
    broker.upload(np.stack([np.stack([np.zeros((512, 1024), np.int16), np.full((512, 1024), 90, np.int16)])]))
    broker.collect(file_prefix="run", images_per_trigger=1)
    answer = broker.api.image_buffer_image_jpeg_get(id=0, saturation=100, show_beam_center=False, show_spots=False,
                                                    show_user_mask=False, show_roi=False, jpeg_quality=95)
    image = np.asarray(Image.open(io.BytesIO(answer)).convert("RGB")).astype(int)
    assert image.shape == (1064, 1030, 3)
    dark, bright = image[560:800, 20:240], image[20:240, 20:240]  # in one chip of each module
    assert dark.std(axis=(0, 1)).max() < 2 and bright.std(axis=(0, 1)).max() < 2
    assert abs(dark.mean(axis=(0, 1)) - bright.mean(axis=(0, 1))).max() > 50


def test_streams_for_a_monitor(broker):
    """What a program that listens to the preview and metadata sockets gets."""
    uploaded = random_module_images(2, 2)
    broker.upload(uploaded)
    broker.configure("zeromq_preview", period_ms=0)
    context = zmq.Context()
    received = {}
    sockets = {}
    for name in ("preview", "metadata"):
        sockets[name] = context.socket(zmq.SUB)
        sockets[name].subscribe(b"")
        sockets[name].setsockopt(zmq.RCVTIMEO, 5000)
        sockets[name].connect(broker.config[f"zeromq_{name}"]["socket_address"])
    broker.collect(file_prefix="warm-up", images_per_trigger=1)  # until a subscriber is connected it gets nothing
    broker.collect(file_prefix="run", images_per_trigger=6)
    for name, socket in sockets.items():
        messages = [cbor2.loads(socket.recv())]
        while not (messages[-1]["type"] == "end" and messages[-1]["series_unique_id"].endswith(":run")):
            messages.append(cbor2.loads(socket.recv()))
        received[name] = [m for m in messages if m["series_unique_id"].endswith(":run")]
    context.destroy(linger=0)

    for messages in received.values():
        assert messages[0]["type"] == "start" and messages[0]["number_of_images"] == 6
        assert messages[-1]["type"] == "end"
    images = received["preview"][1:-1]
    assert images  # the preview skips images rather than wait
    for message in images:
        np.testing.assert_array_equal(cbor_array(message["data"]["default"]), expected(uploaded, 6)[message["image_id"]])
    metadata = [image for message in received["metadata"][1:-1] for image in message["images"]]
    assert sorted(image["image_id"] for image in metadata) == list(range(6))
    assert not any("data" in image for image in metadata)


def test_pulse_numbers(broker):
    """The pulses of a free-electron laser: every image has its own, one after the other."""
    broker.api.config_instrument_put(jf.InstrumentMetadata(source_name="A", instrument_name="B", pulsed_source=True))
    with h5py.File(broker.collect(file_prefix="run", ntrigger=4)) as f:
        pulses = f["/entry/xfel/pulseID"][()].tolist()
        assert pulses == list(range(pulses[0], pulses[0] + 4))
        assert broker.api.xfel_event_code_get() == f["/entry/xfel/eventCode"][()].tolist()
    assert broker.api.xfel_pulse_id_get() == pulses
    assert [image.xfel_pulseid for image in broker.api.result_scan_get().images] == pulses


@known_defect("nimages x ntrigger of the file is not the number of its images with a pulsed source")
def test_number_of_images_with_a_pulsed_source(broker):
    broker.api.config_instrument_put(jf.InstrumentMetadata(source_name="A", instrument_name="B", pulsed_source=True))
    with h5py.File(broker.collect(file_prefix="run", images_per_trigger=5, ntrigger=2)) as f:
        assert len(f["/entry/data/data"]) == 2  # one for each pulse
        specific = f[DETECTOR + "detectorSpecific"]
        assert specific["nimages"][()] * specific["ntrigger"][()] == len(f["/entry/data/data"])


@known_defect("the name counts the collections and ignores the run number that was given")
def test_run_name_is_made_of_the_run_number(broker):
    broker.collect(file_prefix="run", images_per_trigger=1, run_number=17)
    assert cbor2.loads(broker.api.image_buffer_start_cbor_get())["series_unique_id"] == "17:run"


@known_defect("the status still lists the images, although they are not given out any more")
def test_status_of_a_cleared_buffer(broker):
    broker.collect(file_prefix="run", images_per_trigger=1)
    broker.api.image_buffer_clear_post()
    assert not broker.api.image_buffer_status_get().image_numbers
