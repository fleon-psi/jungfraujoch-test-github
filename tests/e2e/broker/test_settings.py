# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""Each group of settings: every field is changed, sent, and read back. What a setting does to the images and
files is in test_collection.py; settings that must be refused are in test_refusals.py."""

import json

import jfjoch_client as jf
import pytest

from harness import HOST, SMALL_DETECTOR, SOURCE, known_defect

# Values that differ from the configuration of harness.py; the fractions are exact in 32 bits, so they return unchanged.
CHANGES = [
    ("azim_int", dict(polarization_corr=False, solid_angle_corr=False, low_q_recip_a=0.25, high_q_recip_a=4.0,
                      q_spacing=0.125, azimuthal_bins=4, force_cpu=True), ["q_bins", "q_binning"]),
    ("azim_int", dict(polarization_corr=False, solid_angle_corr=False, low_q_recip_a=0.25, high_q_recip_a=4.0,
                      q_spacing=None, q_bins=50, q_binning="log10", azimuthal_bins=4, force_cpu=True), []),
    ("bragg_integration", dict(integration_model="BoxSum", max_hkl=50), []),
    ("dark_mask", dict(detector_threshold_ke_v=5.5, frame_time_us=5000, number_of_frames=100,
                       max_allowed_pixel_count=7, max_frames_with_signal=9), []),
    ("detector", dict(frame_time_us=2000, count_time_us=1500, internal_frame_generator=False,
                      internal_frame_generator_images=3, detector_trigger_delay_ns=500, timing="auto",
                      eiger_threshold_ke_v=6.5, eiger_bit_depth=16, jungfrau_pedestal_g0_frames=200,
                      jungfrau_pedestal_g1_frames=201, jungfrau_pedestal_g2_frames=202,
                      jungfrau_pedestal_min_image_count=64, jungfrau_storage_cell_count=2,
                      jungfrau_storage_cell_delay_ns=3000, jungfrau_fixed_gain_g1=True, jungfrau_use_gain_hg0=True), []),
    ("file_writer", dict(overwrite=True, format="NXmxLegacy"), []),
    ("image_format", dict(summation=False, geometry_transform=False, jungfrau_conversion=False,
                          jungfrau_conversion_factor_ke_v=2.5, bit_depth_image=32, signed_output=False,
                          mask_module_edges=False, mask_chip_edges=False, jungfrau_mask_pixels_without_g0=False,
                          apply_mask=True, jungfrau_pedestal_g0_rms_limit=50), []),
    # Not GPU algorithms: they are refused on a machine without one
    ("indexing", dict(algorithm="FFTW", fft_max_unit_cell_a=300, fft_min_unit_cell_a=20, fft_high_resolution_a=3,
                      fft_num_vectors=4096, tolerance=0.25, thread_count=2, geom_refinement_algorithm="OrientationOnly",
                      unit_cell_dist_tolerance=0.125, viable_cell_min_spots=12, index_ice_rings=True, blocking=False),
     ["rotation_indexing", "rotation_indexing_min_angular_range_deg", "rotation_indexing_angular_stride_deg"]),
    ("instrument", dict(source_name="A source", source_type="Free-Electron Laser", instrument_name="An instrument",
                        pulsed_source=True, electron_source=True), []),
    ("rugnux", dict(enable=True, reserved_cpus=2, deadline_s=12.5, refine_solvent=True, force_still=True,
                    stills_downsample=3, stills_prepass_images=200), ["model_loaded", "model_size_bytes"]),
    ("spot_finding", dict(enable=False, indexing=False, signal_to_noise_threshold=5.5, photon_count_threshold=20,
                          min_pix_per_spot=3, max_pix_per_spot=100, high_resolution_limit=2.5, low_resolution_limit=40,
                          high_resolution_limit_for_spot_count_low_res=4, ice_ring_width_q_recip_a=0.0625,
                          high_res_gap_q_recip_a=2, adaptive_threshold=True, false_pixels_per_frame=200),
     ["quick_integration"]),
    # The address is part of the configuration file and cannot be changed
    ("zeromq_preview", dict(period_ms=100), ["enabled", "socket_address"]),
    ("zeromq_preview", dict(enabled=False), ["period_ms", "socket_address"]),
    ("zeromq_metadata", dict(period_ms=100), ["enabled", "socket_address"]),
    ("zeromq_metadata", dict(enabled=False), ["period_ms", "socket_address"]),
]


@pytest.mark.parametrize("group, change, unchanged", CHANGES, ids=[c[0] for c in CHANGES])
def test_changed_settings_are_read_back(shared_broker, group, change, unchanged):
    api = shared_broker.api
    if group == "detector":  # in Idle a change starts a calibration
        api.deactivate_post()
    get, put = getattr(api, f"config_{group}_get"), getattr(api, f"config_{group}_put")
    before = get().to_dict()
    settings = type(get()).from_dict(before)
    for field, value in change.items():
        setattr(settings, field, value)
    names = {name: field.alias or name for name, field in type(settings).model_fields.items()}
    same = [n for n, alias in names.items() if settings.to_dict().get(alias) == before.get(alias)]
    assert same == unchanged, "a setting added to the API needs a value here"

    sent = jf.RugnuxSettings if group == "rugnux" else type(settings)
    put(sent.from_dict(settings.to_dict()))
    received = get().to_dict()
    put(sent.from_dict(before))
    assert received == settings.to_dict()
    assert get().to_dict() == before
    if group == "detector":
        shared_broker.initialize()


@known_defect("a stream that is switched off answers the default period, not the one it was given")
def test_period_of_a_disabled_stream_is_kept(broker):
    broker.api.config_zeromq_preview_put(jf.ZeromqPreviewSettings(enabled=False, period_ms=100))
    assert broker.api.config_zeromq_preview_get().period_ms == 100


def test_regions_of_interest_are_read_back(shared_broker):
    rois = jf.RoiDefinitions(
        box=jf.RoiBoxList(rois=[jf.RoiBox(name="box", min_x_pxl=10, max_x_pxl=20, min_y_pxl=30, max_y_pxl=45)]),
        circle=jf.RoiCircleList(rois=[jf.RoiCircle(name="beam", center_x_pxl=500.5, center_y_pxl=520, radius_pxl=12.5)]),
        azim=jf.RoiAzimList(rois=[
            jf.RoiAzimuthal(name="ring", q_min_recip_a=1, q_max_recip_a=1.5),
            jf.RoiAzimuthal(name="sector", q_min_recip_a=1, q_max_recip_a=1.5, phi_min_deg=30, phi_max_deg=60)]))
    none = shared_broker.api.config_roi_get()
    shared_broker.api.config_roi_put(rois)
    assert shared_broker.api.config_roi_get() == rois
    shared_broker.api.config_roi_put(none)
    assert shared_broker.api.config_roi_get() == none


@pytest.mark.parametrize("group, change, defaults", [
    ("indexing", dict(rotation_indexing=True, rotation_indexing_min_angular_range_deg=30, rotation_indexing_angular_stride_deg=2),
     dict(rotation_indexing=False, rotation_indexing_min_angular_range_deg=20, rotation_indexing_angular_stride_deg=0.5)),
    ("spot_finding", dict(quick_integration=True), dict(quick_integration=False)),
])
def test_deprecated_settings_are_accepted_and_ignored(shared_broker, group, change, defaults):
    settings = shared_broker.raw("GET", f"/config/{group}").json()
    without = {k: v for k, v in settings.items() if k not in change}
    for body in (without, settings | change):
        assert shared_broker.raw("PUT", f"/config/{group}", body).status == 200
        assert shared_broker.raw("GET", f"/config/{group}").json() == settings | defaults


def test_initialize_resets_the_live_analysis_only(broker):
    broker.api.config_rugnux_put(jf.RugnuxSettings(enable=True, reserved_cpus=2, refine_solvent=True, force_still=True,
                                                   stills_downsample=3, stills_prepass_images=200))
    broker.api.config_file_writer_put(jf.FileWriterSettings(format="NXmxLegacy"))
    broker.api.config_rugnux_model_put(MODEL)
    assert broker.api.config_rugnux_get().model_size_bytes == len(MODEL)

    broker.initialize()
    rugnux = broker.api.config_rugnux_get()
    assert not rugnux.model_loaded
    assert (rugnux.enable, rugnux.refine_solvent, rugnux.force_still) == (False, False, False)
    assert (rugnux.stills_downsample, rugnux.stills_prepass_images) == (1, 1000)
    assert rugnux.reserved_cpus == 2
    assert broker.api.config_file_writer_get().format == "NXmxLegacy"


# One residue in a cell: the smallest file that is an atomic model
MODEL = b"""CRYST1   50.000   60.000   70.000  90.00  90.00  90.00 P 21 21 21    4
ATOM      1  N   ALA A   1      11.000  12.000  13.000  1.00 20.00           N
ATOM      2  CA  ALA A   1      12.400  12.300  13.200  1.00 20.00           C
ATOM      3  C   ALA A   1      13.200  11.000  13.300  1.00 20.00           C
ATOM      4  O   ALA A   1      12.700   9.900  13.100  1.00 20.00           O
ATOM      5  CB  ALA A   1      12.900  13.200  12.100  1.00 20.00           C
END
"""


def test_model_is_loaded_and_removed(shared_broker):
    api = shared_broker.api
    api.config_rugnux_model_put(MODEL)
    assert (api.config_rugnux_get().model_loaded, api.config_rugnux_get().model_size_bytes) == (True, len(MODEL))
    api.config_rugnux_model_delete()
    assert not api.config_rugnux_get().model_loaded


def test_detectors_of_the_configuration_can_be_selected(start_broker):
    example = json.loads((SOURCE / "etc/broker_local.json").read_text())["detector"]
    broker = start_broker(detector=[SMALL_DETECTOR, *example])
    detectors = broker.api.config_select_detector_get()
    assert detectors.current_id == 0
    assert [d.description for d in detectors.detectors] == [d["description"] for d in broker.config["detector"]]
    assert [(d.nmodules, d.width, d.height) for d in detectors.detectors] == [
        (2, 1030, 1064), (8, 2068, 2164), (18, 3106, 3264), (18, 3106, 3264), (5, 1612, 2101)]

    broker.api.config_select_detector_put(jf.DetectorSelection(id=4))
    assert broker.api.config_select_detector_get().current_id == 4
    assert broker.state() == "Inactive"  # the new detector has to be initialized
    broker.initialize()
    assert len(broker.api.config_mask_get()) == 4 * 1612 * 2101


def test_statistics_repeat_every_group_of_settings(shared_broker):
    """GET /statistics is what the web page reads: it must say the same as the single requests."""
    everything = shared_broker.raw("GET", "/statistics").json()
    for name, path in [("az_int", "/config/azim_int"), ("bragg_integration", "/config/bragg_integration"),
                       ("dark_mask", "/config/dark_mask"), ("detector_settings", "/config/detector"),
                       ("file_writer_settings", "/config/file_writer"), ("image_format_settings", "/config/image_format"),
                       ("indexing", "/config/indexing"), ("instrument_metadata", "/config/instrument"),
                       ("roi", "/config/roi"), ("data_processing_settings", "/config/spot_finding"),
                       ("zeromq_preview", "/config/zeromq_preview"), ("zeromq_metadata", "/config/zeromq_metadata"),
                       ("detector_list", "/config/select_detector"), ("broker", "/status"), ("fpga", "/fpga_status"),
                       ("buffer", "/image_buffer/status"), ("image_pusher", "/image_pusher/status")]:
        assert everything[name] == shared_broker.raw("GET", path).json(), name


def test_version_and_card_are_those_of_the_program(shared_broker):
    api = shared_broker.api
    assert api.version_get() == api.status_get().broker_version == jf.__version__
    assert [card.serial_number for card in api.fpga_status_get()] == ["MOCK1"]
    assert api.config_zeromq_preview_get().socket_address.startswith(f"tcp://{HOST}:")
