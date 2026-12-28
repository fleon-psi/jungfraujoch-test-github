# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""The live analysis, run on a rotation of images without a crystal: it must say so and leave the collection alone.
A live analysis that gives a structure needs real diffraction images and a GPU, which are not here."""

import h5py
import hdf5plugin  # noqa: F401 - the filters for h5py
import numpy as np

import jfjoch_client as jf
from harness import SMALL_DETECTOR
from images import assemble, random_module_images


def test_analysis_that_fails_does_not_touch_the_images(broker):
    assert broker.api.rugnux_status_get().state == "Idle"
    broker.api.config_rugnux_put(jf.RugnuxSettings(enable=True, reserved_cpus=0))
    uploaded = random_module_images(2, 2, high=4)
    broker.upload(uploaded)
    master = broker.collect(file_prefix="run", images_per_trigger=10, goniometer=jf.RotationAxis(step=0.5, vector=[1, 0, 0]))
    with h5py.File(master) as f:
        np.testing.assert_array_equal(f["/entry/data/data"][()], [assemble(uploaded[i % 2], SMALL_DETECTOR, -32768) for i in range(10)])

    status = broker.api.rugnux_status_get()
    assert (status.state, status.images_expected, status.images_received) == ("Failed", 10, 10)
    assert "no lattice" in status.message
    assert [step.title for step in status.steps][:2] == ["Pre-scan", "Indexing"]
    assert broker.raw("GET", "/rugnux/model.cif").status == 404
    assert broker.raw("GET", "/rugnux/map.ccp4").status == 404

    broker.api.rugnux_clear_post()
    status = broker.api.rugnux_status_get()
    assert (status.state, status.images_received, status.message) == ("Idle", 0, "")
