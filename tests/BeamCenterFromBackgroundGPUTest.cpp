// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include "BeamCenterBackgroundTestData.h"
#include "GpuParity.h"

// With a GPU the passes over the pixels run on it. The cell a pixel lands in is computed from IEEE
// operations alone and without contraction on both sides, and each cell is summed in the host's order,
// so the walk ends on the same bits - a tilted detector and an offset centre included.
TEST_CASE("BeamCenterFromBackground_DeviceMatchesHost", "[gpu][BeamCenter]") {
    DiffractionExperiment x = TestExperiment();
    x.PoniRot1_rad(0.005f).PoniRot2_rad(-0.003f);
    PixelMask pixel_mask(x);

    const DiffractionGeometry geom_true = OffsetBy(x.GetDiffractionGeometry(), 7.0f, -4.5f);
    const auto projection = SynthesiseProjection(x, pixel_mask, geom_true, 60.0f, 0.5f);
    const auto host = FindBeamCenterFromBackground(x, pixel_mask, projection, 0, {}, /*allow_device=*/false);
    const auto device = FindBeamCenterFromBackground(x, pixel_mask, projection, 0, {}, /*allow_device=*/true);

    REQUIRE(host.has_value());
    REQUIRE(device.has_value());
    CHECK_PARITY("Beam centre, background", "centre, pixels",
                 Larger(std::fabs(device->beam_x_pxl - host->beam_x_pxl), std::fabs(device->beam_y_pxl - host->beam_y_pxl)), 0);
    CHECK(device->sigma_pxl == host->sigma_pxl);
}

// The same with panels placed on the plane off the image grid.
TEST_CASE("BeamCenterFromBackground_PanelsDeviceMatchesHost", "[gpu][BeamCenter]") {
    DiffractionExperiment x = TestExperiment();
    std::vector<DetectorModule> moved = ModulesAsImaged(x.GetDetectorSetup().GetGeometry()).Get();
    REQUIRE(!moved.empty());
    for (auto &m: moved) {
        m.ox += 20.4;
        m.oy -= 11.3;
    }
    x.Modules(DetectorModules(moved));
    PixelMask pixel_mask(x);
    const auto &mask = pixel_mask.GetMask(x);

    const DiffractionGeometry geom_true = OffsetBy(x.GetDiffractionGeometry(), 3.0f, -2.5f);
    std::vector<float> projection(x.GetPixelsNum(), NAN);
    std::mt19937 rng(20261021);
    std::normal_distribution<float> gauss(0.0f, 1.0f);
    x.GetModules().ForEachPixel(x.GetXPixelsNumConv(), x.GetYPixelsNumConv(),
                                [&](int64_t, size_t i, double px, double py) {
        if (mask[i] != 0)
            return;
        const float value = background(geom_true.TwoTheta_rad(static_cast<float>(px), static_cast<float>(py)), 60.0f);
        projection[i] = value + gauss(rng) * std::sqrt(value / 60.0f);
    });

    const auto host = FindBeamCenterFromBackground(x, pixel_mask, projection, 0, {}, /*allow_device=*/false);
    REQUIRE(host.has_value());
    const auto device = FindBeamCenterFromBackground(x, pixel_mask, projection, 0, {}, /*allow_device=*/true);
    REQUIRE(device.has_value());
    CHECK_PARITY("Beam centre, background", "centre, pixels",
                 Larger(std::fabs(device->beam_x_pxl - host->beam_x_pxl), std::fabs(device->beam_y_pxl - host->beam_y_pxl)), 0);
    CHECK(device->sigma_pxl == host->sigma_pxl);
}
