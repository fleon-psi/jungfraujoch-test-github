// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// Equivalence of the stored (stacked) and the assembled layout of a panel detector.
//
// One synthetic detector, recorded twice: as an assembled image (panels where they are on the plane, gaps
// masked) and as the stacked array a panel detector stores (panels one under the other, in four
// orientations, no gaps), with the DetectorModules that place the stacked panels on the plane. Both carry
// the same value in every physical pixel, so anything computed on the plane must come out the same.
//
// [PanelLayout] cases check what is already layout-correct. The [PanelLayoutTodo] cases are hidden: they
// state the equivalence each later stage has to deliver, and fail until it does. A stage that converts a
// consumer retags its case [PanelLayout]:
//   stage 1 - dense maps: PanelLayout_AzintMapping, PanelLayout_ResolutionMask (done)
//   stage 2 - sparse/Bragg: PanelLayout_BraggIntegration
//   stage 3 - per-panel spot finding: PanelLayout_SpotsNeverCrossPanels (+ PanelLayout_SpotFinderParity on a
//             GPU); the raster algorithms on the plane raster: PanelLayout_AssembleToPlane,
//             PanelLayout_ShadowFinder, PanelLayout_BeamCenterFFT, PanelLayout_DetectorDiagnostic - each
//             comparing the stacked layout with the assembled image cut to the raster.

#include "PanelLayoutTestData.h"

namespace {

std::vector<Reflection> IntegrateCPU(const DiffractionExperiment &x, const PixelMask &mask,
                                     const ImagePreprocessorBuffer &image, const std::vector<Reflection> &predicted) {
    BraggIntegrationEngineCPU engine(x, mask);
    return engine.Run(image, predicted, predicted.size(), 0);
}

}  // namespace

// The panel table itself: every stored pixel is visited once and lands on a free plane pixel, plane ->
// panel inverts it, a gap is on no panel, and the plane bounds hold every panel.
TEST_CASE("PanelLayout_PanelTable", "[PanelLayout]") {
    const DetectorModules modules = StackedPanels();
    const PlaneBox box = modules.PlaneBounds(PW, NPANELS * PH);
    CHECK(box.x0 == 9.5);
    CHECK(box.y0 == 9.5);
    CHECK(box.x1 == 209.5);
    CHECK(box.y1 == 185.5);

    std::vector<int> visits(PW * NPANELS * PH, 0), on_plane(PLANE_W * PLANE_H, 0);
    modules.ForEachPixel(PW, NPANELS * PH, [&](int64_t panel, size_t i, double px, double py) {
        visits[i]++;
        on_plane[Scene::AssembledIndex(px, py)]++;
        CHECK(panel == static_cast<int64_t>(i / (PW * PH)));
        const auto p = modules.PlaneToPanel(px, py);
        REQUIRE(p.has_value());
        CHECK(p->panel == panel);
        CHECK(static_cast<size_t>(std::lround(p->y)) * PW + static_cast<size_t>(std::lround(p->x)) == i);
        const auto [qx, qy] = modules.PlaneToImage(panel, px, py);
        CHECK(qx == Catch::Approx(p->x));
        CHECK(qy == Catch::Approx(p->y));
    });
    for (int v: visits)
        CHECK(v == 1);
    for (int v: on_plane)
        CHECK(v <= 1);

    CHECK_FALSE(modules.PlaneToPanel(110.0, 40.0).has_value());   // gap between panels 0 and 1
    CHECK_FALSE(modules.PlaneToPanel(110.0, 82.0).has_value());   // gap cross, where the beam is

    // Empty table: the identity, the whole image one panel -1.
    const DetectorModules none;
    const auto p = none.PlaneToPanel(12.5, -3.0);
    REQUIRE(p.has_value());
    CHECK(p->panel == -1);
    CHECK(p->x == 12.5);
    CHECK(p->y == -3.0);
    CHECK(none.ImageToPlane(-1, 4.0, 5.0) == std::pair{4.0, 5.0});
    const PlaneBox image = none.PlaneBounds(PW, PH);
    CHECK(image.x0 == 0.0);
    CHECK(image.x1 == static_cast<double>(PW));
    size_t n = 0;
    none.ForEachPixel(PW, PH, [&](int64_t panel, size_t i, double px, double py) {
        CHECK(panel == -1);
        CHECK(i == n++);
        CHECK(px == static_cast<double>(i % PW));
        CHECK(py == static_cast<double>(i / PW));
    });
    CHECK(n == static_cast<size_t>(PW * PH));
}

// Spot centroids: found in the image, mapped to the plane by SpotAnalyze. A count threshold on interior
// spots, so the finder's neighbourhood never reaches another panel.
TEST_CASE("PanelLayout_SpotPlaneCoordinates", "[PanelLayout]") {
    const Scene scene(INTERIOR_SPOTS);
    const auto a = FindSpots(scene.assembled, scene.assembled_image);
    const auto s = FindSpots(scene.stacked, scene.stacked_image);
    CHECK(a.size() == INTERIOR_SPOTS.size());
    CheckSameSpots(a, s);
}

// Predictions go plane -> panel -> image and come back to where they were on the plane; the integrated
// spot is observed where it is on the plane in both layouts.
TEST_CASE("PanelLayout_IntegrationRoundTrip", "[PanelLayout]") {
    const Scene scene(INTERIOR_SPOTS);
    const auto a = Integrate(scene.assembled, scene.assembled_mask, scene.assembled_image, INTERIOR_SPOTS, IntegrateCPU);
    const auto s = Integrate(scene.stacked, scene.stacked_mask, scene.stacked_image, INTERIOR_SPOTS, IntegrateCPU);
    REQUIRE(a.size() == INTERIOR_SPOTS.size());
    REQUIRE(s.size() == INTERIOR_SPOTS.size());
    for (const auto &[h, r]: s) {
        const Spot &spot = INTERIOR_SPOTS[h - 1];
        CHECK(r.predicted_x == Catch::Approx(spot.x).margin(1e-3));
        CHECK(r.predicted_y == Catch::Approx(spot.y).margin(1e-3));
        CHECK(r.observed_x == Catch::Approx(a.at(h).observed_x).margin(1e-3));
        CHECK(r.observed_y == Catch::Approx(a.at(h).observed_y).margin(1e-3));
    }
}

// The azimuthal-integration map built per stored pixel through the panel table - same bin, resolution and
// correction as the assembled pixel it lands on. The same for the azimuthal ROI map, and the ROI centre of
// mass comes out on the plane.
TEST_CASE("PanelLayout_AzintMapping", "[PanelLayout]") {
    const Scene scene(INTERIOR_SPOTS);
    const AzimuthalIntegrationMapping a(scene.assembled, scene.assembled_mask);
    const AzimuthalIntegrationMapping s(scene.stacked, scene.stacked_mask);
    size_t bin = 0, resolution = 0, correction = 0;   // pixels that differ
    scene.modules.ForEachPixel(PW, NPANELS * PH, [&](int64_t, size_t i, double px, double py) {
        const size_t j = Scene::AssembledIndex(px, py);
        bin += s.GetPixelToBin()[i] != a.GetPixelToBin()[j];
        resolution += std::fabs(s.Resolution()[i] - a.Resolution()[j]) > 1e-5f * a.Resolution()[j];
        correction += std::fabs(s.Corrections()[i] - a.Corrections()[j]) > 1e-5f * a.Corrections()[j];
    });
    CHECK(bin == 0);
    CHECK(resolution == 0);
    CHECK(correction == 0);

    DiffractionExperiment assembled = scene.assembled, stacked = scene.stacked;
    for (auto *x: {&assembled, &stacked})
        x->ROI().SetROI(ROIDefinition{.azimuthal = {ROIAzimuthal("ring", 3.0f, 8.0f, 20.0f, 250.0f)}});
    const auto a_roi = assembled.ExportROIMap(), s_roi = stacked.ExportROIMap();
    size_t roi = 0, in_roi = 0;
    scene.modules.ForEachPixel(PW, NPANELS * PH, [&](int64_t, size_t i, double px, double py) {
        roi += s_roi[i] != a_roi[Scene::AssembledIndex(px, py)];
        in_roi += s_roi[i] != 0;
    });
    CHECK(roi == 0);
    CHECK(in_roi > 1000);

    std::map<std::string, ROIMessage> a_out, s_out;
    ROIIntegrationCPU(assembled).Run(scene.assembled_image, a_out);
    ROIIntegrationCPU(stacked).Run(scene.stacked_image, s_out);
    CHECK(s_out.at("ring").sum == a_out.at("ring").sum);
    CHECK(s_out.at("ring").pixels == a_out.at("ring").pixels);
    CHECK(s_out.at("ring").x_weighted == a_out.at("ring").x_weighted);
    CHECK(s_out.at("ring").y_weighted == a_out.at("ring").y_weighted);
}

// The spot finders' resolution mask, per stored pixel through the panel table.
TEST_CASE("PanelLayout_ResolutionMask", "[PanelLayout]") {
    const Scene scene(INTERIOR_SPOTS);
    const auto a = AzimuthalIntegrationMapping(scene.assembled, scene.assembled_mask).ResolutionMaskBits(3.0f, 8.0f);
    const auto s = AzimuthalIntegrationMapping(scene.stacked, scene.stacked_mask).ResolutionMaskBits(3.0f, 8.0f);
    auto bit = [](const std::vector<uint32_t> &v, size_t i) { return (v[i / 32] >> (i % 32)) & 1u; };
    size_t differ = 0;
    scene.modules.ForEachPixel(PW, NPANELS * PH, [&](int64_t, size_t i, double px, double py) {
        differ += bit(*s, i) != bit(*a, Scene::AssembledIndex(px, py));
    });
    CHECK(differ == 0);
}

TEST_CASE("PanelLayout_BraggIntegration", "[PanelLayout]") {
    CheckBraggIntegration(IntegrateCPU);
}

// Spot finding per panel. Two half spots on the facing edges of panels 0 and 1 as stored - adjacent rows of
// the stacked array, 139 px apart on the plane - stay two spots, and the local-background (SNR) finder
// agrees with the assembled image: its windows stop at the panel edge, as they stop at the masked gap on
// the assembled image (16 px there, wider than the window's 15), instead of reaching into the other spot.
TEST_CASE("PanelLayout_SpotsNeverCrossPanels", "[PanelLayout]") {
    // Panel 0 stored row 63 and panel 1 stored row 0, both at stored column 30.
    const std::vector<Spot> edge = {{40.0, 73.0}, {179.0, 73.0}};
    const Scene scene(edge);
    const auto a = FindSpots(scene.assembled, scene.assembled_image);
    CHECK(a.size() == 2);
    CheckSameSpots(a, FindSpots(scene.stacked, scene.stacked_image));
    const auto a_snr = FindSpots(scene.assembled, scene.assembled_image, 3.0f);
    CHECK(a_snr.size() == 2);
    CheckSameSpots(a_snr, FindSpots(scene.stacked, scene.stacked_image, 3.0f));

    const Scene interior(INTERIOR_SPOTS);
    CheckSameSpots(FindSpots(interior.assembled, interior.assembled_image, 3.0f),
                   FindSpots(interior.stacked, interior.stacked_image, 3.0f));
}

namespace {

// The raster the stacked panels are assembled to starts at the plane origin and ends at the last panel
// pixel, so it is the assembled image cut to its size: the same picture, in which the raster algorithms
// must find the same answer for both layouts.
template<class T>
std::vector<T> CutToRaster(const std::vector<T> &assembled, const PlaneRaster &r) {
    std::vector<T> out;
    for (int64_t j = 0; j < r.height; j++)
        for (int64_t i = 0; i < r.width; i++)
            out.push_back(assembled[(r.y0 + j) * PLANE_W + r.x0 + i]);
    return out;
}

PlaneRaster StackedRaster() {
    return PlaneRasterOf(StackedPanels(), PW, NPANELS * PH);
}

// A plane picture: background b, nothing inside the disk of radius r about the beam and along an arm running
// right of it, and a ring of radius 60 about (cx, cy).
std::vector<int32_t> Frame(const DetectorModules &modules, int64_t width, int64_t height, bool stacked,
                           double r, double cx, double cy) {
    const auto value = [&](double px, double py) {
        const double dx = px - 110.0, dy = py - 82.0;
        if (dx * dx + dy * dy <= r * r || (dx >= 0 && std::fabs(dy) <= 4.0))
            return int32_t{0};
        const double ring = std::hypot(px - cx, py - cy) - 60.0;
        return static_cast<int32_t>(4 + std::lround(20.0 * std::exp(-ring * ring / 8.0)));
    };
    std::vector<int32_t> out(static_cast<size_t>(width * height), INT32_MIN);
    if (stacked)
        modules.ForEachPixel(width, height, [&](int64_t, size_t i, double px, double py) { out[i] = value(px, py); });
    else
        StackedPanels().ForEachPixel(PW, NPANELS * PH, [&](int64_t, size_t, double px, double py) {
            out[std::lround(py) * width + std::lround(px)] = value(px, py);
        });
    return out;
}

// The assembled detector at the raster's size, gaps masked.
struct RasterScene {
    PlaneRaster raster = StackedRaster();
    DiffractionExperiment assembled = Experiment(raster.width, raster.height, {});
    PixelMask assembled_mask;
    DiffractionExperiment stacked = Experiment(PW, NPANELS * PH, StackedPanels());
    PixelMask stacked_mask{PW, NPANELS * PH};

    RasterScene() {
        std::vector<uint32_t> gaps(raster.width * raster.height, 1u << PixelMask::ModuleGapPixelBit);
        StackedPanels().ForEachPixel(PW, NPANELS * PH, [&](int64_t, size_t, double px, double py) {
            gaps[std::lround(py) * raster.width + std::lround(px)] = 0;
        });
        assembled_mask = PixelMask(gaps);
    }
};

}  // namespace

// The panels put together on the plane raster are the assembled image, gaps and all; an empty table is a copy.
TEST_CASE("PanelLayout_AssembleToPlane", "[PanelLayout]") {
    const Scene scene(INTERIOR_SPOTS);
    const PlaneRaster r = StackedRaster();
    CHECK(r.x0 == 0);
    CHECK(r.y0 == 0);
    CHECK(r.width == 210);
    CHECK(r.height == 186);
    const std::vector<int32_t> stacked(scene.stacked_image.data(), scene.stacked_image.data() + scene.stacked_image.size());
    const std::vector<int32_t> assembled(scene.assembled_image.data(),
                                         scene.assembled_image.data() + scene.assembled_image.size());
    const auto plane = AssembleToPlane(scene.modules, stacked, PW, NPANELS * PH, r, INT32_MIN);
    CHECK(plane == CutToRaster(assembled, r));
    CHECK(GatherFromPlane(scene.modules, plane, r, PW, NPANELS * PH, 0) == stacked);

    const DetectorModules none;
    const PlaneRaster image = PlaneRasterOf(none, PLANE_W, PLANE_H);
    CHECK(image.width == PLANE_W);
    CHECK(image.height == PLANE_H);
    CHECK(AssembleToPlane(none, assembled, PLANE_W, PLANE_H, image, 0) == assembled);
    CHECK(GatherFromPlane(none, assembled, image, PLANE_W, PLANE_H, 0) == assembled);
}

// The beam stop - a disk on the beam in the gap cross, reaching onto all four panels, and an arm across the
// gap between panels 0 and 1 - is found on the plane: each stored pixel gets the mask of the assembled pixel
// it is.
TEST_CASE("PanelLayout_ShadowFinder", "[PanelLayout]") {
    const RasterScene rs;
    ShadowFinder assembled(rs.assembled, rs.assembled_mask);
    ShadowFinder stacked(rs.stacked, rs.stacked_mask);
    std::vector<std::vector<int32_t>> frames;
    std::vector<uint8_t> buffer;
    for (int f = 0; f < 12; f++) {
        frames.push_back(Frame({}, rs.raster.width, rs.raster.height, false, 25.0, 110.0, 82.0));
        DataMessage a{};
        a.image = CompressedImage(frames.back(), rs.raster.width, rs.raster.height);
        assembled.AddImage(a, buffer);
        frames.push_back(Frame(StackedPanels(), PW, NPANELS * PH, true, 25.0, 110.0, 82.0));
        DataMessage s{};
        s.image = CompressedImage(frames.back(), PW, NPANELS * PH);
        stacked.AddImage(s, buffer);
    }
    const auto a = assembled.GetMask();
    const auto s = stacked.GetMask();
    REQUIRE(s.size() == static_cast<size_t>(PW * NPANELS * PH));
    size_t shadowed = 0, differ = 0;
    StackedPanels().ForEachPixel(PW, NPANELS * PH, [&](int64_t, size_t i, double px, double py) {
        shadowed += s[i] != 0;
        differ += s[i] != a[std::lround(py) * rs.raster.width + std::lround(px)];
    });
    CHECK(shadowed > 500);
    CHECK(differ == 0);
}

// The point-symmetry capture scores the plane raster and reports plane coordinates: the same shortlist from
// both layouts, led by the centre of the ring.
TEST_CASE("PanelLayout_BeamCenterFFT", "[PanelLayout]") {
    const RasterScene rs;
    const auto to_float = [](const std::vector<int32_t> &v) {
        std::vector<float> out;
        for (int32_t i: v)
            out.push_back(i == INT32_MIN ? NAN : static_cast<float>(i));
        return out;
    };
    const auto a = FindBeamCenterFFT(rs.assembled, to_float(Frame({}, rs.raster.width, rs.raster.height, false,
                                                                    0.0, 104.0, 95.0)));
    const auto s = FindBeamCenterFFT(rs.stacked, to_float(Frame(StackedPanels(), PW, NPANELS * PH, true,
                                                                 0.0, 104.0, 95.0)));
    REQUIRE(!a.point.empty());
    REQUIRE(s.point.size() == a.point.size());
    for (size_t i = 0; i < a.point.size(); i++) {
        CHECK(s.point[i].beam_x_pxl == a.point[i].beam_x_pxl);
        CHECK(s.point[i].beam_y_pxl == a.point[i].beam_y_pxl);
        CHECK(s.point[i].score == a.point[i].score);
    }
    CHECK(s.margin_point == a.margin_point);
}

// The diagnostic picture shows the detector as it is, gaps in the gap colour: the same JPEG from both layouts.
TEST_CASE("PanelLayout_DetectorDiagnostic", "[PanelLayout]") {
    const RasterScene rs;
    const auto to_float = [](const std::vector<int32_t> &v) {
        std::vector<float> out;
        for (int32_t i: v)
            out.push_back(i == INT32_MIN ? NAN : static_cast<float>(i));
        return out;
    };
    const auto a = RenderDetectorDiagnostic(rs.assembled, rs.assembled_mask,
                                            to_float(Frame({}, rs.raster.width, rs.raster.height, false,
                                                           25.0, 104.0, 95.0)));
    const auto s = RenderDetectorDiagnostic(rs.stacked, rs.stacked_mask,
                                            to_float(Frame(StackedPanels(), PW, NPANELS * PH, true,
                                                           25.0, 104.0, 95.0)));
    CHECK(s == a);
}

// A stored panel's readout is its own pixel array (Xp/Yp from its first pixel), however it is turned on the
// plane: its placement entry carries the turn in the steps, and placing panels as imaged by those entries
// puts every one back where it was.
TEST_CASE("PanelLayout_Placement", "[PanelLayout]") {
    const DetectorModules modules = StackedPanels();
    const ModulePlacement p = PlacementOf(modules[2]);
    CHECK(p.x0 == 0);
    CHECK(p.y0 == 2 * PH);
    CHECK(p.fast == DetectorModuleGeometry::Direction::Xpos);
    CHECK(p.slow == DetectorModuleGeometry::Direction::Ypos);
    CHECK(p.x0_plane == 73.0);
    CHECK(p.y0_plane == 90.0);
    CHECK(p.fast_step == std::array<double, 2>{0, 1});
    CHECK(p.slow_step == std::array<double, 2>{-1, 0});

    std::vector<DetectorModule> as_imaged;
    std::vector<ModulePlacement> placement;
    for (int64_t m = NPANELS - 1; m >= 0; m--) {
        as_imaged.push_back(DetectorModule::AsImaged(0, m * PH, PW, PH));
        placement.push_back(PlacementOf(modules[m]));
    }
    const DetectorModules back = ModulesPlaced(DetectorModules(as_imaged), placement);
    for (size_t i = 0; i < back.size(); i++) {
        const DetectorModule &want = modules[NPANELS - 1 - i];
        CHECK(back[i].ox == want.ox);
        CHECK(back[i].oy == want.oy);
        CHECK(back[i].fx == want.fx);
        CHECK(back[i].sy == want.sy);
    }
}
