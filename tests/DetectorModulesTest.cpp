// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>

#include "../common/DetectorGeometryModular.h"
#include "../common/DetectorModules.h"
#include "../common/ModuleGeometryHold.h"
#include "../common/DiffractionExperiment.h"
#include "../common/JFJochMath.h"
#include "../common/PixelMask.h"
#include "../reader/ModuleGeometryFile.h"
#include "../reader/NXmxModules.h"
#include "../rugnux/RugnuxCommandLine.h"
#include "../writer/NXmxModules.h"

// Two JUNGFRAU modules side by side, 8 pixels apart: each a 1030 x 514 box of the assembled image, placed
// as imaged, so every pixel maps onto itself.
TEST_CASE("DetectorModules_JungfrauAsImaged", "[DetectorModules]") {
    const DetectorGeometryModular geom(2, 2, 8, 36, false);
    const DetectorModules modules = ModulesAsImaged(geom);
    REQUIRE(modules.size() == 2);
    CHECK(modules[0].x0 == 0);
    CHECK(modules[1].x0 == 1038);
    for (const auto &m: modules.Get()) {
        CHECK(m.width == 1030);
        CHECK(m.height == 514);
    }
    CHECK_FALSE(modules.Moved());

    CHECK(modules.ModuleOfImagePixel(1033, 100) == -1);   // in the gap
    CHECK(modules.ModuleOfImagePixel(1040, 100) == 1);
    const auto [px, py] = modules.ImageToPlane(1040.25, 100.5);
    CHECK(px == Catch::Approx(1040.25));
    CHECK(py == Catch::Approx(100.5));

    // Not modular: no modules.
    CHECK(ModulesAsImaged(DetectorGeometryModular(1)).empty());
}

// A module moved by a rigid step: the image -> plane map moves its pixels, and plane -> image undoes it.
TEST_CASE("DetectorModules_Apply", "[DetectorModules]") {
    DetectorModules modules({DetectorModule::AsImaged(0, 0, 100, 50), DetectorModule::AsImaged(108, 0, 100, 50)});
    const auto centres = modules.Centres();
    std::vector<ModuleShift> step = centres;
    step[1].dx = 1.5;
    step[1].dy = -0.25;
    step[1].rot_rad = 0.2 * PI / 180.0;
    modules.Apply(step);
    CHECK(modules.Moved());

    // Module 0 is where it was.
    const auto [ax, ay] = modules.ImageToPlane(10, 10);
    CHECK(ax == Catch::Approx(10));
    CHECK(ay == Catch::Approx(10));

    // Module 1's centre moved by the shift, a corner by the shift and the turn.
    const auto [cx, cy] = modules[1].PlaneCentre();
    CHECK(cx == Catch::Approx(centres[1].x0 + 1.5));
    CHECK(cy == Catch::Approx(centres[1].y0 - 0.25));
    const double c = std::cos(step[1].rot_rad), s = std::sin(step[1].rot_rad);
    const double ux = 108 - centres[1].x0, uy = 0 - centres[1].y0;
    const auto [qx, qy] = modules.ImageToPlane(108, 0);
    CHECK(qx == Catch::Approx(centres[1].x0 + c * ux - s * uy + 1.5));
    CHECK(qy == Catch::Approx(centres[1].y0 + s * ux + c * uy - 0.25));

    // And back: a plane point inside module 1's footprint goes to the image pixel that put it there.
    const auto [ix, iy] = modules.PlaneToImage(qx, qy);
    CHECK(ix == Catch::Approx(108).margin(1e-9));
    CHECK(iy == Catch::Approx(0).margin(1e-9));
    const auto [jx, jy] = modules.PlaneToImage(modules.ImageToPlane(150.3, 20.7).first,
                                               modules.ImageToPlane(150.3, 20.7).second);
    CHECK(jx == Catch::Approx(150.3));
    CHECK(jy == Catch::Approx(20.7));
}

// Written as NXdetector_module groups and read back, the modules come back as they were - here two
// JUNGFRAU modules, one of them moved off the image's grid, on a detector stored mirrored.
TEST_CASE("DetectorModules_NXmxRoundTrip", "[DetectorModules]") {
    DetectorModules modules = ModulesAsImaged(DetectorGeometryModular(2, 2, 8, 36, false));
    auto step = modules.Centres();
    step[0].dx = -0.7;
    step[0].dy = 0.35;
    step[0].rot_rad = -0.05 * PI / 180.0;
    modules.Apply(step);

    DiffractionGeometry geom;
    geom.BeamX_pxl(1100).BeamY_pxl(250).DetectorDistance_mm(120).PixelSize_mm(0.075)
        .Orientation(DetectorOrientation(true, 1));

    const std::string path = "detector_modules_roundtrip.h5";
    WriteModuleGeometryFile(path, modules, geom);
    DetectorModules back;
    {
        HDF5ReadOnlyFile file(path);
        back = ReadNXmxModules(file, 0.075e-3, geom.GetOrientation());
    }
    std::filesystem::remove(path);

    REQUIRE(back.size() == 2);
    for (size_t i = 0; i < 2; i++) {
        const auto &a = modules[i], &b = back[i];
        CHECK(b.x0 == a.x0);
        CHECK(b.y0 == a.y0);
        CHECK(b.width == a.width);
        CHECK(b.height == a.height);
        CHECK(b.ox == Catch::Approx(a.ox).margin(1e-3));
        CHECK(b.oy == Catch::Approx(a.oy).margin(1e-3));
        CHECK(b.fx == Catch::Approx(a.fx).margin(1e-6));
        CHECK(b.fy == Catch::Approx(a.fy).margin(1e-6));
        CHECK(b.sx == Catch::Approx(a.sx).margin(1e-6));
        CHECK(b.sy == Catch::Approx(a.sy).margin(1e-6));
    }
}

// A JUNGFRAU file that marks only the gaps between its modules in the mask: the modules come back from
// the mask, one per gap-bounded region; a region that is not one whole module gives none at all.
TEST_CASE("DetectorModules_FromGapMask", "[DetectorModules]") {
    const DetectorGeometryModular geom(4, 2, 8, 36, false);
    const DetectorModules expected = ModulesAsImaged(geom);
    const int64_t width = geom.GetWidth(true), height = geom.GetHeight(true);
    std::vector<uint32_t> mask(width * height, 1u << PixelMask::ModuleGapPixelBit);
    expected.ForEachPixel(width, height, [&](int64_t, size_t i, double, double) { mask[i] = 0; });
    mask[5] |= 1u << PixelMask::ErrorPixelBit;   // other bits do not matter

    const DetectorModules modules = ModulesFromGapMask(mask, width, height);
    REQUIRE(modules.size() == expected.size());
    for (size_t i = 0; i < modules.size(); i++) {
        CHECK(modules[i].x0 == expected[i].x0);
        CHECK(modules[i].y0 == expected[i].y0);
        CHECK(modules[i].width == expected[i].width);
        CHECK(modules[i].height == expected[i].height);
    }

    // A gap pixel inside a module: no longer whole modules.
    auto holed = mask;
    holed[100 * width + 100] |= 1u << PixelMask::ModuleGapPixelBit;
    CHECK(ModulesFromGapMask(holed, width, height).empty());
    // No gaps at all: one region the size of the image, not a module.
    CHECK(ModulesFromGapMask(std::vector<uint32_t>(width * height, 0), width, height).empty());
}

namespace {

// One NXtransformations axis; an empty type or depends_on is left out, the offset is in millimetres.
void WriteAxis(HDF5Object &group, const std::string &name, double value, const std::string &units,
               const std::string &type, const std::vector<double> &vector, const std::vector<double> &offset_mm,
               const std::string &depends_on) {
    SaveScalar(group, name, value)->Transformation(units, depends_on, "", "", type, vector, offset_mm, "mm");
}

// A NXdetector_module the way dxtbx-style writers state one: no module_offset, the pixel directions (pixel
// size in millimetres) depending on a transformation outside the group.
void WriteChainModule(HDF5Object &file, const std::string &name, int32_t y0, int32_t x0, int32_t height, int32_t width,
                      double pixel_mm, const std::string &depends_on, const std::vector<double> &offset_mm = {0, 0, 0}) {
    HDF5Group group(file, "/entry/instrument/detector/" + name);
    group.NXClass("NXdetector_module");
    group.SaveVector("data_origin", std::vector<int32_t>{y0, x0});
    group.SaveVector("data_size", std::vector<int32_t>{height, width});
    WriteAxis(group, "fast_pixel_direction", pixel_mm, "mm", "translation", {1, 0, 0}, offset_mm, depends_on);
    WriteAxis(group, "slow_pixel_direction", pixel_mm, "mm", "translation", {0, 1, 0}, offset_mm, depends_on);
}

// The groups every such file has, and the group for the axes outside the detector.
HDF5Group ChainFileGroups(HDF5File &file) {
    HDF5Group(file, "/entry").NXClass("NXentry");
    HDF5Group(file, "/entry/instrument").NXClass("NXinstrument");
    HDF5Group(file, "/entry/instrument/detector").NXClass("NXdetector");
    HDF5Group axes(file, "/entry/instrument/axes");
    axes.NXClass("NXtransformations");
    return axes;
}

const std::string AXES = "/entry/instrument/axes/";

}  // namespace

// A 2 x 2 JUNGFRAU-like detector stored without the gaps between its modules. Only the transformation chains
// say where the modules are: module -> detector -> rail, named within their group, offsets in millimetres,
// in a frame turned half a turn from the image's. The modules come back with the gaps, the first one where
// the image has it.
TEST_CASE("NXmxModules_GaplessChain", "[DetectorModules]") {
    const std::string path = "nxmx_modules_gapless.h5";
    const double pixel_mm = 0.075;
    {
        HDF5File file(path);
        HDF5Group axes = ChainFileGroups(file);
        WriteAxis(axes, "AXIS_RAIL", 120.0, "mm", "translation", {0, 0, 1}, {0, 0, 0}, ".");
        WriteAxis(axes, "AXIS_D0", 0.0, "mm", "translation", {0, 0, 1}, {5.0, -90.0, 0}, "AXIS_RAIL");
        for (int32_t i = 0; i < 4; i++) {
            const int32_t col = i % 2, row = i / 2;
            WriteAxis(axes, "AXIS_D0M" + std::to_string(i), 0.0, "mm", "translation", {0, 0, 1},
                      {col * 1038 * pixel_mm - 70.0, row * 550 * pixel_mm - 40.0, 0}, "AXIS_D0");
            WriteChainModule(file, "ARRAY_D0M" + std::to_string(i), row * 514, col * 1030, 514, 1030, pixel_mm,
                             AXES + "AXIS_D0M" + std::to_string(i));
        }
    }
    DetectorModules modules;
    double out_of_plane_px = -1;
    {
        HDF5ReadOnlyFile file(path);
        modules = ReadNXmxModules(file, pixel_mm * 1e-3, DetectorOrientation(), &out_of_plane_px);
    }
    std::filesystem::remove(path);

    REQUIRE(modules.size() == 4);
    for (int64_t i = 0; i < 4; i++) {
        const auto &m = modules[i];
        CHECK(m.x0 == (i % 2) * 1030);
        CHECK(m.y0 == (i / 2) * 514);
        CHECK(m.width == 1030);
        CHECK(m.height == 514);
        CHECK(m.ox == Catch::Approx((i % 2) * 1038.0).margin(1e-6));
        CHECK(m.oy == Catch::Approx((i / 2) * 550.0).margin(1e-6));
        CHECK(m.fx == Catch::Approx(1.0).margin(1e-9));
        CHECK(m.fy == Catch::Approx(0.0).margin(1e-9));
        CHECK(m.sx == Catch::Approx(0.0).margin(1e-9));
        CHECK(m.sy == Catch::Approx(1.0).margin(1e-9));
    }
    CHECK(modules.Moved());
    CHECK(out_of_plane_px == Catch::Approx(0.0).margin(1e-9));
}

// Modules turned in the detector plane by a rotation in their chain: a quarter turn stated in degrees, half
// a turn stated in radians. The names end in numbers, which give the order (panel_2 before panel_10).
TEST_CASE("NXmxModules_RotatedInPlane", "[DetectorModules]") {
    const std::string path = "nxmx_modules_rotated.h5";
    {
        HDF5File file(path);
        HDF5Group axes = ChainFileGroups(file);
        WriteAxis(axes, "flat", 0.0, "mm", "translation", {0, 0, 1}, {0, 0, 0}, ".");
        WriteAxis(axes, "quarter", 90.0, "deg", "rotation", {0, 0, 1}, {30.0, 0, 0}, ".");
        WriteAxis(axes, "half", PI, "rad", "rotation", {0, 0, 1}, {10.0, 20.0, 0}, ".");
        WriteChainModule(file, "panel_10", 100, 0, 50, 100, 0.1, AXES + "half");
        WriteChainModule(file, "panel_2", 50, 0, 50, 100, 0.1, AXES + "quarter");
        WriteChainModule(file, "panel_1", 0, 0, 50, 100, 0.1, AXES + "flat");
    }
    DetectorModules modules;
    {
        HDF5ReadOnlyFile file(path);
        const auto groups = NXmxModuleGroups(file);
        REQUIRE(groups.size() == 3);
        CHECK(groups[0] == "/entry/instrument/detector/panel_1/");
        CHECK(groups[1] == "/entry/instrument/detector/panel_2/");
        CHECK(groups[2] == "/entry/instrument/detector/panel_10/");
        modules = ReadNXmxModules(file, 0.1e-3, DetectorOrientation());
    }
    std::filesystem::remove(path);

    REQUIRE(modules.size() == 3);
    CHECK(modules[1].y0 == 50);
    CHECK(modules[1].ox == Catch::Approx(300.0).margin(1e-9));
    CHECK(modules[1].oy == Catch::Approx(0.0).margin(1e-9));
    CHECK(modules[1].fx == Catch::Approx(0.0).margin(1e-9));
    CHECK(modules[1].fy == Catch::Approx(1.0).margin(1e-9));
    CHECK(modules[1].sx == Catch::Approx(-1.0).margin(1e-9));
    CHECK(modules[1].sy == Catch::Approx(0.0).margin(1e-9));
    // Ten pixels along the fast axis of the quarter-turned module are ten pixels down the plane
    const auto [qx, qy] = modules.ImageToPlane(10, 50);
    CHECK(qx == Catch::Approx(300.0).margin(1e-9));
    CHECK(qy == Catch::Approx(10.0).margin(1e-9));

    CHECK(modules[2].y0 == 100);
    CHECK(modules[2].ox == Catch::Approx(100.0).margin(1e-9));
    CHECK(modules[2].oy == Catch::Approx(200.0).margin(1e-9));
    CHECK(modules[2].fx == Catch::Approx(-1.0).margin(1e-9));
    CHECK(modules[2].fy == Catch::Approx(0.0).margin(1e-9));
    CHECK(modules[2].sx == Catch::Approx(0.0).margin(1e-9));
    CHECK(modules[2].sy == Catch::Approx(-1.0).margin(1e-9));
}

// A detector of two quadrants of two modules each: module -> quadrant -> detector. The second quadrant is
// turned a quarter and moved, which turns and moves its modules with it; one module also states an offset
// on its pixel directions.
TEST_CASE("NXmxModules_Hierarchy", "[DetectorModules]") {
    const std::string path = "nxmx_modules_hierarchy.h5";
    {
        HDF5File file(path);
        HDF5Group axes = ChainFileGroups(file);
        WriteAxis(axes, "detector", 100.0, "mm", "translation", {0, 0, 1}, {0, 0, 0}, ".");
        WriteAxis(axes, "quadrant_0", 0.0, "deg", "rotation", {0, 0, 1}, {0, 0, 0}, AXES + "detector");
        WriteAxis(axes, "quadrant_1", 90.0, "deg", "rotation", {0, 0, 1}, {50.0, 0, 0}, AXES + "detector");
        WriteAxis(axes, "q0m0", 0.0, "mm", "translation", {0, 0, 1}, {1.0, 2.0, 0}, "quadrant_0");
        WriteAxis(axes, "q0m1", 10.0, "mm", "translation", {1, 0, 0}, {1.0, 2.0, 0}, "quadrant_0");
        WriteAxis(axes, "q1m0", 0.0, "mm", "translation", {0, 0, 1}, {1.0, 2.0, 0}, "quadrant_1");
        WriteAxis(axes, "q1m1", 0.0, "mm", "translation", {0, 0, 1}, {11.0, 2.0, 0}, "quadrant_1");
        WriteChainModule(file, "q0m0", 0, 0, 50, 100, 0.1, AXES + "q0m0");
        WriteChainModule(file, "q0m1", 0, 100, 50, 100, 0.1, AXES + "q0m1", {1.0, 0, 0});
        WriteChainModule(file, "q1m0", 50, 0, 50, 100, 0.1, AXES + "q1m0");
        WriteChainModule(file, "q1m1", 50, 100, 50, 100, 0.1, AXES + "q1m1");
    }
    DetectorModules modules;
    double out_of_plane_px = -1;
    {
        HDF5ReadOnlyFile file(path);
        modules = ReadNXmxModules(file, 0.1e-3, DetectorOrientation(), &out_of_plane_px);
    }
    std::filesystem::remove(path);

    REQUIRE(modules.size() == 4);
    // q0m0 at (1, 2) mm is where the image has it; q0m1 at (12, 2) mm; the quarter turn takes (1, 2) to
    // (-2, 1) and (11, 2) to (-2, 11), and the quadrant's offset moves both by (50, 0).
    const double ox[4] = {0, 110, 470, 470}, oy[4] = {0, 0, -10, 90};
    for (size_t i = 0; i < 4; i++) {
        CHECK(modules[i].ox == Catch::Approx(ox[i]).margin(1e-9));
        CHECK(modules[i].oy == Catch::Approx(oy[i]).margin(1e-9));
        CHECK(modules[i].fx == Catch::Approx(i < 2 ? 1.0 : 0.0).margin(1e-9));
        CHECK(modules[i].fy == Catch::Approx(i < 2 ? 0.0 : 1.0).margin(1e-9));
        CHECK(modules[i].sx == Catch::Approx(i < 2 ? 0.0 : -1.0).margin(1e-9));
        CHECK(modules[i].sy == Catch::Approx(i < 2 ? 1.0 : 0.0).margin(1e-9));
    }
    CHECK(out_of_plane_px == Catch::Approx(0.0).margin(1e-9));
}

// What this system writes - module_00 ... module_15, each a module_offset from the detector's origin - comes
// back as written, in the order written, and as imaged. A whole-image module beside them, as older masters
// carry, is not one of them.
TEST_CASE("NXmxModules_OwnFileSixteenModules", "[DetectorModules]") {
    const DetectorModules modules = ModulesAsImaged(DetectorGeometryModular(16, 2, 8, 36, true));
    REQUIRE(modules.size() == 16);

    const std::string path = "nxmx_modules_sixteen.h5";
    {
        HDF5File file(path);
        HDF5Group axes = ChainFileGroups(file);
        WriteAxis(axes, "translation", 150.0, "mm", "translation", {0, 0, 1}, {0, 0, 0}, ".");
        WriteNXmxModules(file, modules, 0.075e-3, DetectorOrientation(), AXES + "translation");
        WriteChainModule(file, "module", 0, 0, 8 * 514 + 7 * 36, 2 * 1030 + 8, 0.075, AXES + "translation");
    }
    DetectorModules back;
    double out_of_plane_px = -1;
    {
        HDF5ReadOnlyFile file(path);
        back = ReadNXmxModules(file, 0.075e-3, DetectorOrientation(), &out_of_plane_px);
    }
    std::filesystem::remove(path);

    REQUIRE(back.size() == 16);
    for (size_t i = 0; i < 16; i++) {
        CHECK(back[i].x0 == modules[i].x0);
        CHECK(back[i].y0 == modules[i].y0);
        CHECK(back[i].fast == modules[i].fast);
        CHECK(back[i].slow == modules[i].slow);
    }
    CHECK_FALSE(back.Moved());
    CHECK(out_of_plane_px == Catch::Approx(0.0).margin(1e-3));
}

// A file with the one whole-image module every single-panel detector has states no modules: one flat panel.
TEST_CASE("NXmxModules_SinglePanel", "[DetectorModules]") {
    const std::string path = "nxmx_modules_single.h5";
    {
        HDF5File file(path);
        HDF5Group axes = ChainFileGroups(file);
        WriteAxis(axes, "translation", 150.0, "mm", "translation", {0, 0, 1}, {0, 0, 0}, ".");
        WriteChainModule(file, "module", 0, 0, 2167, 2070, 0.075, AXES + "translation");
    }
    {
        HDF5ReadOnlyFile file(path);
        CHECK(NXmxModuleGroups(file).size() == 1);
        CHECK(ReadNXmxModules(file, 0.075e-3, DetectorOrientation()).empty());
    }
    std::filesystem::remove(path);
}

// A module the file lifts off the plane of the first and tilts out of it is placed where it projects onto
// that plane, and the distance of its farthest corner from the plane is reported.
TEST_CASE("NXmxModules_OutOfPlane", "[DetectorModules]") {
    const std::string path = "nxmx_modules_out_of_plane.h5";
    {
        HDF5File file(path);
        HDF5Group axes = ChainFileGroups(file);
        WriteAxis(axes, "flat", 0.0, "mm", "translation", {0, 0, 1}, {0, 0, 0}, ".");
        WriteAxis(axes, "lifted", -10.0, "deg", "rotation", {0, 1, 0}, {30.0, 0, 1.5}, ".");
        WriteChainModule(file, "panel_0", 0, 0, 50, 100, 0.1, AXES + "flat");
        WriteChainModule(file, "panel_1", 0, 100, 50, 100, 0.1, AXES + "lifted");
    }
    DetectorModules modules;
    double out_of_plane_px = -1;
    {
        HDF5ReadOnlyFile file(path);
        modules = ReadNXmxModules(file, 0.1e-3, DetectorOrientation(), &out_of_plane_px);
    }
    std::filesystem::remove(path);

    const double tilt = 10.0 * PI / 180.0;
    REQUIRE(modules.size() == 2);
    CHECK(modules[1].ox == Catch::Approx(300.0).margin(1e-9));
    CHECK(modules[1].oy == Catch::Approx(0.0).margin(1e-9));
    CHECK(modules[1].fx == Catch::Approx(std::cos(tilt)).margin(1e-9));
    CHECK(modules[1].fy == Catch::Approx(0.0).margin(1e-9));
    CHECK(modules[1].sy == Catch::Approx(1.0).margin(1e-9));
    // 1.5 mm up at its first pixel, and the tilt lifts the far end of its 100 pixels further
    CHECK(out_of_plane_px == Catch::Approx(15.0 + 100.0 * std::sin(tilt)).margin(1e-6));
}

namespace {
    // Two 100 x 50 modules stored side by side without the gap that `gap` puts between them on the plane
    DetectorModules TwoModules(double gap) {
        DetectorModule a = DetectorModule::AsImaged(0, 0, 100, 50);
        DetectorModule b = DetectorModule::AsImaged(100, 0, 100, 50);
        b.ox += gap;
        return DetectorModules({a, b});
    }
}

// A module table describes an image where it has at least two modules and each has its box inside the image.
TEST_CASE("ModuleGeometry_Misfit", "[DetectorModules]") {
    CHECK(ModulesMisfit(TwoModules(8), 200, 50).empty());
    CHECK(ModulesMisfit(TwoModules(8), 400, 400).empty());              // a larger image holds the boxes too
    CHECK_FALSE(ModulesMisfit(TwoModules(8), 199, 50).empty());         // the second module ends past the image
    CHECK_FALSE(ModulesMisfit(TwoModules(8), 200, 49).empty());
    CHECK_FALSE(ModulesMisfit(DetectorModules(), 200, 50).empty());     // no modules at all
    CHECK_FALSE(ModulesMisfit(DetectorModules({DetectorModule::AsImaged(0, 0, 200, 50)}), 200, 50).empty());
    DetectorModule before = DetectorModule::AsImaged(-1, 0, 100, 50);
    CHECK_FALSE(ModulesMisfit(DetectorModules({before, DetectorModule::AsImaged(100, 0, 100, 50)}), 200, 50).empty());

    CHECK(SameModules(TwoModules(8), TwoModules(8)));
    CHECK(SameModules(TwoModules(8), TwoModules(8.0005)));              // within what a file round trip costs
    CHECK_FALSE(SameModules(TwoModules(8), TwoModules(9)));
    CHECK_FALSE(SameModules(TwoModules(8), DetectorModules()));
}

// A geometry file opened once is kept for the files opened after it: it goes onto every file whose frames it
// describes and that states no layout of its own, of the image size it was first used on.
TEST_CASE("ModuleGeometry_HoldKeepsForNextFile", "[DetectorModules]") {
    using Use = ModuleGeometryHold::Use;
    const DetectorModules geometry = TwoModules(8);
    ModuleGeometryHold hold;

    // First file: gapless frames, no modules stated
    CHECK(hold.Offer(geometry, DetectorModules(), 200, 50).use == Use::Applied);
    // The next file of the same detector, and one that states its modules as the image has them
    CHECK(hold.Offer(geometry, DetectorModules(), 200, 50).use == Use::Applied);
    CHECK(hold.Offer(geometry, TwoModules(0), 200, 50).use == Use::Applied);

    // Another detector: the boxes would fit inside, but this is not the image the geometry was used on
    const auto other = hold.Offer(geometry, DetectorModules(), 400, 400);
    CHECK(other.use == Use::Misfit);
    CHECK_FALSE(other.reason.empty());
    // A smaller image: the boxes do not fit
    CHECK(hold.Offer(geometry, DetectorModules(), 100, 50).use == Use::Misfit);
    // Not used there, but still held: back on the first detector it is applied again
    CHECK(hold.Offer(geometry, DetectorModules(), 200, 50).use == Use::Applied);

    // A geometry with fewer than two modules is none
    CHECK(hold.Offer(DetectorModules(), DetectorModules(), 200, 50).use == Use::Misfit);
}

// A file that states a layout of its own keeps it, until the user puts the geometry on it: from then on files
// stating that same layout take the geometry, files stating another keep theirs.
TEST_CASE("ModuleGeometry_HoldFileOwnLayout", "[DetectorModules]") {
    using Use = ModuleGeometryHold::Use;
    const DetectorModules geometry = TwoModules(8);
    const DetectorModules own = TwoModules(20), own_other = TwoModules(30);
    ModuleGeometryHold hold;

    CHECK(hold.Offer(geometry, DetectorModules(), 200, 50).use == Use::Applied);
    CHECK(hold.Offer(geometry, own, 200, 50).use == Use::FileOwn);
    CHECK(hold.Offer(geometry, own, 200, 50).use == Use::FileOwn);       // asked again, same answer

    CHECK(hold.Put(geometry, own, 200, 50).use == Use::Applied);         // the user's choice
    CHECK(hold.Offer(geometry, own, 200, 50).use == Use::Applied);       // the next file of that kind
    CHECK(hold.Offer(geometry, own_other, 200, 50).use == Use::FileOwn);
    CHECK(hold.Offer(geometry, DetectorModules(), 200, 50).use == Use::Applied);   // files without a layout still take it

    // The user cannot put on a file a geometry that does not describe its frames
    CHECK(hold.Put(geometry, DetectorModules(), 150, 50).use == Use::Misfit);
    CHECK(hold.Offer(geometry, own, 200, 50).use == Use::Applied);       // and the refusal changed nothing

    // Putting it on an image of another size moves it there
    CHECK(hold.Put(geometry, DetectorModules(), 400, 400).use == Use::Applied);
    CHECK(hold.Offer(geometry, DetectorModules(), 400, 400).use == Use::Applied);
    CHECK(hold.Offer(geometry, DetectorModules(), 200, 50).use == Use::Misfit);

    // Cleared (another geometry file, or none): nothing is known of where it belongs
    hold.Clear();
    CHECK(hold.Offer(geometry, own, 200, 50).use == Use::FileOwn);
    CHECK(hold.Offer(geometry, DetectorModules(), 200, 50).use == Use::Applied);
}

// A geometry file is told by what it holds, whatever it is called.
TEST_CASE("ModuleGeometry_KindByContents", "[DetectorModules]") {
    {
        std::ofstream f("geometry_kind_a.txt");
        f << "; a CrystFEL geometry\nclen = 0.1\nres = 10000\n\np0/min_fs = 0\np0/max_fs = 99\n";
    }
    {
        std::ofstream f("geometry_kind_b.txt");
        f << " {\"module_placement\": []}\n";
    }
    {
        std::ofstream f("geometry_kind_c.txt");
        f << "{\"something\": 1}\n";
    }
    {
        std::ofstream f("geometry_kind_d.txt");
        f << "data_block\n; p0/min_fs = 0 only in a comment\n";
    }
    CHECK(ModuleGeometryKindOf("geometry_kind_a.txt") == ModuleGeometryKind::CrystFEL);
    CHECK(ModuleGeometryKindOf("geometry_kind_b.txt") == ModuleGeometryKind::Placement);
    CHECK(ModuleGeometryKindOf("geometry_kind_c.txt") == ModuleGeometryKind::None);
    CHECK(ModuleGeometryKindOf("geometry_kind_d.txt") == ModuleGeometryKind::None);
    CHECK(ModuleGeometryKindOf("geometry_kind_missing.txt") == ModuleGeometryKind::None);
    CHECK(HoldsModuleGeometryOnly("geometry_kind_a.txt"));
    CHECK(HoldsModuleGeometryOnly("geometry_kind_b.txt"));
    CHECK_FALSE(HoldsModuleGeometryOnly("geometry_kind_c.txt"));
    CHECK_FALSE(HoldsNXmxDetector("geometry_kind_a.txt"));
    for (const char *name: {"geometry_kind_a.txt", "geometry_kind_b.txt", "geometry_kind_c.txt", "geometry_kind_d.txt"})
        std::filesystem::remove(name);

    // An NXmx file with modules and no images, as a run writes it; read back for an image of that detector
    DiffractionExperiment experiment(DetJF(2, 2, 8, 36, false));
    experiment.BeamX_pxl(100).BeamY_pxl(25).DetectorDistance_mm(100);
    WriteModuleGeometryFile("geometry_kind_modules.dat", TwoModules(8), experiment.GetDiffractionGeometry());
    CHECK(ModuleGeometryKindOf("geometry_kind_modules.dat") == ModuleGeometryKind::NXmx);
    CHECK(HoldsModuleGeometryOnly("geometry_kind_modules.dat"));
    CHECK(HoldsNXmxDetector("geometry_kind_modules.dat"));
    const DetectorModules back = ReadModuleGeometry("geometry_kind_modules.dat", ModuleGeometryKind::NXmx, experiment);
    CHECK(SameModules(back, TwoModules(8)));
    CHECK_THROWS(ReadModuleGeometry("geometry_kind_modules.dat", ModuleGeometryKind::Placement, experiment));
    std::filesystem::remove("geometry_kind_modules.dat");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A job set up in the viewer with a module geometry file names that file on its command line, by the option
// rugnux takes that kind of file with; without one, or where the file is shown without it, none is named.
TEST_CASE("ModuleGeometry_RugnuxCommandLine", "[DetectorModules]") {
    CHECK(RugnuxGeometryOption(ModuleGeometryKind::CrystFEL, true) == "--crystfel-geometry");    // raw XFEL frames
    CHECK(RugnuxGeometryOption(ModuleGeometryKind::CrystFEL, false) == "--module-geometry");     // an NXmx master
    CHECK(RugnuxGeometryOption(ModuleGeometryKind::NXmx, false) == "--module-geometry");
    CHECK(RugnuxGeometryOption(ModuleGeometryKind::Placement, false) == "--module-placement");
    CHECK(RugnuxGeometryOption(ModuleGeometryKind::None, false).empty());

    const DiffractionExperiment x(DetJF(2, 2, 8, 36, false));
    ProcessConfig config;
    config.spot_finding = DiffractionExperiment::DefaultDataProcessingSettings();
    const auto command = [&](ModuleGeometryKind kind, bool lays_out_frames, const std::string &file,
                             const std::string &input) {
        config.geometry_path = file;
        config.geometry_option = RugnuxGeometryOption(kind, lays_out_frames);
        return RugnuxCommandLine(config, x, input, "run", false);
    };
    CHECK(command(ModuleGeometryKind::CrystFEL, true, "/g/det.geom", "run1.cxi")
                  .find(" --crystfel-geometry /g/det.geom ") != std::string::npos);
    CHECK(command(ModuleGeometryKind::CrystFEL, false, "/g/det.geom", "x_master.h5")
                  .find(" --module-geometry /g/det.geom ") != std::string::npos);
    CHECK(command(ModuleGeometryKind::NXmx, false, "/g/run_modules.h5", "x_master.h5")
                  .find(" --module-geometry /g/run_modules.h5 ") != std::string::npos);
    CHECK(command(ModuleGeometryKind::Placement, false, "/g/my placement.json", "x_master.h5")
                  .find(" --module-placement \"/g/my placement.json\" ") != std::string::npos);
    // Each names one geometry option only, and the input stays the last word
    const std::string placed = command(ModuleGeometryKind::Placement, false, "/g/p.json", "x_master.h5");
    CHECK(placed.find("--module-geometry") == std::string::npos);
    CHECK(placed.find("--crystfel-geometry") == std::string::npos);
    CHECK(placed.rfind("x_master.h5") == placed.size() - std::string("x_master.h5").size());
    // No geometry in use: nothing of it on the command line, in any mode
    const std::string none = command(ModuleGeometryKind::None, false, "", "x_master.h5");
    CHECK(none.find("--module-geometry") == std::string::npos);
    CHECK(none.find("--crystfel-geometry") == std::string::npos);
    CHECK(none.find("--module-placement") == std::string::npos);
    config.mode = ProcessMode::AzimuthalIntegration;
    CHECK(command(ModuleGeometryKind::NXmx, false, "/g/run_modules.h5", "x_master.h5")
                  .find(" --module-geometry /g/run_modules.h5 ") != std::string::npos);
}
