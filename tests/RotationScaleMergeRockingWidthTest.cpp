// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <cmath>
#include <cstring>
#include <map>
#include <random>
#include <vector>

#include "../common/Logger.h"
#include "../image_analysis/scale_merge/RotationScaleMerge.h"
#include "RotationScaleMergeTestData.h"

namespace {

uint64_t Hash(const RotationScaleMerge::Result &r) {
    uint64_t hash = 1469598103934665603ULL;
    const auto mix = [&hash](float v) {
        uint32_t w;
        std::memcpy(&w, &v, sizeof w);
        for (int b = 0; b < 4; ++b) {
            hash ^= (w >> (8 * b)) & 0xffu;
            hash *= 1099511628211ULL;
        }
    };
    for (const auto &m : r.merged) {
        mix(m.I);
        mix(m.sigma);
    }
    return hash;
}

}  // namespace

// A width's merge is the same to the bit whatever widths the engine went through before it, and on a copy of the
// engine as on the engine: the rocking-width candidates merged one after the other on one engine and each on a copy
// beside it give the same answer.
TEST_CASE("RotationScaleMerge_RockingWidthSwitchIsExact", "[RotationScale][RockingWidth]") {
    auto frames = RockingSweep(120, 0.1, 5e-4);
    DiffractionExperiment x;
    x.IncidentEnergy_keV(12.4f);
    x.Goniometer(GoniometerAxis("omega", 0.0f, static_cast<float>(ROCKING_WEDGE), Coord(1, 0, 0), {}));
    x.SetUnitCell(UnitCell{static_cast<float>(ROCKING_CELL), static_cast<float>(ROCKING_CELL), static_cast<float>(ROCKING_CELL), 90, 90, 90});
    x.SetSpaceGroup(gemmi::get_spacegroup_by_name("P 2 2 2"));
    Logger logger("RotationScaleMergeRockingWidthTest");
    RotationScaleMerge engine(x, frames, std::nullopt, 3, 4, logger);
    engine.SetRockingWidthHypotheses(true);
    engine.Ingest();
    REQUIRE(engine.RockingWidths().size() == 3);
    const auto merge = [](RotationScaleMerge &e) { return Hash(e.Run(false, true, false)); };

    const uint64_t single = merge(engine);
    engine.UseRockingWidth(1);
    const uint64_t rho = merge(engine);
    engine.UseRockingWidth(2);
    const uint64_t kappa_rho = merge(engine);
    CHECK(rho != single);
    CHECK(kappa_rho != single);

    // Back and forth through the widths, as the series path goes.
    engine.UseRockingWidth(0);
    CHECK(merge(engine) == single);
    engine.UseRockingWidth(2);
    engine.UseRockingWidth(1);
    CHECK(merge(engine) == rho);

    // On a copy taken while the engine holds another width, straight to its own, as the copies beside go.
    Logger copy_log("RotationScaleMergeRockingWidthTest");
    const auto copy = engine.CloneIngest(engine.GetGpuDevice(), copy_log);
    copy->IngestDevice(&engine);
    copy->UseRockingWidth(2);
    CHECK(merge(*copy) == kappa_rho);
    copy->UseRockingWidth(0);
    CHECK(merge(*copy) == single);
}

// The per-frame scales of a merge, taken after it and written back once the engine has merged other widths, are
// to the bit what that merge made again with the write-back on leaves on the outcomes: the rocking-width answer
// in series is not merged twice.
TEST_CASE("RotationScaleMerge_PerFrameScaleWrittenBackIsTheMergeMadeAgain", "[RotationScale][RockingWidth]") {
    DiffractionExperiment x;
    x.IncidentEnergy_keV(12.4f);
    x.Goniometer(GoniometerAxis("omega", 0.0f, static_cast<float>(ROCKING_WEDGE), Coord(1, 0, 0), {}));
    x.SetUnitCell(UnitCell{static_cast<float>(ROCKING_CELL), static_cast<float>(ROCKING_CELL), static_cast<float>(ROCKING_CELL), 90, 90, 90});
    x.SetSpaceGroup(gemmi::get_spacegroup_by_name("P 2 2 2"));
    Logger logger("RotationScaleMergeRockingWidthTest");
    // The single width's merge, then the two other widths', and the single width's as the answer.
    const auto answer = [&](std::vector<IntegrationOutcome> &frames, bool made_again) {
        RotationScaleMerge engine(x, frames, std::nullopt, 3, 4, logger);
        engine.SetRockingWidthHypotheses(true);
        engine.Ingest();
        REQUIRE(engine.RockingWidths().size() == 3);
        engine.SetWriteBackPerFrameScale(false);
        uint64_t hash = Hash(engine.Run(false, true, false));
        const RotationScaleMerge::PerFrameScale scales = engine.LastPerFrameScale();
        for (int w = 1; w <= 2; ++w) {
            engine.UseRockingWidth(w);
            engine.Run(false, true, false);
        }
        engine.UseRockingWidth(0);
        if (made_again) {
            engine.SetWriteBackPerFrameScale(true);
            hash = Hash(engine.Run(false, true, false));
        } else {
            engine.WriteBackPerFrameScale(scales);
        }
        return hash;
    };
    auto written_back = RockingSweep(120, 0.1, 5e-4);
    auto made_again = RockingSweep(120, 0.1, 5e-4);
    CHECK(answer(written_back, false) == answer(made_again, true));

    const auto bits = [](const std::optional<float> &v) {
        uint32_t w = 0xffffffffu;   // no finite float: a value that is not set
        if (v)
            std::memcpy(&w, &*v, sizeof w);
        return w;
    };
    int n_scaled = 0;
    for (size_t f = 0; f < written_back.size(); ++f) {
        const IntegrationOutcome &a = written_back[f], &b = made_again[f];
        CHECK(bits(a.image_scale_g) == bits(b.image_scale_g));
        CHECK(bits(a.image_scale_cc) == bits(b.image_scale_cc));
        CHECK(a.image_scale_cc_n == b.image_scale_cc_n);
        CHECK(bits(a.mosaicity_deg) == bits(b.mosaicity_deg));
        CHECK(bits(a.image_scale_wedge_deg) == bits(b.image_scale_wedge_deg));
        n_scaled += a.image_scale_g.has_value();
    }
    CHECK(n_scaled > 100);
}

// The widths at the adopted group (rugnux, merge_widths): the per-frame scale choice is made once, by the light merge
// the resolution comes from, before the copies are taken, so a candidate merged on a copy beside the single width's
// merge is the same to the bit as the same candidate merged after it on the engine.
TEST_CASE("RotationScaleMerge_RockingWidthCopyAfterLightMergeIsExact", "[RotationScale][RockingWidth]") {
    auto frames = RockingSweep(120, 0.1, 5e-4);
    DiffractionExperiment x;
    x.IncidentEnergy_keV(12.4f);
    x.Goniometer(GoniometerAxis("omega", 0.0f, static_cast<float>(ROCKING_WEDGE), Coord(1, 0, 0), {}));
    x.SetUnitCell(UnitCell{static_cast<float>(ROCKING_CELL), static_cast<float>(ROCKING_CELL), static_cast<float>(ROCKING_CELL), 90, 90, 90});
    x.SetSpaceGroup(gemmi::get_spacegroup_by_name("P 2 2 2"));
    Logger logger("RotationScaleMergeRockingWidthTest");
    RotationScaleMerge engine(x, frames, std::nullopt, 3, 4, logger);
    engine.SetRockingWidthHypotheses(true);
    engine.Ingest();
    REQUIRE(engine.RockingWidths().size() == 3);
    const auto merge = [](RotationScaleMerge &e) { return Hash(e.Run(false, true, false)); };

    engine.SetLight(true);
    engine.Run(false, true, false);
    engine.SetLight(false);

    Logger copy_log("RotationScaleMergeRockingWidthTest");
    const auto copy = engine.CloneIngest(engine.GetGpuDevice(), copy_log);
    copy->IngestDevice(&engine);
    copy->UseRockingWidth(2);
    const uint64_t beside = merge(*copy);

    merge(engine);   // the single width's merge
    engine.UseRockingWidth(2);
    CHECK(merge(engine) == beside);
}
