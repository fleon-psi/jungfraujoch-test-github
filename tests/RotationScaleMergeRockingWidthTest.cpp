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

namespace {

constexpr double CELL = 30.0;
constexpr double WEDGE = 0.5;

// One sweep of a P222 crystal (cubic 30 A cell, to 2 A) recorded as partials: every raw index once, on frames
// of WEDGE deg, with a rocking width that grows with d, sigma^2 = sigma_M^2 + (rho d)^2, so the ingest fits
// widths other than the single one. The frames carry no lattice, so the geometry is not smoothed.
std::vector<IntegrationOutcome> RockingSweep(int n_frames, double sigma_M, double rho) {
    std::mt19937 rng(11);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::normal_distribution<double> g(0.0, 1.0);
    std::exponential_distribution<double> wilson(1.0);
    std::map<std::array<int, 3>, double> I_true;
    std::vector<IntegrationOutcome> frames(n_frames);
    for (auto &f : frames)
        f.mosaicity_deg = static_cast<float>(sigma_M);
    const double deg = M_PI / 180.0;
    for (int h = -15; h <= 15; ++h)
        for (int k = -15; k <= 15; ++k)
            for (int l = -15; l <= 15; ++l) {
                const double d = CELL / std::sqrt(static_cast<double>(h * h + k * k + l * l));
                if (!(h || k || l) || d < 2.0)
                    continue;
                const std::array<int, 3> mmm{std::abs(h), std::abs(k), std::abs(l)};
                if (!I_true.contains(mmm))
                    I_true[mmm] = 20000.0 * (0.05 + wilson(rng));
                const double zeta = 0.3 + 0.7 * u(rng);
                const double centre = 5.0 + (n_frames - 10) * u(rng);   // exact condition, in frames
                const double sigma_true = std::sqrt(sigma_M * sigma_M + std::pow(rho * d / deg, 2.0)) * deg;
                const double c_true = zeta / (std::sqrt(2.0) * sigma_true);
                const double c_single = zeta / (std::sqrt(2.0) * sigma_M * deg);
                for (int f = 0; f < n_frames; ++f) {
                    const double dphi = (centre - f) * WEDGE * deg;
                    const double half = WEDGE * deg / 2.0;
                    const double p = (std::erf((dphi + half) * c_true) - std::erf((dphi - half) * c_true)) / 2.0;
                    const double p_single = (std::erf((dphi + half) * c_single)
                                             - std::erf((dphi - half) * c_single)) / 2.0;
                    if (p < 1e-3 || p_single < 1e-3)
                        continue;
                    const double expected = I_true[mmm] * p;
                    const double sigma = std::sqrt(expected + 20.0);
                    Reflection r{};
                    r.h = static_cast<int16_t>(h); r.k = static_cast<int16_t>(k); r.l = static_cast<int16_t>(l);
                    r.image_number = static_cast<float>(f);
                    r.delta_phi_deg = static_cast<float>(dphi / deg);
                    r.d = static_cast<float>(d);
                    r.zeta = static_cast<float>(zeta);
                    r.I = static_cast<float>(expected + sigma * g(rng));
                    r.sigma = static_cast<float>(sigma);
                    r.var_bkg = 20.0f;
                    r.bkg = 20.0f;
                    r.prescaling_corr = 1.0f;
                    r.partiality = static_cast<float>(p_single);
                    r.image_scale_corr = static_cast<float>(1.0 / p_single);
                    r.predicted_x = 500.0f;
                    r.predicted_y = 500.0f;
                    frames[f].reflections.push_back(r);
                }
            }
    return frames;
}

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
    x.Goniometer(GoniometerAxis("omega", 0.0f, static_cast<float>(WEDGE), Coord(1, 0, 0), {}));
    x.SetUnitCell(UnitCell{static_cast<float>(CELL), static_cast<float>(CELL), static_cast<float>(CELL), 90, 90, 90});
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
    x.Goniometer(GoniometerAxis("omega", 0.0f, static_cast<float>(WEDGE), Coord(1, 0, 0), {}));
    x.SetUnitCell(UnitCell{static_cast<float>(CELL), static_cast<float>(CELL), static_cast<float>(CELL), 90, 90, 90});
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
    x.Goniometer(GoniometerAxis("omega", 0.0f, static_cast<float>(WEDGE), Coord(1, 0, 0), {}));
    x.SetUnitCell(UnitCell{static_cast<float>(CELL), static_cast<float>(CELL), static_cast<float>(CELL), 90, 90, 90});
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
