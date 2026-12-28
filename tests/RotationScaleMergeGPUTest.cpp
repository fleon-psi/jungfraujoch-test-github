// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <cmath>
#include <functional>
#include <vector>

#include "../common/CUDAWrapper.h"
#include "../common/Logger.h"
#include "../image_analysis/scale_merge/RotationScaleMerge.h"
#include "GpuParity.h"
#include "RotationScaleMergeTestData.h"

// The whole rotation merge - ingest, per-frame scales, combine, correction surfaces, error model, outliers, merge,
// statistics - on the CPU engine and on the GPU one, from the same partials.

namespace {
    // The combine, the surfaces, the error model and the outlier tests are held to the bit; the per-frame scales are fitted
    // on sums the card takes in a tree and the host in blocks, so they part by the rounding of a double sum of thousands of
    // terms, ~1e-12, and reach an observation through a float correction: half an ulp, 6e-8, at most one ulp apart, which
    // the iterations of the scaling hand on to the next scale.
    constexpr double FRAME_SCALE = 1.2e-7;
    // A merged intensity is then a mean of terms a float ulp apart. Its error model gives the strongest of these reflections
    // an I/sigma of up to a thousand, so the ulp is up to 1.2e-7 x 1000 of a sigma.
    constexpr double MERGED_I = 1.2e-4;
    // sigma goes with the error model's a and b, a fit over the scatter of all observations: a few ulp each.
    constexpr double MERGED_SIGMA = 1e-5;
    // Means over all observations, their single ulps averaged out.
    constexpr double MERGE_STATISTICS = 1e-7;

    struct Merged {
        RotationScaleMerge::Result result;
        std::vector<double> frame_scale;
    };

    using Setup = std::function<void(RotationScaleMerge &)>;

    Merged Run(const DiffractionExperiment &x, std::vector<IntegrationOutcome> frames, bool on_gpu, const Setup &setup,
               const Setup &after_ingest) {
        Logger logger = Logger::Buffered();
        RotationScaleMerge engine(x, frames, x.GetUnitCell(), 20, 4, logger);
        engine.SetExportScaledFulls(true);
        setup(engine);
        engine.Ingest();
        after_ingest(engine);
        REQUIRE(engine.OnGPU() == on_gpu);
        Merged out;
        out.result = engine.Run(false, true, true);
        out.frame_scale = engine.LastPerFrameScale().g;
        return out;
    }

    void Compare(const DiffractionExperiment &x, const std::vector<IntegrationOutcome> &frames,
                 const Setup &setup = [](RotationScaleMerge &) {}, const Setup &after_ingest = [](RotationScaleMerge &) {}) {
        const Merged cpu = [&] {
            const ScopedHideGPUs hide;
            return Run(x, frames, false, setup, after_ingest);
        }();
        const Merged gpu = Run(x, frames, true, setup, after_ingest);

        const auto &a = cpu.result.merged, &b = gpu.result.merged;
        REQUIRE(a.size() > 500);
        REQUIRE(a.size() == b.size());
        double indices = 0, intensity = 0, sigma = 0, observations = 0, amplitude = 0, anomalous = 0;
        for (size_t i = 0; i < a.size(); i++) {
            indices += a[i].h != b[i].h || a[i].k != b[i].k || a[i].l != b[i].l;
            observations += a[i].n_obs != b[i].n_obs || a[i].rfree_flag != b[i].rfree_flag;
            intensity = Larger(intensity, std::fabs(a[i].I - b[i].I) / a[i].sigma);
            sigma = Larger(sigma, std::fabs(a[i].sigma - b[i].sigma) / a[i].sigma);
            amplitude = Larger(amplitude, std::fabs(a[i].F - b[i].F) / a[i].sigmaF);
            if (std::isfinite(a[i].I_plus) && std::isfinite(a[i].I_minus))
                anomalous = Larger(anomalous, std::fabs((a[i].I_plus - a[i].I_minus) - (b[i].I_plus - b[i].I_minus))
                                              / a[i].sigma);
        }
        CHECK_PARITY("Scale/merge run", "merged reflections with other indices", indices, 0);
        CHECK_PARITY("Scale/merge run", "merged reflections with another n_obs or free flag", observations, 0);
        CHECK_PARITY("Scale/merge run", "merged I, over its sigma", intensity, MERGED_I);
        CHECK_PARITY("Scale/merge run", "merged sigma, relative", sigma, MERGED_SIGMA);
        CHECK_PARITY("Scale/merge run", "amplitude F, over its sigma", amplitude, 2 * MERGED_I);   // F over sigma(F) is twice I over sigma(I)
        CHECK_PARITY("Scale/merge run", "I(+) - I(-), over sigma(I)", anomalous, 2 * MERGED_I);

        REQUIRE(cpu.frame_scale.size() == gpu.frame_scale.size());
        double scale = 0;
        for (size_t f = 0; f < cpu.frame_scale.size(); f++)
            scale = Larger(scale, std::fabs(gpu.frame_scale[f] / cpu.frame_scale[f] - 1));
        CHECK_PARITY("Scale/merge run", "per-frame scale, relative", scale, FRAME_SCALE);

        CHECK(cpu.result.scaled_fulls.size() == gpu.result.scaled_fulls.size());
        CHECK_PARITY("Scale/merge run", "error model a, relative", std::fabs(gpu.result.error_model_a / cpu.result.error_model_a - 1),
                     MERGED_SIGMA);
        CHECK_PARITY("Scale/merge run", "error model b", std::fabs(gpu.result.error_model_b - cpu.result.error_model_b), MERGE_STATISTICS);
        const auto &s = cpu.result.statistics.overall, &t = gpu.result.statistics.overall;
        CHECK(s.total_observations == t.total_observations);
        CHECK(s.unique_reflections == t.unique_reflections);
        CHECK_PARITY("Scale/merge run", "overall CC1/2", std::fabs(s.cc_half - t.cc_half), MERGE_STATISTICS);
        CHECK_PARITY("Scale/merge run", "overall R_meas", std::fabs(s.r_meas - t.r_meas), MERGE_STATISTICS);
        CHECK(cpu.result.segment_decay_model == gpu.result.segment_decay_model);
        CHECK(cpu.result.ice_ring_verdicts.size() == gpu.result.ice_ring_verdicts.size());
    }
}

// The synthetic frames without a background variance below zero: see the known difference below.
std::vector<IntegrationOutcome> Measured(std::vector<IntegrationOutcome> frames) {
    for (auto &f : frames)
        for (auto &r : f.reflections)
            r.var_bkg = std::max(r.var_bkg, 0.0f);
    return frames;
}

TEST_CASE("RotationScaleMergeGPU_RunAsCPU_Fulls", "[gpu][ScaleMerge]") {
    const Synthetic data = MakeSweeps({{40, 1.0, 0.0}, {40, 0.7, 3.0}}, 14);
    for (const bool surfaces : {false, true}) {
        CAPTURE(surfaces);
        Compare(SyntheticExperiment(surfaces), Measured(data.frames));
    }
}

// The sweeps of RotationScaleMerge_DecayChainsAsRecorded: a powder ring whose outliers have the corrections refitted,
// with the decay kept, and dropped for a loss at high resolution.
TEST_CASE("RotationScaleMergeGPU_RunAsCPU_DecayAndOutliers", "[gpu][ScaleMerge]") {
    auto x = SyntheticExperiment(true);
    ScalingSettings s = x.GetScalingSettings();
    s.OutlierRejectNsigma(6.0);
    x.ImportScalingSettings(s);
    Compare(x, Measured(SweepWithPowderRing({200, 1.0, 0.0, 10.0}).frames));
    Compare(x, Measured(SweepWithPowderRing({200, 1.0, 0.0, NAN, 0.0, 1.0}).frames));
}

// KNOWN DIFFERENCE, to be fixed in the engine and this tag then removed: the host leaves an observation whose background
// variance is below zero out of the reference and of the per-frame scales (finite_ok, as AcceptReflection asks), the card
// keeps it. On these frames the two part by 3 % in a frame's scale and by 0.8 sigma in a merged intensity (12 % and 12 sigma
// on the sweep of the decay case); without such observations they agree to 4e-8 and 8e-5 sigma (the cases above).
TEST_CASE("RotationScaleMergeGPU_NegativeBackgroundVarianceAsCPU", "[gpu][ScaleMerge][!shouldfail]") {
    const auto x = SyntheticExperiment(false);
    const auto frames = MakeSweeps({{40, 1.0, 0.0}, {40, 0.7, 3.0}}, 14).frames;
    const auto scales = [&](bool on_gpu) { return Run(x, frames, on_gpu, [](RotationScaleMerge &) {}, [](RotationScaleMerge &) {}); };
    const Merged cpu = [&] {
        const ScopedHideGPUs hide;
        return scales(false);
    }();
    const Merged gpu = scales(true);
    double scale = 0, intensity = 0;
    for (size_t f = 0; f < cpu.frame_scale.size(); f++)
        scale = Larger(scale, std::fabs(gpu.frame_scale[f] / cpu.frame_scale[f] - 1));
    for (size_t i = 0; i < cpu.result.merged.size(); i++)
        intensity = Larger(intensity, std::fabs(gpu.result.merged[i].I - cpu.result.merged[i].I) / cpu.result.merged[i].sigma);
    CHECK_PARITY("Scale/merge, KNOWN", "per-frame scale with background variance < 0, relative", scale, FRAME_SCALE);
    CHECK_PARITY("Scale/merge, KNOWN", "merged I with background variance < 0, over its sigma", intensity, MERGED_I);
}

// Partials: rocking curves over several frames, combined in 3D, at each width the ingest fits. The frames carry no lattice,
// so there is no reference cell to hold them to.
TEST_CASE("RotationScaleMergeGPU_RunAsCPU_Partials", "[gpu][ScaleMerge]") {
    DiffractionExperiment x;
    x.IncidentEnergy_keV(12.4f);
    x.Goniometer(GoniometerAxis("omega", 0.0f, static_cast<float>(ROCKING_WEDGE), Coord(1, 0, 0), {}));
    x.SetSpaceGroup(gemmi::get_spacegroup_by_name("P 2 2 2"));
    const auto frames = RockingSweep(120, 0.1, 5e-4);
    for (const int width : {0, 1, 2}) {
        CAPTURE(width);
        Compare(x, frames, [](RotationScaleMerge &e) { e.SetRockingWidthHypotheses(true); },
                [&](RotationScaleMerge &e) {
                    REQUIRE(e.RockingWidths().size() == 3);
                    e.UseRockingWidth(width);
                });
    }
}
