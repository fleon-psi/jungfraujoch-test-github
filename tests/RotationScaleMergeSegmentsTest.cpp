// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <chrono>
#include <random>
#include <vector>

#include "../common/CorrelationCoefficient.h"
#include "../common/CUDAWrapper.h"
#include "../common/Logger.h"
#include "../image_analysis/scale_merge/RotationScaleMerge.h"

namespace {

// A synthetic crystal measured as pre-combined fulls on several sweeps: a cubic 20 A cell, Wilson
// intensities at B = 15 A^2 to 1.6 A, each sweep at its own scale and relative B, Poisson-like noise.
struct SweepSpec {
    int n_frames;
    double scale;
    double relative_b;                // at the sweep's first frame
    double relative_b_end = NAN;      // at its last; NaN: the same B throughout
    double high_res_loss = 0.0;       // the share lost at 1.6 A, from nothing at 2.4 A, linear in s^2: no B
    double high_res_loss_end = NAN;   // the same at its last frame, linear along the frames; NaN: no change
    double disorder = 0.0;            // the intensities no longer the crystal's: each reflection off by a
                                      // log-normal factor of this width, its own, over the whole sweep
};

struct Synthetic {
    std::vector<IntegrationOutcome> frames;
    std::map<std::array<int, 3>, double> I_true;   // by the Friedel-merged index
};

constexpr double CELL = 20.0;

std::array<int, 3> FriedelKey(int h, int k, int l) {
    const std::array<int, 3> a{h, k, l}, b{-h, -k, -l};
    return std::max(a, b);
}

Synthetic MakeSweeps(const std::vector<SweepSpec> &sweeps, uint32_t seed) {
    std::mt19937 rng(seed);
    std::vector<std::array<int, 3>> hkl;
    for (int h = -12; h <= 12; ++h)
        for (int k = -12; k <= 12; ++k)
            for (int l = -12; l <= 12; ++l) {
                const double d = CELL / std::sqrt(static_cast<double>(h * h + k * k + l * l));
                if ((h || k || l) && d >= 1.6) hkl.push_back({h, k, l});
            }
    Synthetic out;
    std::exponential_distribution<double> wilson(1.0);
    for (const auto &m: hkl) {
        const auto key = FriedelKey(m[0], m[1], m[2]);
        if (!out.I_true.contains(key)) {
            const double s2 = (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) / (4.0 * CELL * CELL);
            out.I_true[key] = 2000.0 * std::exp(-2.0 * 15.0 * s2) * (0.05 + wilson(rng));
        }
    }
    std::uniform_int_distribution<size_t> pick(0, hkl.size() - 1);
    std::normal_distribution<double> noise(0.0, 1.0);
    int frame = 0;
    for (size_t k = 0; k < sweeps.size(); ++k) {
        const SweepSpec &sweep = sweeps[k];
        // Drawn from a generator of its own, so that the sweeps without disorder are what they always were.
        std::mt19937 disorder_rng(seed + 1000 + static_cast<uint32_t>(k));
        std::map<std::array<int, 3>, double> disorder;
        if (sweep.disorder > 0.0)
            for (const auto &[key, I]: out.I_true)
                disorder[key] = std::exp(sweep.disorder * noise(disorder_rng));
        for (int f = 0; f < sweep.n_frames; ++f, ++frame) {
            IntegrationOutcome o;
            o.latt = CrystalLattice(UnitCell{static_cast<float>(CELL), static_cast<float>(CELL),
                                             static_cast<float>(CELL), 90, 90, 90});
            for (int j = 0; j < 400; ++j) {
                const auto &m = hkl[pick(rng)];
                const double s2 = (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) / (4.0 * CELL * CELL);
                const double b = std::isfinite(sweep.relative_b_end)
                                 ? sweep.relative_b + (sweep.relative_b_end - sweep.relative_b) * f / (sweep.n_frames - 1)
                                 : sweep.relative_b;
                const double s2_from = 1.0 / (4.0 * 2.4 * 2.4), s2_to = 1.0 / (4.0 * 1.6 * 1.6);
                const double loss_share = std::isfinite(sweep.high_res_loss_end)
                                          ? sweep.high_res_loss + (sweep.high_res_loss_end - sweep.high_res_loss) * f
                                                                  / (sweep.n_frames - 1)
                                          : sweep.high_res_loss;
                const double loss = loss_share * std::max(0.0, (s2 - s2_from) / (s2_to - s2_from));
                const double expected = out.I_true.at(FriedelKey(m[0], m[1], m[2])) * sweep.scale
                                        * std::exp(-2.0 * b * s2) * (1.0 - loss)
                                        * (sweep.disorder > 0.0 ? disorder.at(FriedelKey(m[0], m[1], m[2])) : 1.0);
                const double sigma = std::sqrt(expected + 20.0);
                Reflection r{};
                r.h = m[0]; r.k = m[1]; r.l = m[2];
                r.image_number = static_cast<float>(frame);
                r.d = static_cast<float>(1.0 / std::sqrt(4.0 * s2));
                r.I = static_cast<float>(expected + sigma * noise(rng));
                r.sigma = static_cast<float>(sigma);
                // The combine rebuilds a full's variance as var_bkg + I: what is not the intensity's own
                r.var_bkg = static_cast<float>(sigma * sigma - std::max(0.0, static_cast<double>(r.I)));
                r.bkg = 20.0f;
                r.prescaling_corr = 1.0f;
                r.partiality = 1.0f;
                r.zeta = 1.0f;
                r.image_scale_corr = 1.0f;
                r.predicted_x = 500.0f;
                r.predicted_y = 500.0f;
                o.reflections.push_back(r);
            }
            out.frames.push_back(std::move(o));
        }
    }
    return out;
}

DiffractionExperiment SyntheticExperiment(bool correction_surfaces) {
    DiffractionExperiment x;
    x.IncidentEnergy_keV(12.4f);
    x.Goniometer(GoniometerAxis("omega", 0.0f, 0.1f, Coord(1, 0, 0), {}));
    x.SetUnitCell(UnitCell{static_cast<float>(CELL), static_cast<float>(CELL), static_cast<float>(CELL), 90, 90, 90});
    ScalingSettings s;
    s.ScaleFulls(true).CorrectionSurfaces(correction_surfaces).ResolutionCutoff(ResolutionCutoffMethod::Off);
    x.ImportScalingSettings(s);
    return x;
}

std::vector<SweepSegment> Segments(const std::vector<SweepSpec> &sweeps) {
    std::vector<SweepSegment> out;
    int32_t first = 0;
    for (const auto &s: sweeps) {
        out.push_back({first, s.n_frames});
        first += s.n_frames;
    }
    return out;
}

RotationScaleMerge::Result Merge(Synthetic &data, const DiffractionExperiment &x,
                                 const std::vector<SweepSegment> &segments, bool export_fulls = false,
                                 bool *on_gpu = nullptr) {
    Logger logger("RotationScaleMergeSegmentsTest");
    const UnitCell cell{static_cast<float>(CELL), static_cast<float>(CELL), static_cast<float>(CELL), 90, 90, 90};
    RotationScaleMerge engine(x, data.frames, cell, 20, 4, logger);
    if (!segments.empty())
        engine.SetSweepSegments(segments);
    engine.SetExportScaledFulls(export_fulls);
    engine.Ingest();
    if (on_gpu)
        *on_gpu = engine.OnGPU();
    return engine.Run(false, true, false);
}

// The median over a frame range of the scaled fulls' ratio to the true intensity (the strong ones).
double MedianRatio(const RotationScaleMerge::Result &r, const Synthetic &data, int f0, int f1) {
    std::vector<double> ratio;
    for (const auto &o: r.scaled_fulls)
        if (o.image_number >= static_cast<float>(f0) && o.image_number < static_cast<float>(f1)) {
            const double t = data.I_true.at(FriedelKey(o.h, o.k, o.l));
            if (t > 500.0)
                ratio.push_back(o.I / t);
        }
    REQUIRE(ratio.size() > 20);
    std::nth_element(ratio.begin(), ratio.begin() + ratio.size() / 2, ratio.end());
    return ratio[ratio.size() / 2];
}

// One sweep of a P222 crystal (the cubic cell above) with no anomalous signal, as pre-combined fulls. Each
// observation carries, besides its counting noise, a relative error `partner_error` shared by every observation
// of raw index h and of -h - the two Friedel partners, which a rotation sweep measures along one path through the
// crystal reversed - and not by the index's symmetry mates.
std::vector<IntegrationOutcome> MakePartnerSharedError(double partner_error, uint32_t seed) {
    std::mt19937 rng(seed);
    std::exponential_distribution<double> wilson(1.0);
    std::normal_distribution<double> noise(0.0, 1.0);
    std::vector<std::array<int, 3>> hkl;
    std::map<std::array<int, 3>, double> I_true, shared;   // by the mmm class, by the Friedel pair of raw indices
    for (int h = -10; h <= 10; ++h)
        for (int k = -10; k <= 10; ++k)
            for (int l = -10; l <= 10; ++l) {
                const double d = CELL / std::sqrt(static_cast<double>(h * h + k * k + l * l));
                if (!(h || k || l) || d < 2.0) continue;
                hkl.push_back({h, k, l});
                const std::array<int, 3> mmm{std::abs(h), std::abs(k), std::abs(l)};
                if (!I_true.contains(mmm))
                    I_true[mmm] = 2000.0 * (0.05 + wilson(rng));
                if (!shared.contains(FriedelKey(h, k, l)))
                    shared[FriedelKey(h, k, l)] = std::exp(partner_error * noise(rng));
            }
    std::uniform_int_distribution<size_t> pick(0, hkl.size() - 1);
    std::vector<IntegrationOutcome> frames(200);
    for (size_t f = 0; f < frames.size(); ++f) {
        frames[f].latt = CrystalLattice(UnitCell{static_cast<float>(CELL), static_cast<float>(CELL),
                                                 static_cast<float>(CELL), 90, 90, 90});
        for (int j = 0; j < 300; ++j) {
            const auto &m = hkl[pick(rng)];
            const double expected = I_true.at({std::abs(m[0]), std::abs(m[1]), std::abs(m[2])})
                                    * shared.at(FriedelKey(m[0], m[1], m[2]));
            const double sigma = std::sqrt(expected + 20.0);
            Reflection r{};
            r.h = m[0]; r.k = m[1]; r.l = m[2];
            r.image_number = static_cast<float>(f);
            r.d = static_cast<float>(CELL / std::sqrt(static_cast<double>(m[0] * m[0] + m[1] * m[1] + m[2] * m[2])));
            r.I = static_cast<float>(expected + sigma * noise(rng));
            r.sigma = static_cast<float>(sigma);
            r.var_bkg = static_cast<float>(sigma * sigma - std::max(0.0, static_cast<double>(r.I)));
            r.bkg = 20.0f;
            r.prescaling_corr = 1.0f;
            r.partiality = 1.0f;
            r.zeta = 1.0f;
            r.image_scale_corr = 1.0f;
            r.predicted_x = 500.0f;
            r.predicted_y = 500.0f;
            frames[f].reflections.push_back(r);
        }
    }
    return frames;
}

}  // namespace

// The error the two Friedel partners share is not anomalous signal: CCanom keeps the partners in one half, where it
// cancels in each half's I(+)-I(-), and reads the zero signal there is.
TEST_CASE("RotationScaleMerge_CCAnomKeepsFriedelPartnersTogether", "[RotationScale]") {
    auto frames = MakePartnerSharedError(0.15, 23);
    DiffractionExperiment x = SyntheticExperiment(false);
    x.SetSpaceGroup(gemmi::get_spacegroup_by_name("P 2 2 2"));
    Logger logger("RotationScaleMergeSegmentsTest");
    const UnitCell cell{static_cast<float>(CELL), static_cast<float>(CELL), static_cast<float>(CELL), 90, 90, 90};
    RotationScaleMerge engine(x, frames, cell, 20, 4, logger);
    engine.Ingest();
    const auto r = engine.Run(false, true, false);
    const auto &o = r.statistics.overall;
    INFO("CC_anom " << o.cc_anom << " over " << o.cc_anom_pairs << " pairs");
    REQUIRE(o.cc_anom_pairs > 300);
    CHECK(std::fabs(o.cc_anom) < 0.15);
}

// In P1 the Friedel pair of one sweep is one partner group, so no pair has two: CCanom falls back to the
// observation-level halves, measured on every pair and in every shell.
TEST_CASE("RotationScaleMerge_CCAnomObservationHalvesInP1", "[RotationScale]") {
    auto frames = MakePartnerSharedError(0.15, 23);
    DiffractionExperiment x = SyntheticExperiment(false);
    x.SetSpaceGroup(gemmi::get_spacegroup_by_name("P 1"));
    Logger logger("RotationScaleMergeSegmentsTest");
    const UnitCell cell{static_cast<float>(CELL), static_cast<float>(CELL), static_cast<float>(CELL), 90, 90, 90};
    RotationScaleMerge engine(x, frames, cell, 20, 4, logger);
    engine.Ingest();
    const auto r = engine.Run(false, true, false);
    const auto &o = r.statistics.overall;
    INFO("CC_anom " << o.cc_anom << " over " << o.cc_anom_pairs << " pairs");
    CHECK(o.cc_anom_pairs > 300);
    CHECK(std::isfinite(o.cc_anom));
    for (const auto &sh : r.statistics.shells)
        CHECK(std::isfinite(sh.cc_anom));
}

TEST_CASE("RotationScaleMergeSegments_PerSweepScaleRecovered", "[RotationScale]") {
    const std::vector<SweepSpec> sweeps{{60, 1.0, 0.0}, {60, 0.5, 0.0}};
    auto data = MakeSweeps(sweeps, 11);
    const auto r = Merge(data, SyntheticExperiment(false), Segments(sweeps), true);
    REQUIRE(r.segments.size() == 2);
    CHECK(r.segments[1].scale / r.segments[0].scale == Catch::Approx(0.5).epsilon(0.03));
    CHECK(r.statistics.overall.cc_half > 0.99);

    // No coupling across the boundary: the frames on either side of it are put on the common scale as
    // well as the middle of their sweeps are.
    const double middle = MedianRatio(r, data, 20, 40);
    CHECK(MedianRatio(r, data, 57, 60) / middle == Catch::Approx(1.0).epsilon(0.03));
    CHECK(MedianRatio(r, data, 60, 63) / middle == Catch::Approx(1.0).epsilon(0.03));
    CHECK(MedianRatio(r, data, 80, 100) / middle == Catch::Approx(1.0).epsilon(0.03));
}

TEST_CASE("RotationScaleMergeSegments_DoseOrderFromTheRelativeB", "[RotationScale]") {
    // Given first, the sweep taken second: its B is 8 A^2 higher. The order comes from the data.
    const std::vector<SweepSpec> sweeps{{60, 1.0, 8.0}, {60, 1.0, 0.0}, {60, 1.0, 4.0}};
    auto data = MakeSweeps(sweeps, 12);
    const auto r = Merge(data, SyntheticExperiment(true), Segments(sweeps));
    REQUIRE(r.segments.size() == 3);
    CHECK(r.segments[1].dose_rank == 0);
    CHECK(r.segments[2].dose_rank == 1);
    CHECK(r.segments[0].dose_rank == 2);
    CHECK(r.segments[1].relative_b == Catch::Approx(0.0).margin(1e-9));
    CHECK(r.segments[0].relative_b == Catch::Approx(8.0).margin(1.0));
    CHECK(r.segments[2].relative_b == Catch::Approx(4.0).margin(1.0));
    // Flat within each sweep: one B per sweep predicts the held-out frames better than a dose-linear ramp
    CHECK(r.segment_decay_model.starts_with("per-sweep B"));
}

TEST_CASE("RotationScaleMerge_RadiationDamageMonitor", "[RotationScale]") {
    // One sweep of 60 deg whose B rises steadily by `added` A^2, every sigma taken from the observation's own
    // counts as an integration gives it. The monitor reports the Debye-Waller B added between its first and last
    // 10 deg batch (5/6 of the sweep's), and nothing where nothing was added - on weak data too, where a mean
    // weighted by those sigmas reads low.
    struct Case { double scale, added; };
    for (const Case &c: {Case{0.05, 0.0}, Case{0.05, 12.0}, Case{0.2, 0.0}, Case{0.2, 6.0}}) {
        auto data = MakeSweeps({{600, c.scale, 0.0, c.added}}, 21);
        for (auto &frame: data.frames)
            for (auto &r: frame.reflections) {
                r.var_bkg = 20.0f;
                r.sigma = std::sqrt(20.0f + std::max(0.0f, r.I));
            }
        const auto r = Merge(data, SyntheticExperiment(false), {});
        INFO("scale " << c.scale << ", B added over the sweep " << c.added);
        CHECK(r.statistics.radiation_damage_b_batch.size() == 6);
        CHECK(r.statistics.radiation_damage_delta_b == Catch::Approx(c.added * 500.0 / 599.0).margin(0.3));
    }
}

TEST_CASE("RotationScaleMergeSegments_DoseLinearDecayAcrossSweeps", "[RotationScale]") {
    // One crystal damaged steadily: the sweep given first was taken second, its B going on from where the
    // other's ended. Along the dose order the B rises in a straight line, which the ramp describes.
    const std::vector<SweepSpec> sweeps{{60, 1.0, 6.0, 12.0}, {60, 1.0, 0.0, 6.0}};
    auto data = MakeSweeps(sweeps, 15);
    const auto r = Merge(data, SyntheticExperiment(true), Segments(sweeps));
    REQUIRE(r.segments.size() == 2);
    CHECK(r.segments[1].dose_rank == 0);
    CHECK(r.segments[0].dose_rank == 1);
    CHECK(r.segments[0].relative_b == Catch::Approx(6.0).margin(1.5));
    // What the B leaves between the two sweeps may be taken by the scale per sweep and shell after it
    CHECK(r.segment_decay_model.starts_with("dose-linear"));
}

TEST_CASE("RotationScaleMergeSegments_HighResolutionLossOfOneSweepScaledOut", "[RotationScale]") {
    // The third sweep loses up to 40% at high resolution and nothing below 2.4 A - not a B. One B per sweep
    // cannot follow it; the scale per sweep and shell puts its high-resolution fulls back on the others'.
    const std::vector<SweepSpec> sweeps{{60, 1.0, 0.0}, {60, 1.0, 0.0}, {60, 1.0, 0.0, NAN, 0.4}};
    auto data = MakeSweeps(sweeps, 17);
    const auto r = Merge(data, SyntheticExperiment(true), Segments(sweeps), true);
    auto ratio = [&](int f0, int f1) {
        std::vector<double> v;
        for (const auto &o: r.scaled_fulls) {
            const double t = data.I_true.at(FriedelKey(o.h, o.k, o.l));
            if (o.image_number >= static_cast<float>(f0) && o.image_number < static_cast<float>(f1)
                && o.d < 1.75f && t > 200.0)
                v.push_back(o.I / t);
        }
        REQUIRE(v.size() > 20);
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    };
    INFO("decay model: " << r.segment_decay_model);
    CHECK(ratio(120, 180) / ratio(0, 60) == Catch::Approx(1.0).epsilon(0.05));
    CHECK(r.segment_decay_model.find("resolution scale per sweep") != std::string::npos);
}

TEST_CASE("RotationScaleMergeSegments_HighResolutionLossBetweenTwoSweepsScaledOut", "[RotationScale]") {
    // Two sweeps, the second losing up to 40% at high resolution: each is the other's only reference, so a fit
    // that moved each the whole way onto the other would only swap them.
    const std::vector<SweepSpec> sweeps{{60, 1.0, 0.0}, {60, 1.0, 0.0, NAN, 0.4}};
    auto data = MakeSweeps(sweeps, 18);
    const auto r = Merge(data, SyntheticExperiment(true), Segments(sweeps), true);
    auto ratio = [&](int f0, int f1, float d_lo, float d_hi) {
        std::vector<double> v;
        for (const auto &o: r.scaled_fulls) {
            const double t = data.I_true.at(FriedelKey(o.h, o.k, o.l));
            if (o.image_number >= static_cast<float>(f0) && o.image_number < static_cast<float>(f1)
                && o.d >= d_lo && o.d < d_hi && t > 200.0)
                v.push_back(o.I / t);
        }
        REQUIRE(v.size() > 20);
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    };
    INFO("decay model: " << r.segment_decay_model);
    CHECK(r.segment_decay_model.find("resolution scale per sweep") != std::string::npos);
    CHECK(ratio(60, 120, 1.6f, 1.75f) / ratio(0, 60, 1.6f, 1.75f) == Catch::Approx(1.0).epsilon(0.05));
    CHECK(ratio(60, 120, 2.6f, 5.0f) / ratio(0, 60, 2.6f, 5.0f) == Catch::Approx(1.0).epsilon(0.03));
}

TEST_CASE("RotationScaleMergeSegments_HighResolutionLossAlongEachSweepScaledOut", "[RotationScale]") {
    // Every sweep loses more at high resolution the longer it runs - nothing at its first frame, half at 1.6 A at
    // its last - and not as a B. A scale per sweep and shell cannot see it (each sweep's mean is the same); one
    // per block of a sweep's frames and shell puts the last frames' high-resolution fulls back on the first's.
    const std::vector<SweepSpec> sweeps{{80, 1.0, 0.0, NAN, 0.0, 0.5}, {80, 1.0, 0.0, NAN, 0.0, 0.5},
                                        {80, 1.0, 0.0, NAN, 0.0, 0.5}};
    auto data = MakeSweeps(sweeps, 19);
    const auto r = Merge(data, SyntheticExperiment(true), Segments(sweeps), true);
    auto ratio = [&](int f0, int f1) {
        std::vector<double> v;
        for (const auto &o: r.scaled_fulls) {
            const double t = data.I_true.at(FriedelKey(o.h, o.k, o.l));
            const int f = static_cast<int>(o.image_number) % 80;
            if (f >= f0 && f < f1 && o.d < 1.75f && t > 200.0)
                v.push_back(o.I / t);
        }
        REQUIRE(v.size() > 20);
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    };
    INFO("decay model: " << r.segment_decay_model);
    CHECK(r.segment_decay_model.find("blocks of frames") != std::string::npos);
    CHECK(ratio(70, 80) / ratio(0, 10) == Catch::Approx(1.0).epsilon(0.08));
}

TEST_CASE("RotationScaleMerge_DecayRampWithinOneSweep", "[RotationScale]") {
    // One sweep whose B rises steadily from 0 to 10 A^2: the per-frame G takes each frame's average, the
    // decay the tilt about it, so the high-resolution fulls come out on one scale from the first frame to
    // the last.
    auto data = MakeSweeps({{200, 1.0, 0.0, 10.0}}, 23);
    const auto r = Merge(data, SyntheticExperiment(true), {}, true);
    auto ratio = [&](int f0, int f1) {
        std::vector<double> v;
        for (const auto &o: r.scaled_fulls) {
            const double t = data.I_true.at(FriedelKey(o.h, o.k, o.l));
            if (o.image_number >= static_cast<float>(f0) && o.image_number < static_cast<float>(f1)
                && o.d < 2.2f && t > 200.0)
                v.push_back(o.I / t);
        }
        REQUIRE(v.size() > 20);
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    };
    CHECK(ratio(170, 200) / ratio(0, 30) == Catch::Approx(1.0).epsilon(0.08));
}

TEST_CASE("RotationScaleMerge_StrongDecayRampWithinOneSweep", "[RotationScale]") {
    // The ramp above four times as steep, 0 to 40 A^2: at 2.2 A the last frames keep 2 % of what the first
    // measure. Fitted once against the uncorrected reference the slope reached half of it (one decay
    // round, v1.0.1) or less (the reweighted line); the decay fit has to take all of it out.
    auto data = MakeSweeps({{200, 1.0, 0.0, 40.0}}, 23);
    const auto r = Merge(data, SyntheticExperiment(true), {}, true);
    auto ratio = [&](int f0, int f1) {
        std::vector<double> v;
        for (const auto &o: r.scaled_fulls) {
            const double t = data.I_true.at(FriedelKey(o.h, o.k, o.l));
            if (o.image_number >= static_cast<float>(f0) && o.image_number < static_cast<float>(f1)
                && o.d < 2.2f && t > 200.0)
                v.push_back(o.I / t);
        }
        REQUIRE(v.size() > 20);
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    };
    CHECK(ratio(170, 200) / ratio(0, 30) == Catch::Approx(1.0).epsilon(0.08));
}

TEST_CASE("RotationScaleMerge_DecayThroughAPowderRingOnPartOfTheSweep", "[RotationScale]") {
    // The sweep above, with a powder ring over its first quarter: every reflection in a narrow band at
    // 2.0 A on those frames carries the ring's intensity as well. Those observations are the strongest
    // of their reflections and pull every correction fitted on them; with them rejected and the
    // corrections fitted again on the rest, the decay is still taken out, and the frames under the ring
    // stay in the merge.
    // Each reflection on a ring of radius proportional to 1/d at a random azimuth, so the detector
    // surfaces have a detector to fit.
    auto data = MakeSweeps({{200, 1.0, 0.0, 10.0}}, 23);
    std::mt19937 rng(24);
    std::uniform_real_distribution<float> azimuth(0.0f, 2.0f * static_cast<float>(M_PI));
    for (int f = 0; f < 200; ++f)
        for (auto &r: data.frames[f].reflections) {
            const float phi = azimuth(rng);
            r.predicted_x = 500.0f + 300.0f / r.d * std::cos(phi);
            r.predicted_y = 500.0f + 300.0f / r.d * std::sin(phi);
            if (f < 50 && r.d > 1.98f && r.d < 2.04f) {
                r.I += 3000.0f;
                r.sigma = std::sqrt(r.sigma * r.sigma + 3000.0f);
                r.var_bkg += 3000.0f;
            }
        }
    auto x = SyntheticExperiment(true);
    ScalingSettings s = x.GetScalingSettings();
    s.OutlierRejectNsigma(6.0);   // rugnux's default on a rotation sweep
    x.ImportScalingSettings(s);
    const auto r = Merge(data, x, {}, true);
    auto ratio = [&](int f0, int f1) {
        std::vector<double> v;
        for (const auto &o: r.scaled_fulls) {
            const double t = data.I_true.at(FriedelKey(o.h, o.k, o.l));
            if (o.image_number >= static_cast<float>(f0) && o.image_number < static_cast<float>(f1)
                && o.d < 1.9f && t > 200.0)
                v.push_back(o.I / t);
        }
        REQUIRE(v.size() > 20);
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    };
    CHECK(ratio(170, 200) / ratio(0, 30) == Catch::Approx(1.0).epsilon(0.08));
    CHECK(std::count(r.statistics.image_merged.begin(), r.statistics.image_merged.end(), 1) == 200);
}

TEST_CASE("RotationScaleMerge_DecayChainsAsRecorded", "[RotationScale]") {
    // The sweep with a powder ring above, whose outliers have the corrections refitted, with the decay kept (the
    // ramp) and dropped (a loss at high resolution growing along the sweep, which is no B): the decay is judged
    // against the surfaces alone in both rounds of corrections. The merged I and sigma, FNV-1a, as recorded on
    // the engine that fitted the decay on the fulls themselves, scored the chain with the decay first and made
    // every merge afresh: fitting the decay beside the surfaces, scoring the chain without it first, and taking
    // the outlier flags and the final merge's core from a merge already made on the same corr leave every bit
    // as it was. Each run twice, so a race between the decay and the surfaces would show as two answers.
    // The CPU record is taken again since the CPU keeps the fulls in the order the device does (the scaled
    // fulls are listed in it) and adds the error model's bins in the device's fixed shape.
    const SweepSpec sweeps[2] = {{200, 1.0, 0.0, 10.0}, {200, 1.0, 0.0, NAN, 0.0, 1.0}};
    const uint64_t cpu_record[2] = {18092466002296010196ULL, 3463419456798742138ULL}, gpu_5080_record[2] = {599935467793926913ULL, 775556086589262306ULL};
    for (int k = 0; k < 2; ++k) {
        auto data = MakeSweeps({sweeps[k]}, 23);
        std::mt19937 rng(24);
        std::uniform_real_distribution<float> azimuth(0.0f, 2.0f * static_cast<float>(M_PI));
        for (int f = 0; f < 200; ++f)
            for (auto &r: data.frames[f].reflections) {
                const float phi = azimuth(rng);
                r.predicted_x = 500.0f + 300.0f / r.d * std::cos(phi);
                r.predicted_y = 500.0f + 300.0f / r.d * std::sin(phi);
                if (f < 50 && r.d > 1.98f && r.d < 2.04f) {
                    r.I += 3000.0f;
                    r.sigma = std::sqrt(r.sigma * r.sigma + 3000.0f);
                    r.var_bkg += 3000.0f;
                }
            }
        auto x = SyntheticExperiment(true);
        ScalingSettings s = x.GetScalingSettings();
        s.OutlierRejectNsigma(6.0);
        x.ImportScalingSettings(s);
        auto hash_of = [](const RotationScaleMerge::Result &r) {
            uint64_t hash = 1469598103934665603ULL;
            auto mix = [&hash](float v) {
                uint32_t u;
                std::memcpy(&u, &v, sizeof u);
                for (int b = 0; b < 4; ++b) {
                    hash ^= (u >> (8 * b)) & 0xffu;
                    hash *= 1099511628211ULL;
                }
            };
            for (const auto &m: r.merged) {
                mix(m.I);
                mix(m.sigma);
            }
            for (const auto &o: r.scaled_fulls) {
                mix(o.I);
                mix(o.sigma);
            }
            return hash;
        };
        bool on_gpu = false;
        const auto r = Merge(data, x, {}, true, &on_gpu);
        CHECK(r.statistics.n_observations_rejected_before_refit > 0);
        const uint64_t first = hash_of(r);
        CHECK(first == hash_of(Merge(data, x, {}, true)));
        INFO("sweep " << k << " hash " << first << (on_gpu ? " (GPU)" : " (CPU)"));
        if (!on_gpu)
            CHECK(first == cpu_record[k]);
        else if (get_gpu_description().find("RTX 5080") != std::string::npos)
            CHECK(first == gpu_5080_record[k]);
    }
}

TEST_CASE("RotationScaleMergeSegments_SegmentsMustCoverTheFrames", "[RotationScale]") {
    const std::vector<SweepSpec> sweeps{{10, 1.0, 0.0}, {10, 1.0, 0.0}};
    auto data = MakeSweeps(sweeps, 13);
    const auto x = SyntheticExperiment(false);
    CHECK_THROWS_AS(Merge(data, x, {{0, 10}, {11, 9}}), JFJochException);
    CHECK_THROWS_AS(Merge(data, x, {{0, 10}}), JFJochException);
}

TEST_CASE("RotationScaleMergeSegments_NoSegmentsIsTheEngineAsBefore", "[RotationScale]") {
    // The same synthetic sweep merged without segments gives, to the bit, what the engine gave before
    // segments existed: FNV-1a over the merged I and sigma, recorded on the engine with the surface gauge
    // counting observations - on the CPU, and on the GPU for the card model it was recorded on (the device path matches the host
    // path to the bit only where every reduction does; this one carries its own, so it is checked against
    // its own record). Re-recorded for the re-referenced decay slope: the merged I moved by at most 1.8
    // sigma (median 0.1 sigma, 4 % at most where I/sigma > 3) and sigma by at most 4 %. Re-recorded on the CPU
    // for SmoothLogScale holding the curve at its end value past the last frame with information: the smoothness
    // is cross-validated on folds of frames whose information is set to zero, and a fold at either end of the
    // sweep was extrapolated as a straight line before. The merged I moved by at most 0.06 sigma (median 0.003
    // sigma, 0.14 % at most where I/sigma > 3) and sigma by at most 1.4 % (median 0.1 %); the GPU record did not
    // move.
    const std::vector<SweepSpec> sweeps{{40, 1.0, 0.0}, {40, 0.7, 3.0}};
    auto data = MakeSweeps(sweeps, 14);
    bool on_gpu = false;
    const auto r = Merge(data, SyntheticExperiment(true), {}, false, &on_gpu);
    uint64_t hash = 1469598103934665603ULL;
    auto mix = [&hash](float v) {
        uint32_t u;
        std::memcpy(&u, &v, sizeof u);
        for (int b = 0; b < 4; ++b) {
            hash ^= (u >> (8 * b)) & 0xffu;
            hash *= 1099511628211ULL;
        }
    };
    for (const auto &m: r.merged) {
        mix(m.I);
        mix(m.sigma);
    }
    CHECK(r.segments.empty());
    CHECK(r.merged.size() == 4106);
    if (!on_gpu)
        CHECK(hash == 13625375528411589612ULL);
    else if (get_gpu_description().find("RTX 5080") != std::string::npos)
        CHECK(hash == 13880607780786936486ULL);
}

// The same data merged on 1, 3 and 16 threads give the same merged intensities to the bit.
TEST_CASE("RotationScaleMerge_SameBitsOnAnyNumberOfThreads", "[RotationScale]") {
    const std::vector<SweepSpec> sweeps{{40, 1.0, 0.0}, {40, 0.7, 3.0}};
    const auto data = MakeSweeps(sweeps, 14);
    const UnitCell cell{static_cast<float>(CELL), static_cast<float>(CELL), static_cast<float>(CELL), 90, 90, 90};
    const DiffractionExperiment x = SyntheticExperiment(true);
    auto merged = [&](size_t nthreads) {
        Logger logger("RotationScaleMergeSegmentsTest");
        auto frames = data.frames;
        RotationScaleMerge engine(x, frames, cell, 20, nthreads, logger);
        engine.Ingest();
        std::vector<float> out;
        for (const auto &m: engine.Run(false, true, false).merged) {
            out.push_back(m.I);
            out.push_back(m.sigma);
        }
        return out;
    };
    const auto one = merged(1);
    REQUIRE(one.size() > 8000);
    CHECK(merged(3) == one);
    CHECK(merged(16) == one);
}

TEST_CASE("RotationScaleMerge_ShadowDoesNotBendTheResolutionShape", "[RotationScale]") {
    // Every reflection lands on a ring of radius proportional to 1/d, at a random azimuth. Past a fixed
    // detector column a shadow passes a fifth of the light and takes the background with it, so those
    // observations have the small sigmas of a dark region - and it reaches only the rings wide enough to
    // cross that column. The surface takes the shadow out; what it must not do is leave the lit part of
    // the shadowed rings dimmer than the rings the shadow never touches.
    const std::vector<SweepSpec> sweeps{{400, 1.0, 0.0}};
    auto data = MakeSweeps(sweeps, 21);
    std::mt19937 rng(22);
    std::uniform_real_distribution<float> azimuth(0.0f, 2.0f * static_cast<float>(M_PI));
    std::normal_distribution<double> noise(0.0, 1.0);
    for (auto &frame: data.frames)
        for (auto &r: frame.reflections) {
            const float radius = 300.0f / r.d;
            const float phi = azimuth(rng);
            r.predicted_x = 500.0f + radius * std::cos(phi);
            r.predicted_y = 500.0f + radius * std::sin(phi);
            if (r.predicted_x > 590.0f) {
                const double expected = data.I_true.at(FriedelKey(r.h, r.k, r.l)) * 0.2;
                const double sigma = std::sqrt(expected + 1.0);
                r.I = static_cast<float>(expected + sigma * noise(rng));
                r.sigma = static_cast<float>(sigma);
                r.var_bkg = static_cast<float>(sigma * sigma - std::max(0.0, static_cast<double>(r.I)));
                r.bkg = 1.0f;
            }
        }
    const auto result = Merge(data, SyntheticExperiment(true), {});

    // <I_merged> / <I_true> in the rings the shadow misses (d > 3.4 A) against those it crosses
    double in_merged = 0.0, in_true = 0.0, out_merged = 0.0, out_true = 0.0;
    for (const auto &m: result.merged) {
        const auto t = data.I_true.find(FriedelKey(m.h, m.k, m.l));
        REQUIRE(t != data.I_true.end());
        (m.d > 3.4 ? in_merged : out_merged) += m.I;
        (m.d > 3.4 ? in_true : out_true) += t->second;
    }
    REQUIRE(in_true > 0.0);
    REQUIRE(out_true > 0.0);
    const double shape = (out_merged / out_true) / (in_merged / in_true);
    // A mean over the ring still lowers its lit part by the shadow it averages in: 0.72 with every
    // observation counted once, 0.57 where the dark ones' small sigmas gave them the weight.
    CHECK(shape > 0.65);
    CHECK(shape < 1.25);
}

// A sweep in which no rocking event is captured whole enough to make a full - as in one exposed 0.2 deg out
// of every 0.6 deg, where each reflection is caught on one frame and only in part. On the GPU the combine
// returned no fulls, the scale-fulls step then fell through to the host loop, which slices a per-frame CSR
// that only the host combine builds, and the process died on SIGSEGV instead of reporting the empty merge.
TEST_CASE("RotationScaleMerge_NoFullsIsAnErrorNotACrash", "[RotationScale]") {
    const std::vector<SweepSpec> sweeps{{60, 1.0, 0.0}};
    auto data = MakeSweeps(sweeps, 17);
    auto x = SyntheticExperiment(false);
    // More than any rocking event can capture: the combine makes no full.
    ScalingSettings s = x.GetScalingSettings();
    s.MinCapturedFraction(1000.0);
    x.ImportScalingSettings(s);
    CHECK_THROWS_AS(Merge(data, x, {}), JFJochException);
}

// The reported CC1/2 is the plain Pearson of the half-set means, every reflection counted alike, as
// XDS, Aimless and DIALS report it; the cc_weight-weighted form is internal (cc_half_internal). A sweep
// with a weak stretch makes the weights differ from 1, so the two are not the same number.
TEST_CASE("RotationScaleMerge_ReportedCCHalfIsThePlainPearson", "[RotationScale]") {
    const std::vector<SweepSpec> sweeps{{60, 1.0, 0.0}, {60, 0.1, 0.0}};
    auto data = MakeSweeps(sweeps, 19);
    const auto r = Merge(data, SyntheticExperiment(false), {});

    CorrelationCoefficient plain, weighted;
    int down_weighted = 0;
    for (const auto &m: r.merged)
        if (std::isfinite(m.I) && std::isfinite(m.sigma) && m.sigma > 0.0f
            && std::isfinite(m.I_half[0]) && std::isfinite(m.I_half[1])) {
            plain.Add(m.I_half[0], m.I_half[1]);
            weighted.Add(m.I_half[0], m.I_half[1], m.cc_weight);
            if (m.cc_weight < 0.9f) ++down_weighted;
        }
    REQUIRE(down_weighted > 100);
    CHECK(r.statistics.overall.cc_half == Catch::Approx(plain.GetCC()).epsilon(1e-9));
    CHECK(r.statistics.overall.cc_half_internal == Catch::Approx(weighted.GetCC()).epsilon(1e-9));
    CHECK(std::fabs(r.statistics.overall.cc_half - r.statistics.overall.cc_half_internal) > 1e-6);
}

// Three clean observations of every reflection, 5 % apart: the outlier band takes its width from the spread of
// the observations about their reflection's median, and the median itself, one of the three, is no part of that
// spread. Counted as a zero deviation it narrowed the band until good strong observations fell outside it.
TEST_CASE("RotationScaleMerge_OutlierBandKeepsCleanObservationsAtLowMultiplicity", "[RotationScale]") {
    std::mt19937 rng(31);
    std::exponential_distribution<double> wilson(1.0);
    std::normal_distribution<double> noise(0.0, 1.0);
    Synthetic data;
    data.frames.resize(201);
    for (auto &f: data.frames)
        f.latt = CrystalLattice(UnitCell{static_cast<float>(CELL), static_cast<float>(CELL),
                                         static_cast<float>(CELL), 90, 90, 90});
    size_t n = 0;
    for (int h = -12; h <= 12; ++h)
        for (int k = -12; k <= 12; ++k)
            for (int l = -12; l <= 12; ++l) {
                const double d = CELL / std::sqrt(static_cast<double>(h * h + k * k + l * l));
                if (!(h || k || l) || d < 1.6 || FriedelKey(h, k, l) != std::array<int, 3>{h, k, l}) continue;
                const double I_true = 50000.0 * (0.05 + wilson(rng));
                for (int m = 0; m < 3; ++m) {
                    const size_t frame = (n + 67 * m) % data.frames.size();
                    const double expected = I_true * std::exp(0.05 * noise(rng));
                    const double sigma = std::sqrt(expected + 20.0);
                    Reflection r{};
                    r.h = h; r.k = k; r.l = l;
                    r.image_number = static_cast<float>(frame);
                    r.d = static_cast<float>(d);
                    r.I = static_cast<float>(expected + sigma * noise(rng));
                    r.sigma = static_cast<float>(sigma);
                    r.var_bkg = 20.0f;
                    r.bkg = 20.0f;
                    r.prescaling_corr = 1.0f;
                    r.partiality = 1.0f;
                    r.zeta = 1.0f;
                    r.image_scale_corr = 1.0f;
                    r.predicted_x = 500.0f;
                    r.predicted_y = 500.0f;
                    data.frames[frame].reflections.push_back(r);
                }
                ++n;
            }
    auto x = SyntheticExperiment(false);
    auto settings = x.GetScalingSettings();
    settings.OutlierRejectNsigma(6.0);
    x.ImportScalingSettings(settings);
    const auto r = Merge(data, x, {});
    REQUIRE(r.merged.size() > 3000);
    CHECK(r.statistics.n_observations_rejected <= 2);
}

// A sweep whose second half is another crystal, weaker: the per-image channels flag that half (low scale,
// low CC to the merge), and the merge removes it whole - it costs the plain CC1/2 far beyond its noise and
// beyond the spread of the first half's batches - and says which frames it removed so.
TEST_CASE("RotationScaleMerge_SecondCrystalStretchRemovedWhole", "[RotationScale]") {
    auto data = MakeSweeps({{600, 1.0, 0.0}}, 21);
    auto other = MakeSweeps({{400, 0.3, 0.0}}, 22);   // another seed: other intensities
    for (auto &o: other.frames) {
        for (auto &r: o.reflections)
            r.image_number += 600.0f;
        data.frames.push_back(std::move(o));
    }
    // A 3% error proportional to the intensity, as every real measurement has: without it the error
    // model's b is not resolved, and the merge is taken from the fulls alone, which this test is not about.
    std::mt19937 rng(24);
    std::normal_distribution<double> noise(0.0, 1.0);
    for (auto &o: data.frames)
        for (auto &r: o.reflections)
            r.I *= static_cast<float>(1.0 + 0.03 * noise(rng));
    const auto r = Merge(data, SyntheticExperiment(true), {});
    const auto &sq = r.statistics.sweep_quality;
    const auto &removed = sq.removed_stretches;
    REQUIRE(!removed.empty());
    int in_first = 0, in_second = 0;
    for (const auto &[f0, f1]: removed)
        for (int f = f0; f <= f1; ++f)
            (f < 600 ? in_first : in_second)++;
    CHECK(in_second >= 380);
    CHECK(in_first <= 10);
    // ... and the merge was made again without them (RotationScaleMerge::TakenOut): their reflections are out
    // of the data, their frames rejected in the ledger.
    for (const auto &[f0, f1]: removed)
        for (int f = f0; f <= f1; ++f) {
            CHECK(data.frames[f].reflections.empty());
            CHECK(sq.frame_disposition[f] == static_cast<uint8_t>(FrameDisposition::Rejected));
        }
}

// The same sweep, one crystal throughout and the second half only weaker: nothing to remove.
TEST_CASE("RotationScaleMerge_WeakStretchOfOneCrystalKept", "[RotationScale]") {
    auto data = MakeSweeps({{600, 1.0, 0.0}, {400, 0.3, 0.0}}, 21);
    const auto r = Merge(data, SyntheticExperiment(true), {});
    CHECK(r.statistics.sweep_quality.removed_stretches.empty());
}

// A decay and a loss of diffraction in one sweep of 0.5 deg frames, each piece of the sweep a SweepSpec: the crystal
// loses its high resolution steadily (a B rising along the sweep), or abruptly (to 0.2 of its scale, 30 A^2 more B
// and intensities a factor e off the crystal's, from one frame to the next). A steady loss is the decay's to take out, every frame staying in the merge; an
// abrupt one is a stretch to take out of the data, and the decay fitted on what is left must not have absorbed it -
// the healthy frames come out on one scale at high resolution, first to last. Merged with the per-frame scale from
// the fulls alone (counting noise only: the error model's b is not resolved) and fitted on the partials (with a 3%
// error proportional to the intensity), so that both arms of the merge are covered.
TEST_CASE("RotationScaleMerge_DecayAndLossOfDiffraction", "[RotationScale]") {
    struct Case {
        const char *name;
        std::vector<SweepSpec> sweep;
        std::vector<std::pair<int, int>> lost;      // the frames that must be out of the merge
        std::pair<int, int> early, late;            // healthy frames that must be on one scale
    };
    const std::vector<Case> cases{
        {"continuous decay", {{240, 1.0, 0.0, 20.0}}, {}, {0, 40}, {200, 240}},
        {"abrupt loss", {{140, 1.0, 0.0}, {100, 0.2, 30.0, NAN, 0.0, NAN, 1.0}}, {{140, 239}}, {0, 40}, {100, 140}},
        {"temporary interruption", {{100, 1.0, 0.0}, {50, 0.2, 30.0, NAN, 0.0, NAN, 1.0}, {90, 1.0, 0.0}}, {{100, 149}},
         {0, 40}, {200, 240}},
        {"decay followed by loss", {{150, 1.0, 0.0, 15.0}, {90, 0.2, 45.0, NAN, 0.0, NAN, 1.0}}, {{150, 239}}, {0, 40},
         {110, 150}},
    };
    DiffractionExperiment x = SyntheticExperiment(true);
    x.Goniometer(GoniometerAxis("omega", 0.0f, 0.5f, Coord(1, 0, 0), {}));
    for (const auto &c : cases)
        for (const bool proportional_error : {false, true}) {
            INFO(c.name << (proportional_error ? ", 3% proportional error" : ", counting noise only"));
            auto data = MakeSweeps(c.sweep, 31);
            if (proportional_error) {
                std::mt19937 rng(32);
                std::normal_distribution<double> noise(0.0, 1.0);
                for (auto &o : data.frames)
                    for (auto &r : o.reflections)
                        r.I *= static_cast<float>(1.0 + 0.03 * noise(rng));
            }
            const auto r = Merge(data, x, {}, true);
            const auto &merged = r.statistics.image_merged;
            REQUIRE(merged.size() == data.frames.size());
            int lost_in = 0, lost_total = 0, healthy_out = 0;
            for (int f = 0; f < static_cast<int>(merged.size()); ++f) {
                const bool lost = std::any_of(c.lost.begin(), c.lost.end(),
                                              [f](const auto &s) { return f >= s.first && f <= s.second; });
                lost_total += lost ? 1 : 0;
                lost_in += lost && merged[f] ? 1 : 0;
                healthy_out += !lost && !merged[f] ? 1 : 0;
            }
            auto ratio = [&](std::pair<int, int> frames) {
                std::vector<double> v;
                for (const auto &o : r.scaled_fulls) {
                    const double t = data.I_true.at(FriedelKey(o.h, o.k, o.l));
                    if (o.image_number >= static_cast<float>(frames.first)
                        && o.image_number < static_cast<float>(frames.second) && o.d < 2.2f && t > 200.0)
                        v.push_back(o.I / t);
                }
                REQUIRE(v.size() > 20);
                std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
                return v[v.size() / 2];
            };
            INFO(lost_in << " of " << lost_total << " lost frames merged, " << healthy_out << " healthy frames out");
            CHECK(lost_in <= lost_total / 10);
            CHECK(healthy_out <= 10);
            CHECK(ratio(c.late) / ratio(c.early) == Catch::Approx(1.0).epsilon(0.08));
        }
}

TEST_CASE("CombineSweepDifferences_PairsTheHandsWithinEachSweep", "[RotationScale]") {
    // Sweep 0 measured both hands, sweep 1 only I(+).
    std::vector<SweepBijvoetSums> s(2);
    s[0].sw[0][0] = 1.0; s[0].swI[0][0] = 110.0;   // I(+) = 110, variance 1
    s[0].sw[1][1] = 0.5; s[0].swI[1][1] = 45.0;    // I(-) = 90, variance 2
    s[1].sw[0][0] = 4.0; s[1].swI[0][0] = 800.0;   // I(+) = 200 only, at another scale: no pair in this sweep
    // Sweep means free to differ without bound: the difference is sweep 0's alone, at its variance.
    const double unbounded = 1e12;
    DifferenceFirst d = CombineSweepDifferences(s, unbounded);
    CHECK(d.d == Catch::Approx(20.0));
    CHECK(d.var == Catch::Approx(3.0));
    CHECK(std::isnan(d.half[0]));   // half 0 holds I(+) alone, half 1 I(-) alone
    CHECK(std::isnan(d.half[1]));
    // Sweep means equal: the hands merged over all sweeps, I(+) = (110 + 800) / 5.
    d = CombineSweepDifferences(s, 0.0);
    CHECK(d.d == Catch::Approx(182.0 - 90.0));
    CHECK(d.var == Catch::Approx(1.0 / 5.0 + 2.0));
    // Sweep means apart by a variance of 1: sweep 1's I(+) enters at variance 0.25 + 1, the difference falls between
    // the two and is better determined than sweep 0's alone (the normal equations worked by hand).
    d = CombineSweepDifferences(s, 1.0);
    CHECK(d.d == Catch::Approx(24.8 / 0.52));
    CHECK(d.var == Catch::Approx(1.4 / 0.52));

    // Sweep 1 now measures I(-) too, at its own (doubled) intensity: its difference enters by inverse variance,
    // and its mean intensity, twice sweep 0's, does not.
    s[1].sw[1][0] = 4.0; s[1].swI[1][0] = 640.0;   // I(-) = 160, so the difference is 40, variance 0.5
    d = CombineSweepDifferences(s, unbounded);
    CHECK(d.d == Catch::Approx((20.0 / 3.0 + 40.0 / 0.5) / (1.0 / 3.0 + 1.0 / 0.5)));
    CHECK(d.var == Catch::Approx(1.0 / (1.0 / 3.0 + 1.0 / 0.5)));
    CHECK(d.half[0] == Catch::Approx(40.0));
    CHECK(std::isnan(d.half[1]));

    CHECK(std::isnan(CombineSweepDifferences(std::vector<SweepBijvoetSums>(3), 1.0).d));
}

TEST_CASE("SweepMidpointScatter_FromSweepsWithBothHands", "[RotationScale]") {
    std::vector<SweepBijvoetSums> s(3);
    s[0].sw[0][0] = 1.0; s[0].swI[0][0] = 110.0; s[0].sw[1][0] = 1.0; s[0].swI[1][0] = 90.0;    // midpoint 100, var 0.5
    s[1].sw[0][1] = 2.0; s[1].swI[0][1] = 260.0; s[1].sw[1][1] = 2.0; s[1].swI[1][1] = 220.0;   // midpoint 120, var 0.25
    s[2].sw[0][0] = 4.0; s[2].swI[0][0] = 4000.0;                                                // one hand: not counted
    const MidpointScatter m = SweepMidpointScatter(s);
    CHECK(m.n == 2);
    CHECK(m.sum == Catch::Approx(2.0 * (20.0 * 20.0 - 0.5 - 0.25)));
    CHECK(SweepMidpointScatter(std::span(s).first(1)).n == 0);
}

namespace {

// Two sweeps of a P1 crystal with an anomalous signal (I(+/-) = I (1 +/- a), a up to 5 %) whose second sweep is
// not isomorphous with the first: each Friedel pair's intensity is off by its own factor there, the same for
// both hands. The hands are measured as often as random sampling gives, so each sweep weighs them unequally.
struct AnomalousSweeps {
    std::vector<IntegrationOutcome> frames;
    std::map<std::array<int, 3>, double> I_true;   // by raw index, the anomalous signal included
};

AnomalousSweeps MakeNonIsomorphousAnomalousSweeps(int frames_per_sweep, double non_isomorphism, uint32_t seed) {
    std::mt19937 rng(seed);
    std::exponential_distribution<double> wilson(1.0);
    std::normal_distribution<double> noise(0.0, 1.0);
    std::uniform_real_distribution<double> signal(-0.05, 0.05);
    std::vector<std::array<int, 3>> hkl;
    AnomalousSweeps out;
    std::map<std::array<int, 3>, double> second_sweep;   // by Friedel pair
    for (int h = -12; h <= 12; ++h)
        for (int k = -12; k <= 12; ++k)
            for (int l = -12; l <= 12; ++l) {
                const double d = CELL / std::sqrt(static_cast<double>(h * h + k * k + l * l));
                if (!(h || k || l) || d < 1.6) continue;
                hkl.push_back({h, k, l});
                const auto key = FriedelKey(h, k, l);
                if (out.I_true.contains(key)) continue;
                const double s2 = 1.0 / (4.0 * d * d);
                const double I = 2000.0 * std::exp(-2.0 * 15.0 * s2) * (0.05 + wilson(rng));
                const double a = signal(rng);
                out.I_true[key] = I * (1.0 + a);
                out.I_true[{-key[0], -key[1], -key[2]}] = I * (1.0 - a);
                second_sweep[key] = std::exp(non_isomorphism * noise(rng));
            }
    std::uniform_int_distribution<size_t> pick(0, hkl.size() - 1);
    for (int f = 0; f < 2 * frames_per_sweep; ++f) {
        IntegrationOutcome o;
        o.latt = CrystalLattice(UnitCell{static_cast<float>(CELL), static_cast<float>(CELL),
                                         static_cast<float>(CELL), 90, 90, 90});
        for (int j = 0; j < 400; ++j) {
            const auto &m = hkl[pick(rng)];
            const double expected = out.I_true.at(m) * (f < frames_per_sweep ? 1.0 : second_sweep.at(FriedelKey(m[0], m[1], m[2])));
            const double sigma = std::sqrt(expected + 20.0);
            Reflection r{};
            r.h = m[0]; r.k = m[1]; r.l = m[2];
            r.image_number = static_cast<float>(f);
            r.d = static_cast<float>(CELL / std::sqrt(static_cast<double>(m[0] * m[0] + m[1] * m[1] + m[2] * m[2])));
            r.I = static_cast<float>(expected + sigma * noise(rng));
            r.sigma = static_cast<float>(sigma);
            r.var_bkg = static_cast<float>(sigma * sigma - std::max(0.0, static_cast<double>(r.I)));
            r.bkg = 20.0f;
            r.prescaling_corr = 1.0f;
            r.partiality = 1.0f;
            r.zeta = 1.0f;
            r.image_scale_corr = 1.0f;
            r.predicted_x = 500.0f;
            r.predicted_y = 500.0f;
            o.reflections.push_back(r);
        }
        out.frames.push_back(std::move(o));
    }
    return out;
}

}  // namespace

// The written I(+) - I(-) of a merge of two sweeps against the true anomalous difference, next to the two limits
// recomputed from the merge's own scaled fulls: the hands merged over both sweeps, and the hands paired only within
// each sweep. With the second sweep not isomorphous, merging the hands first lets its offset into the difference,
// and the written difference keeps it out as pairing within the sweeps does; with the sweeps isomorphous, it also
// keeps the observations of a hand that a sweep measured alone, which pairing within the sweeps drops. Merged as one
// sweep (no segments), the written difference is the hands merged over all.
TEST_CASE("RotationScaleMergeSegments_AnomalousDifferenceFormedWithinEachSweep", "[RotationScale]") {
    const int n = 60;
    DiffractionExperiment x = SyntheticExperiment(false);
    x.SetSpaceGroup(gemmi::get_spacegroup_by_name("P 1"));
    const HKLKeyGenerator keygen(false, gemmi::get_spacegroup_by_name("P 1"));

    for (const auto &[joint, non_isomorphism] : {std::pair{true, 0.3}, std::pair{true, 0.0}, std::pair{false, 0.3}}) {
        INFO((joint ? "two sweeps" : "one sweep") << ", non-isomorphism " << non_isomorphism);
        auto data = MakeNonIsomorphousAnomalousSweeps(n, non_isomorphism, 31);
        Synthetic wrap;
        wrap.frames = data.frames;
        const auto r = Merge(wrap, x, joint ? std::vector<SweepSegment>{{0, n}, {n, n}} : std::vector<SweepSegment>{}, true);
        // [pair][sweep] sums from the exported fulls.
        std::map<std::array<int, 3>, std::vector<SweepBijvoetSums>> sums;
        for (const auto &f: r.scaled_fulls) {
            const HKLKey k = keygen(f.h, f.k, f.l);
            auto &v = sums[{k.h, k.k, k.l}];
            v.resize(2);
            const int sweep = f.image_number >= static_cast<float>(n) ? 1 : 0;
            const double w = 1.0 / (static_cast<double>(f.sigma) * f.sigma);
            v[sweep].sw[k.plus ? 0 : 1][0] += w;
            v[sweep].swI[k.plus ? 0 : 1][0] += w * f.I;
        }
        size_t n_pairs = 0, n_merge_first = 0;
        CorrelationCoefficient cc_written, cc_merge_first, cc_within;
        for (const auto &m: r.merged) {
            if (!std::isfinite(m.I_plus) || !std::isfinite(m.I_minus)) continue;
            const HKLKey k = keygen(m.h, m.k, m.l);
            const auto it = sums.find({k.h, k.k, k.l});
            if (it == sums.end()) continue;
            ++n_pairs;
            const double merge_first = CombineSweepDifferences(it->second, 0.0).d;
            const double within = CombineSweepDifferences(it->second, 1e12).d;
            const double written = static_cast<double>(m.I_plus) - m.I_minus;
            if (std::fabs(written - merge_first) < 0.01 * std::hypot(m.sigma_plus, m.sigma_minus))
                ++n_merge_first;
            const double truth = data.I_true.at({k.h, k.k, k.l}) - data.I_true.at({-k.h, -k.k, -k.l});
            cc_written.Add(written, truth);
            cc_merge_first.Add(merge_first, truth);
            cc_within.Add(std::isfinite(within) ? within : merge_first, truth);
        }
        INFO(n_merge_first << " of " << n_pairs << " pairs as merged first; CC to the true difference "
             << cc_written.GetCC() << " written, " << cc_merge_first.GetCC() << " merged first, "
             << cc_within.GetCC() << " paired within the sweeps");
        REQUIRE(n_pairs > 2000);
        if (joint && non_isomorphism > 0.0) {
            CHECK(cc_written.GetCC() > cc_merge_first.GetCC() + 0.05);
            CHECK(cc_written.GetCC() > cc_within.GetCC() - 0.01);
        } else {
            // No scatter between the sweeps to allow for: the hands merged over all sweeps.
            CHECK(n_merge_first > 0.98 * n_pairs);
            if (joint)
                CHECK(cc_written.GetCC() > cc_within.GetCC());
        }
        CHECK(std::isfinite(r.statistics.overall.cc_anom));
    }
}

// An ice-ring band the merge leaves out, or down-weights, does the same in everything else made of the fulls: the
// per-hand table counts the observations the merge counts, CCanom pairs only the reflections written, and the
// exported fulls - one for each observation merged, each with the sigma it was weighted by - merge back to the
// written I, I(+) and I(-).
TEST_CASE("RotationScaleMerge_IceRingBandLeftOutOfEverything", "[RotationScale]") {
    constexpr double cell_a = 40.0, ring_d = 2.667;
    const UnitCell cell{static_cast<float>(cell_a), static_cast<float>(cell_a), static_cast<float>(cell_a), 90, 90, 90};
    for (const bool biased : {true, false}) {
        INFO((biased ? "biased ring: left out" : "noisy ring: down-weighted"));
        std::mt19937 rng(31);
        std::exponential_distribution<double> wilson(1.0);
        std::normal_distribution<double> noise(0.0, 1.0);
        std::vector<std::array<int, 3>> hkl;
        // By the Friedel-merged index: the crystal's intensity, and what the ring adds to it - its own intensity on
        // the core and less background on the flanks, or zero-mean scatter, the same on every observation.
        std::map<std::array<int, 3>, double> I_true;
        for (int h = -18; h <= 18; ++h)
            for (int k = -18; k <= 18; ++k)
                for (int l = -18; l <= 18; ++l) {
                    const double d = cell_a / std::sqrt(static_cast<double>(h * h + k * k + l * l));
                    if (!(h || k || l) || d < 2.3 || d > 3.2) continue;
                    hkl.push_back({h, k, l});
                    if (I_true.contains(FriedelKey(h, k, l)))
                        continue;
                    double I = 1000.0 * (0.05 + wilson(rng));
                    const double dq = 2.0 * M_PI / d - 2.0 * M_PI / ring_d;
                    if (std::fabs(dq) < 0.03)
                        I += biased ? (std::fabs(dq) < 0.01 ? 2000.0 : -500.0) : 2000.0 * noise(rng);
                    I_true[FriedelKey(h, k, l)] = I;
                }
        std::uniform_int_distribution<size_t> pick(0, hkl.size() - 1);
        std::vector<IntegrationOutcome> frames(200);
        for (int f = 0; f < 200; ++f) {
            frames[f].latt = CrystalLattice(cell);
            for (int j = 0; j < 600; ++j) {
                const auto &m = hkl[pick(rng)];
                const double d = cell_a / std::sqrt(static_cast<double>(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]));
                const double expected = I_true.at(FriedelKey(m[0], m[1], m[2]));
                const double sigma = std::sqrt(std::fabs(expected) + 20.0);
                Reflection r{};
                r.h = m[0]; r.k = m[1]; r.l = m[2];
                r.image_number = static_cast<float>(f);
                r.d = static_cast<float>(d);
                r.I = static_cast<float>(expected + sigma * noise(rng));
                r.sigma = static_cast<float>(sigma);
                r.var_bkg = static_cast<float>(sigma * sigma - std::max(0.0, static_cast<double>(r.I)));
                r.bkg = 20.0f;
                r.prescaling_corr = 1.0f;
                r.partiality = 1.0f;
                r.zeta = 1.0f;
                r.image_scale_corr = 1.0f;
                r.predicted_x = 500.0f;
                r.predicted_y = 500.0f;
                r.on_ice_ring = IsOnIceRing(r.d, 0.03f);
                frames[f].reflections.push_back(r);
            }
        }
        DiffractionExperiment x = SyntheticExperiment(false);
        x.SetUnitCell(cell);
        x.SetSpaceGroup(gemmi::get_spacegroup_by_name("P 1"));
        Logger logger("RotationScaleMergeSegmentsTest");
        RotationScaleMerge engine(x, frames, cell, 20, 4, logger);
        engine.SetExportScaledFulls(true);
        engine.Ingest();
        const auto r = engine.Run(false, true, false);

        const IceRingAction wanted = biased ? IceRingAction::Reject : IceRingAction::DownWeight;
        CHECK(std::ranges::any_of(r.ice_ring_verdicts, [&](const IceRingZoneVerdict &z) { return z.action == wanted; }));

        const auto &o = r.statistics.overall;
        CHECK(r.statistics.per_hand.overall.total_observations == o.total_observations);
        int64_t n_hands = 0;
        size_t pairs = 0;
        for (const auto &m : r.merged) {
            n_hands += m.n_plus + m.n_minus;
            pairs += std::isfinite(m.anom_half[0]) && std::isfinite(m.anom_half[1]);
        }
        CHECK(n_hands == o.total_observations);
        CHECK(static_cast<size_t>(o.cc_anom_pairs) == pairs);
        CHECK(r.scaled_fulls.size() == static_cast<size_t>(o.total_observations));

        // The exported fulls merged again, inverse-variance, by reflection and by hand.
        std::map<std::array<int, 3>, std::array<double, 6>> sums;   // sw, swI, then the same for each hand
        for (const auto &f : r.scaled_fulls) {
            const auto key = FriedelKey(f.h, f.k, f.l);
            const int hand = key == std::array<int, 3>{f.h, f.k, f.l} ? 0 : 1;
            const double w = 1.0 / (static_cast<double>(f.sigma) * f.sigma);
            auto &s = sums[key];
            s[0] += w; s[1] += w * f.I;
            s[2 + 2 * hand] += w; s[3 + 2 * hand] += w * f.I;
        }
        size_t checked = 0;
        for (const auto &m : r.merged) {
            const auto it = sums.find(FriedelKey(m.h, m.k, m.l));
            REQUIRE(it != sums.end());
            const auto &s = it->second;
            CHECK(s[1] / s[0] == Catch::Approx(m.I).epsilon(1e-4).margin(1e-2));
            CHECK(1.0 / std::sqrt(s[0]) == Catch::Approx(m.sigma).epsilon(1e-4));
            if (std::isfinite(m.I_plus) && std::isfinite(m.I_minus)) {
                // I(+) is the hand of the merged reflection's own index
                const bool own_is_key = FriedelKey(m.h, m.k, m.l) == std::array<int, 3>{m.h, m.k, m.l};
                const double Ip = own_is_key ? s[3] / s[2] : s[5] / s[4];
                const double Im = own_is_key ? s[5] / s[4] : s[3] / s[2];
                CHECK(Ip == Catch::Approx(m.I_plus).epsilon(1e-4).margin(1e-2));
                CHECK(Im == Catch::Approx(m.I_minus).epsilon(1e-4).margin(1e-2));
                ++checked;
            }
        }
        CHECK(sums.size() == r.merged.size());
        CHECK(checked > 1000);
    }
}

// Every reflection on nearly every frame - what a geometry turning the crystal several times per frame
// leaves - at hundreds of fulls a reflection. The CC1/2 half-sets were ranked by comparing every pair of a
// reflection's fulls, which at this multiplicity was the largest single cost of the merge; ranked by sorting,
// the merge costs about what the same number of fulls at normal multiplicity does.
TEST_CASE("RotationScaleMerge_HighMultiplicity", "[RotationScale]") {
    const std::vector<SweepSpec> sweeps{{4000, 1.0, 0.0}};
    auto data = MakeSweeps(sweeps, 23);
    const auto start = std::chrono::steady_clock::now();
    const auto r = Merge(data, SyntheticExperiment(false), {});
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    size_t n_fulls = 0;
    for (const auto &m: r.merged)
        n_fulls += m.n_obs;
    INFO("merge " << seconds << " s, " << r.merged.size() << " unique, " << n_fulls << " fulls");
    REQUIRE(r.merged.size() > 3000);
    CHECK(n_fulls / r.merged.size() > 200);
    CHECK(r.statistics.overall.cc_half > 0.99);
    // 1.2 s on one RTX 5080 (1.4 s with the pair loop; at 4x the frames 4.7 s against 6.5 s): a bound against
    // the run-away, not a benchmark.
    CHECK(seconds < 60.0);
}
