// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// The synthetic sweeps the CPU and the GPU cases of the rotation scaling and merging share.

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <random>
#include <vector>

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

// A sweep of 200 frames with a powder ring at 2 A over its first 50, whose outliers have the corrections refitted.
Synthetic SweepWithPowderRing(const SweepSpec &sweep) {
    auto data = MakeSweeps({sweep}, 23);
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
    return data;
}

constexpr double ROCKING_CELL = 30.0;
constexpr double ROCKING_WEDGE = 0.5;

// One sweep of a P222 crystal (cubic 30 A cell, to 2 A) recorded as partials: every raw index once, on frames
// of ROCKING_WEDGE deg, with a rocking width that grows with d, sigma^2 = sigma_M^2 + (rho d)^2, so the ingest fits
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
                const double d = ROCKING_CELL / std::sqrt(static_cast<double>(h * h + k * k + l * l));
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
                    const double dphi = (centre - f) * ROCKING_WEDGE * deg;
                    const double half = ROCKING_WEDGE * deg / 2.0;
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

}  // namespace
