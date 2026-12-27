// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <cmath>
#include <random>
#include <catch2/catch_all.hpp>

#include "../image_analysis/scale_merge/RockingWidthFit.h"

namespace {
    // A sweep of rocking events whose true width is sigma^2 = sigma_M^2 + (rho d)^2, recorded on
    // frames of `wedge` deg with the frames' measured mosaicity sigma_M. Each event's partials carry Poisson-like
    // noise on a flat background.
    std::vector<IntegrationOutcome> Sweep(double rho, double sigma_M, double wedge, int n_frames,
                                          int n_refl, std::vector<float> &mos, bool on_frame_centre = false) {
        std::mt19937 rng(7);
        std::uniform_real_distribution<double> u(0.0, 1.0);
        std::normal_distribution<double> g(0.0, 1.0);
        std::vector<IntegrationOutcome> frames(n_frames);
        mos.assign(n_frames, static_cast<float>(sigma_M));
        const double deg = M_PI / 180.0;
        for (int r = 0; r < n_refl; ++r) {
            const double d = 2.0 + 28.0 * u(rng) * u(rng);
            const double zeta = 0.3 + 0.7 * u(rng);
            const double F = 2000.0 + 50000.0 * u(rng);
            double centre = 10.0 + (n_frames - 20) * u(rng);   // exact condition, in frames
            if (on_frame_centre)
                centre = std::round(centre);
            const double km = sigma_M, rd = rho * d / deg;
            const double sigma = std::sqrt(km * km + rd * rd) * deg;
            const double c1 = zeta / (std::sqrt(2.0) * sigma);
            for (int f = 0; f < n_frames; ++f) {
                const double dphi = (centre - f) * wedge * deg;
                const double p = (std::erf((dphi + wedge * deg / 2) * c1) - std::erf((dphi - wedge * deg / 2) * c1)) / 2;
                if (p < 1e-3)
                    continue;
                Reflection x{};
                x.h = r % 61 - 30; x.k = (r / 61) % 61 - 30; x.l = r / 3721;
                x.image_number = static_cast<float>(f);
                x.delta_phi_deg = static_cast<float>(dphi / deg);
                x.d = static_cast<float>(d);
                x.zeta = static_cast<float>(zeta);
                const double var = F * p + 20.0;
                x.I = static_cast<float>(F * p + std::sqrt(var) * g(rng));
                x.sigma = static_cast<float>(std::sqrt(var));
                frames[f].reflections.push_back(x);
            }
        }
        return frames;
    }
}

TEST_CASE("FitRockingWidth_RecoversTheResolutionTerm", "[RockingWidth]") {
    // Blocks of 0.1 deg angular spread whose own size adds 5e-4 1/A x d: 0.58 deg at 20 A, 0.15 deg at 4 A.
    std::vector<float> mos;
    const auto frames = Sweep(5e-4, 0.1, 0.5, 200, 4000, mos);
    const auto m = FitRockingWidth(frames, mos, 0.5, 0.5, 2.0f, 0.0, 1.0);
    CHECK(m.n_events > 3000);
    CHECK(m.rho.kappa == 1.0);
    CHECK(m.rho.rlp_sigma_recipA == Catch::Approx(5e-4).epsilon(0.05));
    CHECK(m.rho.rss < m.single.rss);
    CHECK(RockingWidth_deg(m.rho, 0.1, 20.0, 0.0, 1.0) == Catch::Approx(0.58).epsilon(0.05));
    // The spot-based sigma_M is the true one here, so the pair finds kappa at one.
    CHECK(m.kappa_rho.kappa == Catch::Approx(1.0).epsilon(0.1));
    CHECK(m.kappa_rho.rlp_sigma_recipA == Catch::Approx(5e-4).epsilon(0.05));
    CHECK(m.kappa_rho.rss <= m.rho.rss * 1.0001);
}

TEST_CASE("FitRockingWidth_TakesBackWhatSigmaMAbsorbed", "[RockingWidth]") {
    // The frames report 0.3 deg where the blocks spread 0.1 deg (the spot fit absorbed the d term): the pair
    // narrows sigma_M by a third and finds the block term.
    std::vector<float> mos;
    auto frames = Sweep(5e-4, 0.1, 0.5, 200, 4000, mos);
    mos.assign(mos.size(), 0.3f);
    const auto m = FitRockingWidth(frames, mos, 0.5, 0.5, 2.0f, 0.0, 1.0);
    CHECK(m.kappa_rho.kappa == Catch::Approx(1.0 / 3.0).epsilon(0.1));
    CHECK(m.kappa_rho.rlp_sigma_recipA == Catch::Approx(5e-4).epsilon(0.1));
    CHECK(m.kappa_rho.rss < m.rho.rss);
}

TEST_CASE("FitRockingWidth_SingleWidthStaysSingle", "[RockingWidth]") {
    // Where the curve has no resolution term the fit finds none, and the width it keeps is sigma_M.
    std::vector<float> mos;
    const auto frames = Sweep(0.0, 0.2, 0.1, 400, 3000, mos);
    const auto m = FitRockingWidth(frames, mos, 0.1, 0.1, 2.0f, 0.0, 1.0);
    CHECK(m.rho.rlp_sigma_recipA < 2e-5);
    CHECK(m.rho.rss <= m.single.rss);
    CHECK(RockingWidth_deg(m.rho, 0.2, 20.0, 0.0, 1.0) == Catch::Approx(0.2).epsilon(0.03));
    CHECK(RockingWidth_deg(m.kappa_rho, 0.2, 20.0, 0.0, 1.0) == Catch::Approx(0.2).epsilon(0.03));
}

TEST_CASE("FitRockingWidth_NoEventsNoFit", "[RockingWidth]") {
    // A sharp crystal whose every reflection peaks mid-frame on coarse frames records each event on one
    // frame: no curve shape to fit, and every width is the single one.
    std::vector<float> mos;
    const auto frames = Sweep(0.0, 0.01, 2.0, 100, 1000, mos, true);
    const auto m = FitRockingWidth(frames, mos, 2.0, 2.0, 1.0f, 0.0, 1.0);
    CHECK(m.n_events == 0);
    CHECK(m.rho.IsSingleWidth());
    CHECK(m.kappa_rho.IsSingleWidth());
}

TEST_CASE("FitRockingWidth_BlockHoldsAUnitCell", "[RockingWidth]") {
    // Curves as wide as blocks of 40 A would make them, on a crystal whose cell edge is 100 A: a block holds at
    // least one cell, so rho stops at 0.40 / 100 A.
    std::vector<float> mos;
    auto frames = Sweep(1e-2, 0.1, 0.5, 200, 2000, mos);
    for (auto &f : frames)
        f.latt = CrystalLattice(100.0f, 50.0f, 60.0f, 90.0f, 90.0f, 90.0f);
    const auto m = FitRockingWidth(frames, mos, 0.5, 0.5, 2.0f, 0.0, 1.0);
    CHECK(m.rho.rlp_sigma_recipA <= 0.40 / 100.0 + 1e-9);
    CHECK(m.kappa_rho.rlp_sigma_recipA <= 0.40 / 100.0 + 1e-9);
}
