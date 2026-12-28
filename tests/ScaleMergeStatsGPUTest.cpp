// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <cmath>
#include <cstring>
#include <random>
#include <vector>

#include "../image_analysis/scale_merge/ErrorModelGPU.h"
#include "../image_analysis/scale_merge/WilsonOutliers.h"
#include "../image_analysis/scale_merge/WilsonOutliersGPU.h"
#include "ErrorModelTestData.h"
#include "GpuParity.h"

// The device fit against the host one: same bins in the same order, same medians and each bin's two sums
// added in the same shape, so the same bits.
TEST_CASE("ErrorModel_DeviceFitIsTheHostFit", "[gpu][ScaleMerge]") {
    for (const auto &pool : {SyntheticErrorModelSamples(1.3, 0.03, 300.0, 0.003),
                             SyntheticErrorModelSamples(0.9, 0.05, 1.5, 0.0)}) {
        std::vector<ErrorModelBinned> scratch;
        const auto host = FitErrorModel(pool, scratch, 4);
        const auto dev = FitErrorModelGPU(pool);
        const auto again = FitErrorModelGPU(pool);
        CHECK(dev.active == host.active);
        CHECK(dev.b_measured == host.b_measured);
        CHECK(dev.b_resolved == host.b_resolved);
        CHECK_PARITY("Error model", "a and b^2, relative",
                     Larger(std::fabs(dev.a - host.a) / host.a, host.b2 == dev.b2 ? 0 : std::fabs(dev.b2 / host.b2 - 1)), 0);
        CHECK(again.a == dev.a);
        CHECK(again.b2 == dev.b2);
    }
}
// The device test against the host one, on a population that takes every branch: reflections measured
// one to six times, resolutions on a coarse grid (so many observations share a d and the tie order
// counts) reaching past the 4 A limit, symmetry factors 1-4, centrics, clipped mates, observations
// outside the test (no reflection, NaN, zero sigma), a heavy-tailed mixture and planted artefacts. The
// two results must be the same to the bit.
TEST_CASE("WilsonOutliers: the device test is the host test", "[gpu][ScaleMerge]") {
    for (uint32_t seed : {11u, 12u}) {
        std::mt19937 rng(seed);
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        std::normal_distribution<double> gauss(0.0, 1.0);
        std::vector<WilsonObservation> obs;
        for (int u = 0; u < 120000; ++u) {
            const float d = 1.5f + 0.01f * static_cast<float>(static_cast<int>(uni(rng) * 300));
            const double mean = 1000.0 * std::exp(-2.0 / (d * d)) * (u % 2 ? 2.0 : 0.1);
            const float epsilon = static_cast<float>(1 << static_cast<int>(uni(rng) * 3));
            const bool centric = uni(rng) < 0.1;
            const double I_true = -mean * std::log(1.0 - uni(rng)) * epsilon;
            const int mult = 1 + static_cast<int>(uni(rng) * 6);
            for (int m = 0; m < mult; ++m) {
                const double sigma = std::sqrt(I_true + 100.0);
                double I = I_true + sigma * gauss(rng);
                if (uni(rng) < 0.002) I *= 200.0;
                obs.push_back({static_cast<float>(I), static_cast<float>(sigma), d, epsilon, centric,
                               uni(rng) < 0.05, u, HKLFriedelKey(m % 2 ? -1 : 1, m % 2 ? -2 : 2, m % 3 ? 3 : -3)});
            }
        }
        obs[3].unit = -1;
        obs[5].I = NAN;
        obs[7].sigma = 0.0f;

        const auto host = WilsonOutliers(obs, 0.01, 8);
        const auto dev = WilsonOutliersGPU(obs, 0.01);
        REQUIRE(host.n_rejected > 0);
        CHECK(host.tail_scale > 1.0);
        CHECK(dev.n_tested == host.n_tested);
        CHECK(dev.n_rejected == host.n_rejected);
        CHECK(dev.tail_scale == host.tail_scale);
        CHECK(dev.bound == host.bound);
        CHECK(dev.rejected == host.rejected);
        REQUIRE(dev.e2.size() == host.e2.size());
        CHECK_PARITY("Wilson outliers", "normalised intensities that differ in any bit", DifferingBits(dev.e2, host.e2), 0);
    }
}
