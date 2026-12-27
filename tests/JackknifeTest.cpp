// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <cmath>
#include <random>
#include <catch2/catch_all.hpp>

#include "../image_analysis/scale_merge/Jackknife.h"

TEST_CASE("DeleteBlockJackknifeSE_MeanOfBlocks", "[RotationScale]") {
    // The mean of n values dealt into K blocks: the jackknife error of the mean is the ordinary
    // standard error of the mean, s / sqrt(n), up to its own sampling noise.
    std::mt19937 rng(7);
    std::normal_distribution<double> nd(3.0, 2.0);
    constexpr int n = 20000, K = 20;
    std::vector<double> v(n);
    for (auto &x : v) x = nd(rng);
    double sum = 0.0;
    std::vector<double> block_sum(K, 0.0);
    std::vector<int> block_n(K, 0);
    for (int i = 0; i < n; ++i) { sum += v[i]; block_sum[i % K] += v[i]; ++block_n[i % K]; }
    std::vector<double> without(K);
    for (int b = 0; b < K; ++b) without[b] = (sum - block_sum[b]) / (n - block_n[b]);
    CHECK(DeleteBlockJackknifeSE(without) == Catch::Approx(2.0 / std::sqrt(n)).epsilon(0.4));
}

TEST_CASE("DeleteBlockJackknifeSE_Degenerate", "[RotationScale]") {
    CHECK(DeleteBlockJackknifeSE({}) == 0.0);
    CHECK(DeleteBlockJackknifeSE({1.5}) == 0.0);
    CHECK(DeleteBlockJackknifeSE({0.25, 0.25, 0.25}) == 0.0);
}
