// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// How far a GPU engine is from its CPU counterpart: every parity case ends in CHECK_PARITY, which checks the largest
// difference it found against what the engine's contract allows and keeps it for the table printed after the run
// (GpuTestMain.cpp). Engines that promise the same bits allow 0, the difference then being a count of what differs.

#include <algorithm>
#include <cmath>
#include <cstring>
#include <iterator>
#include <string>
#include <tuple>
#include <vector>

#include <catch2/catch_all.hpp>

#include "../common/DiffractionSpot.h"

// The larger of two differences, a NaN the largest of all: std::max() would drop it.
inline double Larger(double worst, double difference) {
    return difference <= worst || std::isnan(worst) ? worst : difference;
}

// How many elements of two arrays differ in any bit; all of them where the sizes differ. Two NaNs are the same: the sign
// of a NaN made by 0/0 is the hardware's (x86 sets it, ARM and CUDA do not).
template <class T>
double DifferingBits(const std::vector<T> &a, const std::vector<T> &b) {
    if (a.size() != b.size())
        return static_cast<double>(std::max(a.size(), b.size()));
    double n = 0;
    for (size_t i = 0; i < a.size(); i++)
        n += std::memcmp(&a[i], &b[i], sizeof(T)) != 0 && !(a[i] != a[i] && b[i] != b[i]);
    return n;
}

// How many spots one engine has and the other has not, by position, counts and pixels, whatever the order the connected
// components come out in.
inline double DifferentSpots(const std::vector<DiffractionSpot> &a, const std::vector<DiffractionSpot> &b) {
    const auto sorted = [](const std::vector<DiffractionSpot> &spots) {
        std::vector<std::tuple<float, float, int64_t, int64_t, int64_t>> out;
        for (const DiffractionSpot &s : spots)
            out.emplace_back(s.RawCoord().y, s.RawCoord().x, s.Count(), s.PixelCount(), s.MaxCount());
        std::sort(out.begin(), out.end());
        return out;
    };
    const auto x = sorted(a), y = sorted(b);
    std::vector<std::tuple<float, float, int64_t, int64_t, int64_t>> different;
    std::set_symmetric_difference(x.begin(), x.end(), y.begin(), y.end(), std::back_inserter(different));
    return static_cast<double>(different.size());
}

// The largest difference of two azimuthal profiles, over what their arithmetic may make of it; an empty ring is NaN in both.
// The card sums a corrected pixel in steps of 1/4096 of a count (CORR_FIXED, AZINT_FIXED), so it is off by up to 1/8192,
// and so at most is the mean of a ring. The host sums in float, each addition rounding by up to 6e-8 of the sum: over the
// 1e5 pixels of a wide ring that walks 300 times as far, 2e-5, twice that allowed.
inline double ProfileDifference(const std::vector<float> &cpu, const std::vector<float> &gpu) {
    double worst = 0;
    for (size_t b = 0; b < cpu.size(); b++)
        if (!std::isnan(cpu[b]) || !std::isnan(gpu[b]))
            worst = Larger(worst, std::fabs(gpu[b] - cpu[b]) / (1.0 / 8192 + 4e-5 * std::fabs(cpu[b])));
    return worst;
}

// Keeps the largest difference per engine and quantity; false where it is over what is allowed.
bool RecordParity(const std::string &engine, const std::string &compared, double largest, double allowed);

#define CHECK_PARITY(engine, compared, largest, allowed)                                          \
    do {                                                                                          \
        INFO("largest difference " << (largest) << ", allowed " << (allowed));                    \
        CHECK(RecordParity(engine, compared, largest, allowed));                                  \
    } while (false)
