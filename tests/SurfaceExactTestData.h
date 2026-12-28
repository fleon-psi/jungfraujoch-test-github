// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// A synthetic correction-surface problem that every platform builds to the same bits (integer
// arithmetic and exact conversions only, no <random> distributions), and the checksum of its exact
// rounds. The CPU test (CorrectionSurfaceExactTest.cpp, [portable]) and the CUDA test
// (CorrectionSurfaceGPUTest.cpp) assert the same number, so the host on any compiler and thread
// count and the device on any card are held to one another.

#include <cstdint>
#include <cstring>
#include <random>
#include <vector>

#include "../image_analysis/scale_merge/RotationScaleMergeGPU.h"

struct ExactSurfaceSet {
    int n_groups = 0, ncell = 0;
    std::vector<RotationScaleMergeGPU::SurfaceTerm> term;
    std::vector<uint8_t> parity;
    std::vector<double> A;   // a surface on the clamp's whole range, both ends included
};

inline uint64_t SplitMix64(uint64_t &s) {
    uint64_t z = (s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

inline ExactSurfaceSet MakeExactSurfaceSet() {
    ExactSurfaceSet s;
    s.n_groups = 6000;
    s.ncell = 144;
    uint64_t rng = 2026;
    const int n_terms = 200000;
    for (int i = 0; i < n_terms; ++i) {
        const uint64_t r = SplitMix64(rng);
        // Group 0 takes every 50th term: far past a group sum's lane in both halves. Every 100th
        // group gets no terms at all.
        int g = i % 50 == 0 ? 0 : static_cast<int>(r % 6000);
        if (g != 0 && g % 100 == 0) g += 1;
        // Intensities over five decades, a tenth of them negative; now and then a sigma of zero.
        const int decade = static_cast<int>((r >> 13) % 5);
        float I = static_cast<float>((r >> 16) % 4096) * 0.25f;
        for (int k = 0; k < decade; ++k) I *= 10.0f;
        if ((r >> 28) % 10 == 0) I = -I * 0.125f;
        const float sigma = i % 997 == 0 ? 0.0f : 1.0f + static_cast<float>((r >> 32) % 2048) * 0.015625f;
        const float corr = 0.5f + static_cast<float>((r >> 44) % 1024) * 0.0009765625f;
        s.term.push_back({I, sigma, corr, 2.0f, static_cast<int32_t>((r >> 54) % 144), g});
        s.parity.push_back(static_cast<uint8_t>((r >> 63) & 1));
    }
    s.A.resize(s.ncell);
    for (int c = 0; c < s.ncell; ++c) s.A[c] = 0.25 + 3.75 * c / (s.ncell - 1);
    return s;
}

// FNV-1a over the bytes of the doubles of one round after another.
inline void ExactSurfaceChecksum(uint64_t &h, const std::vector<double> &v) {
    for (double x : v) {
        unsigned char b[sizeof(double)];
        std::memcpy(b, &x, sizeof(double));
        for (unsigned char c : b) { h ^= c; h *= 1099511628211ull; }
    }
}

constexpr uint64_t EXACT_SURFACE_CHECKSUM_SEED = 1469598103934665603ull;
// The rounds of parity 0, 1 and all under s.A, each with its fit: sw, swI, cross, ref2.
constexpr uint64_t EXACT_SURFACE_CHECKSUM = 0x27fb6c9055776278ull;

struct Surface {
    using Term = RotationScaleMergeGPU::SurfaceTerm;
    int n_groups = 0, ncell = 0;
    std::vector<Term> term;
    std::vector<uint8_t> parity;
    std::vector<int32_t> gperm, gstart;
    std::vector<int32_t> sel[3];   // even, odd, all - in term order
};

inline Surface MakeSurface(int n_terms, int n_groups, int ncell, uint32_t seed) {
    std::mt19937 rng(seed);
    std::uniform_int_distribution<int> group(0, n_groups - 1), cell(0, ncell - 1), bit(0, 1);
    std::uniform_real_distribution<float> u(0.0f, 1.0f);
    Surface s;
    s.n_groups = n_groups;
    s.ncell = ncell;
    for (int i = 0; i < n_terms; ++i) {
        // Negative intensities, and now and then a sigma of zero: both reach the host sums as they are.
        const float I = 1000.0f * u(rng) - 100.0f;
        const float sigma = (i % 997 == 0) ? 0.0f : 1.0f + 30.0f * u(rng);
        // Every 50th group gets no terms at all, so its reference is empty.
        int g = group(rng);
        if (g % 50 == 0) g = (g + 1) % n_groups;
        s.term.push_back({I, sigma, 0.5f + u(rng), 1.0f + 3.0f * u(rng), cell(rng), g});
        s.parity.push_back(static_cast<uint8_t>(bit(rng)));
        s.sel[s.parity.back()].push_back(i);
        s.sel[2].push_back(i);
    }
    s.gstart.assign(n_groups + 1, 0);
    for (const Surface::Term &t : s.term) ++s.gstart[t.group + 1];
    for (int g = 0; g < n_groups; ++g) s.gstart[g + 1] += s.gstart[g];
    s.gperm.resize(n_terms);
    std::vector<int32_t> fill(s.gstart.begin(), s.gstart.end() - 1);
    for (int i = 0; i < n_terms; ++i) s.gperm[fill[s.term[i].group]++] = i;
    return s;
}
