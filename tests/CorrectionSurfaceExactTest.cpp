// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <cmath>
#include <vector>

#include "SurfaceExactTestData.h"
#include "../image_analysis/scale_merge/CorrectionSurfaceSums.h"

namespace {
    uint64_t ExactRounds(const ExactSurfaceSet &s, int nt) {
        const SurfaceExactTerms x = SurfaceExactOrder(s.term, s.parity, s.n_groups, s.ncell, nt);
        const std::vector<double> uv = SurfaceExactFactors(s.A);
        uint64_t h = EXACT_SURFACE_CHECKSUM_SEED;
        for (int parity : {0, 1, -1}) {
            std::vector<double> sw(s.n_groups), swI(s.n_groups), cross, ref2;
            std::vector<int64_t> cell_sums;
            SurfaceExactRound(x, parity, uv, true, nt, sw, swI, cell_sums);
            SurfaceExactCellSums(cell_sums, x.ex, x.er, uv, cross, ref2);
            for (const auto *v : {&sw, &swI, &cross, &ref2}) ExactSurfaceChecksum(h, *v);
        }
        return h;
    }
}

TEST_CASE("CorrectionSurfaceExact_SameBitsEverywhere", "[RotationScale][portable]") {
    const ExactSurfaceSet s = MakeExactSurfaceSet();
    const uint64_t h1 = ExactRounds(s, 1);
    CHECK(ExactRounds(s, 3) == h1);
    CHECK(ExactRounds(s, 8) == h1);
    // The device asserts the same number (CorrectionSurfaceGPUTest.cpp).
    CHECK(h1 == EXACT_SURFACE_CHECKSUM);
}

TEST_CASE("CorrectionSurfaceExact_CloseToPlainSums", "[RotationScale][portable]") {
    // The exact sums are the plain double sums to within the plain sums' own rounding.
    const ExactSurfaceSet s = MakeExactSurfaceSet();
    const SurfaceExactTerms x = SurfaceExactOrder(s.term, s.parity, s.n_groups, s.ncell, 4);
    const std::vector<double> uv = SurfaceExactFactors(s.A);
    std::vector<double> sw(s.n_groups), swI(s.n_groups), cross, ref2;
    std::vector<int64_t> cell_sums;
    SurfaceExactRound(x, -1, uv, true, 4, sw, swI, cell_sums);
    SurfaceExactCellSums(cell_sums, x.ex, x.er, uv, cross, ref2);

    // Reference sums in long double, with the sum of magnitudes as the scale of each one's error.
    std::vector<long double> pw(s.n_groups, 0.0), pwI(s.n_groups, 0.0), awI(s.n_groups, 0.0);
    std::vector<long double> pc(s.ncell, 0.0), ac(s.ncell, 0.0), pr(s.ncell, 0.0);
    for (const auto &t : s.term) {
        const long double a = s.A[t.cell], sc = (long double) t.sigma * t.corr * a;
        if (!(sc > 0.0)) continue;
        const long double w = 1.0L / (sc * sc), wI = w * t.I * t.corr * a;
        pw[t.group] += w; pwI[t.group] += wI; awI[t.group] += std::fabs(wI);
    }
    for (const auto &t : s.term) {
        const long double a = s.A[t.cell], sc = (long double) t.sigma * t.corr * a;
        if (!(sc > 0.0) || !(pw[t.group] > 0.0)) continue;
        const long double iref = pwI[t.group] / pw[t.group];
        if (!(iref > 0.0)) continue;
        const long double w = 1.0L / (sc * sc), c = w * t.I * t.corr * a * iref;
        pc[t.cell] += c; ac[t.cell] += std::fabs(c); pr[t.cell] += w * iref * iref;
    }
    for (int g = 0; g < s.n_groups; ++g) {
        CHECK(std::fabs(sw[g] - double(pw[g])) <= 1e-12 * double(pw[g]));
        CHECK(std::fabs(swI[g] - double(pwI[g])) <= 1e-12 * double(awI[g]));
    }
    for (int c = 0; c < s.ncell; ++c) {
        CHECK(std::fabs(cross[c] - double(pc[c])) <= 1e-12 * double(ac[c]));
        CHECK(std::fabs(ref2[c] - double(pr[c])) <= 1e-12 * double(pr[c]));
    }
}
