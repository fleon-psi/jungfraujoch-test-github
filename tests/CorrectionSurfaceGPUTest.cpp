// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>
#include "../common/CUDAWrapper.h"

#include <cmath>
#include <cstring>
#include <random>
#include <vector>

#include "../common/ParallelFor.h"
#include "../image_analysis/scale_merge/RotationScaleMergeGPU.h"
#include "../image_analysis/scale_merge/CorrectionSurfaceSums.h"
#include "SurfaceExactTestData.h"
#include "GpuParity.h"

namespace {

// The device side of one subset: ApplyCellSurface's per-block counting sort by cell.
void UploadSubset(RotationScaleMergeGPU &gpu, const Surface &s, int id, const std::vector<int32_t> &sel) {
    const int n = static_cast<int>(sel.size()), nb = ReductionBlocks(n, SURFACE_BLOCK);
    std::vector<int32_t> perm(n), seg_start(static_cast<size_t>(nb) * s.ncell + 1, n);
    for (int b = 0; b < nb; ++b) {
        const int lo = static_cast<int>(int64_t(n) * b / nb), hi = static_cast<int>(int64_t(n) * (b + 1) / nb);
        std::vector<int32_t> pos(s.ncell + 1, 0);
        for (int k = lo; k < hi; ++k) ++pos[s.term[sel[k]].cell + 1];
        for (int c = 0; c < s.ncell; ++c) pos[c + 1] += pos[c];
        for (int c = 0; c < s.ncell; ++c) seg_start[size_t(b) * s.ncell + c] = lo + pos[c];
        for (int k = lo; k < hi; ++k) perm[lo + pos[s.term[sel[k]].cell]++] = sel[k];
    }
    gpu.SurfaceSetSubset(id, nb, perm.data(), seg_start.data());
}

}  // namespace

TEST_CASE("CorrectionSurfaceGPU_SumsMatchHostBitForBit", "[gpu][ScaleMerge]") {
    // Enough terms for several reduction blocks in every subset.
    const Surface s = MakeSurface(250000, 4000, 144, 7);
    RotationScaleMergeGPU gpu;
    REQUIRE(gpu.Available());
    gpu.SurfaceSetTerms(static_cast<int>(s.term.size()), s.term.data(), s.parity.data(), s.n_groups,
                        s.gperm.data(), s.gstart.data(), s.ncell);
    for (int id = 0; id < 3; ++id)
        UploadSubset(gpu, s, id, s.sel[id]);

    const SurfaceGroupTerms groups = SurfaceGroupOrder(s.term, s.parity, s.n_groups, 4);

    std::mt19937 rng(11);
    std::uniform_real_distribution<double> u(0.7, 1.4);
    std::vector<double> A(s.ncell);
    for (double &a : A) a = u(rng);

    for (int parity : {0, 1, -1}) {
        const int id = parity < 0 ? 2 : parity;
        // The host's own passes, as RotationScaleMerge::ApplyCellSurface runs them.
        std::vector<double> sw(s.n_groups), swI(s.n_groups), iref(s.n_groups), cross, ref2;
        SurfaceReferenceSums(groups, parity, A, s.n_groups, 4, sw, swI, iref);
        const int nb = ReductionBlocks(static_cast<int>(s.sel[id].size()), SURFACE_BLOCK);
        REQUIRE(nb > 1);
        std::vector<std::vector<double>> tcross(nb, std::vector<double>(s.ncell)), tref2(nb, std::vector<double>(s.ncell));
        SurfaceFitSums(s.term, s.sel[id], iref, A, s.ncell, 4, tcross, tref2, cross, ref2);

        gpu.SurfaceReference(parity, A.data());
        std::vector<double> dsw(s.n_groups), dswI(s.n_groups), dcross(s.ncell), dref2(s.ncell);
        gpu.SurfaceGetReference(dsw.data(), dswI.data());
        gpu.SurfaceFitSums(id, dcross.data(), dref2.data());
        CHECK_PARITY("Correction surfaces", "group sums that differ in any bit", DifferingBits(sw, dsw), 0);
        CHECK_PARITY("Correction surfaces", "group sums that differ in any bit", DifferingBits(swI, dswI), 0);
        CHECK_PARITY("Correction surfaces", "group sums that differ in any bit", DifferingBits(cross, dcross), 0);
        CHECK_PARITY("Correction surfaces", "group sums that differ in any bit", DifferingBits(ref2, dref2), 0);
    }
}

TEST_CASE("CorrectionSurfaceGPU_ExactSumsMatchHostBitForBit", "[gpu][ScaleMerge]") {
    const ExactSurfaceSet s = MakeExactSurfaceSet();
    const int n_terms = static_cast<int>(s.term.size());
    std::vector<int32_t> gstart(s.n_groups + 1, 0), gperm(n_terms);
    for (const RotationScaleMergeGPU::SurfaceTerm &t : s.term) ++gstart[t.group + 1];
    for (int g = 0; g < s.n_groups; ++g) gstart[g + 1] += gstart[g];
    std::vector<int32_t> fill(gstart.begin(), gstart.end() - 1);
    for (int i = 0; i < n_terms; ++i) gperm[fill[s.term[i].group]++] = i;

    RotationScaleMergeGPU gpu;
    REQUIRE(gpu.Available());
    gpu.SurfaceSetTerms(n_terms, s.term.data(), s.parity.data(), s.n_groups, gperm.data(), gstart.data(), s.ncell);
    std::vector<int32_t> ex(s.ncell), er(s.ncell);
    gpu.SurfaceExactSetup(ex.data(), er.data());

    const SurfaceExactTerms x = SurfaceExactOrder(s.term, s.parity, s.n_groups, s.ncell, 4);
    CHECK(ex == x.ex);
    CHECK(er == x.er);
    const std::vector<double> uv = SurfaceExactFactors(s.A);
    uint64_t h = EXACT_SURFACE_CHECKSUM_SEED;
    for (int parity : {0, 1, -1}) {
        std::vector<double> sw(s.n_groups), swI(s.n_groups), cross, ref2;
        std::vector<int64_t> cell_sums;
        SurfaceExactRound(x, parity, uv, true, 4, sw, swI, cell_sums);
        SurfaceExactCellSums(cell_sums, x.ex, x.er, uv, cross, ref2);

        std::vector<double> dsw(s.n_groups), dswI(s.n_groups), dcross, dref2;
        std::vector<int64_t> dcell_sums(4 * s.ncell);
        gpu.SurfaceExactRound(parity, uv.data(), true, dcell_sums.data());
        gpu.SurfaceGetReference(dsw.data(), dswI.data());
        SurfaceExactCellSums(dcell_sums, ex, er, uv, dcross, dref2);
        CHECK_PARITY("Correction surfaces", "group sums that differ in any bit", DifferingBits(sw, dsw), 0);
        CHECK_PARITY("Correction surfaces", "group sums that differ in any bit", DifferingBits(swI, dswI), 0);
        CHECK_PARITY("Correction surfaces", "group sums that differ in any bit", DifferingBits(cross, dcross), 0);
        CHECK_PARITY("Correction surfaces", "group sums that differ in any bit", DifferingBits(ref2, dref2), 0);
        for (const auto *v : {&dsw, &dswI, &dcross, &dref2}) ExactSurfaceChecksum(h, *v);
    }
    // The host asserts the same number (CorrectionSurfaceExactTest.cpp).
    CHECK(h == EXACT_SURFACE_CHECKSUM);
}
