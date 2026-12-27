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

namespace {

using Term = RotationScaleMergeGPU::SurfaceTerm;

struct Surface {
    int n_groups = 0, ncell = 0;
    std::vector<Term> term;
    std::vector<uint8_t> parity;
    std::vector<int32_t> gperm, gstart;
    std::vector<int32_t> sel[3];   // even, odd, all - in term order
};

Surface MakeSurface(int n_terms, int n_groups, int ncell, uint32_t seed) {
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
    for (const Term &t : s.term) ++s.gstart[t.group + 1];
    for (int g = 0; g < n_groups; ++g) s.gstart[g + 1] += s.gstart[g];
    s.gperm.resize(n_terms);
    std::vector<int32_t> fill(s.gstart.begin(), s.gstart.end() - 1);
    for (int i = 0; i < n_terms; ++i) s.gperm[fill[s.term[i].group]++] = i;
    return s;
}

}  // namespace

TEST_CASE("SurfaceGroupOrder_SameAtAnyThreadCount", "[RotationScale]") {
    // Enough terms, and few enough groups, for several chunks of the counting sort.
    const Surface s = MakeSurface(250000, 4000, 144, 5);
    const SurfaceGroupTerms ref = SurfaceGroupOrder(s.term, s.parity, s.n_groups, 1);
    for (size_t nthreads : {2, 3, 8}) {
        const SurfaceGroupTerms g = SurfaceGroupOrder(s.term, s.parity, s.n_groups, nthreads);
        for (int par = 0; par < 2; ++par) {
            CHECK(g.start[par] == ref.start[par]);
            REQUIRE(g.term[par].size() == ref.term[par].size());
            CHECK(std::memcmp(g.term[par].data(), ref.term[par].data(),
                              ref.term[par].size() * sizeof(SurfaceGroupTerms::RefTerm)) == 0);
        }
    }
    // Every group's terms of one parity, in term order.
    bool in_order = true;
    for (int par = 0; par < 2; ++par)
        for (int g = 0; g < s.n_groups; ++g)
            for (int k = ref.start[par][g]; k < ref.start[par][g + 1]; ++k) {
                const int at = ref.term[par][k].at;
                in_order = in_order && s.term[at].group == g && s.parity[at] == par
                           && (k == ref.start[par][g] || at > ref.term[par][k - 1].at);
            }
    CHECK(in_order);
    CHECK(ref.start[0][s.n_groups] + ref.start[1][s.n_groups] == static_cast<int32_t>(s.term.size()));
}

#ifdef JFJOCH_USE_CUDA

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

// The same bits, except that any two NaNs are the same: the sign of a NaN made by 0/0 is the hardware's
// (x86 sets it, ARM does not), and a NaN group is skipped by its test whatever its sign.
bool SameBits(const std::vector<double> &a, const std::vector<double> &b) {
    if (a.size() != b.size())
        return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (!(std::isnan(a[i]) && std::isnan(b[i])) && std::memcmp(&a[i], &b[i], sizeof(double)) != 0)
            return false;
    return true;
}

}  // namespace

TEST_CASE("CorrectionSurfaceGPU_SumsMatchHostBitForBit", "[RotationScale][gpu]") {
    if (get_gpu_count() == 0)
        SKIP("No GPU");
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
        CHECK(SameBits(sw, dsw));
        CHECK(SameBits(swI, dswI));
        CHECK(SameBits(cross, dcross));
        CHECK(SameBits(ref2, dref2));
    }
}

TEST_CASE("CorrectionSurfaceGPU_ExactSumsMatchHostBitForBit", "[RotationScale][gpu]") {
    if (get_gpu_count() == 0)
        SKIP("No GPU");
    const ExactSurfaceSet s = MakeExactSurfaceSet();
    const int n_terms = static_cast<int>(s.term.size());
    std::vector<int32_t> gstart(s.n_groups + 1, 0), gperm(n_terms);
    for (const Term &t : s.term) ++gstart[t.group + 1];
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
        CHECK(SameBits(sw, dsw));
        CHECK(SameBits(swI, dswI));
        CHECK(SameBits(cross, dcross));
        CHECK(SameBits(ref2, dref2));
        for (const auto *v : {&dsw, &dswI, &dcross, &dref2}) ExactSurfaceChecksum(h, *v);
    }
    // The host asserts the same number (CorrectionSurfaceExactTest.cpp).
    CHECK(h == EXACT_SURFACE_CHECKSUM);
}

#endif
