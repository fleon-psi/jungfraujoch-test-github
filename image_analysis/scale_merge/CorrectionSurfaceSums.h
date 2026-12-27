// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// The host sums of the correction-surface fit (RotationScaleMerge::ApplyCellSurface). They are the
// reference for the device kernels (RotationScaleMergeGPU), which form the same sums from the same terms
// in the same order with the same roundings; tests/CorrectionSurfaceGPUTest.cpp holds the two together.

#include <array>
#include <cstdint>
#include <vector>

#include "ExactSurfaceSums.h"
#include "RotationScaleMergeGPU.h"   // SurfaceTerm

// Terms per block of the per-cell sums of the fit: every block zeroes and hands back two ncell-long
// arrays, so a block has to hold many more terms than there are cells.
constexpr int SURFACE_BLOCK = 32768;

// The terms once more, in ASU-GROUP order, one copy per frame parity. The reference pass sums per group,
// so group order is the only layout that lets a thread own a whole group's sum - and it still adds that
// group's terms in term order, because the counting sort is stable. `at` is a term's position in `term`.
struct SurfaceGroupTerms {
    struct RefTerm { float I, sigma, corr; int32_t cell, at; };
    std::array<std::vector<int32_t>, 2> start;
    std::array<std::vector<RefTerm>, 2> term;
};

SurfaceGroupTerms SurfaceGroupOrder(const std::vector<RotationScaleMergeGPU::SurfaceTerm> &term,
                                    const std::vector<uint8_t> &term_parity, int n_groups, size_t nthreads);

// Per-group inverse-variance sums of the terms of frame parity `parity` (< 0 = all) with surface A
// applied; iref = swI / sw, NaN where a group has no weight. nt worker threads.
void SurfaceReferenceSums(const SurfaceGroupTerms &g, int parity, const std::vector<double> &A, int n_groups,
                          int nt, std::vector<double> &sw, std::vector<double> &swI, std::vector<double> &iref);

// The fit's per-cell sums over the terms `sel` (positions in `term`) against the reference iref, in
// blocks of SURFACE_BLOCK added up in block order. tcross / tref2 are the blocks' scratch,
// ReductionBlocks(sel.size(), SURFACE_BLOCK) arrays of ncell each.
void SurfaceFitSums(const std::vector<RotationScaleMergeGPU::SurfaceTerm> &term, const std::vector<int32_t> &sel,
                    const std::vector<double> &iref, const std::vector<double> &A, int ncell, int nt,
                    std::vector<std::vector<double>> &tcross, std::vector<std::vector<double>> &tref2,
                    std::vector<double> &cross, std::vector<double> &ref2);

// The same two passes in exact sums (ExactSurfaceSums.h), which the device forms to the same bits
// (RotationScaleMergeGPU::SurfaceExactSetup / SurfaceExactRound) at any thread count, on any card.
// Because no order matters, one walk over the groups gives a group's reference and at once its terms'
// part of the fit.

// The terms as records in group order, bin 2g + p holding group g's terms of frame parity p, with the
// powers of two each group's records were divided by and each cell's fit exponents.
struct SurfaceExactTerms {
    std::vector<int32_t> start;                  // bin b: rec[start[b], start[b + 1])
    std::vector<surface_exact::Record> rec;
    std::vector<double> gw, gq;                  // per group: 2^ew and 2^eq
    std::vector<int32_t> ex, er;                 // per cell: exponents of its cross and ref2 terms' bounds
    std::vector<double> sx, sr;                  // per cell: 2^-ex and 2^-er
};

SurfaceExactTerms SurfaceExactOrder(const std::vector<RotationScaleMergeGPU::SurfaceTerm> &term,
                                    const std::vector<uint8_t> &term_parity, int n_groups, int ncell, int nt);

// The surface A as the round's factors {1 / (16 A^2), 1 / (4 A)} per cell.
std::vector<double> SurfaceExactFactors(const std::vector<double> &A);

// One round over the terms of frame parity `parity` (< 0 = all) under the factors uv: the per-group
// sums sw / swI (as SurfaceReferenceSums) and, with `fit`, each cell's fit sums against the reference
// swI / sw as integers, 4 per cell {cross hi, cross lo, ref2 hi, ref2 lo} (SurfaceExactCellSums reads them).
void SurfaceExactRound(const SurfaceExactTerms &x, int parity, const std::vector<double> &uv, bool fit, int nt,
                       std::vector<double> &sw, std::vector<double> &swI, std::vector<int64_t> &cell_sums);

// cross = sum w Is Iref and ref2 = sum w Iref^2 per cell (as SurfaceFitSums) from a round's integers.
void SurfaceExactCellSums(const std::vector<int64_t> &cell_sums, const std::vector<int32_t> &ex,
                          const std::vector<int32_t> &er, const std::vector<double> &uv,
                          std::vector<double> &cross, std::vector<double> &ref2);
