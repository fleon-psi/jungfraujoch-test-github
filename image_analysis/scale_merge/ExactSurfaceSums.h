// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// Exact, order-free sums for the rounds of the correction-surface fit (RotationScaleMerge::ApplyCellSurface).
//
// Every term is put on a fixed grid before it is added: t (|t| <= 1 after an exact power-of-two scale)
// becomes RN(t / d) * d, rounded to the nearest multiple of the grid unit d, ties to even. A sum of grid
// multiples is an integer count of units, and an integer sum is the same in any order. So the host,
// with any number of threads, and the device, with any number of blocks, card model or card count,
// get the same bits. The sum is rounded to a double once, at the end.
//
// The host does it in plain doubles ("pre-rounding"): q1 = (t + C1) - C1 rounds t to a multiple of d1
// and q2 = ((t - q1) + C2) - C2 rounds the (exact) remainder to a multiple of d2, so q1 + q2 = RN(t / d2) d2.
// q1 and q2 lie on fixed grids with fixed bounds, so up to a known number of them add up in a double
// without a single rounding; past that, the double is emptied into integers. That needs round-to-nearest
// and no contraction of the product into the following add (-ffp-contract=off, MSVC /fp:precise). The
// device makes the same number from the bits of the factors in integers (RotationScaleMergeGPU.cu,
// GridProduct), so it needs no fast fp64.
//
// The bounds: a group's terms are divided by powers of two that bring its largest weight and
// largest |w I| under 1, and the surface's factors are taken as 1 / (16 A^2) and 1 / (4 A), at most 1
// on the [0.25, 4] clamp. A fit term carries one surface factor, which is the cell's and comes out of
// the cell's sum, and the reference, which is bounded by its group's largest |I corr| times the clamp:
// each cell's terms are divided by the power of two that brings the largest of them under 1.

#include <cmath>
#include <cstdint>

#ifdef __CUDACC__
#define SURFACE_EXACT_FN __host__ __device__ inline
#else
#define SURFACE_EXACT_FN inline
#endif

namespace surface_exact {

    // A group's two sums: terms on the grid 2^-87, as the levels 2^-43 and 2^-87. A lane of up to
    // GROUP_LANE terms keeps both levels exact in a double; a longer group is added lane by lane in
    // integers, hi * 2^44 + lo units.
    constexpr int GROUP_K = 87, GROUP_SHIFT = 44, GROUP_LANE = 1024;
    constexpr double GROUP_C1 = 768.0;                           // 1.5 * 2^9:   t + C1 has the unit 2^-43
    constexpr double GROUP_C2 = 768.0 / 17592186044416.0;        // C1 * 2^-44:  the unit 2^-87
    constexpr double GROUP_I1 = 8796093022208.0;                 // 2^43
    constexpr double GROUP_I2 = 154742504910672534362390528.0;   // 2^87

    // A cell's two fit sums: terms on the grid 2^-75, as the levels 2^-37 and 2^-75. An accumulator
    // meets at most FIT_TERMS terms before it is emptied into integers; a cell's sum is
    // hi * 2^38 + lo units.
    constexpr int FIT_K = 75, FIT_SHIFT = 38, FIT_TERMS = 65536;
    constexpr double FIT_C1 = 49152.0;                           // 1.5 * 2^15:  the unit 2^-37
    constexpr double FIT_C2 = 49152.0 / 274877906944.0;          // C1 * 2^-38:  the unit 2^-75
    constexpr double FIT_I1 = 137438953472.0;                    // 2^37
    constexpr double FIT_I2 = 37778931862957161709568.0;         // 2^75

    // A cell's exponents before any term has raised them; a cell left with it has no term.
    constexpr int32_t NO_EXPONENT = -30000;

    // One term in group order: its weight and weighted intensity divided by its group's powers of two.
    struct Record { double wn, pn; int32_t cell, pad; };

    // The weight w0 = 1 / (sigma corr)^2, the intensity I corr and w0 I corr of a term without the
    // surface; a term without a positive sigma carries no weight.
    SURFACE_EXACT_FN void TermWeights(float I, float sigma, float corr, double &w0, double &ic, double &q0) {
        const double sc = static_cast<double>(sigma) * corr;
        ic = static_cast<double>(I) * corr;
        w0 = sc > 0.0 ? 1.0 / (sc * sc) : 0.0;
        q0 = w0 * ic;
    }

    // The e with x < 2^e (0 for x = 0).
    SURFACE_EXACT_FN int32_t Exponent(double x) {
        int e = 0;
        (void) frexp(x, &e);
        return e;
    }

    // The largest w0, |w0 I corr| and |I corr| over a group's weighted terms.
    struct GroupBound {
        double w = 0.0, q = 0.0, i = 0.0;
        SURFACE_EXACT_FN void Add(double w0, double ic, double q0) {
            if (!(w0 > 0.0)) return;
            w = w0 > w ? w0 : w;
            q = fabs(q0) > q ? fabs(q0) : q;
            i = fabs(ic) > i ? fabs(ic) : i;
        }
    };

    // The exponents of the bounds of a fit term of a group with exponents ew, eq (largest weight and
    // |w I corr|) and ei (largest |I corr|): the reference is below 4 * 2^ei, and 8 leaves headroom
    // for its roundings.
    SURFACE_EXACT_FN int32_t CrossExponent(int32_t eq, int32_t ei) { return eq + ei + 3; }
    SURFACE_EXACT_FN int32_t Ref2Exponent(int32_t ew, int32_t ei) { return ew + 2 * ei + 6; }

    struct Int128 { uint64_t lo, hi; };   // two's complement

    SURFACE_EXACT_FN void Add(Int128 &a, Int128 b) {
        a.lo += b.lo;
        a.hi += b.hi + (a.lo < b.lo ? 1 : 0);
    }

    // hi * 2^shift + lo, 0 < shift < 64
    SURFACE_EXACT_FN Int128 FromPair(int64_t hi, int64_t lo, int shift) {
        Int128 a{static_cast<uint64_t>(hi) << shift, static_cast<uint64_t>(hi >> (64 - shift))};
        Add(a, Int128{static_cast<uint64_t>(lo), static_cast<uint64_t>(lo >> 63)});
        return a;
    }

    SURFACE_EXACT_FN int BitWidth(uint64_t x) {   // position of the highest set bit + 1, 0 for 0
        int n = 0;
        if (x >> 32) { n += 32; x >>= 32; }
        if (x >> 16) { n += 16; x >>= 16; }
        if (x >> 8) { n += 8; x >>= 8; }
        if (x >> 4) { n += 4; x >>= 4; }
        if (x >> 2) { n += 2; x >>= 2; }
        if (x >> 1) { n += 1; x >>= 1; }
        return n + static_cast<int>(x);
    }

    SURFACE_EXACT_FN uint64_t Bit(Int128 a, int i) { return i < 64 ? (a.lo >> i) & 1 : (a.hi >> (i - 64)) & 1; }

    // a * 2^-k, rounded once to the nearest double (ties to even).
    SURFACE_EXACT_FN double ToDouble(Int128 a, int k) {
        const bool negative = (a.hi >> 63) != 0;
        if (negative) {
            a.lo = ~a.lo + 1;
            a.hi = ~a.hi + (a.lo == 0 ? 1 : 0);
        }
        const int nb = a.hi != 0 ? 64 + BitWidth(a.hi) : BitWidth(a.lo);
        const int drop = nb > 53 ? nb - 53 : 0;   // at most 75 for a magnitude under 2^128
        uint64_t m = a.lo;
        if (drop > 0) {
            m = drop < 64 ? (a.lo >> drop) | (a.hi << (64 - drop)) : a.hi >> (drop - 64);
            // the bits under the kept ones: the half bit, and whether any bit below it is set
            const int h = drop - 1;
            const bool below = h <= 64 ? (h == 64 ? a.lo != 0 : (a.lo & ((uint64_t(1) << h) - 1)) != 0)
                                       : a.lo != 0 || (a.hi & ((uint64_t(1) << (h - 64)) - 1)) != 0;
            if (Bit(a, h) && (below || (m & 1))) ++m;   // m may reach 2^53, still exact
        }
        const double v = ldexp(static_cast<double>(m), drop - k);
        return negative ? -v : v;
    }

    // t on the grid of (c1, c2): a + b = RN(t / d2) d2, both exactly.
    SURFACE_EXACT_FN void Split(double t, double c1, double c2, double &a, double &b) {
        a = (t + c1) - c1;
        b = ((t - a) + c2) - c2;
    }
}
