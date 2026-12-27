// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// The arithmetic the FFT indexer does around the transform. A spot's histogram bin and a bin's magnitude are
// written once for FFTIndexerCPU and FFTIndexerGPU, so the two build the same histograms bit for bit. The peak
// search here is FFTIndexerCPU's; the GPU's (direction_peaks) finds the same peak from sums of integers.

#include <cmath>
#include <cstdint>

#ifdef __CUDACC__
#define FFT_PEAK_HD __host__ __device__ inline
#else
#define FFT_PEAK_HD inline
#endif

// Histogram bin of a spot on a direction: a float dot product and a float division. The division
// stays a division - a multiply by the reciprocal would move a spot across a bin edge.
FFT_PEAK_HD int64_t FFTHistogramBin(float dx, float dy, float dz, float cx, float cy, float cz,
                                    float histogram_spacing) {
    const float dot = fabsf(dx * cx + dy * cy + dz * cz);
    return static_cast<int64_t>(dot / histogram_spacing);
}

// |z| of one transform bin, in float.
FFT_PEAK_HD float FFTMagnitude(float re, float im) {
    return sqrtf(re * re + im * im);
}

// The peak search splits each spectrum into FFT_PEAK_CHUNKS consecutive runs of bins; every run sums its
// starting window afresh and then slides it.
constexpr int FFT_PEAK_CHUNKS = 4;

struct FFTPeak {
    float prominence;
    float length;
};

// The first bin of highest PROMINENCE above a running-mean background of half-width bg_half in run
// `run` of a spectrum of out_len = histogram_size/2 + 1 bins, past min_length_A; mag(k) is |transform| of
// bin k. The projected histogram has a broad low-frequency envelope whose magnitude can exceed the
// true lattice peaks, so a plain argmax|spec| returns a short envelope vector on weak/pink-beam frames;
// subtracting the local mean removes that envelope while sharp lattice peaks - fundamentals and
// harmonics - keep their height.
// The window has a constant width, slid inward at the ends instead of truncated: a peak within bg_half
// of either end - where the LONGEST cells sit, the last usable bin being max_length_A itself -
// otherwise gets a one-sided background and a biased prominence. A spectrum shorter than the window
// averages over all of itself.
template <class Mag>
inline FFTPeak FFTPeakInRun(const Mag &mag, int histogram_size, float max_length_A, float min_length_A,
                             int bg_half, int run) {
    const int out_len = (histogram_size / 2) + 1;
    const float len_coeff = 2.0f * max_length_A / static_cast<float>(histogram_size);
    const int width = (2 * bg_half < out_len - 1) ? 2 * bg_half : out_len - 1;
    const int lo_max = out_len - 1 - width;
    const auto window_lo = [&](int j) {
        const int lo = j - bg_half > 0 ? j - bg_half : 0;
        return lo < lo_max ? lo : lo_max;
    };
    const double count = width + 1;

    FFTPeak best{0.0f, -1.0f};
    const int j0 = (out_len * run) / FFT_PEAK_CHUNKS;
    const int j1 = (out_len * (run + 1)) / FFT_PEAK_CHUNKS;
    int lo = window_lo(j0);
    double winsum = 0.0;
    for (int k = lo; k <= lo + width; ++k)
        winsum += mag(k);

    for (int j = j0; j < j1; ++j) {
        if (window_lo(j) > lo) {
            winsum += mag(lo + width + 1);
            winsum -= mag(lo);
            ++lo;
        }
        const float len = len_coeff * static_cast<float>(j);
        if (len <= min_length_A)
            continue;
        const float bg = static_cast<float>(winsum / count);
        const float prom = mag(j) - bg;
        if (prom > best.prominence) {
            best.prominence = prom;
            best.length = len;
        }
    }
    return best;
}

// Each run keeps its first bin of highest prominence; taking the runs in order with the same strict
// comparison gives the direction's first bin of highest prominence.
inline void FFTPeakCombine(FFTPeak &best, const FFTPeak &run) {
    if (run.prominence > best.prominence)
        best = run;
}
