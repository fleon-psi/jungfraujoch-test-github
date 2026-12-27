// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// The merge's outlier test (MergeAndStats and its device twin MergeAccumKernel): is a full outside the
// band its reflection's median and the error model allow? Written once for both, so they read the same
// formula.
//
// The error model's systematic term b*<I> is a MULTIPLICATIVE error - absorption, the illuminated
// volume, a scale that is off - and a factor is as likely to be 1/f as f. A band of +-n*sigma about the
// median is symmetric in I instead: with b of a few percent the two agree, but where b is large the
// linear band reaches far below the median and only a little above it. On a strongly absorbing crystal
// (b = 0.34) every full the test removed read 2-7x its median - the least absorbed fulls, the ones
// nearest the true intensity - and none read low, so the merged intensities were cut from above only.
// Here the multiplicative part of the band is exp(+-n*s) about the expected intensity, s the spread of
// ln(I / median) measured on the merge's own fulls (MergeAndStats), and the counting part stays linear.
// With s = b it is the linear band to first order in n*b.
// up = exp(n*s) - 1 and down = 1 - exp(-n*s) are per-merge constants, taken on the host and handed to
// the device, so that both sides compute them from the same library call.

#include <cmath>

#ifdef __CUDACC__
#define OUTLIER_BAND_HD __host__ __device__ inline
#else
#define OUTLIER_BAND_HD inline
#endif

// I: the full's intensity; median: its reflection's outlier-test median; var: the full's variance under
// the error model plus any added variance; b_I: the multiplicative part of that sigma, b * I_expected.
OUTLIER_BAND_HD bool OutsideOutlierBand(double I, double median, double nsigma, double var, double I_expected,
                                        double b_I, double up, double down) {
    const double count_var = var - b_I * b_I > 0.0 ? var - b_I * b_I : 0.0;
    const double n2c = nsigma * nsigma * count_var;
    const double hi = I_expected * up, lo = I_expected * down;
    return I - median > sqrt(n2c + hi * hi) || median - I > sqrt(n2c + lo * lo);
}
