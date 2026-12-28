// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cmath>
#include <random>
#include <vector>

#include "../image_analysis/scale_merge/ErrorModel.h"

// Samples of var = a*s2 + b^2*I2 over four decades of counting I/sigma, with counting variances
// spread over a factor of 100 at every intensity, and a fraction of gross outliers.
inline std::vector<ErrorModelSample> SyntheticErrorModelSamples(double a, double b, double max_snr,
                                                         double outlier_fraction) {
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::normal_distribution<double> z(0.0, 1.0);
    std::vector<ErrorModelSample> out;
    for (int i = 0; i < 200000; ++i) {
        const double s2 = std::pow(10.0, 2.0 * u(rng));
        const double snr = max_snr * std::pow(10.0, -4.0 * u(rng));
        const double I2 = snr * snr * s2;
        const double e = z(rng);
        double dev2 = (a * s2 + b * b * I2) * e * e;
        if (u(rng) < outlier_fraction) dev2 *= 400.0;
        out.push_back({s2, I2, dev2, 2.0f, i / 8});   // eight mates per reflection
    }
    return out;
}
