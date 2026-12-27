// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cmath>
#include <vector>

// The standard error of an estimate from its values with each of K blocks of the data left out in turn:
// sqrt((K - 1) / K * sum (t_k - mean t)^2). 0 for fewer than two blocks.
// Following Efron & Tibshirani (1993) An Introduction to the Bootstrap, ch. 11
inline double DeleteBlockJackknifeSE(const std::vector<double> &leave_one_out) {
    const size_t k = leave_one_out.size();
    if (k < 2) return 0.0;
    double mean = 0.0;
    for (double v : leave_one_out) mean += v;
    mean /= static_cast<double>(k);
    double ss = 0.0;
    for (double v : leave_one_out) ss += (v - mean) * (v - mean);
    return std::sqrt((static_cast<double>(k) - 1.0) / static_cast<double>(k) * ss);
}
