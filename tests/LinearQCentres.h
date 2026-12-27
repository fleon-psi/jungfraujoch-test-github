// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstddef>
#include <vector>

// Centres of n linear q bins, as AzimuthalIntegrationSettings::GetQBinCentres_recipA lays them out.
inline std::vector<double> LinearQCentres(size_t n, float low_q, float dq) {
    std::vector<double> ret(n);
    for (size_t i = 0; i < n; i++)
        ret[i] = low_q + (i + 0.5) * dq;
    return ret;
}
