// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <vector>
#include "../IntegrationOutcome.h"

struct ScalingResult {
    std::vector<float> image_scale_g;
    std::vector<float> mosaicity_deg;
    std::vector<float> rotation_wedge_deg;
    std::vector<float> image_cc;
    std::vector<int> image_cc_n;
    explicit ScalingResult(size_t n);
    explicit ScalingResult(const std::vector<IntegrationOutcome> &v);
};
