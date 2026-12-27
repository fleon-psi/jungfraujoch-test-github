// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ScalingResult.h"
#include <cmath>

ScalingResult::ScalingResult(size_t n)
    : image_scale_g(n, NAN),
      mosaicity_deg(n, NAN),
      rotation_wedge_deg(n, NAN),
      image_cc(n, NAN),
      image_cc_n(n, 0) {}

ScalingResult::ScalingResult(const std::vector<IntegrationOutcome> &v)
: image_scale_g(v.size(), NAN),
      mosaicity_deg(v.size(), NAN),
      rotation_wedge_deg(v.size(), NAN),
      image_cc(v.size(), NAN),
      image_cc_n(v.size(), 0) {
        for (int i = 0; i < v.size(); i++) {
            image_scale_g[i] = v[i].image_scale_g.value_or(NAN);
            mosaicity_deg[i] = v[i].mosaicity_deg.value_or(NAN);
            rotation_wedge_deg[i] = v[i].image_scale_wedge_deg.value_or(NAN);
            image_cc[i] = v[i].image_scale_cc.value_or(NAN);
            image_cc_n[i] = v[i].image_scale_cc_n.value_or(0);
        }
}
