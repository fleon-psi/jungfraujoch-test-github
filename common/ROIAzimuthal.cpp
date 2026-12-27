// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <cmath>
#include "JFJochMath.h"
#include "ROIAzimuthal.h"
#include "JFJochException.h"

static float NormalizePhi_deg(float phi) {
    phi = std::fmod(phi, 360.0f);
    if (phi < 0)
        phi += 360.0f;
    return phi;
}

ROIAzimuthal::ROIAzimuthal(const std::string &in_name, float in_d_min_A, float in_d_max_A,
                           float in_phi_min_deg, float in_phi_max_deg)
        : ROIElement(in_name),
          phi_min_deg(NormalizePhi_deg(in_phi_min_deg)),
          phi_max_deg(NormalizePhi_deg(in_phi_max_deg)) {
    // isfinite, not just > 0: NaN passes every <= test and inf passes > 0 (see ROICircle).
    if (!std::isfinite(in_d_min_A) || !std::isfinite(in_d_max_A)
        || (in_d_min_A <= 0) || (in_d_max_A <= 0)
        || !std::isfinite(in_phi_min_deg) || !std::isfinite(in_phi_max_deg))
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Resolution and angles must be positive finite numbers");
    if (in_d_min_A > in_d_max_A) {
        d_max_A = in_d_min_A;
        d_min_A = in_d_max_A;
    } else {
        d_max_A = in_d_max_A;
        d_min_A = in_d_min_A;
    }
}

float ROIAzimuthal::GetDMin_A() const {
    return d_min_A;
}

float ROIAzimuthal::GetDMax_A() const {
    return d_max_A;
}

bool ROIAzimuthal::HasPhi() const {
    return phi_min_deg != phi_max_deg;
}

float ROIAzimuthal::GetPhiMin_deg() const {
    return phi_min_deg;
}

float ROIAzimuthal::GetPhiMax_deg() const {
    return phi_max_deg;
}

bool ROIAzimuthal::CheckROI(int64_t x, int64_t y, float resolution, float phi_deg) const {
    if (resolution < d_min_A || resolution > d_max_A)
        return false;
    if (phi_min_deg == phi_max_deg)
        return true;                          // full ring: all angles
    if (phi_min_deg <= phi_max_deg)
        return (phi_deg >= phi_min_deg) && (phi_deg <= phi_max_deg);
    return (phi_deg >= phi_min_deg) || (phi_deg <= phi_max_deg);   // sector wraps across 0
}

float ROIAzimuthal::GetQMax_recipA() const {
    return 2.0f * PI / d_min_A;
}

float ROIAzimuthal::GetQMin_recipA() const {
    return 2.0f * PI / d_max_A;
}

ROIConfig ROIAzimuthal::ExportMetadata() const {
    double qmin = GetQMin_recipA();
    double qmax = GetQMax_recipA();
    return ROIConfig{
        .type = ROIConfig::ROIType::Azim,
        .name = name,
        .azim = ROIConfigAzim{.qmin = qmin, .qmax = qmax,
                              .phi_min = phi_min_deg, .phi_max = phi_max_deg}
    };
}
