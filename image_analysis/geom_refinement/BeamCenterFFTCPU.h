// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "BeamCenterFFTEngine.h"

// The beam-centre transforms on the CPU (pocketfft, common/CpuFFT). Always built, and the
// fallback wherever there is no GPU to run them on.
class BeamCenterFFTCPU : public BeamCenterFFTEngine {
public:
    BeamCenterConvSurfaces2D PointSurfaces(const std::vector<float> &a, const std::vector<float> &m,
                                           int64_t h, int64_t w) override;
};
