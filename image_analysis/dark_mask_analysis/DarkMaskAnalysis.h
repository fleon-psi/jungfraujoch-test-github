// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <vector>
#include <mutex>
#include "../common/CompressedImage.h"
#include "../common/PixelMask.h"
#include "../common/DiffractionExperiment.h"

class DarkMaskAnalysis {
    mutable std::mutex m;

    const int64_t max_allowed_value;
    const int64_t max_frames_with_signal;

    std::vector<uint32_t> mask;

    template <class T> void check(const T *ptr);
public:
    DarkMaskAnalysis(const DarkMaskSettings& settings, size_t det_size);
    void AnalyzeImage(const DataMessage &msg, std::vector<uint8_t> &buffer);
    std::vector<uint32_t> GetMask() const;
};


