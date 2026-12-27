// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <mutex>
#include <chrono>
#include <optional>

class PreviewCounter {
    mutable std::mutex m;
    std::optional<std::chrono::microseconds> period;
    std::chrono::time_point<std::chrono::system_clock> last_preview;
public:
    PreviewCounter(const std::optional<std::chrono::microseconds> &period);
    PreviewCounter& Period(const std::optional<std::chrono::microseconds> &period);
    bool GeneratePreview();
    std::optional<std::chrono::microseconds> GetPeriod() const;
};
