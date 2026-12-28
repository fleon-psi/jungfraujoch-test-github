// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <mutex>
#include <chrono>

class PreviewCounter {
    mutable std::mutex m;
    bool enabled = true;
    std::chrono::microseconds period;
    std::chrono::time_point<std::chrono::system_clock> last_preview;
public:
    explicit PreviewCounter(std::chrono::microseconds period);
    PreviewCounter& Enable(bool input);
    PreviewCounter& Period(std::chrono::microseconds period);
    bool GeneratePreview();
    bool IsEnabled() const;
    std::chrono::microseconds GetPeriod() const;
};
