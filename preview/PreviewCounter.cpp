// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "PreviewCounter.h"
#include "../common/JFJochException.h"

PreviewCounter::PreviewCounter(std::chrono::microseconds in_period) : period(in_period), last_preview() {}

bool PreviewCounter::GeneratePreview() {
    std::unique_lock ul(m);

    if (!enabled)
        return false;

    if (period.count() == 0)
        return true;
    auto now = std::chrono::system_clock::now();

    if (now > last_preview + period) {
        last_preview = now;
        return true;
    } else
        return false;
}

PreviewCounter &PreviewCounter::Enable(bool input) {
    std::unique_lock ul(m);
    enabled = input;
    return *this;
}

PreviewCounter &PreviewCounter::Period(std::chrono::microseconds in_period) {
    // Refused here: an exception while an image is being sent would keep its slot of the image buffer for ever
    if (in_period.count() < 0)
        throw JFJochException(JFJochExceptionCategory::InputParameterBelowMin, "Preview period must be zero or above");

    std::unique_lock ul(m);
    period = in_period;
    return *this;
}

bool PreviewCounter::IsEnabled() const {
    std::unique_lock ul(m);
    return enabled;
}

std::chrono::microseconds PreviewCounter::GetPeriod() const {
    std::unique_lock ul(m);
    return period;
}
