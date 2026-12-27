// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <optional>
#include <chrono>

struct ZMQPreviewSettings {
    std::optional<std::chrono::microseconds> period;
    std::string address;
};



