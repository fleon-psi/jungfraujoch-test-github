// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <optional>
#include <chrono>

struct ZMQPreviewSettings {
    bool enabled = true;
    std::chrono::microseconds period = std::chrono::seconds(1);
    std::string address;
};



