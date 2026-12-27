// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once
#include "../common/CompressedImage.h"

struct SimpleImage {
    CompressedImage image;
    std::vector<uint8_t> buffer;
};
