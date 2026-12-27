// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <vector>
#include <string>
#include "../common/ColorScale.h"
#include "../common/CompressedImage.h"

std::string WriteJPEGToMem(const CompressedImage &image, int quality = 70);
