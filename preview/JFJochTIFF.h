// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>
#include <vector>
#include "../common/JFJochMessages.h"

// deflate: compressed (Adobe Deflate), for an image that is mostly one value - a mask.
std::string WriteTIFFToString(const CompressedImage& image, bool deflate = false);
void WriteTIFFToFile(const std::string &filename, const CompressedImage& image);

CompressedImage ReadTIFF(const std::string &s, std::vector<uint8_t> &buffer);

std::vector<uint16_t> ReadTIFFFromString16(const std::string& s, uint32_t &cols, uint32_t &lines);

void SuppressTIFFErrors();
