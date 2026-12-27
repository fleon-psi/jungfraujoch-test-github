// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <cstddef>

class JFJochZstdCompressor {
    size_t BlockStateMachine(uint8_t *dst, const uint64_t *src, size_t frame_size64);
    size_t CompressFrame(uint8_t *dst, const uint64_t *src, size_t frame_size64);
    size_t DataBlock(uint8_t *dst, const void *src, uint32_t src_size, bool last);
public:
    JFJochZstdCompressor();
    static size_t RawBlock(uint8_t *dst, const void *src, uint32_t src_size, bool last);
    static size_t RLEBlock(uint8_t *dst, uint8_t src, uint32_t src_size, bool last);
    size_t Compress(uint8_t *dst, const uint64_t *src, size_t src_size, size_t frame_sizes);
};
