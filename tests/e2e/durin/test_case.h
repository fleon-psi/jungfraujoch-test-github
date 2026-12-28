// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// What a test file holds: shared by write_files (which writes it) and check_plugin (which expects it).

#pragma once

#include <cstdint>
#include <cstdlib>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>

constexpr float PIXEL_SIZE_X_M = 75e-6f;
constexpr float PIXEL_SIZE_Y_M = 80e-6f;   // not square, so that the two cannot be mistaken for each other

struct TestCase {
    std::string type;          // u8 i8 u16 i16 u32 i32
    std::string compression;   // none lz4 zstd zstd_rle zstd_huff
    std::string layout;        // legacy vds integrated
    int width = 0, height = 0, frames = 0, images_per_file = 0;
    bool mask_applied = false; // masked pixels hold the error marker, as Jungfraujoch writes them by default
    std::set<int> lost;        // frames (from 1) that never reached the writer

    bool IsSigned() const { return type[0] == 'i'; }
    int ByteDepth() const { return std::stoi(type.substr(1)) / 8; }
};

constexpr const char *TEST_CASE_USAGE =
        "<type> <compression> <layout> <width> <height> <frames> <images per file> <raw|applied> <lost frames, comma separated|->";
constexpr int TEST_CASE_ARGS = 9;

inline TestCase ParseTestCase(char **a) {
    TestCase c;
    c.type = a[0];
    c.compression = a[1];
    c.layout = a[2];
    c.width = std::atoi(a[3]);
    c.height = std::atoi(a[4]);
    c.frames = std::atoi(a[5]);
    c.images_per_file = std::atoi(a[6]);
    c.mask_applied = std::string(a[7]) == "applied";
    if (std::string(a[8]) != "-") {
        std::istringstream list(a[8]);
        for (std::string s; std::getline(list, s, ',');)
            c.lost.insert(std::stoi(s));
    }
    return c;
}

// Every third column of every 16th row is masked, by one bit; all 32 bits take their turn.
inline uint32_t MaskValue(int x, int y) {
    return (y % 16 == 5 && x % 3 == 0) ? 1u << ((x / 3) % 32) : 0;
}

template<class T>
constexpr T ErrorMarker() {
    return std::is_signed_v<T> ? std::numeric_limits<T>::min() : std::numeric_limits<T>::max();
}

// The pixel at (x, y) of a frame, counted from 1. Bands of 64 rows alternate between low counts, which
// compress, and values over the whole range of the type, which do not and differ in every pixel from the
// neighbours, the transposed position and the other frames. Every 32nd row walks the special values.
template<class T>
T PixelValue(int frame, int x, int y) {
    using L = std::numeric_limits<T>;
    if (y % 32 == 0) {
        const T special[] = {L::min(), static_cast<T>(L::min() + 1), L::max(), static_cast<T>(L::max() - 1),
                             0, 1, static_cast<T>(-1), static_cast<T>(-2), static_cast<T>(L::max() / 2 + 1),
                             static_cast<T>(L::max() / 2)};
        return special[(x + frame) % 10];
    }
    if ((y / 64) % 2 == 0)
        return static_cast<T>((3 * x + 5 * y + 7 * frame) % 11);
    uint32_t h = static_cast<uint32_t>(frame) * 0x9E3779B1u ^ static_cast<uint32_t>(x) * 0x85EBCA77u
                 ^ static_cast<uint32_t>(y) * 0xC2B2AE3Du;
    h = (h ^ (h >> 15)) * 0x2C1B3C6Du;
    h = (h ^ (h >> 12)) * 0x297A2D39u;
    return static_cast<T>(h ^ (h >> 15));
}

template<class T>
T StoredValue(const TestCase &c, int frame, int x, int y) {
    if (c.mask_applied && MaskValue(x, y) != 0)
        return ErrorMarker<T>();
    return PixelValue<T>(frame, x, y);
}

template<class F>
auto DispatchType(const std::string &type, F f) {
    if (type == "u8") return f(uint8_t{});
    if (type == "i8") return f(int8_t{});
    if (type == "u16") return f(uint16_t{});
    if (type == "i16") return f(int16_t{});
    if (type == "u32") return f(uint32_t{});
    if (type == "i32") return f(int32_t{});
    throw std::runtime_error("Unknown pixel type " + type);
}
