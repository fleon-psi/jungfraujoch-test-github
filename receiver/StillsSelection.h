// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>

// The first images of a serial collection the live pre-pass looks at, unless set (rugnux_settings.stills_prepass_images);
// they wait in the image buffer. The geometry is refined where RUGNUX_LIVE_GEOMETRY_MIN_FRAMES of them are strong.
constexpr int64_t STILLS_PREPASS_IMAGES = 1000;

// Rugnux live stills with a downsizing factor F analyse on average 1 of every F images, each image chosen on its
// own with probability 1/F from a hash of its number. A stride would be in step with any period of the stream
// (pump-probe on/off, storage cells, module or card interleave) and could take e.g. only the dark frames; the hash
// is not, and the choice is reproducible and the same on every thread and card.
// The first `all_before` images are all taken: the pre-pass may use any of them.
inline bool StillsImageSelected(int64_t image_number, int64_t factor, int64_t all_before) {
    if ((factor <= 1) || (image_number < all_before))
        return true;
    // The SplitMix64 finaliser: Steele, Lea & Flood (2014) Proc. OOPSLA 2014, 453-472; salted
    uint64_t z = static_cast<uint64_t>(image_number) + 0x5d0f3c1a7b2e9d46ULL + 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z = z ^ (z >> 31);
    return z % static_cast<uint64_t>(factor) == 0;
}
