// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// Random draws that are the same on every standard library. The std::mt19937 engine is fixed by the standard,
// but std::uniform_int_distribution, std::uniform_real_distribution and std::normal_distribution are not, so
// libstdc++, libc++ and MSVC turn one seed into different numbers. These draw straight from the engine's 32-bit outputs instead.

#include <cmath>
#include <cstdint>
#include <random>

#include "../../common/JFJochMath.h"

// A uniform integer in [0, n), for 0 < n < 2^32: the top 32 bits of output x times n, with the few outputs
// that would favour some values (the low 32 bits below 2^32 mod n) drawn again.
// Following Lemire (2019) ACM Trans. Model. Comput. Simul. 29, 3
inline uint32_t PortableIndex(std::mt19937 &rng, uint32_t n) {
    uint64_t m = static_cast<uint64_t>(rng()) * n;
    if (static_cast<uint32_t>(m) < n) {
        const uint32_t t = (0u - n) % n;
        while (static_cast<uint32_t>(m) < t)
            m = static_cast<uint64_t>(rng()) * n;
    }
    return static_cast<uint32_t>(m >> 32);
}

// A uniform double in [0, 1): 27 + 26 bits of two outputs make a 53-bit integer, times 2^-53 (as Python's
// random.random() does, so the values can be checked there).
inline double PortableUniform(std::mt19937 &rng) {
    const uint64_t a = rng() >> 5;
    const uint64_t b = rng() >> 6;
    return static_cast<double>((a << 26) | b) * (1.0 / 9007199254740992.0);
}

// A uniform double in [lo, hi).
inline double PortableUniform(std::mt19937 &rng, double lo, double hi) {
    return lo + (hi - lo) * PortableUniform(rng);
}

// A normal draw, one per two uniforms (1 - u is in (0, 1], so the logarithm is finite).
// Following Box & Muller (1958) Ann. Math. Statist. 29, 610-611
inline double PortableNormal(std::mt19937 &rng, double mean, double sigma) {
    const double u1 = PortableUniform(rng);
    const double u2 = PortableUniform(rng);
    return mean + sigma * std::sqrt(-2.0 * std::log(1.0 - u1)) * std::cos(2.0 * PI * u2);
}
