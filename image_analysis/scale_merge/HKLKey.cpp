// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <cmath>

#include "HKLKey.h"
#include "gemmi/symmetry.hpp"

uint64_t HKLKey::pack() const {
    constexpr int bits = 21;
    constexpr int bias = 1 << (bits - 1); // 1,048,576
    constexpr int max_value = bias - 1;
    constexpr int min_value = -bias;
    constexpr std::uint64_t mask = (1ULL << bits) - 1ULL;

    if (h < min_value || h > max_value ||
        k < min_value || k > max_value ||
        l < min_value || l > max_value) {
        throw std::out_of_range("HKL index outside packable range");
        }

    const std::uint64_t hh = static_cast<std::uint64_t>(h + bias) & mask;
    const std::uint64_t kk = static_cast<std::uint64_t>(k + bias) & mask;
    const std::uint64_t ll = static_cast<std::uint64_t>(l + bias) & mask;

    return (hh << 1) | (kk << (bits + 1)) | (ll << (2 * bits + 1)) | (plus ? 1ULL : 0ULL);
}

HKLKey HKLKey::unpack(uint64_t packed) {
    constexpr int bits = 21;
    constexpr int bias = 1 << (bits - 1);
    constexpr std::uint64_t mask = (1ULL << bits) - 1ULL;
    return HKLKey{static_cast<int>((packed >> 1) & mask) - bias,
                  static_cast<int>((packed >> (bits + 1)) & mask) - bias,
                  static_cast<int>((packed >> (2 * bits + 1)) & mask) - bias,
                  (packed & 1ULL) != 0};
}

HKLKeyGenerator::HKLKeyGenerator(bool merge_friedel, const gemmi::SpaceGroup &sg)
    : merge_friedel(merge_friedel),
      sg(sg),
      ops(sg.operations()),
      asu(&sg) {
}

HKLKey HKLKeyGenerator::operator()(const MergedReflection &r) const {
    return operator()(r.h, r.k, r.l);
}

HKLKey HKLKeyGenerator::operator()(const Reflection &r) const {
    return operator()(r.h, r.k, r.l);
}

HKLKey HKLKeyGenerator::operator()(const StillReflection &r) const {
    return operator()(r.h, r.k, r.l);
}

HKLKey HKLKeyGenerator::operator()(int32_t h, int32_t k, int32_t l) const {
    HKLKey key{h, k, l, true};

    if (sg.number == 1) {
        const HKLKey neg{-h, -k, -l, true};
        if (std::tie(key.h, key.k, key.l) < std::tie(neg.h, neg.k, neg.l)) {
            key.h = -key.h;
            key.k = -key.k;
            key.l = -key.l;
            key.plus = merge_friedel;
        }
    } else {
        const gemmi::Op::Miller in{h, k, l};
        const auto [hkl, sign_plus] = asu.to_asu_sign(in, ops);

        key.h = hkl[0];
        key.k = hkl[1];
        key.l = hkl[2];
        key.plus = merge_friedel ? true : sign_plus;
    }
    return key;
}

bool HKLKeyGenerator::IsSystematicallyAbsent(int32_t h, int32_t k, int32_t l) const {
    return ops.is_systematically_absent(gemmi::Op::Miller{h, k, l});
}

bool HKLKeyGenerator::IsSystematicallyAbsent(const Reflection &r) const {
    return IsSystematicallyAbsent(r.h, r.k, r.l);
}

bool HKLKeyGenerator::IsSystematicallyAbsent(const StillReflection &r) const {
    return IsSystematicallyAbsent(r.h, r.k, r.l);
}

template <class R>
bool AcceptReflection(const R &r, std::optional<double> d_min_limit, std::optional<double> d_max_limit) {
    if (!std::isfinite(r.I) || r.overloaded)   // a saturated spot is not a measurement
        return false;
    if (!std::isfinite(r.d) || r.d <= 0.0f)
        return false;
    if (d_min_limit && r.d < d_min_limit)
        return false;
    if (d_max_limit && r.d > d_max_limit)
        return false;
    const float corr = Correction(r);
    if (!std::isfinite(corr) || corr == 0.0f)
        return false;
    if (!std::isfinite(r.sigma) || r.sigma <= 0.0)
        return false;
    // A background variance below zero is no measurement either. It is what a background region reading
    // below zero leaves - pixels that are not counting photons, such as a module whose pedestal is off on
    // that frame - and the sigma of such a reflection falls to its floor of a photon while its net intensity
    // reaches thousands: an observation a hundred times more trusted than any real one, which takes its
    // reflection over in every merge and drags every frame that sees that reflection towards a scale of 0.
    if (r.var_bkg < 0.0f)
        return false;
    return true;
}

template <class R>
bool AcceptReflection(const R &r, double d_min_limit, double d_max_limit) {
    if (!std::isfinite(r.I) || r.overloaded)   // a saturated spot is not a measurement
        return false;
    if (!std::isfinite(r.d) || r.d <= 0.0f)
        return false;
    if (d_min_limit > 0.0 && r.d < d_min_limit)
        return false;
    if (d_max_limit > 0.0 && r.d > d_max_limit)
        return false;
    const float corr = Correction(r);
    if (!std::isfinite(corr) || corr == 0.0f)
        return false;
    if (!std::isfinite(r.sigma) || r.sigma <= 0.0)
        return false;
    if (r.var_bkg < 0.0f)   // see above
        return false;
    return true;
}

template bool AcceptReflection(const Reflection &, std::optional<double>, std::optional<double>);
template bool AcceptReflection(const StillReflection &, std::optional<double>, std::optional<double>);
template bool AcceptReflection(const Reflection &, double, double);
template bool AcceptReflection(const StillReflection &, double, double);
