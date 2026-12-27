// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ModuleGeometryHold.h"

#include <cmath>

#include "Definitions.h"

std::string ModulesMisfit(const DetectorModules &modules, int64_t width, int64_t height) {
    if (modules.size() < 2)
        return "it describes fewer than two modules";
    for (const auto &m: modules.Get())
        if (m.x0 < 0 || m.y0 < 0 || m.x0 + m.width > width || m.y0 + m.height > height)
            return "its module at (" + std::to_string(m.x0) + ", " + std::to_string(m.y0) + "), "
                   + std::to_string(m.width) + " x " + std::to_string(m.height) + " pixels, lies outside the "
                   + std::to_string(width) + " x " + std::to_string(height) + " image";
    return "";
}

bool SameModules(const DetectorModules &a, const DetectorModules &b) {
    constexpr double tolerance = 1e-3;   // as DetectorModules::Moved
    if (a.size() != b.size())
        return false;
    for (size_t i = 0; i < a.size(); i++) {
        const DetectorModule &p = a[i], &q = b[i];
        if (p.x0 != q.x0 || p.y0 != q.y0 || p.width != q.width || p.height != q.height
            || std::fabs(p.ox - q.ox) > tolerance || std::fabs(p.oy - q.oy) > tolerance
            || std::fabs(p.fx - q.fx) > tolerance / CONVERTED_MODULE_COLS
            || std::fabs(p.fy - q.fy) > tolerance / CONVERTED_MODULE_COLS
            || std::fabs(p.sx - q.sx) > tolerance / CONVERTED_MODULE_COLS
            || std::fabs(p.sy - q.sy) > tolerance / CONVERTED_MODULE_COLS)
            return false;
    }
    return true;
}

ModuleGeometryHold::Decision ModuleGeometryHold::Offer(const DetectorModules &geometry, const DetectorModules &own,
                                                       int64_t width, int64_t height) {
    if (const std::string misfit = ModulesMisfit(geometry, width, height); !misfit.empty())
        return {Use::Misfit, misfit};
    if (target_ && (target_->width != width || target_->height != height))
        return {Use::Misfit, "it was used on a " + std::to_string(target_->width) + " x "
                             + std::to_string(target_->height) + " image, this one is "
                             + std::to_string(width) + " x " + std::to_string(height)};
    if (own.Moved() && !(target_ && SameModules(own, target_->own)))
        return {Use::FileOwn, "the file states its own module layout"};
    if (!target_)
        target_ = Target{width, height, own};
    return {Use::Applied, ""};
}

ModuleGeometryHold::Decision ModuleGeometryHold::Put(const DetectorModules &geometry, const DetectorModules &own,
                                                     int64_t width, int64_t height) {
    if (const std::string misfit = ModulesMisfit(geometry, width, height); !misfit.empty())
        return {Use::Misfit, misfit};
    target_ = Target{width, height, own};
    return {Use::Applied, ""};
}

void ModuleGeometryHold::Clear() {
    target_.reset();
}
