// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <optional>
#include <string>

#include "DetectorModules.h"

// A module geometry opened from a file of its own (a CrystFEL .geom, an NXmx file with module groups, a
// module placement file) and kept for the data files opened after it. Whether it goes onto a data file is
// decided by what that file holds, never by its name:
//   - the geometry has to describe the file's frames: at least two modules, each inside the image;
//   - once it has been used on a file, it goes only onto images of that size;
//   - a file that states a layout of its own - modules placed other than as the image has them - keeps it,
//     unless the user puts the geometry on it; files stating that same layout then take the geometry too.
// A geometry that is not used on a file stays held for the next one.

// Why a module table does not describe a width x height image, in words for the user; empty where it does.
std::string ModulesMisfit(const DetectorModules &modules, int64_t width, int64_t height);

// The same boxes at the same places, within the tolerance of DetectorModules::Moved.
bool SameModules(const DetectorModules &a, const DetectorModules &b);

class ModuleGeometryHold {
    // The image the geometry was last used on: its size, and the modules the file itself stated
    struct Target {
        int64_t width, height;
        DetectorModules own;
    };
    std::optional<Target> target_;
public:
    enum class Use { Applied, FileOwn, Misfit };
    struct Decision {
        Use use;
        std::string reason;   // why not, for the user; empty when applied
    };

    // For a file just opened. `geometry`: the held geometry's modules on this file's image; `own`: the
    // modules the file itself states.
    Decision Offer(const DetectorModules &geometry, const DetectorModules &own, int64_t width, int64_t height);
    // The user puts the geometry on the open file: only a geometry that does not describe its frames is refused.
    Decision Put(const DetectorModules &geometry, const DetectorModules &own, int64_t width, int64_t height);
    // Another geometry, or none: nothing is known of where it belongs.
    void Clear();
};
