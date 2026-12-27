// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "PanelBoxes.h"

std::vector<PanelBox> PanelBoxes(const DetectorModules &modules, int64_t width, int64_t height) {
    if (modules.empty())
        return {PanelBox{0, 0, static_cast<int32_t>(width), static_cast<int32_t>(height), -1}};
    std::vector<PanelBox> out;
    for (size_t p = 0; p < modules.size(); p++) {
        const DetectorModule &m = modules[p];
        out.push_back(PanelBox{static_cast<int32_t>(m.x0), static_cast<int32_t>(m.y0),
                               static_cast<int32_t>(m.x0 + m.width), static_cast<int32_t>(m.y0 + m.height),
                               static_cast<int32_t>(p)});
    }
    return out;
}
