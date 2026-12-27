// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <vector>
#include "Coord.h"
#include "DetectorModuleGeometry.h"

class DetectorGeometry {
public:
    [[nodiscard]] virtual int64_t GetModulesNum() const = 0;
    [[nodiscard]] virtual int64_t GetWidth(bool geom_transformed) const = 0;
    [[nodiscard]] virtual int64_t GetHeight(bool geom_transformed) const = 0;
    [[nodiscard]] virtual int64_t GetPixel0(int64_t module_number, bool geom_transformed) const = 0;
    [[nodiscard]] virtual int64_t GetX0(int64_t module_number) const = 0;
    [[nodiscard]] virtual int64_t GetY0(int64_t module_number) const = 0;
    [[nodiscard]] virtual int64_t GetFastDirectionStep(int64_t module_number) const = 0;
    [[nodiscard]] virtual int64_t GetSlowDirectionStep(int64_t module_number) const = 0;
    [[nodiscard]] virtual Coord GetFastDirection(int64_t module_number) const = 0;
    [[nodiscard]] virtual Coord GetSlowDirection(int64_t module_number) const = 0;
};
