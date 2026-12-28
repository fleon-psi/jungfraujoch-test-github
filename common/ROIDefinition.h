// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// Copyright (2019-2024) Paul Scherrer Institute

#pragma once

#include <vector>
#include "ROIBox.h"
#include "ROICircle.h"
#include "ROIAzimuthal.h"

struct ROIDefinition {
    std::vector<ROIBox> boxes;
    std::vector<ROICircle> circles;
    std::vector<ROIAzimuthal> azimuthal;

    // Each name becomes a group of the HDF5 file: throws if one is empty, has a slash, or is used twice
    void CheckNames() const;
};
