// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "DiffractionGeometry.h"

struct SpotToSave {
    float x = 0;
    float y = 0;
    float phi = 0;
    float intensity = 0;
    int64_t maxc = 0;
    int64_t lattice = -1; // -1 non indexed
    int64_t image = 0;
    int64_t h = 0, k = 0, l= 0;
    float d_A = 0.0;
    float dist_ewald_sphere = 0.0;
    bool ice_ring = false;
    bool indexed = false;
    int16_t panel = -1; // index into the experiment's DetectorModules; -1 = no panel table

    Coord ReciprocalCoord(const DiffractionGeometry &experiment) const;
};
