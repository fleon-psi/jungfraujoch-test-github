// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "SpotToSave.h"

Coord SpotToSave::ReciprocalCoord(const DiffractionGeometry &geom) const {
    return geom.DetectorToRecip(x, y);
}