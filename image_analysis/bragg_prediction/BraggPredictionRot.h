// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "BraggPrediction.h"

class BraggPredictionRot : public BraggPrediction {
public:
    explicit BraggPredictionRot(int max_reflections = kPredictionCapacity) : BraggPrediction(max_reflections) {}

    int Calc(const DiffractionExperiment &experiment,
        const CrystalLattice &lattice,
        const BraggPredictionSettings &settings) override;
protected:
    // Walk every l of every column rather than only those that can pass the phi test - for the test
    // that checks the two give the same reflections.
    bool enumerate_full_box = false;
};
