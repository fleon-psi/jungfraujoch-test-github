// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "../image_analysis/bragg_prediction/BraggPrediction.h"

// A large cell, and a frame that predicts more reflections than the prediction buffer starts with, on
// both the still and the rotation path. Shared by the CPU and the GPU cases.
namespace {
    DiffractionExperiment LargeCellExperiment() {
        DiffractionExperiment experiment(DetJF4M());
        experiment.DetectorDistance_mm(100.0).BeamX_pxl(1500.0).BeamY_pxl(1000.0)
            .IncidentEnergy_keV(12.0)
            .Goniometer(GoniometerAxis("omega", 0.0f, 1.0f, Coord(-1, 0, 0), {}));
        return experiment;
    }

    CrystalLattice LargeCell() {
        return CrystalLattice(Coord{150, 10, 0}, Coord{-10, 140, 5}, Coord{0, -5, 160});
    }

    BraggPredictionSettings LargeCellSettings() {
        return BraggPredictionSettings{
            .high_res_A = 1.6,
            .ewald_dist_cutoff = 0.004,
            .max_h = 95, .max_k = 90, .max_l = 100,
            .wedge_deg = 1.0f
        };
    }
}
