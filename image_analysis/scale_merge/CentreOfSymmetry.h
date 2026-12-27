// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <vector>

#include "../../common/Reflection.h"
#include "gemmi/symmetry.hpp"

// Whether the intensity distribution says the crystal has a centre of symmetry. Asked only where the
// absences cannot say it: two groups predicting exactly the same absences in the same Laue class, one
// centrosymmetric and one not (C2/c and Cc, Pnma and Pna2_1). Friedel's law hides the centre from the
// merged intensities' SYMMETRY, but not from their DISTRIBUTION: a centric structure factor is real,
// so its intensity follows a different law from an acentric one's.
//
// Read on the GENERAL reflections - those no operator of the Laue class other than the identity maps
// to themselves. They are centric exactly when the crystal is centrosymmetric, whichever of the two
// groups is right. The CONTROL is the reflections a proper rotation maps to their Friedel mate: those
// are centric in both groups, so they have to read centric here, or the statistic is not working.
//
// Each statistic is placed between what the same reflections would read if they were acentric and if
// they were centric, simulated with the shell means and the measured sigmas of these very reflections:
// f = 0 reads acentric, f = 1 centric. That calibration is what makes the statistics usable on noisy
// data, where the noise pulls every statistic away from its textbook value.
struct CentreStatistic {
    double measured = 0.0;
    double acentric = 0.0;   // the same statistic on simulated acentric intensities with these sigmas
    double centric = 0.0;    // ...and on simulated centric ones
    double f = 0.0;          // (measured - acentric) / (centric - acentric)
};

struct CentreOfSymmetryResult {
    int n_general = 0;             // general reflections read (after the resolution cut)
    int n_control = 0;             // control reflections read
    int l_pairs = 0;               // L-test pairs among the general reflections
    double d_min_A = 0.0;          // where <I/sigma> first fell below 3
    CentreStatistic mean_abs_e2_minus_1;   // <|E^2-1|>: 0.736 acentric, 0.968 centric
    CentreStatistic n_z_01;                // N(0.1), the fraction with E^2 < 0.1: 0.095 acentric, 0.248 centric
    CentreStatistic mean_abs_l;            // <|L|>: 0.5 acentric, 2/pi centric
    CentreStatistic control_mean_abs_e2_minus_1;
    // The statistics can be read at all: enough reflections and pairs, every reading inside the range a
    // Wilson population can produce, and the control centric. A reading beyond centric is not "very
    // centric" - it is a structure the statistics do not describe (a few heavy atoms on special
    // positions read hypercentric), and it says nothing either way.
    bool applicable = false;
    // ...and they read acentric, all three of them.
    bool reads_acentric = false;
};

// `merged` is a merge in any group of the Laue class of `space_group` (P1 included); it is folded onto
// that Laue class here. Reflections `space_group` extinguishes are left out.
CentreOfSymmetryResult AnalyzeCentreOfSymmetry(const std::vector<MergedReflection>& merged,
                                               const gemmi::SpaceGroup& space_group, size_t nthreads = 1);
