// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>

#include "gemmi/model.hpp"

#include "../common/Logger.h"
#include "../image_analysis/structure_refinement/Refinement.h"
#include "../writer/RugnuxReflectionFile.h"

// rugnux --mode refine: a model refined against merged structure factors it is given, nothing processed. The
// reflections and the model come in parsed (RugnuxReflectionFile.h, RugnuxModelFile.h); the refinement and what
// had to be made of the input to run it go out. No file is read or written here.
struct RefineOnlyResult {
    RefinementResult refinement;
    std::string space_group;         // the data's, which the model is refined in
    double wavelength_A = 0;         // the file's, or 1 A where it states none
    bool french_wilson = false;      // amplitudes made here from the file's intensities
    bool free_flags_generated = false;   // the file has no free set: one was drawn here (AssignRfreeFlags)
    // Where the file's free flags are classes (0-19), the class taken as the test set and what chose it (ChooseFreeClass
    // in RugnuxRefine.cpp): "STATUS" the file's own mark, "REMARK3_COUNT" the class whose count the model file
    // records and that the model fits worst, "WORST_FIT" the class the model fits worst. -1 / empty: not classes.
    int free_class = -1;
    std::string free_set_source;
    int reflections = 0;             // amplitudes refined against, after the resolution limit
    int free_reflections = 0;
    double d_min_limit = 0;          // the limit asked for (0: none)
    bool score_only = false;         // the model only scored (RefinementSettings::score_only)
};

// `data` as parsed; `d_min_limit`: leave out reflections finer than this (0: keep all).
RefineOnlyResult RunRefineOnly(RugnuxReflections data, const gemmi::Structure &model, double d_min_limit,
                               const RefinementSettings &settings, Logger &logger);
