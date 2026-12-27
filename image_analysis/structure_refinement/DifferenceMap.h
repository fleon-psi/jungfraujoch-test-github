// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>
#include <vector>

#include <gemmi/model.hpp>

#include "../../common/MtzTable.h"
#include "../../common/Reflection.h"

// The isomorphous difference map of two merges of one crystal form - a light and a reference (dark) group of a split
// run: F(light) - F(reference) on the reflections both hold, F(light) scaled to F(reference) shell by shell, on the
// phases of the reference model's Fc. Following Henderson & Moffat (1971) Acta Cryst. B27, 1414-1420
//
// Both merges are on the same indices and are read on the reference's cell: a map in the reference's fractional
// coordinates. An anomalous merge (-A) enters as the inverse-variance Friedel mean of its Bijvoet mates.
struct DifferencePeak {
    gemmi::Position pos;               // Cartesian, the copy nearest the model
    double sigma = 0.0;                // the peak's height, in map sigma; negative for a trough
    std::string nearest_atom;          // the model's atom nearest to it, e.g. "SG CYS A7"
    double nearest_atom_distance = 0.0;
};

struct DifferenceMapResult {
    size_t reflections = 0;            // common to both merges
    double d_min = 0.0;                // A, the finest of them
    double r_iso = 0.0;                // sum |F_light - F_ref| / sum F_ref, after the scaling
    std::vector<DifferencePeak> positive, negative;   // strongest first
    MtzTable coefficients;             // DELFWT/PHDELWT, the scaled F_light and F_ref
};

// `reference_maps` is a model's maps table of the reference merge (ModelMaps::coefficients): its PHIC gives the phases,
// its cell and space group the map's; `model` is that model, for the atoms nearest the peaks.
DifferenceMapResult IsomorphousDifferenceMap(const std::vector<MergedReflection> &light,
                                             const std::vector<MergedReflection> &reference,
                                             const MtzTable &reference_maps, const gemmi::Structure &model,
                                             float wavelength_A);
