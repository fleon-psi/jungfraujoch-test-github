// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "../../common/CrystalLattice.h"
#include <gemmi/symmetry.hpp>
#include <functional>
#include <optional>

struct LePageResult {
    CrystalLattice primitive_reduced;
    CrystalLattice conventional;
    gemmi::CrystalSystem system = gemmi::CrystalSystem::Triclinic;
    char centering = 'P';
    gemmi::Mat33 reindex = gemmi::Mat33(1, 0, 0, 0, 1, 0, 0, 0, 1);
    double max_obliquity_deg = 0;   // largest Le Page delta among the operators kept
    int n_operators = 1;            // order of the metric rotation group
};

// How far a two-fold may sit from exact and still count. Le Page's obliquity is the angle between a
// direct-space axis and its reciprocal partner, so it measures the same deviation whatever basis the
// lattice arrives in - unlike a relative length tolerance plus an angle tolerance, which measure
// different things in different presentations of the same lattice. One degree is the middle of the
// band over which the answer is stable, and it is the same bound the run's metric-symmetry note is
// stated at, so the program has one notion of "the metric carries more symmetry than the group":
// everything that note reports has been offered to the intensities.
constexpr double LATTICE_MAX_OBLIQUITY_DEG = 1.0;

// A filter on the two-folds the metric offers, called once per candidate with its Miller-index
// matrix EXPRESSED IN THE BASIS OF THE LATTICE HANDED IN - not in the Niggli-reduced basis the search
// runs in - so a caller whose reflections are indexed on that lattice can score the operator on them
// without knowing anything about the reduction done inside. An empty filter keeps every two-fold.
using LePageOperatorFilter = std::function<bool(const gemmi::Mat33 &)>;

// The Bravais lattice of L, built from the metric symmetry OPERATORS: Le Page's two-fold search
// (gemmi/twin.hpp) gives the rotation group of the reduced primitive cell, and the conventional
// axes are then the shortest lattice vectors along that group's symmetry directions. Returns
// nothing when the operators do not close into a lattice rotation group - never a guess.
// With a filter, the answer is the largest sub-lattice whose two-folds the filter keeps: every
// order-2 element of the group it returns has been offered to the filter and accepted.
std::optional<LePageResult> LePageLattice(const CrystalLattice &L,
                                          double max_obliquity_deg = LATTICE_MAX_OBLIQUITY_DEG,
                                          const LePageOperatorFilter &keep_operator = {});
