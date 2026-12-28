// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "gemmi/model.hpp"
#include "gemmi/symmetry.hpp"
#include "gemmi/unitcell.hpp"

#include "../../common/Reflection.h"   // MergedReflection

class Logger;

// --- putting the model in the data's description of the lattice ---------------------------------
//
// A model arrives in the cell its depositor chose and rugnux indexes in the cell its own reduction
// chose, and the two are often different descriptions of the SAME lattice: I-centred where the other
// is C-centred, unique axis c where the other took b, a cyclic permutation of an orthorhombic cell.
// The space-group NUMBER is identical in every one of those, so no comparison of numbers can see it,
// and re-fractionalizing straight across such a pair scrambles the model. The rigid body further
// down cannot undo it either - six parameters about a centroid are not a change of basis - so the
// run would otherwise report a placement R-free near 0.6 for data that are perfectly good.

// What was done to a model to describe it on the data's axes (PutModelInDataSetting).
struct ModelSetting {
    // Why the model's cell is not the data's lattice, naming both cells; empty where it is.
    std::string cell_mismatch;
    // The change of basis the model was put through, and the setting it was read in where it changed
    // (ModelValidationResult::change_of_basis_op and setting_as_read).
    gemmi::Op change_of_basis_op = gemmi::Op::identity();
    std::string setting_as_read;
    // The model was expanded into the data's lower group. `images`: the rotations that make its images; the
    // identity alone for a model as read.
    bool expanded = false;
    std::vector<gemmi::Mat33> images{gemmi::Mat33()};
    // Why a fit of the model as it stands would say nothing about it; empty where it would
    // (ModelValidationResult::fit_not_tested_reason).
    std::string fit_not_tested_reason;
};

// Put the model `st` of group `sg` on the axes of the data `merged` in `data_space_group` (null: P1), changing
// both. Scored, never asserted: the candidates are ranked by R on a coarse shell, and the identity is always
// among them, so a probe that finds nothing better than leaving the model where it is leaves it there. The
// ordinary isomorphous run - where the only operators mapping the cell are the identity and its own symmetry
// equivalents - collapses to a single candidate and never reaches the scoring at all. The model is not yet in
// the data's cell after it (RefractionalizeInto), unless it was expanded.
//
// An alternative indexing (`reindex_ops`) maps the cell onto itself too, but it is not a description of the
// lattice for the model to be moved into. Where the model and the data share a point group, it
// is left out here and the DATA are relabelled into the model's indexing by the probe further
// down instead - so that every dataset of one crystal form comes out in the model's convention,
// and their maps and reflection files can be compared directly. Moving the model would leave
// each dataset in whichever indexing its own run happened to pick.
ModelSetting PutModelInDataSetting(gemmi::Structure &st, const gemmi::SpaceGroup *&sg,
                                   const std::vector<MergedReflection> &merged, const gemmi::UnitCell &data_cell,
                                   const gemmi::SpaceGroup *data_space_group,
                                   const std::vector<gemmi::Op> &reindex_ops, double d_min, size_t nthreads,
                                   Logger &logger);

// Move a model into another cell by keeping its fractional coordinates. Correct only when the two
// cells describe the same axes in the same order, which is what PutModelInDataSetting is there to arrange.
void RefractionalizeInto(gemmi::Structure &st, const gemmi::UnitCell &target);

// A rotation of the lattice, given on fractional coordinates as a symmetry operator is, in Cartesian
// coordinates.
gemmi::Mat33 CartesianRotation(const gemmi::Op &op, const gemmi::UnitCell &cell);
