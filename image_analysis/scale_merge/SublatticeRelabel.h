// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <array>
#include <cstdint>
#include <optional>
#include <vector>

#include "../../common/CrystalLattice.h"
#include "../../common/IndexingSettings.h"
#include "../../common/UnitCell.h"
#include "../IntegrationOutcome.h"

// A still indexed on few spots is often given a lattice that explains them just as well as the true
// one: an axis multiple (a supercell, whose reciprocal lattice holds every true node plus nodes in
// between) or the true lattice in another setting. Such a frame's cell is not close to the run's cell,
// so the merge leaves it out, although its reflections at the true nodes are as good as any.
//
// FindSublatticeBases looks for the run's reciprocal lattice inside the frame's: integer combinations
// of the frame's reciprocal axes whose metric (all three lengths and three angles) is the reference
// cell's, within the merge's own cell tolerances. Each is returned as the integer matrix M with
// (a*, b*, c*)_reference = M (a*, b*, c*)_frame, right-handed.
std::vector<std::array<std::array<int, 3>, 3>> FindSublatticeBases(const CrystalLattice &frame,
                                                                   const UnitCell &reference,
                                                                   const IndexingSettings &settings);

// A frame's cell described on the reference's axes, when its lattice contains the reference (the
// reference in another setting, or an axis multiple of it): the cell the frame has once it is put on the
// reference. Empty where the lattice does not contain it.
std::optional<UnitCell> CellOnReference(const UnitCell &cell, const UnitCell &reference,
                                        const IndexingSettings &settings);

struct SublatticeRelabelResult {
    size_t frames = 0;            // frames put on the reference cell
    size_t reflections_kept = 0;  // reflections of those frames at nodes of the reference lattice
    size_t reflections_dropped = 0;
    double kept_i_sigma = 0.0;     // mean I/sigma of the reflections kept
    double dropped_i_sigma = 0.0;  // and of those dropped (between the nodes, or finer than the run reaches)
};

// For every frame whose cell is not close to the reference but whose lattice contains it: re-derive its
// reflection indices on the reference axes - of several ways to place the reference in its lattice, the
// one with the strongest mean I/sigma at its nodes - drop the reflections that are not reference nodes
// or are finer than any frame on the reference cell reaches, and give the frame the reference basis in
// its own orientation.
SublatticeRelabelResult RelabelOnSublattice(std::vector<IntegrationOutcome> &outcomes,
                                            const UnitCell &reference,
                                            const IndexingSettings &settings,
                                            size_t nthreads = 1);

// One frame's spots as its own lattice indexes them: the Miller indices of those on it, and how many of its
// spots are not on it.
struct FrameSpotIndices {
    // Sixteen bits an index, as Reflection: a run keeps these for every frame to its end, carved from its
    // frames' reflection arena (IndexAndRefine), so they are in files where the reflections are (SpillTo).
    std::vector<std::array<int16_t, 3>, ArenaAllocator<std::array<int16_t, 3>>> hkl;
    int64_t off_lattice = 0;
};

struct SubLatticeTest {
    int index = 0;                       // the best sub-lattice's index p, 0 where nothing was tested
    std::array<int, 3> translation{};    // and its translation (u,v,w)/p on the frames' axes
    int64_t spots = 0;                   // the frames' spots on their lattices
    int64_t dropped = 0;                 // of them, on the nodes the sub-lattice drops
    double chance = 0.0;                 // what the spots off the lattices put there by chance
    bool adopt = false;
};

// Whether the frames, all indexed on one cell in one setting, were indexed on a supercell of the crystal's:
// of that cell's sub-lattices of prime index 2, 3, 5 and 7, the one whose dropped nodes hold the fewest of the
// frames' spots, adopted where they hold no more than chance.
SubLatticeTest TestSubLattices(const std::vector<const FrameSpotIndices *> &frames, float indexing_tolerance,
                               size_t nthreads = 1);

// The cell of the sub-lattice that adds the translation (u,v,w)/index to the cell's lattice, Niggli-reduced.
UnitCell SubLatticeCell(const UnitCell &cell, const std::array<int, 3> &translation, int index);
