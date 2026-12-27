// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

#include "../common/CrystalLattice.h"
#include "../common/GoniometerAxis.h"

// Stills read from rotation wedges (--force-still). Each frame is indexed on its own, as a still; a frame
// too weak to index alone - late in a wedge, mostly - is still a frame of the crystal its neighbours indexed,
// turned by the spindle. So a frame that did not index starts from its nearest indexed neighbour's lattice in
// the same wedge, turned by the spindle through the angle between them, and is refined and accepted from
// there as a lattice the indexer found (IndexAndRefine::SetLatticeSeed). The wedges come from the data - the
// inputs and where the angle goes back (JFJochReaderDataset::spindle_wedge) - and a still that never turned
// has none, so true stills are untouched.

// The processing order of a stills pass: one group per wedge, its frames (pass ordinals) in order, and a
// group of one for every frame outside a wedge (-1). `wedge_of_ordinal` is each ordinal's wedge. A long wedge
// is cut into groups of at most `max_group` frames, so that a whole sweep read as stills still spreads over
// the workers.
std::vector<std::vector<int>> StillsWedgeGroups(const std::vector<int32_t> &wedge_of_ordinal, size_t max_group = 32);

// The lattice of a frame at `from_deg` turned by the spindle to `to_deg`; `sign` -1 turns it the other way, for
// a spindle whose sense the file has backwards.
CrystalLattice TurnLattice(const CrystalLattice &lattice, const GoniometerAxis &spindle, float from_deg,
                           float to_deg, int sign = 1);

// The sense the spindle turns the wedge's lattices in, voted on its indexed neighbours (consecutive frames
// both with a lattice): +1 where turning one onto the other by +1 fits better more often, else -1; +1 with
// no pair to vote. `lattice` and `angle_deg` per frame of the wedge.
int WedgeSpindleSign(const std::vector<std::optional<CrystalLattice>> &lattice,
                     const std::vector<float> &angle_deg, const GoniometerAxis &spindle);

// Every frame of a wedge without a lattice, in order, is analysed again (`reanalyse(i, seed)`, which returns
// the frame's lattice where it now indexes) from its nearest frame with one - the earlier one on a tie - turned
// to its angle. A frame that indexes this way seeds the frames after it. Returns how many did.
size_t SeedWedge(std::vector<std::optional<CrystalLattice>> &lattice, const std::vector<float> &angle_deg,
                 const GoniometerAxis &spindle,
                 const std::function<std::optional<CrystalLattice>(size_t, const CrystalLattice &)> &reanalyse);
