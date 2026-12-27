// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "Rugnux.h"
#include "../image_analysis/scale_merge/RotationScaleMerge.h"

// Analyses of a merge that --mode mx (Rugnux::ScaleMergeAndSymmetry) and --mode scale (rugnux_cli.cpp) both make
// after it, for the report and the statistics text.

// The angle in degrees between one rotation's axis and the goniometer axis, with the rotation's order;
// nullopt for the identity.
std::optional<std::pair<double, int>> AxisAngleToSpindle(const gemmi::Op &op, const CrystalLattice &lattice,
                                                         const Coord &spindle);

// How the crystal sat on the spindle (rotation): the closest symmetry axis and the unique reflections the mounting
// made unmeasurable at the merge's resolution, into `result` and `stats_text`; that fraction, where it was measured.
std::optional<double> SpindleAnalysis(const gemmi::SpaceGroup &sg, const CrystalLattice &lattice, const Coord &spindle,
                                      double wavelength_A, const std::vector<MergedReflection> &merged,
                                      ProcessResult &result, std::ostringstream &stats_text, Logger &logger);

// The warning where the cell a rotation run refined is not the cell given with -C: more than 1% in a length or 1 deg
// in an angle on the axes closest to the given cell's. Empty where the two agree.
std::string CellGivenDisagreement(const UnitCell &refined, const UnitCell &given);

// The indexing-ambiguity advisory and what each twin law of the lattice reads on the merge (twin_law_evidence).
// `ambiguity_reference`: the ambiguity was resolved per crystal (stills) against the data or a reference. Returns the
// warning paragraph as it went into `stats_text` (empty where there is none).
std::string IndexingAmbiguityAdvisory(const std::vector<MergedReflection> &merged, const UnitCell &cell,
                                      const gemmi::SpaceGroup &sg, bool ambiguity_reference, bool rotation,
                                      int nthreads, ProcessResult &result, std::ostringstream &stats_text,
                                      Logger &logger);

// The merged I and sigma the report plots: every n-th reflection, at most about 4000
std::vector<std::pair<float, float>> MergedISigmaSample(const std::vector<MergedReflection> &merged);

// The merge against a reference MTZ: its CC and matched fraction, and its free set inherited where it is the same
// crystal form on the same axes.
void MatchReferenceFreeFlags(std::vector<MergedReflection> &merged, const std::vector<MergedReflection> &reference,
                             bool reference_has_free_flags, const gemmi::SpaceGroup &sg, ProcessResult &result,
                             Logger &logger);

// Rotation: the radiation-damage report (per-image CC to the merge and mosaicity by dose) and the sweep-quality report,
// from the per-frame scales the merge wrote back onto `outcomes`.
void SweepReports(const std::vector<IntegrationOutcome> &outcomes, const MergeStatistics &statistics,
                  ProcessResult &result, Logger &logger);

// The cell's e.s.d.s (CellEsd.h), in the log
void LogCellEsd(const CellEsd &e, Logger &logger);

// What a rotation merge leaves in the report: its error model, resolution fits, scaling convergence and sweep segments,
// and, for the merge that is written (not `for_search`), the ice rings' verdicts and the ice in its intensities.
void RecordRotationMerge(const std::string &label, bool for_search, const RotationScaleMerge::Result &r,
                         ProcessResult &result, Logger &logger);

// Rotation: the per-frame sigma_M the merge wrote back onto `outcomes`, its median and 10th/90th percentiles
void MosaicitySummary(const std::vector<IntegrationOutcome> &outcomes, ProcessResult &result);
