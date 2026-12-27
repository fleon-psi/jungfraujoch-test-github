// SPDX-FileCopyrightText: 2025 Paul Scherrer Institute
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <ostream>
#include <string>
#include <vector>

#include "../common/Reflection.h"
#include "../common/UnitCell.h"
#include "../common/DiffractionExperiment.h"
#include "../common/MtzTable.h"
#include "IntegrationOutcome.h"
#include "scale_merge/Merge.h"
#include "../common/StillsRunWidth.h"

struct MergeStatistics;
struct TwinningAnalysisResult;
struct CellEsd;   // geom_refinement/CellEsd.h

// The error model as it is reported, already formatted. `isa` is the whole-range 1/sqrt(a*b), the
// same quantity XDS's ISa denotes, so a file written here is directly comparable with a CORRECT.LP;
// `isa_asymptotic` is the strong-reflection tier, which only the rotation path has. `a` and `b` are
// in XDS's convention, sigma^2 = a*(sigma0^2 + b*I^2), and `c` is the stills partiality term in the same
// convention, sigma^2 = a*(sigma0^2 + b*I^2 + c*((1-p)/p)^2*I^2). Empty strings are written as unknown.
// A stills merge writes no ISa (MergeStatistics::stills).
struct ErrorModelReport {
    std::string isa;
    std::string isa_asymptotic;
    std::string a;
    std::string b;
    std::string c;
};

// What the reflection files record about where they came from, beyond the experiment itself and the
// Rugnux version and commit: the MTZ HISTORY records and the mmCIF's _software and
// _jfjoch_provenance. Empty strings are left out.
struct OutputProvenance {
    std::string command_line;
    std::string input_file;        // the input as found on disk, absolute
    std::string input_identity;    // a cheap identifier of it: size and modification time
    std::string collection_date;   // as the input states it (NXmx /entry/start_time), ISO-8601
    std::string jfjoch_release;    // the Jungfraujoch that collected the input, empty when another program did
};

// An e.s.d. below this is a parameter the symmetry fixes: written "." in the mmCIF.
constexpr double CELL_ESD_FIXED = 1e-9;

// The merged reflections, their statistics and the experiment, as one PDBx/mmCIF data block.
// nthreads: workers for the per-reflection row formatting, which is the bulk of the file.
// cell_esd: the cell's e.s.d.s (_cell.*_esd, _cell_measurement), where there are any.
void WriteMmcifReflections(const std::vector<MergedReflection> &reflections,
                           const UnitCell &unitCell,
                           const DiffractionExperiment &experiment,
                           const MergeStatistics &statistics,
                           const ErrorModelReport &error_model,
                           const TwinningAnalysisResult &twinning,
                           const OutputProvenance &provenance,
                           const std::string &filename,
                           size_t nthreads,
                           const CellEsd *cell_esd = nullptr);

// The merged MTZ: H K L IMEAN SIGIMEAN [I(+) SIGI(+) I(-) SIGI(-)] F SIGF [F(+) SIGF(+) F(-) SIGF(-)]
// FreeR_flag, one row per unique reflection in the CCP4 anomalous layout, the bracketed columns only where
// the merge kept a Bijvoet split; with the HISTORY records saying where it came from. WriteMtzReflections
// writes it (WriteMtz, writer/WriteRugnuxFiles.h).
MtzTable MergedMtzTable(const std::vector<MergedReflection> &reflections,
                        const UnitCell &unitCell,
                        const DiffractionExperiment &experiment,
                        const OutputProvenance &provenance);

void WriteMtzReflections(const std::vector<MergedReflection> &reflections,
                         const UnitCell &unitCell,
                         const DiffractionExperiment &experiment,
                         const OutputProvenance &provenance,
                         const std::string &filename);

// SHELX HKLF-4 text file, FORMAT(3I4,2F8.2) h k l I sigma(I), scaled so the largest value fits the
// field, ended by a 0 0 0 record. nthreads: workers for the row formatting, as for the mmCIF.
// Merged reflections, Bijvoet mates as separate records (the stills output).
void WriteShelxHklReflections(const std::vector<MergedReflection> &reflections,
                              const DiffractionExperiment &experiment,
                              const std::string &filename,
                              size_t nthreads);
// Unmerged scaled fulls, one record each at its measured index (the rotation output).
void WriteShelxHklReflections(const std::vector<ScaledFull> &fulls,
                              const std::string &filename,
                              size_t nthreads);

// CrystFEL's name for the point group reflections merged in `sg` are listed in (the Symmetry: line of
// its reflection lists): the Laue class where Friedel mates are merged, the point group otherwise, with
// the unique axis of a monoclinic setting and the hexagonal or rhombohedral axes of a trigonal one.
std::string CrystfelPointGroup(const gemmi::SpaceGroup &sg, bool merge_friedel);

// The stills merge as CrystFEL reflection lists, as partialator writes them: `filename` holds the
// merge, `filename`1 and `filename`2 the merges of the two halves the frames were dealt into whole
// (the half-sets of R_split and the serial CC1/2). Each row is h k l I phase sigma(I) nmeas, the phase
// "-", one per merged reflection (per Bijvoet mate where the mates are kept apart); a reflection a half
// did not measure is left out of that half.
void WriteCrystfelReflections(const std::vector<MergedReflection> &reflections,
                              const DiffractionExperiment &experiment,
                              const std::string &filename);

// The SHELX instruction file to go with the .hkl: TITL, CELL (at the wavelength), ZERR (e.s.d.s 0 where
// they are not known), LATT, SYMM, a placeholder SFAC/UNIT, TEMP where the file records the sample
// temperature, HKLF 4, END, no line over 80 characters -
// what SHELXT reads, and what SHELXL's CIF takes the cell and its e.s.d.s from.
void WriteShelxIns(const UnitCell &cell, const CellEsd *esd, const DiffractionExperiment &experiment,
                   const std::string &title, const std::string &filename);

// Unmerged observations in the column and batch-header layout POINTLESS writes: aimless, pointless,
// careless and iotbx.merging_statistics all read that layout. H K L are the ASU indices and M/ISYM
// recovers the index the reflection was measured at (which is what careless needs to see the crystal
// frame) and says whether the observation is a partial.
// sum_partials: add the partials of each rocking event into one full, written at the batch of the
// event's centroid with the summed rocking-curve fraction in FRACTIONCALC - the plain sum every
// rotation program writes, over the events the combine would assemble (--min-partiality). False
// writes one row per integrated box instead, flagged as partials for the reading program to sum.
// Stills have no rocking events and are unaffected either way; only the crystals on unitCell are written.
// The intensities carry the deterministic per-reflection corrections and nothing else - Lorentz
// and polarization in LP, the sensor's angle-dependent efficiency in QE, and the attenuation of the
// flight-path medium in FLIGHT - so raw counts are I / LP * QE * FLIGHT (a stills run's file carries their
// product alone, as CORR). The partiality and the per-image scale are left for the reading program to fit.
// Given the merge's scaled fulls (rotation, summed partials), the file holds the merge's observations
// instead, as a scaling program's unmerged output does: one row for each full the merge kept, and none for
// one it rejected or cut, with its scaled I, the sigma the merge weighted it by and the batch it took its
// scale from; the columns beside them describe the rocking event it was summed from.
// The file is streamed to `out` as it is made, a window of at most window_bytes of its rows at a time - a
// serial run has hundreds of millions of rows, and the table of them all would be as large as the observations
// they come from - and the batch headers written are returned (a joint merge of several sweeps reads them).
// Each window is one more pass over the outcomes (a stills run's window: StillsUnmergedMtzWindow).
// scaled_fulls: the merge's, on the indices the outcomes carry (see above); null or empty writes the unscaled
// events. More rows than MTZ_MAX_ROWS throw std::length_error (UnmergedMtzRefusal) before anything is written.
constexpr size_t UNMERGED_MTZ_WINDOW_BYTES = size_t(256) << 20;
std::vector<MtzTable::Batch> WriteUnmergedMtz(const std::vector<IntegrationOutcome> &outcomes,
                                              const UnitCell &unitCell,
                                              const DiffractionExperiment &experiment,
                                              bool sum_partials,
                                              const OutputProvenance &provenance,
                                              size_t nthreads,
                                              const std::vector<ScaledFull> *scaled_fulls,
                                              std::ostream &out,
                                              size_t window_bytes = UNMERGED_MTZ_WINDOW_BYTES);
// The rows an MTZ file can hold: its header counts them in a 32-bit integer.
constexpr size_t MTZ_MAX_ROWS = 2147483647;
// The rows WriteUnmergedMtz writes of a stills run's outcomes, counted without making them: a caller checks
// them against MTZ_MAX_ROWS before it opens the file.
size_t StillsUnmergedMtzRows(const std::vector<IntegrationOutcome> &outcomes,
                             const UnitCell &unitCell,
                             const DiffractionExperiment &experiment,
                             size_t nthreads);
// What a run says where the unmerged MTZ would have `rows` rows, more than MTZ_MAX_ROWS.
std::string UnmergedMtzRefusal(size_t rows);
// The window_bytes a stills run's unmerged MTZ of `rows` rows is written in. Where the observations are kept in
// files, the plan's window (ObservationSpill): every window reads them back. Otherwise a sixteenth of the file,
// and at least UNMERGED_MTZ_WINDOW_BYTES: at most 16 passes over the observations however many there are, while
// the rows held at once stay a small part of the observations the run holds anyway.
size_t StillsUnmergedMtzWindow(size_t rows, const ObservationSpill &spill);
// The same, into the file `filename`.
std::vector<MtzTable::Batch> WriteUnmergedMtzReflections(const std::vector<IntegrationOutcome> &outcomes,
                                                         const UnitCell &unitCell,
                                                         const DiffractionExperiment &experiment,
                                                         bool sum_partials,
                                                         const OutputProvenance &provenance,
                                                         const std::string &filename,
                                                         size_t nthreads = 1,
                                                         const std::vector<ScaledFull> *scaled_fulls = nullptr,
                                                         size_t window_bytes = UNMERGED_MTZ_WINDOW_BYTES);

// Diagnostic (--export-observations, stills): every integrated observation of the merged run with what the
// merge made of it - one row per reflection of every outcome, the ones the merge left out included, with a
// FLAGS bit for each test it failed (ObservationFlag; BEYOND_DMIN 4096 = past the written resolution cut).
// verdicts: MergeOnTheFly::Verdicts of the written merge, in the outcomes' order. Columns are listed in the
// code and documented with the campaign's loader, not here; H K L are the indices as measured.
// Streamed into `out` frame by frame, never held as a table. An MTZ counts its rows in 32 bits: a run with more
// observations than that writes nothing and throws std::length_error, before anything is written.
void WriteObservationMtz(const std::vector<IntegrationOutcome> &outcomes,
                         const ObservationVerdicts &verdicts,
                         std::optional<double> written_d_min,
                         const std::optional<StillsRunWidth> &run_width,
                         const UnitCell &unitCell,
                         const DiffractionExperiment &experiment,
                         std::ostream &out);

void WriteReflections(const std::vector<MergedReflection> &reflections,
                         const UnitCell &unitCell,
                         const DiffractionExperiment &experiment,
                         const MergeStatistics &statistics,
                         const ErrorModelReport &error_model,
                         const TwinningAnalysisResult &twinning,
                         const OutputProvenance &provenance,
                         const std::string &filename,
                         size_t nthreads,
                         const std::vector<ScaledFull> *scaled_fulls = nullptr);
