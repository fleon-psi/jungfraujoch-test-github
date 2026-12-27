// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <optional>
#include <string>
#include <vector>

#include "Rugnux.h"
#include "../image_analysis/scale_merge/ReferenceFreeReindex.h"

// The stills scale and merge of `rugnux --mode scale`, made from reflections in memory - no files are
// read or written here. Shared by --mode scale and by the merge of a live serial collection.

struct StillsMergeOutput {
    StillsMergeResult merge;
    size_t images = 0;         // frames with reflections that went in
    // The indexing ambiguity as the data resolved it (ResolveIndexingAmbiguity): the model, each frame's
    // indexing, and the evidence - how many crystals took part and were reindexed, the median margin of the
    // chosen indexing over the best other one and the share decided at over 3 sigma. Of the cold merge: in a
    // live run, of the first checkpoint, which the crystals after it were decided against. Untouched (crystals
    // 0) where the cell and group admit no ambiguity.
    ReferenceFreeReindexResult ambiguity;
    // The analyses the report's checklist reads (AnalyseStillsMerge): pseudo-translation and twinning here,
    // anisotropy in merge.statistics.
    TranslationalNCSResult tncs;
    TwinningAnalysisResult twinning;
    double seconds = 0.0;
};

// The frames of the run's cell form (the given cell's population where one was given), put on the run's
// cell where indexed in a lattice containing it, their ice-ring reflections flagged (flag_ice), the indexing
// ambiguity resolved (ResolveIndexingAmbiguity, against reference_data too where it is given), then
// StillsScaleMerge. `experiment` carries the cell and space group
// merged in; outcomes are changed in place. spill: where the per-observation arrays live (ObservationSpill).
StillsMergeOutput MergeStills(DiffractionExperiment experiment, std::vector<IntegrationOutcome> &outcomes,
                              const std::optional<UnitCell> &given_cell,
                              const std::optional<StillsRunWidth> &run_width,
                              const std::vector<MergedReflection> &reference_data, bool flag_ice, float ice_width,
                              int nthreads, Logger &logger, const ObservationSpill &spill = {});

// The pseudo-translation, twinning and anisotropy analyses of a stills merge, as the full pipeline makes them on
// its final merge: into `out`. Reporting only - no reflection depends on them. `outcomes` are the frames as merged
// (scaled), for the anisotropy's systematic-error floor.
void AnalyseStillsMerge(StillsMergeOutput &out, const DiffractionExperiment &experiment,
                        const std::vector<IntegrationOutcome> &outcomes, int nthreads, Logger &logger);

// The same merge for a collection whose frames arrive one by one, at a fixed cost after the last of them.
// At the first checkpoint the frames so far are merged as MergeStills merges them, which leaves them
// scaled, post-refined and in a consistent indexing. Every crystal that comes after is prepared on its
// own against that merge (Prepare): put on the run's cell, its ambiguity decided against the merge, scaled
// and post-refined against it with the rocking width and the crystal prior the checkpoint settled on. A
// later checkpoint renews that reference from all the crystals prepared so far and merges them for its
// statistics. After the last frame, Final prepares whatever is left and makes one merge of everything
// (StillsMergeScaled) - no scaling or post-refinement over the whole run. Before each such merge the run's
// indexing is taken as a whole as the cold merge takes it (RelabelRunIndexing), so that the merge is
// reported in the frame a cold merge of the same frames reports it in.
// Not thread-safe: one thread calls everything.
class StillsLiveMerge {
public:
    // run_width: the rocking curve the frames were predicted through, where it is known (else measured at the
    // first checkpoint, as MergeStills measures it).
    StillsLiveMerge(const DiffractionExperiment &experiment, int64_t images, std::optional<UnitCell> given_cell,
                    std::optional<StillsRunWidth> run_width, bool flag_ice, float ice_width, Logger &logger);

    // The cell merged in, where the experiment had none; before the first checkpoint.
    void Cell(const UnitCell &cell);
    // The group merged in, where the experiment had none; before the first checkpoint.
    void SpaceGroup(const gemmi::SpaceGroup &space_group);
    // Frame `image` as analysed: without reflections where it was not indexed.
    void Add(int64_t image, IntegrationOutcome &&outcome);
    // Frames added so far
    [[nodiscard]] int64_t Added() const;
    // The merge of every frame added so far, as it stands (see above).
    StillsMergeOutput Checkpoint(int nthreads);
    // The crystals added since the last checkpoint, each against its reference. No-op before the first one.
    void Prepare(int nthreads);
    // The merge of the whole collection: the cold MergeStills where no checkpoint was made, and with
    // full_scaling after one too - every crystal scaled and post-refined over the whole run, as a cold merge
    // of the same frames would, at the cold merge's cost after the last frame.
    StillsMergeOutput Final(int nthreads, bool full_scaling = false);
    // The frames as merged, moved out.
    std::vector<IntegrationOutcome> TakeOutcomes();

private:
    DiffractionExperiment experiment;
    const std::optional<UnitCell> given_cell;
    const bool flag_ice;
    const float ice_width;
    Logger &logger;

    std::vector<IntegrationOutcome> outcomes;   // by image number
    int64_t added = 0;
    std::vector<int64_t> pending;               // crystals added and not yet prepared

    // What the first checkpoint settled on, for the crystals after it
    bool checkpointed = false;
    std::vector<MergedReflection> reference;
    std::optional<StillsRunWidth> run_width;   // given, then the one the first checkpoint used
    std::optional<StillsPartialityRefine::CrystalPrior> prior;
    std::optional<std::array<double, 3>> error_model;   // of the last checkpoint's merge
    std::vector<gemmi::Op> ops;
    ReferenceFreeReindexResult ambiguity;       // of the first checkpoint; choice grown to every frame

    void LeaveOutOtherForms();
    void Finish(StillsMergeOutput &out, int nthreads);
};

// The frames of `outcomes` given to a StillsLiveMerge one by one in image order, as a live collection gives
// them, with a checkpoint at each of the fractions of the images in `checkpoints` (ascending) and the
// crystals after one prepared every few hundred frames; the timings logged. For --mode scale
// --live-checkpoints, to measure what a live run would do on a collection already integrated; final_full
// is Final's full_scaling (--live-final-full).
StillsMergeOutput ReplayLiveStillsMerge(const DiffractionExperiment &experiment,
                                        std::vector<IntegrationOutcome> &outcomes,
                                        const std::optional<UnitCell> &given_cell,
                                        const std::optional<StillsRunWidth> &run_width, bool flag_ice, float ice_width,
                                        const std::vector<double> &checkpoints, bool final_full, int nthreads,
                                        Logger &logger);

// The result the report is read from (BuildReportDocument), of a merge made here: the cell and group merged in
// (`experiment`), the merge's statistics and error model, the frames analysed and indexed, the indexing
// ambiguity's resolution and the merge's analyses (AnalyseStillsMerge). What this merge does not look at -
// powder rings, ice, further lattices - is left unmeasured, so the report's checklist says "not measured" for
// it, never a verdict.
ProcessResult StillsLiveResult(const DiffractionExperiment &experiment, const StillsMergeOutput &out,
                               int64_t images_analysed, int64_t images_indexed);

// One _process.h5 of several that --mode scale merges together, as the file states it.
struct ScaleInput {
    std::string file;
    bool rotation = false;                    // a rotation sweep (not under --force-still)
    std::optional<UnitCell> cell;
    std::optional<int> space_group_number;
};

// Why --mode scale cannot merge these files together; empty where it can. Several files are merged as one
// stills run: all of them stills, of one lattice - each file's cell the first's, in that setting or another
// (an axis permutation: the merge puts every crystal on the first file's axes, RelabelOnSublattice) - unless
// the cell is given (cell_given, -C), and of one space group unless it is given (space_group_given, -S).
std::string ScaleInputsRefusal(const std::vector<ScaleInput> &inputs, bool cell_given, bool space_group_given,
                               const IndexingSettings &settings);

// The frames of one more file put after those of the files before it: their image numbers moved on by the
// frames already there, so that frames of different files stay distinct.
void AppendScaleInput(std::vector<IntegrationOutcome> &outcomes, std::vector<IntegrationOutcome> &&more);

// Leaves out the reflections each frame predicted outside the window `width` makes - k times its three-term
// formula, about the curve's centre (radial_scale) - as if the frame had been predicted through that window.
// Returns how many were left out.
size_t LeaveOutsideWindow(std::vector<IntegrationOutcome> &outcomes, const StillsRunWidth &width, double k);

