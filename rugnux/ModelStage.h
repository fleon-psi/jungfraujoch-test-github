// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <functional>
#include <future>
#include <list>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "Rugnux.h"
#include "ModelStep.h"
#include "../image_analysis/scale_merge/RotationScaleMerge.h"
#include "../image_analysis/scale_merge/TwinningAnalysis.h"
#include "../image_analysis/structure_refinement/ModelValidation.h"

// The model step of a run, after its merge: the symmetry hypotheses' merges, the model placed against the answer's
// merge - by its rigid body where it fits, by molecular replacement where it does not - and against the hypotheses',
// the answer relabelled into the model's frame, the refinement (and the rival hypothesis' beside it), and the files
// and report entries all of that makes. One code for --mode mx (Rugnux::ScaleMergeAndSymmetry, rotation and stills)
// and --mode scale (the merge of the integrated reflections of a _process.h5): the two differ only in where the
// merge, its hypotheses and the observations it relabels come from, which the context says.
//
// The parts are called in this order: MakeHypothesisMerges, StartBeside (the analyses of the merge run between it
// and Place), Place, ReportSymmetryHypotheses, Refine, Files, Groups.

// The subgroup a twin-law merge is made in (<prefix>_twin_<SG>), and the law it carries, where the adopted group may
// have absorbed a twin law (ChooseTwinSubgroup, RugnuxScaleMerge.cpp).
struct TwinSubgroupChoice {
    gemmi::SpaceGroup subgroup;
    gemmi::Op law;
    std::vector<std::string> others;
    // Not a subgroup of the adopted group but another index-2 subgroup of the group the search refused
    // (SiblingTwinSubgroups): perfectly twinned by `law`, it merges into the refused group as the adopted
    // one does.
    bool sibling = false;
};

// The suffix of the files of a twin-law merge in `subgroup`: _twin_<SG>, the group's short name without the '/'
// of a glide plane (_twin_P21c).
std::string TwinFileSuffix(const gemmi::SpaceGroup &subgroup);

// A twin-law choice on other axes: the group by SpaceGroupInBasis, the law conjugated by the
// Miller-index operator the change of basis moves the reflections by. False where no setting in
// GEMMI's table names the moved group.
bool MoveTwinSubgroupChoice(TwinSubgroupChoice &c, const gemmi::Op &cob);

// The symmetry hypotheses the space-group search left beside the answer, in the scaler's frame (the frame the merge
// was made in). Empty where no search ran.
struct SymmetryHypotheses {
    std::optional<TwinSubgroupChoice> twin_choice;         // the data's twin hypothesis
    std::string twin_choice_reason;
    int twin_choice_group_number = 0;                      // the adopted group's, when the choice was made
    bool twin_for_mr_only = false;                         // its merge is made only for the model to test
    std::optional<TwinSubgroupChoice> model_twin_choice;   // the model's own subgroup, where it is not the above
    std::vector<TwinSubgroupChoice> sibling_choices;       // the perfect-twin hypotheses of a refused promotion
    std::string sibling_for_model;                         // the one of them made for the model, by name
};

struct ModelStageContext {
    const ProcessConfig &config;               // the model, --mr, the reference, --free-flags, the refinement, threads
    DiffractionExperiment &experiment;         // its group: the model's enantiomorph is written there
    ProcessResult &result;                     // the consensus cell, the model's entries, warnings and outputs
    std::vector<MergedReflection> &merged;     // the answer's merge, put into the model's frame
    const MergeStatistics &statistics;         // the answer's merge's
    SymmetryHypotheses hypotheses;
    // The model's kind, from the file alone (PrepareSearchModel): a prediction, and the group of a crystal's model
    bool model_predicted = false;
    std::optional<gemmi::SpaceGroup> model_group;
    // The group the user fixed (-S, or the reference's), which the model's enantiomorph overrules out loud
    std::optional<gemmi::SpaceGroup> user_fixed_sg;
    // The text of the indexing-ambiguity warning as the statistics text holds it, withdrawn where the model settles it
    const std::string &ambiguity_warning_text;
    // The relabellings done since the group was determined: the merge's, and the report's
    gemmi::Op &merge_to_written;
    gemmi::Op &determined_to_written;

    // A merge of the same observations in a hypothesis' subgroup, to the answer's resolution; empty (or nullopt)
    // where the run has no engine to make one (stills).
    std::function<std::optional<RotationScaleMerge::Result>(const TwinSubgroupChoice &)> merge_in;
    // The integrated observations (and the cell) put through a change of basis of the same cell (a relabelling)
    std::function<void(const gemmi::Op &cob)> reseat_integrated;
    // The answer's files put on other axes: the merge (or `relabelled`, the merge already moved), the observations,
    // the group and the free set
    std::function<void(const gemmi::Op &cob, const char *source, std::vector<MergedReflection> *relabelled)>
            relabel_output;
    // The steps as they start and what they decided, for the progress display
    std::function<void(const std::string &)> phase, step, note;
    // The run is cut (fast_live: the broker's deadline or a cancel): the model is left out, and a refinement
    // that runs is cut short (`cancel`)
    std::function<bool()> cut;
    // A refinement cut short, keeping what it has (RefinementSettings::cancel)
    const std::atomic<bool> *cancel = nullptr;
    // The merge engine's card memory given back where nothing needs it any more; what it still holds on the card
    std::function<size_t()> release_merge_engine;
    // What the merge engine holds on the card, which the refinement's GPU budget leaves it
    std::function<size_t()> merge_engine_bytes;
    // The P1 merge of the finalist ledger taken, before anything acts on what the validation decides
    std::function<void()> take_ledger;
    // A molecular replacement made earlier on another merge of the run, carried over where it holds on these merges
    std::function<std::optional<MolecularReplacementResult>(const std::vector<MRMerge> &, Logger &, size_t)> carry_mr;
    // The card the validation started on the forecast goes to
    int32_t forecast_card = 0;
};

class ModelStage {
public:
    ModelStage(ModelStageContext ctx, Logger &logger);

    // The hypotheses' merges (MakeHypothesisMerges: `active` - the run writes this merge's files); then, with the model
    // run (`model_run`), the validation or the molecular replacement started beside the analyses, which read only the
    // merge's amplitudes; `merge_on_card` what the merge engine holds on the card meanwhile.
    void MakeHypothesisMerges(bool active);
    void StartBeside(bool model_run, size_t merge_on_card);
    // The model placed, the answer relabelled into its frame; `finish_analyses` ends the merge's analyses where the
    // validation needs them ended (before it) or after the molecular replacement.
    void Place(const std::function<void()> &finish_analyses);
    // The symmetry hypotheses, for the report (ProcessResult::symmetry_hypotheses)
    void ReportSymmetryHypotheses();
    // The notes of the placement, the refinement (and the rival's) and the model's files
    void Refine();
    // The twin hypothesis' and the model's choice's reflection files beside the answer's
    void Files(const ErrorModelReport &em_report);
    // A split run's groups (result.outputs->groups) against the model; `reference_halves` merges the reference
    // group's frames as two halves, for the difference maps' null
    void Groups(const std::function<std::vector<MergedOutput>()> &reference_halves);

    // The run is cut: the model is left out, said where it is asked
    bool ModelCut();

private:
    // The twin-law merge made ready to be written (MakeTwinFile)
    struct TwinFile {
        std::vector<MergedReflection> merged;
        UnitCell cell;
        gemmi::SpaceGroup space_group;
        gemmi::Op law;
        TwinLawFraction fraction;
        const RotationScaleMerge::Result *merge = nullptr;   // the merge it was made from, for its statistics
        bool sibling = false;                                // TwinSubgroupChoice::sibling
    };
    // The model's choice of another group, or of the twin hypothesis' subgroup: never the answer's files,
    // which take from a model at most the enantiomorph and the indexing, but files of their own beside
    // them, <prefix>_mr, from the merge it was chosen on, with the model as placed there.
    struct ModelPriorFile {
        std::vector<MergedReflection> merged;
        UnitCell cell;
        gemmi::SpaceGroup space_group;
        std::optional<gemmi::Op> law;
        TwinLawFraction fraction;
        std::shared_ptr<gemmi::Structure> placed;
        const RotationScaleMerge::Result *twin_merge = nullptr;   // the subgroup merge it is, where it is one
    };
    // The other of the two hypotheses the model was scored on - the answer's merge and the twin hypothesis' -
    // where it fits both within HYPOTHESIS_R_FREE_MARGIN: refined beside the chosen one, which it replaces
    // where it refines better by REFINEMENT_PATH_NOISE in R-free. `prior` holds the twin hypothesis' files
    // where the rival is that hypothesis (its merged reflections are what it is refined against); the
    // answer's merge otherwise.
    struct RivalPlacement {
        PlacedModelOutput placed;
        const std::vector<MergedReflection> *merged = nullptr;
        std::optional<ModelPriorFile> prior;
        double r_free_validation = NAN;
    };
    // The validation in the model's setting, started on the forecast beside the first (see StartBeside)
    struct Ahead {
        gemmi::Op change_of_basis_op, indexing_op;
        // The reflections it validates against, relabelled as the files would be: where it is kept,
        // they are the written ones, and the relabelling below is not made a second time.
        std::vector<MergedReflection> merged;
        Logger log = Logger::Buffered();
        std::future<ModelValidationResult> run;
        std::promise<bool> write;   // destroyed before `run`, so a run left waiting on it is released
    };

    bool ForecastKept(const ModelValidationResult &v) const;
    MolecularReplacementResult SearchModel(const std::vector<MRMerge> &merges, Logger &log);
    std::optional<TwinFile> MakeTwinFile(const TwinSubgroupChoice &choice, const RotationScaleMerge::Result &merge,
                                         const std::string &file_suffix, ProcessResult::TwinSubgroupMerge &t);
    void PrepareTwinFile();
    void WarnGroupOverridden(const gemmi::SpaceGroup &adopted);
    // The twin hypothesis the model is asked about: its own subgroup's merge where it has one, the data's otherwise
    std::optional<TwinFile> &ModelTwin() { return model_twin_merge_ ? model_twin_file_ : twin_file_; }
    std::optional<ProcessResult::TwinSubgroupMerge> &ModelTwinEntry() {
        return model_twin_merge_ ? model_twin_report_ : ctx_.result.twin_subgroup_merge;
    }

    ModelStageContext ctx_;
    Logger &logger_;
    bool model_run_ = false;
    size_t merge_on_card_ = 0;
    std::vector<float> report_shell_d_min_;   // the merge's own shell bounds, so CC(model, data) is on CC1/2's

    std::optional<RotationScaleMerge::Result> twin_merge_, model_twin_merge_;
    // The sibling hypotheses' merges, for a model without a group to choose one by; std::list, as the files made
    // from them point into them
    std::list<std::pair<TwinSubgroupChoice, RotationScaleMerge::Result>> sibling_merges_;

    std::vector<MergedReflection> model_merged_;
    std::optional<gemmi::SpaceGroup> data_sg_;
    Ahead ahead_;
    ModelValidationSchedule first_schedule_;
    Logger model_validation_log_ = Logger::Buffered();
    std::future<ModelValidationResult> model_validation_run_;   // last of these: joined before what it reads goes
    Logger model_search_log_ = Logger::Buffered();
    std::future<MolecularReplacementResult> model_search_run_;

    std::optional<TwinFile> twin_file_, model_twin_file_;
    std::list<TwinFile> sibling_files_;   // the sibling hypotheses' merges molecular replacement searches
    std::optional<ProcessResult::TwinSubgroupMerge> model_twin_report_;
    std::optional<ModelPriorFile> model_prior_file_;
    std::optional<PlacedModelOutput> placed_model_out_;   // the coordinates that go with the maps beside the files
    const std::vector<MergedReflection> *placed_merged_ = nullptr;   // the merge it was placed against
    std::optional<RivalPlacement> rival_;
    bool model_twin_only_ = false;   // the twin hypothesis' merge was made only for the model to test
    bool placed_by_rigid_body_ = false;
    bool twin_chosen_by_model_ = false;
    std::optional<RefinementSettings> group_refinement_;   // the refinement's settings, which the groups take too
};
