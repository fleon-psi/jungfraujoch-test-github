// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ModelStage.h"

#include <algorithm>
#include <cmath>

#include "spdlog/fmt/fmt.h"

#include "../common/CUDAWrapper.h"
#include "../image_analysis/scale_merge/AnisotropyAnalysis.h"
#include "../image_analysis/scale_merge/CrystalSetting.h"
#include "../image_analysis/scale_merge/FrenchWilson.h"
#include "../image_analysis/scale_merge/RfreeFlags.h"
#include "../image_analysis/WriteReflections.h"

namespace {
    // Two symmetry hypotheses a model fits this close in R-free, unrefined - the answer's merge and the twin
    // hypothesis' - are both refined, and decided on the refined R-free: molecular replacement's margin for
    // telling two placements apart (R_FREE_MARGIN, MolecularReplacement.cpp). Following Zwart et al. (2008)
    // Acta Cryst. D64, 99-107, and Lebedev & Isupov (2014) Acta Cryst. D70, 2430-2443: refine in the
    // candidate groups and compare.
    constexpr double HYPOTHESIS_R_FREE_MARGIN = 0.03;
    // What two refinements of one model on one merge differ by in R-free from their paths alone (a twinned
    // and an untwinned arm of the same model that the null puts level, ~0.01): the rival refined has to
    // beat the hypothesis the validation chose by more than this to replace it.
    constexpr double REFINEMENT_PATH_NOISE = 0.01;

    // A validation's maps go to the outputs as it returns: at <prefix> or <prefix>_mr, the ones the last
    // validation there made.
    void TakeMaps(std::shared_ptr<ModelMaps> &at, ModelValidationResult &v) {
        if (v.maps)
            at = std::move(v.maps);
    }
}

std::string TwinFileSuffix(const gemmi::SpaceGroup &subgroup) {
    std::string name = subgroup.short_name();
    std::erase(name, '/');   // P21/c: a file name takes no path separator
    return "_twin_" + name;
}

bool MoveTwinSubgroupChoice(TwinSubgroupChoice &c, const gemmi::Op &cob) {
    const gemmi::SpaceGroup *moved = SpaceGroupInBasis(c.subgroup, cob);
    if (moved == nullptr)
        return false;
    const gemmi::Op m = HklOperator(cob);
    c.subgroup = *moved;
    c.law = m.inverse().combine(c.law).combine(m);   // h' = m h: back by m, the law, forward by m
    return true;
}

ModelStage::ModelStage(ModelStageContext ctx, Logger &logger) : ctx_(std::move(ctx)), logger_(logger) {
    // The merge's own shell bounds, so CC(model, data) is reported on the shells CC1/2 was.
    for (const auto &sh : ctx_.statistics.shells)
        report_shell_d_min_.push_back(sh.d_min);
}

bool ModelStage::ModelCut() {
    if (!ctx_.cut || !ctx_.cut())
        return false;
    ctx_.note("cut: the model is left out");
    return true;
}

// The twin-law merge (see SymmetryHypotheses::twin_choice), from the same engine as the answer's, to the resolution the
// answer was cut at. It merges the engine's own copy of the observations in a group of its own and writes no per-frame
// scale back, so nothing the answer is made of sees it. The model's own subgroup (model_twin_choice) the same way.
void ModelStage::MakeHypothesisMerges(bool active) {
    const ProcessConfig &config = ctx_.config;
    const SymmetryHypotheses &h = ctx_.hypotheses;
    if (!ctx_.merge_in)
        return;
    if (h.twin_choice)
        twin_merge_ = ctx_.merge_in(*h.twin_choice);
    if (h.model_twin_choice)
        model_twin_merge_ = ctx_.merge_in(*h.model_twin_choice);
    // A model without a group of its own to choose a sibling hypothesis by (a prediction, or coordinates without a
    // crystal cell) is searched for by molecular replacement in every sibling's merge, beside the answer's. Each
    // stays in the scaler's frame here.
    const bool model_run_search_siblings = active && config.model
                                           && (ctx_.model_predicted || (config.force_mr && !ctx_.model_group));
    if (model_run_search_siblings)
        for (const auto &c : h.sibling_choices)
            if (!(h.model_twin_choice && h.model_twin_choice->subgroup.xhm() == c.subgroup.xhm()))
                if (auto m = ctx_.merge_in(c))
                    sibling_merges_.emplace_back(c, std::move(*m));
}

void ModelStage::StartBeside(bool model_run, size_t merge_on_card) {
    // Nothing here names the context's members through locals: what is started here runs on after it returns.
    model_run_ = model_run;
    merge_on_card_ = merge_on_card;
    // The model's first validation reads of the merge only its amplitudes, which the analyses below make
    // last, from the anisotropy tensor - a fit to the merge alone (AnisotropyPriorHKL). So it starts here,
    // beside the analyses, on a copy of the merge given the same amplitudes: the same French-Wilson on the
    // same tensor. Its log is held, and printed where it is taken; nothing it decides is acted on before.
    data_sg_ = ctx_.experiment.GetGemmiSpaceGroup();
    // With a reference MTZ the merohedral indexing was already resolved against it (rotation
    // merge / stills scaling), so trust that; only probe indexing by R-free when model-only.
    // The validation in the model's setting further down depends on this one only through the
    // setting and the indexing it settles, and both are forecast well before this one has finished
    // (ModelFrameForecast). So it is started on that forecast, beside this one - on the next card
    // where there is one - and kept only where the decision is the one forecast; its log is held,
    // and its files wait, until then. On any other decision it is dropped, unwritten. The relabelling
    // it runs on is the one AdoptModelFrame and relabel_output below make, made here on a copy.
    // A model asserting the other enantiomorph is not forecast: whether the label is taken is
    // only known at the end, from the anomalous map.
    first_schedule_.gpu_resident_bytes = merge_on_card_;
    first_schedule_.on_forecast = [&](const ModelFrameForecast &f) {
        if (ahead_.run.valid() || !ctx_.config.reference_data.empty() || !ctx_.config.free_flags.empty() || !data_sg_.has_value()
            || !f.may_run_beside || f.enantiomorph_candidate
            || f.change_of_basis_op == gemmi::Op::identity())
            return;
        ahead_.change_of_basis_op = f.change_of_basis_op;
        ahead_.indexing_op = f.indexing_op;
        ahead_.run = std::async(std::launch::async,
                [&, merged = model_merged_, sg = ctx_.experiment.GetSpaceGroupOrP1(), cell = *ctx_.result.consensus_cell,
                 friedel = ctx_.experiment.GetScalingSettings().GetMergeFriedel(),
                 rfree_fraction = ctx_.experiment.GetScalingSettings().GetRfreeFraction(),
                 wavelength = ctx_.experiment.GetWavelength_A(),
                 gate = ahead_.write.get_future().share(), beside = f.gpu_bytes]() mutable {
            if (const int32_t cards = get_gpu_count(); cards > 0)
                pin_gpu(ctx_.forecast_card);
            if (!(ahead_.indexing_op == gemmi::Op::identity())) {
                merged = ReindexMergedIntoAsu(merged, ahead_.indexing_op, sg, friedel);
                cell = CellInBasis(cell, HklOperator(ahead_.indexing_op));
            }
            gemmi::Op to_model = ahead_.change_of_basis_op;
            to_model.tran = {0, 0, 0};
            const gemmi::Op cob = to_model.inverse();
            MergeIntoBasis(merged, cell, sg, cob, friedel, rfree_fraction, ctx_.config.nthreads);
            ModelValidationSchedule schedule;
            schedule.maps_gate = gate;
            schedule.fit_test = false;   // the verdict is the first validation's (KeepModelVerdict)
            schedule.gpu_resident_bytes = merge_on_card_;
            schedule.gpu_beside_bytes = beside;
            ahead_.merged = std::move(merged);
            return ValidateAgainstModel(ahead_.merged, cell, *ctx_.config.model, ahead_.log,
                                        &sg, /*probe_indexing_ambiguity=*/false,
                                        static_cast<size_t>(ctx_.config.nthreads), wavelength,
                                        report_shell_d_min_, schedule);
        });
    };
    first_schedule_.maps_superseded = [this](const ModelValidationResult &v) { return ForecastKept(v); };
    if (model_run_ && !ctx_.model_predicted && !ctx_.config.force_mr) {
        model_merged_ = ctx_.merged;
        model_validation_run_ = std::async(std::launch::async, [&, device = get_gpu()] {
            set_gpu(device);
            TimingMark mark(model_validation_log_, "model validation (beside the analyses)");
            FrenchWilsonOptions fw_opts;
            fw_opts.num_threads = ctx_.config.nthreads;
            const gemmi::UnitCell cell(*ctx_.result.consensus_cell);
            fw_opts.anisotropy_hkl = AnisotropyPriorHKL(model_merged_, cell, data_sg_ ? &*data_sg_ : nullptr);
            ApplyFrenchWilson(model_merged_, ctx_.experiment.GetSpaceGroupOrP1(), fw_opts);
            return ValidateAgainstModel(model_merged_, *ctx_.result.consensus_cell, *ctx_.config.model,
                                        model_validation_log_, data_sg_ ? &*data_sg_ : nullptr,
                                        /*probe_indexing_ambiguity=*/ctx_.config.reference_data.empty(),
                                        static_cast<size_t>(ctx_.config.nthreads), ctx_.experiment.GetWavelength_A(),
                                        report_shell_d_min_, first_schedule_);
        });
    }
    // A prediction, or --mr, has no validation to start here, but the search reads of the merge only its amplitudes
    // too. Where there is no twin hypothesis' merge to search beside it and no reference to take the free set from,
    // nothing up to the search changes the merge or the group, so it starts here the same way, beside the analyses,
    // on a copy given the same amplitudes. Its log is held, and printed where it is taken.
    if (model_run_ && (ctx_.model_predicted || ctx_.config.force_mr) && !twin_merge_ && !model_twin_merge_ && sibling_merges_.empty()
        && ctx_.config.reference_data.empty()) {
        model_merged_ = ctx_.merged;
        model_search_run_ = std::async(std::launch::async,
                [&, device = get_gpu(), sg = ctx_.experiment.GetSpaceGroupOrP1()] {
            set_gpu(device);
            FrenchWilsonOptions fw_opts;
            fw_opts.num_threads = ctx_.config.nthreads;
            fw_opts.anisotropy_hkl = AnisotropyPriorHKL(model_merged_, gemmi::UnitCell(*ctx_.result.consensus_cell),
                                                         data_sg_ ? &*data_sg_ : nullptr);
            ApplyFrenchWilson(model_merged_, sg, fw_opts);
            return SearchModel({{"MERGE", &model_merged_, *ctx_.result.consensus_cell, sg}}, model_search_log_);
        });
    }
}

// Whether the validation started on the forecast is the one kept: the decision is the one forecast.
// Asked by the first validation before it makes its maps, which are then left to that one, and
// again in Place with the verdict in hand - the same answer, as nothing it reads changes between.
bool ModelStage::ForecastKept(const ModelValidationResult &v) const {
    return ahead_.run.valid() && ctx_.config.reference_data.empty() && v.model_fits
           && !(v.change_of_basis_op == gemmi::Op::identity()) && !v.adopted_model_enantiomorph
           && v.change_of_basis_op == ahead_.change_of_basis_op && v.indexing_op == ahead_.indexing_op;
}

// The molecular replacement (below): the search started on the geometry pre-pass's merge, where there is one,
// taken over where it holds on this one - not where the twin hypothesis' merge is searched too, as that search
// is this merge's own - and this merge searched itself where it does not.
MolecularReplacementResult ModelStage::SearchModel(const std::vector<MRMerge> &merges, Logger &log) {
    if (ctx_.carry_mr)
        if (auto carried = ctx_.carry_mr(merges, log, merge_on_card_))
            return std::move(*carried);
    return RunMolecularReplacement(*ctx_.config.model, merges, log, static_cast<size_t>(ctx_.config.nthreads),
                                   merge_on_card_);
}

// The twin-law merge made ready to be written: on the axes the answer is written on (every
// relabelling since it was merged), with the answer's own free set - read off the answer's merge
// by the adopted group's asymmetric unit, which both twin mates of a pair fall in - then in the
// subgroup's standard setting, with its French-Wilson amplitudes and the law's fraction. Made once
// the model, which can relabel the answer, is done with it; and before the model is asked about
// the hypothesis itself (below).
std::optional<ModelStage::TwinFile> ModelStage::MakeTwinFile(const TwinSubgroupChoice &choice,
                                                         const RotationScaleMerge::Result &merge,
                                                         const std::string &file_suffix,
                                                         ProcessResult::TwinSubgroupMerge &t) {
    DiffractionExperiment &experiment = ctx_.experiment;
    ProcessResult &result = ctx_.result;
    const ProcessConfig &config = ctx_.config;
    const SymmetryHypotheses &h = ctx_.hypotheses;
    const bool friedel = experiment.GetScalingSettings().GetMergeFriedel();
    const gemmi::SpaceGroup adopted = experiment.GetSpaceGroupOrP1();
    TwinSubgroupChoice c = choice;
    std::vector<MergedReflection> merged = merge.merged;
    if (!(ctx_.merge_to_written == gemmi::Op::identity())) {
        if (!MoveTwinSubgroupChoice(c, ctx_.merge_to_written.inverse())) {
            logger_.Warning("Twin hypothesis: {} has no setting on the axes the answer is written on; "
                           "its merge is not written", choice.subgroup.xhm());
            return std::nullopt;
        }
        merged = ReindexMergedIntoAsu(merged, ctx_.merge_to_written, choice.subgroup, c.subgroup, friedel);
    }
    // A subgroup of the group written - which the model can relabel to its enantiomorph, a change
    // of label only, so the subgroup's label follows it.
    const auto rotations_in = [](const gemmi::SpaceGroup &sub, const gemmi::SpaceGroup &group) {
        const gemmi::GroupOps g = group.operations();
        for (const auto &op : sub.operations().sym_ops)
            if (std::none_of(g.sym_ops.begin(), g.sym_ops.end(),
                             [&](const gemmi::Op &o) { return o.rot == op.rot; }))
                return false;
        return true;
    };
    if (adopted.number != h.twin_choice_group_number && c.subgroup.is_enantiomorphic()) {
        gemmi::GroupOps e = c.subgroup.operations();
        e.change_basis_forward(c.subgroup.change_of_hand_op());
        if (const gemmi::SpaceGroup *other = gemmi::find_spacegroup_by_ops(e))
            c.subgroup = *other;
    }
    if (!c.sibling && !rotations_in(c.subgroup, adopted)) {
        logger_.Warning("Twin hypothesis: {} is not a subgroup of {} as written; its merge is not written",
                       c.subgroup.xhm(), adopted.xhm());
        return std::nullopt;
    }
    AssignRfreeFlags(merged, c.subgroup, experiment.GetScalingSettings().GetRfreeFraction(), 500,
                     result.consensus_cell, config.nthreads);
    ApplyReferenceFreeFlags(merged, adopted, ctx_.merged);
    const TwinLawFraction fraction = EstimateTwinLawFraction(merged, c.subgroup, c.law, friedel);
    UnitCell cell = *result.consensus_cell;
    // The subgroup's reference setting first: a subgroup of a centred group can be a primitive
    // group written on a multiple of its cell - C 1 1 2_1 is P 1 2_1 1 on twice the volume - which
    // no unimodular relabelling reaches. The reflections the centring extinguished have no index on
    // the primitive cell and are dropped; the rest move exactly.
    if (!(c.subgroup.basisop() == gemmi::Op::identity())) {
        const gemmi::Op to_reference = c.subgroup.basisop().inverse();
        const gemmi::Op m = HklOperator(to_reference);
        const gemmi::SpaceGroup before = c.subgroup;
        if (MoveTwinSubgroupChoice(c, to_reference)) {
            std::erase_if(merged, [&](const MergedReflection &r) {
                const auto h = m.apply_to_hkl_without_division({{r.h, r.k, r.l}});
                return h[0] % gemmi::Op::DEN != 0 || h[1] % gemmi::Op::DEN != 0 || h[2] % gemmi::Op::DEN != 0;
            });
            merged = ReindexMergedIntoAsu(merged, m, before, c.subgroup, friedel);
            cell = CellInBasis(cell, to_reference);
        } else {
            c.subgroup = before;
        }
    }
    const gemmi::Op standard = ChooseOutputSetting(cell, c.subgroup);
    if (!(standard == gemmi::Op::identity())) {
        const gemmi::SpaceGroup before = c.subgroup;
        if (MoveTwinSubgroupChoice(c, standard)) {
            merged = ReindexMergedIntoAsu(merged, HklOperator(standard), before, c.subgroup, friedel);
            cell = CellInBasis(cell, standard);
        } else {
            c.subgroup = before;
        }
    }
    FrenchWilsonOptions fw_opts;
    fw_opts.num_threads = config.nthreads;
    ApplyFrenchWilson(merged, c.subgroup, fw_opts);

    t.reason = h.twin_choice_reason;
    t.adopted_space_group = adopted.xhm();
    t.space_group = c.subgroup.xhm();
    t.file_suffix = file_suffix.empty() ? TwinFileSuffix(c.subgroup) : file_suffix;
    t.twin_law = c.law.as_hkl().triplet();
    t.twin_fraction = fraction.fraction;
    t.twin_fraction_pairs = fraction.pairs;
    t.other_subgroups = c.others;
    logger_.Info("Twin hypothesis: {} in {}, twin law {} at a fraction of at least {:.2f} ({} pairs) -> <prefix>{}.mtz/.cif{}",
                adopted.xhm(), c.subgroup.xhm(), t.twin_law, fraction.fraction, fraction.pairs,
                t.file_suffix, file_suffix.empty() ? "" : " where the model chooses it");
    return TwinFile{std::move(merged), cell, c.subgroup, c.law, fraction, &merge, c.sibling};
}

void ModelStage::PrepareTwinFile() {
    const SymmetryHypotheses &h = ctx_.hypotheses;
    ProcessResult &result = ctx_.result;
    if (!twin_file_ && twin_merge_ && h.twin_choice) {
        ProcessResult::TwinSubgroupMerge t;
        twin_file_ = MakeTwinFile(*h.twin_choice, *twin_merge_, std::string(), t);
        if (twin_file_)
            result.twin_subgroup_merge = std::move(t);
    }
    if (!model_twin_file_ && model_twin_merge_ && h.model_twin_choice) {
        ProcessResult::TwinSubgroupMerge t;
        model_twin_file_ = MakeTwinFile(*h.model_twin_choice, *model_twin_merge_, "_mr", t);
        if (model_twin_file_) {
            t.reason = "the model's group asks for it";
            model_twin_report_ = std::move(t);
        }
    }
}

// The model's enantiomorph taken as the answer's label where the run was given a group of its own (-S, or the
// reference's) is the model overruling the user, so it is said out loud rather than only logged.
void ModelStage::WarnGroupOverridden(const gemmi::SpaceGroup &adopted) {
    ProcessResult &result = ctx_.result;
    if (!ctx_.user_fixed_sg || ctx_.user_fixed_sg->number == adopted.number)
        return;
    const std::string msg = fmt::format(
            "The space group fixed for this run, {} ({}), was replaced by the model's enantiomorph {} ({}): "
            "the model fits these data in its own hand. Give -S {} to match the model, or a model in {}",
            ctx_.user_fixed_sg->xhm(), ctx_.user_fixed_sg->number, adopted.xhm(), adopted.number, adopted.number,
            ctx_.user_fixed_sg->xhm());
    logger_.Warning("{}", msg);
    result.warnings.push_back({PathologyCode::MODEL_SPACE_GROUP, msg});
}

// Model validation runs BEFORE the reflection files are made, because it is what settles the
// frame they are written in: the enantiomorph, which merged intensities cannot choose, and -
// with no reference MTZ - the alternative indexing. Both are relabelings of the same
// measurements, so the statistics computed above are unaffected; what changes is that the file,
// the R-factors and the maps then all describe one indexing instead of two.
void ModelStage::Place(const std::function<void()> &finish_analyses) {
    DiffractionExperiment &experiment = ctx_.experiment;
    ProcessResult &result = ctx_.result;
    const ProcessConfig &config = ctx_.config;
    const SymmetryHypotheses &h = ctx_.hypotheses;
    ReferenceMatch free_flags_match;   // --free-flags against the merge, where the remade validation compared them
    const bool validated_first = model_run_ && !ctx_.model_predicted && !config.force_mr;
    model_twin_only_ = model_twin_merge_ || h.twin_for_mr_only;
    if (validated_first)
        finish_analyses();
    if (validated_first) {
        ctx_.phase("Validating against model");
        ctx_.step("Model validation");
        TimingMark mark(logger_, "model validation");
        // The ledger's P1 merge (started above) is taken before anything below acts on what the
        // validation decides: relabelling the outcomes and the group is what it must not see happen.
        // Every such relabelling reaches the P1 merge afterwards, through merge_to_written.
        ModelValidationResult validation = model_validation_run_.get();
        model_validation_log_.ReplayInto(logger_);
        TakeMaps(result.outputs->maps, validation);
        if (ctx_.take_ledger)
            ctx_.take_ledger();
        // A model that was asked for and could not be used has to say so where anyone will see
        // it. Without this the run ends successfully with no R-free, no maps and nothing in the
        // report - indistinguishable from a run that was never given --model at all.
        result.model_validation = validation;
        // The ambiguity warning above was issued before the model was read; take it back only
        // where the model actually settled the indexing.
        if (validation.indexing_decided)
            result.indexing_ambiguity_operators.clear();
        if (validation.indexing_decided && !ctx_.ambiguity_warning_text.empty()) {
            std::erase_if(result.warnings, [](const ReportWarning &w) {
                return w.code == PathologyCode::INDEXING_AMBIGUITY;
            });
            const auto pos = result.merge_statistics_text.find(ctx_.ambiguity_warning_text);
            if (pos != std::string::npos)
                result.merge_statistics_text.erase(pos, ctx_.ambiguity_warning_text.size());
            logger_.Info("Indexing ambiguity resolved against the model; warning withdrawn");
        }
        bool indexing_moved_cell = false;
        if (data_sg_.has_value()) {
            const gemmi::SpaceGroup *adopted =
                AdoptModelFrame(validation, ctx_.merged, *data_sg_,
                                experiment.GetScalingSettings().GetMergeFriedel(), logger_);
            if (adopted->number != data_sg_->number) {
                // The written reflections and the report that describes them, but deliberately not
                // end_msg: the _process.h5 already holds the per-image reflections as they were
                // integrated, and a file whose recorded group did not match its own reflections
                // would mis-merge on a later --mode scale. An enantiomorphic pair merges identically
                // anyway - same Laue class, same absences - so nothing is lost by leaving it.
                experiment.SetSpaceGroup(*adopted);
                result.space_group = *adopted;
                WarnGroupOverridden(*adopted);
            }
            // The unmerged export below comes from the integrated observations, not from the merge,
            // so it follows the same relabeling - otherwise the two files would describe different
            // indexings of one dataset. The enantiomorph is a label, so only the indexing moves it.
            // The cell moves with the indices: an alternative indexing that is only a near-symmetry of
            // the lattice (b within 2% of c, beta within a degree of 90) permutes the axes or flips an
            // angle, and the written cell has to be the one the written indices are on.
            const gemmi::Op &op = validation.indexing_op;
            if (!(op == gemmi::Op::identity())) {
                const UnitCell before = *result.consensus_cell;
                ctx_.reseat_integrated(HklOperator(op));
                indexing_moved_cell = !(*result.consensus_cell == before);
                ctx_.merge_to_written = ctx_.merge_to_written.combine(op);
                ctx_.determined_to_written = ctx_.determined_to_written.combine(op);
                result.setting_operator = IndexTriplet(ctx_.determined_to_written);
            }
        }
        // A model that fits and is written on other axes than the data - the depositor's setting,
        // an I-centred cell, an unreduced triclinic one - takes the files into its own setting,
        // so the reflections and the deposited coordinates can be used together as they are. The
        // validation is then made again on the relabelled data, so the maps and the placed model
        // come out on the same axes as the reflections; what it had decided is kept, since the
        // second one, facing a model already in the data's setting, has nothing left to decide.
        // The same where the model's indexing moved the cell (a near-symmetry, above): the first
        // validation placed the model in the cell as it was before.
        // So too where the free set is not the one the merge drew - taken from --free-flags here, on the axes the
        // files are written on, or inherited from the reference above - so that R_FREE is read on it.
        const bool relabel = config.reference_data.empty()
                             && (!(validation.change_of_basis_op == gemmi::Op::identity()) || indexing_moved_cell);
        const bool free_flags_given = !config.free_flags.empty() || result.reference_free_flags_inherited;
        const bool remake = validation.model_fits && (relabel || free_flags_given);
        const bool forecast_held = ForecastKept(validation);
        if (ahead_.run.valid() && !forecast_held) {
            ahead_.write.set_value(false);
            ahead_.run.wait();
        }
        if (remake) {
            gemmi::Op to_model = validation.change_of_basis_op;
            to_model.tran = {0, 0, 0};
            ModelValidationResult remade;
            if (forecast_held) {
                ahead_.write.set_value(true);
                remade = ahead_.run.get();
                TakeMaps(result.outputs->maps, remade);
                ctx_.relabel_output(to_model.inverse(), "MODEL", &ahead_.merged);
                ahead_.log.ReplayInto(logger_);
            } else {
                if (relabel && !(to_model == gemmi::Op::identity()))
                    ctx_.relabel_output(to_model.inverse(), "MODEL", nullptr);
                if (!config.free_flags.empty()) {
                    free_flags_match = MatchReference(ctx_.merged, config.free_flags, experiment.GetSpaceGroupOrP1());
                    if (free_flags_match.cc >= MIN_REFERENCE_CC
                        && free_flags_match.matched_fraction >= MIN_REFERENCE_MATCHED_FRACTION) {
                        const size_t matched = ApplyReferenceFreeFlags(ctx_.merged, experiment.GetSpaceGroupOrP1(),
                                                                       config.free_flags);
                        result.free_flags_source = "FILE";
                        logger_.Info("R-free flags: taken from --free-flags ({} of {} merged reflections matched; CC "
                                    "{:.3f})", matched, ctx_.merged.size(), free_flags_match.cc);
                    }
                } else if (result.reference_free_flags_inherited)
                    result.free_flags_source = "REFERENCE";
                const auto sg_now = experiment.GetGemmiSpaceGroup();
                ModelValidationSchedule kept_verdict;
                kept_verdict.fit_test = false;
                kept_verdict.gpu_resident_bytes = merge_on_card_;
                remade = ValidateAgainstModel(ctx_.merged, *result.consensus_cell, *config.model,
                                              logger_,
                                              sg_now ? &*sg_now : nullptr,
                                              /*probe_indexing_ambiguity=*/false,
                                              static_cast<size_t>(config.nthreads),
                                              experiment.GetWavelength_A(), report_shell_d_min_, kept_verdict);
                TakeMaps(result.outputs->maps, remade);
            }
            if (remade.ok) {
                KeepModelVerdict(remade, validation);
                validation = std::move(remade);
                result.model_validation = validation;
            } else if (forecast_held) {
                logger_.Warning("Model validation: the validation in the model's setting failed ({}), and the "
                               "first left its maps to it - no maps were made", remade.failure_reason);
            }
        }
        placed_by_rigid_body_ = validation.ok && validation.model_fits;
        // The coordinates that go with the maps just written, in the frame the reflection files
        // beside them carry. Written whenever the validation ran, not only where the rigid-body
        // step moved the model: it is also re-fractionalized into the data cell and may be
        // relabelled to the model's enantiomorph, so "did not move" is not "identical to the input
        // file". A rejected model is scored, placed and mapped like any other, and that is the case
        // where someone most wants to see the model in the density, so it gets its file too.
        // Written beside the reflection files below: nothing after this reads it.
        // The model asked about the twin hypothesis too, where one was written: scored against the
        // subgroup's merge, plainly and as twinned by its law (the twin target, at a scanned fraction),
        // against the answer's merge as above. The maps and the placed model come from whichever merge
        // the model fits better on R-free; the answer's files are the answer's either way - the model
        // chooses the maps, never the merge (see docs/RUGNUX_REPORT.md). A merge made only for the model to
        // test is chosen only where the model fits against its null there too; otherwise it is not written.
        PrepareTwinFile();
        bool maps_from_twin = false;
        if (ModelTwin() && validation.ok) {
            TwinFile &mt = *ModelTwin();
            ProcessResult::TwinSubgroupMerge &mt_report = *ModelTwinEntry();
            const double answer_r_free = validation.r_free;
            const auto twin_r_free = [](const ModelValidationResult &v) {
                return v.twin_target ? std::min(v.r_free, v.r_free_twin) : v.r_free;
            };
            const auto maps_from = [&](const ModelValidationResult &v) {
                return twin_r_free(v) < answer_r_free && (!model_twin_only_ || v.model_fits);
            };
            ModelValidationSchedule twin_schedule;
            twin_schedule.gpu_resident_bytes = merge_on_card_;
            twin_schedule.maps_superseded = [&](const ModelValidationResult &v) { return !maps_from(v); };
            ctx_.phase("Validating against model (twin hypothesis)");
            auto twin_validation = ValidateAgainstModel(
                    mt.merged, mt.cell, *config.model, logger_,
                    &mt.space_group, /*probe_indexing_ambiguity=*/config.reference_data.empty(),
                    static_cast<size_t>(config.nthreads), experiment.GetWavelength_A(), {}, twin_schedule,
                    &mt.law);
            TakeMaps(result.outputs->maps, twin_validation);
            maps_from_twin = twin_validation.ok && maps_from(twin_validation);
            const bool placed_in_twin = twin_validation.ok && twin_validation.model_fits;
            placed_by_rigid_body_ = placed_by_rigid_body_ || placed_in_twin;
            // The subgroup file follows its own validation's indexing, as the answer follows its own:
            // the file, the R-factors and the maps then describe one indexing.
            if (twin_validation.ok) {
                const gemmi::Op op = twin_validation.indexing_op;
                mt.space_group = *AdoptModelFrame(twin_validation, mt.merged, mt.space_group,
                                                  experiment.GetScalingSettings().GetMergeFriedel(), logger_);
                if (!(op == gemmi::Op::identity())) {
                    mt.law = op.inverse().combine(mt.law).combine(op);
                    mt.cell = CellInBasis(mt.cell, HklOperator(op));
                }
                mt_report.twin_law = mt.law.as_hkl().triplet();
                mt_report.space_group = mt.space_group.xhm();
            }
            logger_.Info("Model validation, twin hypothesis: R-free {:.4f} against the answer's merge in {}, "
                        "{:.4f} against the merge in {}{} - the maps and the placed model come from {}",
                        answer_r_free, experiment.GetSpaceGroupOrP1().xhm(), twin_validation.r_free,
                        mt.space_group.xhm(),
                        twin_validation.twin_target
                                ? fmt::format(" and {:.4f} as twinned at a fraction of {:.2f}",
                                              twin_validation.r_free_twin, twin_validation.twin_fraction)
                                : std::string(),
                        maps_from_twin ? "the merge in " + mt.space_group.xhm() : "the answer's merge");
            if (maps_from_twin && twin_validation.placed_model) {
                placed_model_out_ = PlacedModelOutput{twin_validation.placed_model, mt.cell, mt.space_group};
                placed_merged_ = &mt.merged;
            }
            // The model placed there chooses the subgroup where it also fits better there: its files, <prefix>_mr.
            // They carry the model's own group where it has the subgroup's rotations - the screws and the hand are
            // the model's, as the coordinates beside them are, unless the anomalous map at its atoms is inverted -
            // and none of the reflections that group extinguishes. The model is refined in that group, against
            // those reflections: a sibling's merge (SiblingTwinChoices) is labelled with the symmorphic group of
            // its rotations only.
            std::optional<ModelPriorFile> twin_prior;
            bool twin_holds = false;
            if (placed_in_twin && twin_validation.placed_model) {
                const RefinablePlacement r = RefinableIn(twin_validation.placed_model, mt.cell, mt.space_group,
                                                         twin_validation.anomalous_hands_disagree);
                twin_holds = r.holds;
                twin_prior = ModelPriorFile{mt.merged, mt.cell, r.space_group, mt.law, mt.fraction, r.model, mt.merge};
                if (r.space_group.xhm() != mt.space_group.xhm()) {
                    const gemmi::GroupOps lops = r.space_group.operations();
                    std::erase_if(twin_prior->merged, [&](const MergedReflection &r) {
                        return lops.is_systematically_absent({{r.h, r.k, r.l}});
                    });
                }
            }
            // The two hypotheses the model fits within HYPOTHESIS_R_FREE_MARGIN of each other are both carried into
            // refinement, and decided there (see the refinement below): the one not chosen here is the rival.
            // Only where each merge's group holds the model whole (RefinableIn): a refinement of part of the
            // crystal's content is no measure of its hypothesis.
            const RefinablePlacement answer_refinable =
                    RefinableIn(validation.placed_model, *result.consensus_cell, experiment.GetSpaceGroupOrP1(),
                                validation.anomalous_hands_disagree);
            const bool both_fit = validation.model_fits && validation.placed_model && twin_prior
                                  && twin_holds && answer_refinable.holds;
            const bool close = both_fit && std::abs(twin_r_free(twin_validation) - answer_r_free) < HYPOTHESIS_R_FREE_MARGIN;
            if (maps_from_twin && twin_prior) {
                twin_chosen_by_model_ = true;
                model_prior_file_ = std::move(twin_prior);
                result.model_prior_file_suffix = "_mr";
                if (placed_model_out_) {
                    placed_model_out_->model = model_prior_file_->placed;
                    placed_model_out_->space_group = model_prior_file_->space_group;
                    placed_merged_ = &model_prior_file_->merged;
                }
                if (close)
                    rival_ = RivalPlacement{PlacedModelOutput{answer_refinable.model, *result.consensus_cell,
                                                             answer_refinable.space_group},
                                           &ctx_.merged, std::nullopt, answer_r_free};
            } else if (close && !maps_from_twin) {
                PlacedModelOutput p{twin_prior->placed, twin_prior->cell, twin_prior->space_group};
                rival_ = RivalPlacement{std::move(p), nullptr, std::move(twin_prior), twin_r_free(twin_validation)};
            }
            mt_report.maps_from_this_merge = maps_from_twin;
            mt_report.model_validation = std::move(twin_validation);
        }
        // Refined as the answer's merge holds it (RefinableIn): in the model's own group where it has the merge's
        // rotations, so that screws the merge's label leaves open are the model's.
        if (validation.placed_model && !maps_from_twin) {
            const RefinablePlacement r = RefinableIn(validation.placed_model, *result.consensus_cell,
                                                     experiment.GetSpaceGroupOrP1(),
                                                     validation.anomalous_hands_disagree);
            placed_model_out_ = PlacedModelOutput{r.model, *result.consensus_cell, r.space_group};
            placed_merged_ = &ctx_.merged;
        }
    }
    PrepareTwinFile();

    // Molecular replacement: for a prediction, which has no placement of its own; with --mr; and for an
    // experimental structure the rigid body did not place (or could not use: no crystal cell). The model is
    // placed, as many copies as the cell holds, in the groups the answer's merge cannot tell apart and in the
    // twin hypothesis' subgroup. It takes the enantiomorph label into the answer - only past the anomalous
    // veto - and nothing else, never an indexing: a different group or the subgroup it chooses goes to the
    // files of its own, <prefix>_mr, from the merge it was chosen on. It never makes the rigid body's
    // verdict (MODEL_FIT) either; its own null is what placed it.
    if (model_run_ && (ctx_.model_predicted || config.force_mr || !placed_by_rigid_body_) && !ModelCut()) {
        ctx_.phase("Molecular replacement");
        ctx_.step("Molecular replacement");
        TimingMark mark(logger_, "model prior");
        // As before the validation above, which a predicted model or --mr does not run: the engine's card
        // memory goes back before the search reserves its rigid-body engines on the card.
        const size_t merge_on_card = ctx_.release_merge_engine();
        MolecularReplacementResult mr;
        // The merge each candidate's `merge` index names, past the answer's (index 0, null here).
        std::vector<const TwinFile *> mr_twin_files{nullptr};
        if (model_search_run_.valid()) {
            TimingMark wait_mark(logger_, "molecular replacement (beside the analyses) wait");
            mr = model_search_run_.get();
            wait_mark.Stop();
            model_search_log_.ReplayInto(logger_);
        } else {
            std::vector<MRMerge> merges{{"MERGE", &ctx_.merged, *result.consensus_cell, experiment.GetSpaceGroupOrP1()}};
            if (ModelTwin()) {
                merges.push_back({"TWIN_SUBGROUP_MERGE", &ModelTwin()->merged, ModelTwin()->cell,
                                  ModelTwin()->space_group, ModelTwin()->law, ModelTwin()->sibling});
                mr_twin_files.push_back(&*ModelTwin());
            }
            // Every sibling hypothesis, for a model without a group to choose one by (sibling_merges_).
            for (auto &[c, m] : sibling_merges_) {
                ProcessResult::TwinSubgroupMerge t;
                if (auto f = MakeTwinFile(c, m, "_mr", t))
                    sibling_files_.push_back(std::move(*f));
            }
            for (const TwinFile &f : sibling_files_) {
                merges.push_back({"SIBLING_MERGE", &f.merged, f.cell, f.space_group, f.law, true});
                mr_twin_files.push_back(&f);
            }
            mr = SearchModel(merges, logger_);
        }
        if (mr.chosen >= 0) {
            const MRCandidate &c = mr.candidates[mr.chosen];
            if (mr.decision == "ENANTIOMORPH")
                CheckEnantiomorphHand(mr, ctx_.merged, experiment.GetSpaceGroupOrP1(), logger_,
                                      static_cast<size_t>(config.nthreads), merge_on_card);
            if (mr.decision == "ENANTIOMORPH") {
                // A change of label only (see ValidateAgainstModel): the two groups index identically.
                experiment.SetSpaceGroup(c.space_group);
                result.space_group = c.space_group;
                WarnGroupOverridden(c.space_group);
                if (twin_file_ && twin_file_->space_group.is_enantiomorphic()) {
                    gemmi::GroupOps e = twin_file_->space_group.operations();
                    e.change_basis_forward(twin_file_->space_group.change_of_hand_op());
                    if (const gemmi::SpaceGroup *other = gemmi::find_spacegroup_by_ops(e))
                        twin_file_->space_group = *other;
                }
                logger_.Info("Molecular replacement: the answer is relabelled {}, the enantiomorph the placed model chose "
                            "(fit {:+.1f} sd over its null, anomalous map at its atoms not inverted, {:.3f} s)",
                            c.space_group.xhm(), mr.hand_check.fit_sigma, mr.hand_check.seconds);
            } else if (mr.decision == "SPACE_GROUP") {
                ModelPriorFile f{ctx_.merged, *result.consensus_cell, c.space_group, std::nullopt, {}, c.placed};
                const gemmi::GroupOps gops = c.space_group.operations();
                std::erase_if(f.merged, [&](const MergedReflection &r) {
                    return gops.is_systematically_absent({{r.h, r.k, r.l}});
                });
                model_prior_file_ = std::move(f);
            } else if (mr.decision == "TWIN_SUBGROUP" && c.merge > 0
                       && static_cast<size_t>(c.merge) < mr_twin_files.size()) {
                const TwinFile &tf = *mr_twin_files[c.merge];
                model_prior_file_ = ModelPriorFile{tf.merged, tf.cell, c.space_group, tf.law, tf.fraction, c.placed,
                                                  tf.merge};
                if (c.space_group.xhm() != tf.space_group.xhm()) {
                    const gemmi::GroupOps gops = c.space_group.operations();
                    std::erase_if(model_prior_file_->merged, [&](const MergedReflection &r) {
                        return gops.is_systematically_absent({{r.h, r.k, r.l}});
                    });
                }
                twin_chosen_by_model_ = ModelTwin() && &tf == &*ModelTwin();
            }
            result.model_prior_file_suffix = model_prior_file_ ? "_mr" : "";
            // The maps, the R-factors and CC(model, data): the placement validated against the merge it was
            // chosen on, with nothing left for that validation to decide. The rigid body's verdict stays.
            const ModelPriorFile *own = model_prior_file_ ? &*model_prior_file_ : nullptr;
            const gemmi::SpaceGroup data_sg = own ? own->space_group : experiment.GetSpaceGroupOrP1();
            const UnitCell cell = own ? own->cell : *result.consensus_cell;
            ctx_.phase("Validating against model (molecular replacement)");
            ModelValidationResult v = ValidatePlacement(
                    own ? own->merged : ctx_.merged, cell, data_sg, *config.model, *c.placed,
                    experiment.GetWavelength_A(), report_shell_d_min_, static_cast<size_t>(config.nthreads),
                    merge_on_card, result.model_validation ? &*result.model_validation : nullptr, logger_);
            // Its maps go beside the files of the merge it was validated against.
            TakeMaps(own ? result.outputs->model_prior_maps : result.outputs->maps, v);
            v.maps_suffix = result.model_prior_file_suffix;
            if (v.ok) {
                // Refined where it was chosen: in the group of the model's choice, against that choice's merge.
                if (own) {
                    model_prior_file_->placed = v.placed_model;
                    placed_model_out_ = PlacedModelOutput{v.placed_model, cell, data_sg};
                    placed_merged_ = &model_prior_file_->merged;
                } else {
                    placed_model_out_ = PlacedModelOutput{v.placed_model, cell, data_sg};
                    placed_merged_ = &ctx_.merged;
                }
                result.model_validation = std::move(v);
            }
        }
        result.model_prior = std::move(mr);
    }
    if (!validated_first)
        finish_analyses();
}

void ModelStage::ReportSymmetryHypotheses() {
    DiffractionExperiment &experiment = ctx_.experiment;
    ProcessResult &result = ctx_.result;
    const SymmetryHypotheses &h = ctx_.hypotheses;
    // The symmetry hypotheses a refused promotion leaves (SiblingTwinChoices), on the axes the answer is written
    // on: report only, whether or not a model tested one.
    if (!h.sibling_choices.empty() && result.space_group_search
        && result.space_group_search->refused_point_group_representative) {
        const auto moved = [&](TwinSubgroupChoice c) {
            if (!(ctx_.merge_to_written == gemmi::Op::identity()))
                MoveTwinSubgroupChoice(c, ctx_.merge_to_written.inverse());
            return c;
        };
        const auto &search = *result.space_group_search;
        ProcessResult::SymmetryHypothesis adopted{experiment.GetSpaceGroupOrP1().xhm(), {}, "ADOPTED", false};
        adopted.tested_by_model = result.model_validation && result.model_validation->ok;
        result.symmetry_hypotheses.push_back(adopted);
        // The index-2 subgroup of the refused group that is not a sibling has the adopted group's rotations: it,
        // twinned by a law of the refused group outside it.
        for (const auto &t : IndexTwoTwinSubgroups(*search.refused_point_group_representative))
            if (std::none_of(h.sibling_choices.begin(), h.sibling_choices.end(), [&](const TwinSubgroupChoice &c) {
                    return SortedRotations(c.subgroup.operations()) == SortedRotations(t.subgroup.operations());
                })) {
                const TwinSubgroupChoice c = moved({t.subgroup, t.laws.front(), {}, false});
                result.symmetry_hypotheses.push_back(
                        {adopted.space_group, c.law.as_hkl().triplet('h'), "ADOPTED_TWINNED", adopted.tested_by_model});
            }
        for (const auto &sc : h.sibling_choices) {
            const TwinSubgroupChoice c = moved(sc);
            const bool tested = (!sibling_files_.empty() && result.model_prior)
                                || h.sibling_for_model == sc.subgroup.xhm()
                                && ((model_twin_report_ && model_twin_report_->model_validation)
                                    || (result.twin_subgroup_merge && result.twin_subgroup_merge->model_validation)
                                    || result.model_prior);
            result.symmetry_hypotheses.push_back({c.subgroup.xhm(), c.law.as_hkl().triplet('h'), "SIBLING_TWINNED",
                                                  tested});
        }
    }
}

void ModelStage::Refine() {
    DiffractionExperiment &experiment = ctx_.experiment;
    ProcessResult &result = ctx_.result;
    const ProcessConfig &config = ctx_.config;
    if (model_run_) {
        result.model_placement = placed_by_rigid_body_ ? "RIGID_BODY"
                                 : result.model_prior && result.model_prior->chosen >= 0 ? "MR" : "NOT_PLACED";
        // A model that was asked for and could not be used has to say so where anyone will see it. Without
        // this the run ends successfully with no R-free, no maps and nothing in the report - indistinguishable
        // from a run that was never given --model at all. A model that was used and not placed is a result.
        // So is a model of another lattice (MODEL_VALIDATION=CELL_MISMATCH in its own section): it says which
        // model was given, not anything about the data, whose verdict must not depend on it.
        std::string why = result.model_validation ? result.model_validation->failure_reason : std::string();
        if (why.empty() && result.model_prior && !result.model_prior->ok)
            why = "the model could not be searched for: " + result.model_prior->failure_reason;
        const bool cell_mismatch = result.model_validation && result.model_validation->cell_mismatch;
        if (!(result.model_validation && result.model_validation->ok) && !why.empty() && !cell_mismatch)
            result.warnings.push_back({PathologyCode::MODEL_NOT_VALIDATED, "Model validation did not run: " + why});
        // The outcome, as notes of the step that decided it
        if (result.model_prior) {
            const MolecularReplacementResult &mp = *result.model_prior;
            if (mp.chosen >= 0) {
                const MRCandidate &c = mp.candidates[mp.chosen];
                ctx_.note(fmt::format("placed {} {} in {}: TFZ {:.1f}, RFZ {:.1f}", c.copies, c.copies == 1 ? "copy" : "copies",
                                 c.space_group.xhm(), c.tf_z, c.rf_z));
            } else
                ctx_.note(mp.ok ? mp.decision : "not searched: " + mp.failure_reason);
        }
        if (result.model_validation && result.model_validation->ok) {
            const ModelValidationResult &v = *result.model_validation;
            std::string note = fmt::format("R-work {:.3f}, R-free {:.3f} (unrefined)", v.r_work, v.r_free);
            if (std::isfinite(v.cc_model_overall))
                note += fmt::format(", CC(model, data) {:.3f}", v.cc_model_overall);
            ctx_.note(note);
            if (v.rigid_body_applied)
                ctx_.note(fmt::format("rigid body: {:.2f} deg, {:.2f} A", v.rigid_body_angle_deg, v.rigid_body_shift_A));
        }
        // The placed model refined against the merge it was placed on, after everything above has been decided,
        // so that nothing reads what it finds - and after the notes above, which belong to the step that placed
        // the model. Only a model that was placed: one the rigid body rejected and molecular replacement did not
        // place has nothing to refine. Left out, as the model is, on a cut.
        const bool refine_cut = ctx_.cut && ctx_.cut();
        if (refine_cut && config.refine && result.model_placement != "NOT_PLACED")
            ctx_.note("cut: the refinement is left out");
        if (config.refine && !refine_cut && result.model_placement != "NOT_PLACED" && placed_model_out_
            && placed_merged_ != nullptr && result.model_validation && result.model_validation->ok) {
            ctx_.phase("Refining the model");
            ctx_.step("Refinement");
            TimingMark mark(logger_, "refinement");
            RefinementSettings settings = PlacedModelRefinementSettings(
                    result, static_cast<size_t>(config.nthreads), config.refine_solvent, config.restraints,
                    ctx_.merge_engine_bytes());
            // A cut (the broker's deadline or cancel, Ctrl+C) cuts a running refinement short, keeping what it has
            settings.cancel = ctx_.cancel;
            const PlacedModelOutput p = *placed_model_out_;   // a copy: a rival taken below replaces *placed_model_out_
            // In the group RefinableIn chose: the model's own where it has the rotations of the group written -
            // the screws are then the model's, as its fit already took them - so a model whose screws the merge
            // did not decide (I2(1)3 written I23, P6_3 written P6 with no 00l measured), or whose screws lie on
            // other axes (P2_12_12 written, the model's P2_12_2_1 on the same cell), does not pack its copies
            // wrongly. The reflections that group extinguishes are left out.
            const gemmi::SpaceGroup refine_sg = p.space_group;
            std::vector<MergedReflection> refine_merged;
            if (const gemmi::SpaceGroup written = experiment.GetSpaceGroupOrP1();
                refine_sg.xhm() != written.xhm()
                && SortedRotations(refine_sg.operations()) == SortedRotations(written.operations())) {
                logger_.Info("Refinement: in the model's {}, the group it was validated in, not the written {}",
                            refine_sg.xhm(), written.xhm());
                const gemmi::GroupOps ops = refine_sg.operations();
                for (const MergedReflection &r : *placed_merged_)
                    if (!ops.is_systematically_absent({{r.h, r.k, r.l}}))
                        refine_merged.push_back(r);
            }
            // processing-inert: a refinement that fails is reported, and the run goes on to its other outputs
            RefinementResult refined = RefinePlacedModel(*p.model, refine_merged.empty() ? *placed_merged_ : refine_merged,
                                                         p.cell, refine_sg, experiment.GetWavelength_A(), settings, logger_);
            // The rival hypothesis (see RivalPlacement), refined the same way, and the two decided on the refined
            // R-free: each refinement has made its own twin decision against its own null, so what is compared is
            // the best each hypothesis can do. The validation's choice stands unless the rival beats it by
            // REFINEMENT_PATH_NOISE.
            if (rival_ && refined.ok && !refined.cancelled) {
                ctx_.phase("Refining the model (rival symmetry hypothesis)");
                const RivalPlacement &rv = *rival_;
                const std::vector<MergedReflection> &rv_merged = rv.prior ? rv.prior->merged : *rv.merged;
                RefinementResult other = RefinePlacedModel(*rv.placed.model, rv_merged, rv.placed.cell, rv.placed.space_group,
                                                           experiment.GetWavelength_A(), settings, logger_);
                ProcessResult::RivalRefinement rr;
                rr.space_group = rv.placed.space_group.xhm();
                rr.merge = rv.prior ? "TWIN_SUBGROUP_MERGE" : "MERGE";
                rr.chosen_space_group = p.space_group.xhm();
                rr.chosen_r_free = refined.r_free;
                if (other.ok) {
                    rr.r_work = other.r_work;
                    rr.r_free = other.r_free;
                    rr.twin = other.twin_decision;
                    rr.twin_law = other.twin_law;
                }
                rr.replaced = other.ok && !other.cancelled && other.r_free < refined.r_free - REFINEMENT_PATH_NOISE;
                logger_.Info("Symmetry hypotheses: refined in {} R-free {:.4f}{}, in {} (the rival) {} - {}",
                            p.space_group.xhm(), refined.r_free,
                            refined.twin_decision == "TWINNED" ? " twinned by " + refined.twin_law : std::string(),
                            rr.space_group,
                            other.ok ? fmt::format("R-free {:.4f}{}", other.r_free,
                                                   other.twin_decision == "TWINNED" ? " twinned by " + other.twin_law
                                                                                    : std::string())
                                     : other.failure_reason,
                            rr.replaced ? "the rival is taken" : "the validation's choice stands");
                if (rr.replaced) {
                    // The model's choice moves with it: the twin hypothesis' files where the rival is it, none
                    // (the answer's merge) where it is the answer.
                    if (rival_->prior) {
                        model_prior_file_ = std::move(rival_->prior);
                        result.model_prior_file_suffix = "_mr";
                        twin_chosen_by_model_ = true;
                        placed_model_out_ = PlacedModelOutput{model_prior_file_->placed, model_prior_file_->cell,
                                                             model_prior_file_->space_group};
                    } else {
                        model_prior_file_.reset();
                        result.model_prior_file_suffix.clear();
                        twin_chosen_by_model_ = false;
                        placed_model_out_ = rival_->placed;
                    }
                    refined = std::move(other);
                }
                result.rival_refinement = std::move(rr);
                result.model_choice_decided_by = "REFINEMENT";
            }
            const PlacedModelOutput &p_final = *placed_model_out_;
            group_refinement_ = settings;
            if (refined.ok) {
                // in the group it was refined in: the model's own where that is a subgroup of the data's (RefineModel)
                const gemmi::SpaceGroup *refined_in = gemmi::find_spacegroup_by_name(refined.space_group);
                result.outputs->refined_model = PlacedModelOutput{refined.model, p_final.cell,
                                                                  refined_in ? *refined_in : p_final.space_group};
                result.outputs->refined_maps = refined.maps;
                result.outputs->blobs = refined.blobs;
                result.outputs->solvent = refined.solvent;
                result.outputs->solvent_build = refined.solvent_build;
                ctx_.note(fmt::format("refined{}: R-work {:.3f}, R-free {:.3f}, rmsd bonds {:.3f} A, {} blobs",
                                 refined.cancelled ? " (cut short)" : "", refined.r_work, refined.r_free,
                                 refined.geometry.rmsd_bonds, refined.blobs.size()));
            } else
                logger_.Warning("Refinement did not run: {}", refined.failure_reason);
            result.refinement = std::move(refined);
        }
        // The twin hypothesis' merge made only for the model to test: written, and reported, only where it chose it.
        if (model_twin_only_ && !twin_chosen_by_model_) {
            ModelTwin().reset();
            ModelTwinEntry().reset();
        }
        result.model_twin_subgroup_merge = model_twin_report_;
        if (model_prior_file_) {
            result.model_prior_file_space_group = model_prior_file_->space_group.xhm();
            if (model_prior_file_->law)
                result.model_prior_file_twin_law = model_prior_file_->law->as_hkl().triplet('h');
        }
        if (result.model_choice_decided_by.empty() && result.model_validation && result.model_validation->ok)
            result.model_choice_decided_by = "VALIDATION";
        // A model placed nowhere - the rigid body rejected it and molecular replacement did not place it - is no
        // model of this crystal: its R-factors stay in the report as the negative result, but no coordinates or
        // maps are written for it, which would read as a placement.
        if (result.model_placement == "NOT_PLACED") {
            placed_model_out_.reset();
            result.outputs->maps.reset();
            result.outputs->model_prior_maps.reset();
        }
        result.outputs->placed_model = placed_model_out_;
    }
}

void ModelStage::Files(const ErrorModelReport &em_report) {
    DiffractionExperiment &experiment = ctx_.experiment;
    ProcessResult &result = ctx_.result;
    const ProcessConfig &config = ctx_.config;
    // The twin hypothesis beside it (PrepareTwinFile): the reflection files only, with the
    // law and its fraction in the mmCIF's _pdbx_reflns_twin.
    if (twin_file_) {
        DiffractionExperiment twin_x = experiment;
        twin_x.SetSpaceGroup(twin_file_->space_group);
        TwinningAnalysisResult law;
        law.twin_law_operator = twin_file_->law.as_hkl().triplet();
        law.twin_law_fraction = std::isfinite(twin_file_->fraction.fraction) ? twin_file_->fraction.fraction : 0.5;
        const ErrorModelReport twin_em{
                twin_merge_->isa > 0 && twin_merge_->isa_resolved ? fmt::format("{:.2f}", twin_merge_->isa) : "?",
                std::string(), twin_merge_->error_model_a > 0 ? fmt::format("{:.3f}", twin_merge_->error_model_a)
                                                             : std::string(),
                twin_merge_->error_model_b > 0 ? fmt::format("{:.4e}", twin_merge_->error_model_b)
                                              : std::string()};
        result.outputs->twin = MergedOutput{result.twin_subgroup_merge->file_suffix,
                                            MergedMtzTable(twin_file_->merged, twin_file_->cell, twin_x,
                                                           config.provenance),
                                            twin_file_->merged, twin_file_->cell, twin_x, twin_merge_->statistics,
                                            twin_em, law, {}};
    }
    // The predicted model's choice (see ModelPriorFile): its reflections, from the merge it was
    // chosen on and labelled with the group it chose, and the model as it placed it.
    if (model_prior_file_) {
        const ModelPriorFile &f = *model_prior_file_;
        DiffractionExperiment mr_x = experiment;
        mr_x.SetSpaceGroup(f.space_group);
        TwinningAnalysisResult law;
        const MergeStatistics *statistics = &ctx_.statistics;
        ErrorModelReport mr_em = em_report;
        if (f.law) {
            const RotationScaleMerge::Result &tm = *f.twin_merge;
            law.twin_law_operator = f.law->as_hkl().triplet();
            law.twin_law_fraction = std::isfinite(f.fraction.fraction) ? f.fraction.fraction : 0.5;
            statistics = &tm.statistics;
            mr_em = ErrorModelReport{
                    tm.isa > 0 && tm.isa_resolved ? fmt::format("{:.2f}", tm.isa) : "?",
                    std::string(), tm.error_model_a > 0 ? fmt::format("{:.3f}", tm.error_model_a) : std::string(),
                    tm.error_model_b > 0 ? fmt::format("{:.4e}", tm.error_model_b) : std::string()};
        }
        result.outputs->model_prior = MergedOutput{result.model_prior_file_suffix,
                                                   MergedMtzTable(f.merged, f.cell, mr_x, config.provenance),
                                                   f.merged, f.cell, mr_x, *statistics, mr_em, law, {}};
        if (f.placed)
            result.outputs->model_prior_placed_model = PlacedModelOutput{f.placed, f.cell, f.space_group};
    }
}

void ModelStage::Groups(const std::function<std::vector<MergedOutput>()> &reference_halves) {
    DiffractionExperiment &experiment = ctx_.experiment;
    ProcessResult &result = ctx_.result;
    const ProcessConfig &config = ctx_.config;
    // Each group against the run's model, where it was placed on the answer's merge, which the groups are
    // written on: not where the model chose the twin hypothesis' (<prefix>_mr), another merge and group.
    if (result.outputs->placed_model && model_prior_file_)
        logger_.Warning("The groups get no maps or refined models: the model was placed on the merge "
                       "written as {}, not on the groups' merges", result.model_prior_file_suffix);
    else if (result.outputs->placed_model) {
        ctx_.phase("Groups against the model");
        TimingMark mark(logger_, "groups against the model");
        for (const MergedOutput &g: result.outputs->groups)
            result.outputs->group_models.push_back(
                    GroupModel(g, *result.outputs->placed_model, *config.model, experiment.GetWavelength_A(),
                               group_refinement_ && result.refinement && result.refinement->ok
                                       ? &*group_refinement_ : nullptr,
                               static_cast<size_t>(config.nthreads), merge_on_card_, logger_));
        // Every other group against the reference, beside the null of its two halves
        if (config.group_names.size() > 1) {
            const std::string &ref = config.group_names[config.reference_group];
            const auto halves = reference_halves();
            GroupDifferenceMaps(result.outputs->groups, result.outputs->group_models,
                                "_" + ref, *result.outputs->placed_model,
                                experiment.GetWavelength_A(), halves, logger_);
        }
    }
}
