// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "StillsLiveMerge.h"

#include <chrono>
#include <ctime>

#include "../common/ParallelFor.h"
#include "../common/time_utc.h"
#include "../image_analysis/scale_merge/AnisotropyAnalysis.h"
#include "../image_analysis/scale_merge/Merge.h"
#include "../image_analysis/scale_merge/ReferenceFreeReindex.h"
#include "../image_analysis/scale_merge/ReindexAmbiguity.h"
#include "../image_analysis/scale_merge/ScaleOnTheFly.h"
#include "../image_analysis/scale_merge/SublatticeRelabel.h"

namespace {
    size_t ImagesWithReflections(const std::vector<IntegrationOutcome> &outcomes) {
        size_t n = 0;
        for (const auto &o : outcomes)
            n += !o.stills.empty();
        return n;
    }

    void FlagIceRings(std::vector<IntegrationOutcome> &outcomes, float ice_width, int nthreads) {
        ParallelChunks(static_cast<int>(outcomes.size()), nthreads, [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i)
                for (auto &r : outcomes[i].stills)
                    r.on_ice_ring = IsOnIceRing(r.d, ice_width);
        });
    }

    void LeaveOutOtherCellForms(std::vector<IntegrationOutcome> &outcomes, const DiffractionExperiment &x,
                                const std::optional<UnitCell> &given_cell, Logger &logger) {
        if (given_cell)
            LeaveOutOtherCellForms(outcomes, *given_cell, logger);
        else
            LeaveOutMinorCellForm(outcomes, x.GetUnitCell().value(), x.GetIndexingSettings(), logger);
    }

    // The ambiguity operators of the cell and group merged in; empty where there is none.
    std::vector<gemmi::Op> AmbiguityOperators(const DiffractionExperiment &x) {
        const auto sg = x.GetGemmiSpaceGroup();
        if (!sg)
            return {};
        return ReindexAmbiguityOperators(*x.GetUnitCell(), *sg);
    }
}

StillsMergeOutput MergeStills(DiffractionExperiment experiment, std::vector<IntegrationOutcome> &outcomes,
                              const std::optional<UnitCell> &given_cell,
                              const std::optional<StillsRunWidth> &run_width,
                              const std::vector<MergedReflection> &reference_data, bool flag_ice, float ice_width,
                              int nthreads, Logger &logger, const ObservationSpill &spill) {
    const auto t0 = std::chrono::steady_clock::now();
    StillsMergeOutput out;
    const UnitCell cell = experiment.GetUnitCell().value();
    LeaveOutOtherCellForms(outcomes, experiment, given_cell, logger);
    // A crystal indexed in a lattice containing the run's cell is put on that cell, as --mode mx does.
    const auto relabel = RelabelOnSublattice(outcomes, cell, experiment.GetIndexingSettings(), nthreads);
    logger.Info("Put {} crystal(s) indexed in a lattice containing the run's cell on that cell", relabel.frames);
    out.images = ImagesWithReflections(outcomes);
    experiment.ImagesPerTrigger(static_cast<int64_t>(out.images));
    if (flag_ice)
        FlagIceRings(outcomes, ice_width, nthreads);
    if (const auto ops = AmbiguityOperators(experiment); !ops.empty()) {
        const auto rf = ResolveIndexingAmbiguity(outcomes, experiment, cell, ops, reference_data, nthreads, spill);
        LogCellMetric(logger, rf.model.metric, ops, rf.metric_log_odds);
        logger.Info("Indexing ambiguity resolved {}: {} of {} crystals reindexed; median separation {:.1f} sigma, "
                    "{:.0f}% of crystals decided at over 3 sigma (CC with the rest {:.3f} as chosen, {:.3f} "
                    "otherwise); {} crystal(s) where the cell outweighed the intensities",
                    reference_data.empty() ? "from the data" : "against the reference and from the data",
                    rf.reindexed, rf.crystals, rf.median_sigma, 100.0 * rf.decided_fraction, rf.cc_chosen,
                    rf.cc_other, rf.cell_moved);
        if (!reference_data.empty())
            logger.Info("Indexing ambiguity: {} of {} crystals put by the data and their cells into another "
                        "indexing than the reference alone would", rf.reference_overruled, rf.crystals);
        out.ambiguity = rf;
    }
    out.merge = StillsScaleMerge(experiment, outcomes, cell, run_width, reference_data, /*for_search=*/false,
                                 /*verdicts=*/false, nthreads, logger, [](const std::string &) {}, spill);
    AnalyseStillsMerge(out, experiment, outcomes, nthreads, logger);
    out.seconds = SecondsSince(t0);
    return out;
}

void AnalyseStillsMerge(StillsMergeOutput &out, const DiffractionExperiment &experiment,
                        const std::vector<IntegrationOutcome> &outcomes, int nthreads, Logger &logger) {
    const auto t0 = std::chrono::steady_clock::now();
    const gemmi::UnitCell cell(experiment.GetUnitCell().value());
    const auto sg_opt = experiment.GetGemmiSpaceGroup();
    const gemmi::SpaceGroup *sg = sg_opt ? &*sg_opt : nullptr;
    // The pseudo-translation first: the twin verdict must know whether its own L-test was biased by one.
    out.tncs = AnalyzeTranslationalNCS(out.merge.merged, cell, sg, 30, 0, nthreads);
    const double tncs_s = SecondsSince(t0);
    out.twinning = AnalyzeTwinning(out.merge.merged, sg, 20, TranslationalNCSVectorForLTest(out.tncs),
                                   sg ? sg->centring_type() : 'P', &cell);
    const double twinning_s = SecondsSince(t0) - tncs_s;
    // The unmerged observations measure the anisotropy's systematic-error floor, a scale that does not improve
    // with their number (AnisotropyAnalysis.cpp), and measuring it is nearly all of what the analyses cost: 5.6 s
    // of 5.7 on 16M observations (54k crystals, 8 threads), linear in their number, where a live merge of 160k
    // images is to be reported within seconds. The first crystals' observations up to this many are enough: on
    // that run the floor read 0.76 A^2 on the first 4M and 0.78 A^2 on all 16M. (ScaledObservations gathers
    // only the reflections the floor keeps, which on such a run is a few per cent of them, and of those only
    // the first this many.)
    constexpr size_t FLOOR_OBSERVATIONS = 4'000'000;
    size_t gathered = 0;
    const auto observations = ScaledObservations(outcomes, false, sg, 0.0f, 0.5, nthreads, FLOOR_OBSERVATIONS, &gathered);
    const double gather_s = SecondsSince(t0) - tncs_s - twinning_s;
    AnisotropyRunInfo run;
    run.nthreads = nthreads;
    out.merge.statistics.anisotropy = AnalyzeAnisotropy(out.merge.merged, observations, cell, sg, run);
    logger.Info("Stills merge analyses in {:.2f} s: pseudo-translation {:.2f} s, twinning {:.2f} s, anisotropy {:.2f} s "
                "({:.2f} s of it gathering {} observations, {} used)", SecondsSince(t0), tncs_s, twinning_s,
                SecondsSince(t0) - tncs_s - twinning_s, gather_s, gathered, observations.size());
    if (out.tncs.measurable)
        logger.Info("{}", TranslationalNCSToText(out.tncs));
    logger.Info("{}", TwinningAnalysisToText(out.twinning));
    logger.Info("{}", AnisotropyToText(out.merge.statistics.anisotropy));
}

StillsLiveMerge::StillsLiveMerge(const DiffractionExperiment &in_experiment, int64_t images,
                                 std::optional<UnitCell> in_given_cell, std::optional<StillsRunWidth> in_run_width,
                                 bool in_flag_ice, float in_ice_width, Logger &in_logger)
    : experiment(in_experiment), given_cell(std::move(in_given_cell)), flag_ice(in_flag_ice),
      ice_width(in_ice_width), logger(in_logger), outcomes(images), run_width(std::move(in_run_width)) {}

void StillsLiveMerge::Cell(const UnitCell &cell) {
    experiment.SetUnitCell(cell);
}

void StillsLiveMerge::SpaceGroup(const gemmi::SpaceGroup &space_group) {
    experiment.SetSpaceGroup(space_group);
}

void StillsLiveMerge::Add(int64_t image, IntegrationOutcome &&outcome) {
    ++added;
    if (outcome.stills.empty())
        return;
    outcomes.at(image) = std::move(outcome);
    pending.push_back(image);
}

int64_t StillsLiveMerge::Added() const {
    return added;
}

StillsMergeOutput StillsLiveMerge::Checkpoint(int nthreads) {
    const auto t0 = std::chrono::steady_clock::now();
    StillsMergeOutput out;
    if (!checkpointed) {
        // The frames so far, merged cold - the ambiguity resolved reference-free, every crystal scaled and
        // post-refined - and kept so.
        ops = AmbiguityOperators(experiment);
        out = MergeStills(experiment, outcomes, given_cell, run_width, {}, flag_ice, ice_width, nthreads, logger);
        ambiguity = out.ambiguity;
        ambiguity.choice.resize(outcomes.size(), -1);
        run_width = out.merge.used_width;
        prior = out.merge.used_prior;
        error_model = out.merge.error_model;
        checkpointed = true;
    } else {
        Prepare(nthreads);
        LeaveOutOtherForms();
        Finish(out, nthreads);
    }
    pending.clear();
    // The crystals after this one are prepared against the merge of all those so far.
    reference = MergeAll(experiment, outcomes, nthreads, experiment.GetUnitCell());
    out.seconds = SecondsSince(t0);
    return out;
}

void StillsLiveMerge::Prepare(int nthreads) {
    if (!checkpointed || pending.empty())
        return;
    const UnitCell cell = experiment.GetUnitCell().value();
    std::vector<IntegrationOutcome> batch;
    batch.reserve(pending.size());
    for (const int64_t i : pending)
        batch.push_back(std::move(outcomes[i]));

    // As MergeStills prepares the crystals of a checkpoint, one at a time against its merge.
    RelabelOnSublattice(batch, cell, experiment.GetIndexingSettings(), nthreads);
    if (flag_ice)
        FlagIceRings(batch, ice_width, nthreads);
    if (!ops.empty()) {
        const ReindexAmbiguityResolver resolver(experiment, reference);
        ParallelFor(static_cast<int>(batch.size()), nthreads, [&](int i) {
            ambiguity.choice[pending[i]] = ReindexOnReference(batch[i], resolver, ops, ambiguity.model);
        });
    }
    const ScaleOnTheFly scaling(experiment, reference);
    ParallelFor(static_cast<int>(batch.size()), nthreads, [&](int i) { scaling.Scale(batch[i]); });
    if (run_width && prior && experiment.GetScalingSettings().GetStillsPartialityRefine())
        StillsPartialityRefine(experiment).RefineAgainst(batch, nthreads, cell, reference, *run_width, *prior);

    for (size_t k = 0; k < pending.size(); ++k)
        outcomes[pending[k]] = std::move(batch[k]);
    pending.clear();
}

StillsMergeOutput StillsLiveMerge::Final(int nthreads, bool full_scaling) {
    if (!checkpointed || full_scaling)
        return MergeStills(experiment, outcomes, given_cell, run_width, {}, flag_ice, ice_width, nthreads, logger);
    const auto t0 = std::chrono::steady_clock::now();
    Prepare(nthreads);
    LeaveOutOtherForms();
    StillsMergeOutput out;
    Finish(out, nthreads);
    out.seconds = SecondsSince(t0);
    return out;
}

std::vector<IntegrationOutcome> StillsLiveMerge::TakeOutcomes() {
    return std::move(outcomes);
}

void StillsLiveMerge::LeaveOutOtherForms() {
    // Decided on the whole population, as MergeStills decides it.
    LeaveOutOtherCellForms(outcomes, experiment, given_cell, logger);
}

void StillsLiveMerge::Finish(StillsMergeOutput &out, int nthreads) {
    if (const size_t moved = RelabelRunIndexing(outcomes, ambiguity.choice, experiment, ops, ambiguity.model.metric);
        moved > 0)
        logger.Info("Indexing ambiguity: the run relabelled as a whole, {} crystals moved", moved);
    out.ambiguity = ambiguity;
    // Every crystal is scaled and post-refined: what is left of StillsScaleMerge is its merge.
    ScaleOnTheFly::RejectCollapsedScales(outcomes);
    out.images = ImagesWithReflections(outcomes);
    DiffractionExperiment x(experiment);
    x.ImagesPerTrigger(static_cast<int64_t>(out.images));
    StillsMergeScaled(x, outcomes, x.GetUnitCell(), {}, /*for_search=*/false, /*verdicts=*/false,
                      nthreads, logger, [](const std::string &) {}, out.merge, error_model);
    error_model = out.merge.error_model;
    AnalyseStillsMerge(out, x, outcomes, nthreads, logger);
}

StillsMergeOutput ReplayLiveStillsMerge(const DiffractionExperiment &experiment,
                                        std::vector<IntegrationOutcome> &outcomes,
                                        const std::optional<UnitCell> &given_cell,
                                        const std::optional<StillsRunWidth> &run_width, bool flag_ice, float ice_width,
                                        const std::vector<double> &checkpoints, bool final_full, int nthreads,
                                        Logger &logger) {
    constexpr int64_t PREPARE_EVERY = 500;   // frames between two Prepare calls after a checkpoint
    // CPU time of the whole process, all threads: what each part costs the machine, whatever else runs on it
    const auto cpu_s = [] { return static_cast<double>(std::clock()) / CLOCKS_PER_SEC; };
    const auto n = static_cast<int64_t>(outcomes.size());
    StillsLiveMerge live(experiment, n, given_cell, run_width, flag_ice, ice_width, logger);
    size_t next = 0;
    double prepare_s = 0.0, prepare_cpu_s = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        live.Add(i, std::move(outcomes[i]));
        if (next < checkpoints.size() && live.Added() >= std::llround(checkpoints[next] * static_cast<double>(n))) {
            const double c0 = cpu_s();
            const auto c = live.Checkpoint(nthreads);
            logger.Info("Live checkpoint at {:.0f}% of the frames: {} frames merged in {:.2f} s ({:.1f} CPU s), "
                        "{:.2f} A, CC1/2 {:.4f}", 100.0 * checkpoints[next], c.images, c.seconds, cpu_s() - c0,
                        c.merge.statistics.overall.d_min, c.merge.statistics.overall.cc_half);
            ++next;
        } else if (next > 0 && live.Added() % PREPARE_EVERY == 0) {
            const auto t0 = std::chrono::steady_clock::now();
            const double c0 = cpu_s();
            live.Prepare(nthreads);
            prepare_s += SecondsSince(t0);
            prepare_cpu_s += cpu_s() - c0;
        }
    }
    logger.Info("Live: crystals prepared between the checkpoints and the end in {:.2f} s ({:.1f} CPU s)", prepare_s,
                prepare_cpu_s);
    const double c0 = cpu_s();
    auto out = live.Final(nthreads, final_full);
    logger.Info("Live: the merge after the last frame took {:.2f} s ({:.1f} CPU s, {} frames)", out.seconds,
                cpu_s() - c0, out.images);
    outcomes = live.TakeOutcomes();
    return out;
}

ProcessResult StillsLiveResult(const DiffractionExperiment &experiment, const StillsMergeOutput &out,
                               int64_t images_analysed, int64_t images_indexed) {
    ProcessResult result;
    result.images_processed = static_cast<uint64_t>(images_analysed);
    if (images_analysed > 0)
        result.indexing_rate = static_cast<float>(images_indexed) / static_cast<float>(images_analysed);
    result.images_indexed = images_indexed;
    result.consensus_cell = experiment.GetUnitCell();
    result.space_group = experiment.GetGemmiSpaceGroup();
    result.powder_measured = false;
    result.has_merge_statistics = true;
    result.merge_statistics = out.merge.statistics;
    result.resolution_fit_A = out.merge.resolution_fit_A;
    result.error_model_isa = out.merge.isa;
    result.error_model_isa_resolved = out.merge.isa_resolved;
    result.error_model_a = out.merge.a;
    result.error_model_b = out.merge.b;
    result.error_model_c = out.merge.c;
    // The live merge has no reference: the ambiguity, where the cell and group admit one, was resolved from the data
    if (out.ambiguity.crystals > 0) {
        result.ambiguity_reference_free = true;
        result.ambiguity_reference_free_applied = true;
        result.ambiguity_crystals = out.ambiguity.crystals;
        result.ambiguity_reindexed = out.ambiguity.reindexed;
        result.ambiguity_separation_sigma = out.ambiguity.median_sigma;
        result.ambiguity_decided_fraction = out.ambiguity.decided_fraction;
    }
    result.tncs = out.tncs;
    result.twinning = out.twinning;
    return result;
}

namespace {
    std::string CellText(const UnitCell &c) {
        return fmt::format("a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} beta={:.2f} gamma={:.2f}", c.a, c.b, c.c, c.alpha,
                           c.beta, c.gamma);
    }

    // The same lattice in this setting or another: a change of basis of determinant one carries `cell` onto
    // `reference` (an axis multiple, a basis of larger determinant, is a different lattice).
    bool SameLattice(const UnitCell &cell, const UnitCell &reference, const IndexingSettings &settings) {
        for (const auto &m : FindSublatticeBases(CrystalLattice(cell), reference, settings)) {
            const int det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
            if (std::abs(det) == 1)
                return true;
        }
        return false;
    }
}

std::string ScaleInputsRefusal(const std::vector<ScaleInput> &inputs, bool cell_given, bool space_group_given,
                               const IndexingSettings &settings) {
    size_t rotation = 0;
    for (const auto &in : inputs)
        rotation += in.rotation;
    if (rotation > 0 && rotation < inputs.size()) {
        const auto rot = std::find_if(inputs.begin(), inputs.end(), [](const ScaleInput &i) { return i.rotation; });
        const auto still = std::find_if(inputs.begin(), inputs.end(), [](const ScaleInput &i) { return !i.rotation; });
        return fmt::format("{} is a rotation sweep and {} is stills: --mode scale merges several _process.h5 files "
                           "of stills only", rot->file, still->file);
    }
    if (rotation > 0)
        return fmt::format("{} _process.h5 files of rotation sweeps: --mode scale merges several files of stills "
                           "only. To merge sweeps of one crystal together, give their masters to --mode mx",
                           rotation);
    const ScaleInput &first = inputs.front();
    for (const auto &in : inputs) {
        if (!cell_given) {
            if (!in.cell)
                return fmt::format("{} states no unit cell: give the cell to merge in with -C", in.file);
            if (!SameLattice(*in.cell, *first.cell, settings))
                return fmt::format("{} was integrated in {} and {} in {}, not one lattice, so their crystals are "
                                   "not merged together. If they are one crystal, give the cell to merge in with -C",
                                   first.file, CellText(*first.cell), in.file, CellText(*in.cell));
        }
        if (!space_group_given && in.space_group_number != first.space_group_number)
            return fmt::format("{} is in space group {} and {} in {}: give the group to merge in with -S", first.file,
                               first.space_group_number ? std::to_string(*first.space_group_number) : "none",
                               in.file, in.space_group_number ? std::to_string(*in.space_group_number) : "none");
    }
    return {};
}

size_t LeaveOutsideWindow(std::vector<IntegrationOutcome> &outcomes, const StillsRunWidth &width, double k) {
    size_t left_out = 0;
    for (auto &o : outcomes) {
        if (o.stills.empty())
            continue;
        const Coord S0 = o.geom.GetScatteringVector();
        const double lambda = o.geom.GetWavelength_A();
        const size_t before = o.stills.size();
        // As MeasureRunWidth takes the window: the formula at the reflection's d*, its bandwidth term at
        // |q_z| = lambda d*^2 / 2, and the excitation error at the curve's centre.
        std::erase_if(o.stills, [&](const StillReflection &r) {
            const Coord q = (o.latt.Astar() * static_cast<float>(r.h) + o.latt.Bstar() * static_cast<float>(r.k)
                             + o.latt.Cstar() * static_cast<float>(r.l)) * static_cast<float>(width.radial_scale);
            const Coord S = q + S0;
            const double de = std::sqrt(S.x * S.x + S.y * S.y + S.z * S.z) - 1.0 / lambda;
            const double dstar = 1.0 / r.d;
            const double a = width.gamma_e * dstar;
            const double b = width.bandwidth_sigma * lambda * dstar * dstar / 2.0;
            return std::fabs(de) > k * std::sqrt(width.gamma0 * width.gamma0 + a * a + b * b);
        });
        left_out += before - o.stills.size();
    }
    return left_out;
}

void AppendScaleInput(std::vector<IntegrationOutcome> &outcomes, std::vector<IntegrationOutcome> &&more) {
    const auto offset = static_cast<float>(outcomes.size());
    for (auto &o : more) {
        o.ForEachReflection([&](auto &r) { r.image_number += offset; });
        outcomes.push_back(std::move(o));
    }
}

