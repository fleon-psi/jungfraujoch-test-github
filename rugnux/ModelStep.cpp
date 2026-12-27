// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ModelStep.h"

#include <algorithm>
#include <chrono>
#include <cmath>

#include "spdlog/fmt/fmt.h"
#include "gemmi/cellred.hpp"

#include "../common/time_utc.h"
#include "../image_analysis/scale_merge/CrystalSetting.h"
#include "../image_analysis/scale_merge/ReindexAmbiguity.h"
#include "../image_analysis/scale_merge/RfreeFlags.h"
#include "../image_analysis/structure_refinement/DifferenceMap.h"
#include "ResultReport.h"   // TwinningVerdictKey

namespace {
    bool Cut(const ModelStepSettings &settings) {
        return settings.cut != nullptr && settings.cut->load();
    }

    void Step(const ModelStepSettings &settings, const std::string &title) {
        if (settings.step)
            settings.step(title);
    }
}

bool MergeIntoBasis(std::vector<MergedReflection> &merged, UnitCell &cell, gemmi::SpaceGroup &space_group,
                    const gemmi::Op &cob, bool merge_friedel, double rfree_fraction, size_t nthreads) {
    const gemmi::SpaceGroup *moved = SpaceGroupInBasis(space_group, cob);
    if (moved == nullptr)
        return false;
    merged = ReindexMergedIntoAsu(merged, HklOperator(cob), space_group, *moved, merge_friedel);
    cell = CellInBasis(cell, cob);
    AssignRfreeFlags(merged, *moved, rfree_fraction, 500, cell, nthreads);
    space_group = *moved;
    return true;
}

ModelValidationResult ValidatePlacement(const std::vector<MergedReflection> &merged, const UnitCell &cell,
                                        const gemmi::SpaceGroup &space_group, const RugnuxModel &model,
                                        const gemmi::Structure &placed, double wavelength_A,
                                        const std::vector<float> &report_shell_d_min, size_t nthreads,
                                        size_t gpu_resident_bytes, const ModelValidationResult *rigid_body,
                                        Logger &logger) {
    ModelValidationSchedule placed_elsewhere;
    placed_elsewhere.fit_test = false;
    placed_elsewhere.gpu_resident_bytes = gpu_resident_bytes;
    ModelValidationResult v = ValidateAgainstModel(merged, cell, model, logger, &space_group,
                                                   /*probe_indexing_ambiguity=*/false, nthreads, wavelength_A,
                                                   report_shell_d_min, placed_elsewhere, nullptr, &placed);
    if (v.ok && rigid_body != nullptr) {
        v.fit_tested = rigid_body->fit_tested;
        v.fit_not_tested_reason = rigid_body->fit_not_tested_reason;
        v.model_fits = rigid_body->model_fits;
        v.null_r_work_mean = rigid_body->null_r_work_mean;
        v.null_r_work_sd = rigid_body->null_r_work_sd;
        v.r_work_sigma = rigid_body->r_work_sigma;
        v.null_replicates = rigid_body->null_replicates;
    }
    return v;
}

std::vector<gemmi::Op::Rot> SortedRotations(const gemmi::GroupOps &g) {
    std::vector<gemmi::Op::Rot> r;
    for (const auto &op : g.sym_ops)
        r.push_back(op.rot);
    std::sort(r.begin(), r.end());
    return r;
}

RefinablePlacement RefinableIn(const std::shared_ptr<gemmi::Structure> &placed, const UnitCell &cell,
                               const gemmi::SpaceGroup &merge_sg, bool hands_disagree) {
    RefinablePlacement out{placed, merge_sg, false};
    const gemmi::SpaceGroup *own = placed ? placed->find_spacegroup() : nullptr;
    if (own == nullptr)
        return out;
    const auto m = SortedRotations(merge_sg.operations());
    const auto o = SortedRotations(own->operations());
    if (o == m) {
        if (!hands_disagree)
            out.space_group = *own;
        out.holds = true;
    } else if (o.size() > m.size() && std::includes(o.begin(), o.end(), m.begin(), m.end())) {
        const gemmi::UnitCell h(cell);
        if (const auto setting = SubgroupBasis(h, *own, h, merge_sg)) {
            int n = 0;
            out.model = std::make_shared<gemmi::Structure>(
                    ExpandIntoSubgroup(*placed, 1, *own, *setting, h, merge_sg, &n));
            out.holds = n > 1;
            if (!out.holds)
                out.model = placed;
        }
    }
    return out;
}

RefinementSettings PlacedModelRefinementSettings(const ProcessResult &result, size_t nthreads, bool solvent,
                                                 const RestraintDictionary &restraints, size_t gpu_resident_bytes) {
    RefinementSettings settings;
    settings.nthreads = nthreads;
    settings.solvent = solvent;
    settings.dictionary = restraints;
    settings.gpu_resident_bytes = gpu_resident_bytes;
    // The data-side evidence for a twin law, from this merge: the L-test itself reads twinned - the verdict
    // the report gives (TWINNING_VERDICT INDICATED), carried by the L-test (ESTIMATED_TWIN_FRACTION_FROM
    // L_TEST), not by a second moment alone or an L-test a pseudo-translation left unreadable. With it the
    // refinement takes a law at a smaller lead over its null (AdoptTwinLaw).
    settings.twin_data_indicated = TwinningVerdictKey(result) == "INDICATED"
                                   && result.twinning.twin_fraction_source == TwinFractionSource::LTest;
    // a model placed as given on a free set drawn here was most likely refined against those reflections: its
    // R-free as given is no free statistic to keep it by
    settings.as_given_competes = !(result.model_placement == "RIGID_BODY" && result.free_flags_source == "DRAWN");
    return settings;
}

RefinementResult RefinePlacedModel(const gemmi::Structure &placed, const std::vector<MergedReflection> &merged,
                                   const UnitCell &cell, const gemmi::SpaceGroup &space_group, double wavelength_A,
                                   const RefinementSettings &settings, Logger &logger) {
    try {
        return RefineModel(placed, merged, gemmi::UnitCell(cell), space_group, wavelength_A, logger, settings);
    } catch (const std::exception &e) {
        RefinementResult failed;
        failed.failure_reason = std::string("refinement failed: ") + e.what();
        return failed;
    }
}

GroupModelOutput GroupModel(const MergedOutput &group, const PlacedModelOutput &placed, const RugnuxModel &model,
                            double wavelength_A, const RefinementSettings *refine, size_t nthreads,
                            size_t gpu_resident_bytes, Logger &logger) {
    const std::string name = group.suffix.substr(1);
    GroupModelOutput out{group.suffix, nullptr, std::nullopt, nullptr};
    std::vector<MergedReflection> merged = group.reflections;
    if (placed.space_group.xhm() != group.experiment.GetSpaceGroupOrP1().xhm()) {
        const gemmi::GroupOps ops = placed.space_group.operations();
        std::erase_if(merged, [&](const MergedReflection &r) {
            return ops.is_systematically_absent({{r.h, r.k, r.l}});
        });
    }
    std::vector<float> shell_d_min;
    for (const auto &sh: group.statistics.shells)
        shell_d_min.push_back(sh.d_min);

    ModelValidationResult v = ValidatePlacement(merged, placed.cell, placed.space_group, model, *placed.model,
                                                wavelength_A, shell_d_min, nthreads, gpu_resident_bytes, nullptr,
                                                logger);
    if (!v.ok) {
        logger.Warning("Group {}: no maps: {}", name, v.failure_reason);
        return out;
    }
    out.maps = std::move(v.maps);
    logger.Info("Group {}: the placed model against its merge: R-work {:.4f}, R-free {:.4f}", name, v.r_work,
                v.r_free);
    if (refine == nullptr)
        return out;
    const RefinementResult refined = RefinePlacedModel(*placed.model, merged, placed.cell, placed.space_group,
                                                       wavelength_A, *refine, logger);
    if (!refined.ok) {
        logger.Warning("Group {}: refinement did not run: {}", name, refined.failure_reason);
        return out;
    }
    const gemmi::SpaceGroup *refined_in = gemmi::find_spacegroup_by_name(refined.space_group);
    out.refined_model = PlacedModelOutput{refined.model, placed.cell, refined_in ? *refined_in : placed.space_group};
    out.refined_maps = refined.maps;
    logger.Info("Group {}: refined{}: R-work {:.4f}, R-free {:.4f}", name, refined.cancelled ? " (cut short)" : "",
                refined.r_work, refined.r_free);
    return out;
}

void GroupDifferenceMaps(const std::vector<MergedOutput> &groups, std::vector<GroupModelOutput> &models,
                         const std::string &reference_suffix, const PlacedModelOutput &placed, double wavelength_A,
                         const std::vector<MergedOutput> &reference_halves, Logger &logger) {
    const auto ref = std::find_if(groups.begin(), groups.end(),
                                  [&](const MergedOutput &g) { return g.suffix == reference_suffix; });
    if (ref == groups.end()) {
        logger.Warning("No difference maps: the reference group {} was not merged", reference_suffix.substr(1));
        return;
    }
    const GroupModelOutput &ref_model = models.at(ref - groups.begin());
    const std::shared_ptr<ModelMaps> phases = ref_model.refined_maps ? ref_model.refined_maps : ref_model.maps;
    const std::shared_ptr<gemmi::Structure> model = ref_model.refined_model ? ref_model.refined_model->model
                                                                            : placed.model;
    if (!phases) {
        logger.Warning("No difference maps: the reference group {} has no maps", reference_suffix.substr(1));
        return;
    }
    // How far from the centre of the model a cell change moves an atom: its largest distance from the centroid
    gemmi::Position centre;
    size_t atoms = 0;
    double reach = 0;
    for (const auto &chain: model->models.at(0).chains)
        for (const auto &residue: chain.residues)
            for (const auto &atom: residue.atoms) {
                centre += atom.pos;
                atoms++;
            }
    centre /= static_cast<double>(std::max<size_t>(atoms, 1));
    for (const auto &chain: model->models.at(0).chains)
        for (const auto &residue: chain.residues)
            for (const auto &atom: residue.atoms)
                reach = std::max(reach, atom.pos.dist(centre));

    const std::string ref_name = reference_suffix.substr(1);
    // The null: the reference against itself, half against half
    if (reference_halves.size() == 2) {
        try {
            const DifferenceMapResult d = IsomorphousDifferenceMap(reference_halves[1].reflections,
                                                                   reference_halves[0].reflections,
                                                                   phases->coefficients, *model,
                                                                   static_cast<float>(wavelength_A));
            const auto height = [](const std::vector<DifferencePeak> &peaks) {
                return peaks.empty() ? std::string("below 3 sigma") : fmt::format("{:+.1f} sigma", peaks.front().sigma);
            };
            logger.Info("Difference map of the two halves of {} (the null): {} common reflections to {:.2f} A, R_iso "
                        "{:.3f}; highest peak {}, deepest {}", ref_name, d.reflections, d.d_min, d.r_iso,
                        height(d.positive), height(d.negative));
        } catch (const std::exception &e) {
            logger.Warning("No null difference map of the two halves of {}: {}", ref_name, e.what());
        }
    }
    for (size_t i = 0; i < groups.size(); i++) {
        if (groups[i].suffix == reference_suffix)
            continue;
        const std::string name = groups[i].suffix.substr(1) + " - " + ref_name;
        if (groups[i].frames_cell && ref->frames_cell) {
            const UnitCell &a = *groups[i].frames_cell, &b = *ref->frames_cell;
            const double da = 100.0 * (a.a - b.a) / b.a, db = 100.0 * (a.b - b.b) / b.b, dc = 100.0 * (a.c - b.c) / b.c;
            const double largest = std::max({std::abs(da), std::abs(db), std::abs(dc)});
            logger.Info("Difference map {}: the cells of the frames differ by {:+.3f}% {:+.3f}% {:+.3f}% in a, b, c "
                        "(angles {:+.2f} {:+.2f} {:+.2f} deg), which moves an atom of the model by up to {:.2f} A in "
                        "the map", name, da, db, dc, a.alpha - b.alpha, a.beta - b.beta, a.gamma - b.gamma,
                        largest / 100.0 * reach);
        }
        try {
            DifferenceMapResult d = IsomorphousDifferenceMap(groups[i].reflections, ref->reflections,
                                                             phases->coefficients, *model,
                                                             static_cast<float>(wavelength_A));
            logger.Info("Difference map {}: {} common reflections to {:.2f} A, R_iso {:.3f}, phases of the {} model",
                        name, d.reflections, d.d_min, d.r_iso, ref_model.refined_model ? "refined" : "placed");
            for (const auto *peaks: {&d.positive, &d.negative})
                for (const DifferencePeak &p: *peaks)
                    logger.Info("Difference map {}: peak {:+.1f} sigma at {:.2f} {:.2f} {:.2f} ({:.2f} A from {})",
                                name, p.sigma, p.pos.x, p.pos.y, p.pos.z, p.nearest_atom_distance, p.nearest_atom);
            models[i].difference = std::move(d.coefficients);
        } catch (const std::exception &e) {
            logger.Warning("No difference map {}: {}", name, e.what());
        }
    }
}

ModelStepGroup ModelStepSpaceGroup(const std::optional<gemmi::SpaceGroup> &collection, const UnitCell &consensus,
                                       const RugnuxModel &model) {
    if (collection)
        return {collection, ""};
    const gemmi::Structure &st = model.structure;
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    if (sg == nullptr || !st.cell.is_crystal())
        return {std::nullopt, "the collection states no space group, and the model gives no crystal's"};
    if (!CellsCorrespond(st.cell, gemmi::UnitCell(consensus)))
        return {std::nullopt, fmt::format("the collection states no space group, and the model's cell {:.2f} {:.2f} "
                                          "{:.2f} {:.1f} {:.1f} {:.1f} ({}) is not the run's {:.2f} {:.2f} {:.2f} "
                                          "{:.1f} {:.1f} {:.1f}", st.cell.a, st.cell.b, st.cell.c, st.cell.alpha,
                                          st.cell.beta, st.cell.gamma, sg->xhm(), consensus.a, consensus.b,
                                          consensus.c, consensus.alpha, consensus.beta, consensus.gamma)};
    return {*sg, ""};
}

ModelStepResult RunModelStep(const std::vector<MergedReflection> &merged, const UnitCell &cell,
                                            const gemmi::SpaceGroup &space_group, const RugnuxModel &model,
                                            double wavelength_A, bool merge_friedel,
                                            const std::vector<float> &report_shell_d_min,
                                            const ModelStepSettings &settings, const ModelStepResult *earlier,
                                            Logger &logger) {
    const auto t0 = std::chrono::steady_clock::now();
    ModelStepResult out;
    out.merged = merged;
    out.cell = cell;
    out.space_group = space_group;

    // Warm: in the earlier step's frame, from where it placed the model
    if (earlier && earlier->placed_model && earlier->validation) {
        std::vector<MergedReflection> moved = out.merged;
        UnitCell moved_cell = cell;
        gemmi::SpaceGroup moved_group = space_group;
        const bool setting_moved = !(earlier->to_model_setting == gemmi::Op::identity());
        if (setting_moved)
            MergeIntoBasis(moved, moved_cell, moved_group, earlier->to_model_setting, merge_friedel,
                           settings.rfree_fraction, settings.nthreads);
        const ReindexChoice c = ChooseReindex(moved, moved_cell, moved_group,
                                              [&](const std::vector<MergedReflection> &m) {
            const double cc = ReferenceIntensityCC(m, earlier->merged, moved_group);
            return std::isfinite(cc) ? cc : -1.0;
        });
        if (!c.is_identity) {
            moved = ReindexMergedIntoAsu(moved, c.op, moved_group, merge_friedel);
            moved_cell = CellInBasis(moved_cell, c.op);
        }
        Step(settings, "Model validation");
        ModelValidationResult v = ValidatePlacement(moved, moved_cell, earlier->space_group, model,
                                                    *earlier->placed_model->model, wavelength_A, report_shell_d_min,
                                                    settings.nthreads, settings.gpu_resident_bytes, nullptr, logger);
        if (v.ok && v.placed_model) {
            logger.Info("Model: placed as on the earlier merge{} - R-work {:.3f}, R-free {:.3f}",
                        c.is_identity ? "" : ", the merge reindexed into its frame", v.r_work, v.r_free);
            KeepModelVerdict(v, *earlier->validation);
            out.merged = std::move(moved);
            out.cell = moved_cell;
            out.space_group = earlier->space_group;
            out.to_model_setting = earlier->to_model_setting;
            out.placement = earlier->placement;
            out.mr = earlier->mr;
            out.warm = true;
            out.maps = std::move(v.maps);
            out.placed_model = PlacedModelOutput{v.placed_model, out.cell, out.space_group};
            out.validation = std::move(v);
        } else
            logger.Warning("Model: the earlier placement does not validate on this merge ({}) - placed again",
                           v.failure_reason);
    }

    if (!out.warm) {
        const bool predicted = PrepareSearchModel(model).predicted;
        // An experimental structure as given, by its rigid body; a prediction has no placement of its own
        if (!predicted) {
            Step(settings, "Model validation");
            ModelValidationSchedule schedule;
            schedule.gpu_resident_bytes = settings.gpu_resident_bytes;
            ModelValidationResult v = ValidateAgainstModel(out.merged, cell, model, logger, &space_group,
                                                           /*probe_indexing_ambiguity=*/true, settings.nthreads,
                                                           wavelength_A, report_shell_d_min, schedule);
            if (v.ok && v.model_fits) {
                out.space_group = *AdoptModelFrame(v, out.merged, space_group, merge_friedel, logger);
                // The cell moves with an indexing that is only a near-symmetry, and a model on other axes takes the merge
                // to them; the maps and the placed model are then made again, there. As a rotation run does.
                bool moved = false;
                if (!(v.indexing_op == gemmi::Op::identity())) {
                    const UnitCell before = out.cell;
                    out.cell = CellInBasis(out.cell, HklOperator(v.indexing_op));
                    moved = !(out.cell == before);
                }
                gemmi::Op to_model = v.change_of_basis_op;
                to_model.tran = {0, 0, 0};
                if (!(to_model == gemmi::Op::identity())
                    && MergeIntoBasis(out.merged, out.cell, out.space_group, to_model.inverse(), merge_friedel,
                                      settings.rfree_fraction, settings.nthreads)) {
                    out.to_model_setting = to_model.inverse();
                    moved = true;
                }
                if (moved) {
                    ModelValidationSchedule kept_verdict;
                    kept_verdict.fit_test = false;
                    kept_verdict.gpu_resident_bytes = settings.gpu_resident_bytes;
                    ModelValidationResult remade = ValidateAgainstModel(out.merged, out.cell, model, logger, &out.space_group,
                                                                        /*probe_indexing_ambiguity=*/false, settings.nthreads,
                                                                        wavelength_A, report_shell_d_min, kept_verdict);
                    if (remade.ok) {
                        KeepModelVerdict(remade, v);
                        v = std::move(remade);
                    }
                }
                out.placement = "RIGID_BODY";
                out.maps = std::move(v.maps);
                out.placed_model = PlacedModelOutput{v.placed_model, out.cell, out.space_group};
            }
            v.maps.reset();
            out.validation = std::move(v);
        }
        // Molecular replacement, where the rigid body did not place it
        if (out.placement == "NOT_PLACED" && Cut(settings))
            out.left_out.emplace_back("molecular replacement");
        else if (out.placement == "NOT_PLACED") {
            Step(settings, "Molecular replacement");
            MolecularReplacementResult mr = RunMolecularReplacement(
                    model, {{"MERGE", &out.merged, cell, space_group}}, logger, settings.nthreads,
                    settings.gpu_resident_bytes);
            if (mr.chosen >= 0) {
                const MRCandidate &c = mr.candidates[mr.chosen];
                if (mr.decision == "ENANTIOMORPH")
                    CheckEnantiomorphHand(mr, out.merged, space_group, logger, settings.nthreads,
                                          settings.gpu_resident_bytes);
                // The merge labelled in the group the model chose, where it chose one of those the merge cannot
                // tell apart (the enantiomorph past its anomalous veto, or another screw)
                if (mr.decision == "ENANTIOMORPH" || mr.decision == "SPACE_GROUP") {
                    out.space_group = c.space_group;
                    const gemmi::GroupOps ops = c.space_group.operations();
                    std::erase_if(out.merged, [&](const MergedReflection &r) {
                        return ops.is_systematically_absent({{r.h, r.k, r.l}});
                    });
                }
                ModelValidationResult v = ValidatePlacement(out.merged, cell, out.space_group, model, *c.placed,
                                                            wavelength_A, report_shell_d_min, settings.nthreads,
                                                            settings.gpu_resident_bytes,
                                                            out.validation ? &*out.validation : nullptr, logger);
                if (v.ok && v.placed_model) {
                    out.placement = "MR";
                    out.maps = std::move(v.maps);
                    out.placed_model = PlacedModelOutput{v.placed_model, cell, out.space_group};
                    out.validation = std::move(v);
                }
            }
            out.mr = std::move(mr);
        }
    }
    out.placement_s = SecondsSince(t0);

    if (!settings.refine || !out.placed_model)
        return out;
    if (Cut(settings)) {
        out.left_out.emplace_back("refinement");
        return out;
    }
    Step(settings, "Refinement");
    const auto t1 = std::chrono::steady_clock::now();
    RefinementSettings rs;
    rs.nthreads = settings.nthreads;
    rs.gpu_resident_bytes = settings.gpu_resident_bytes;
    rs.solvent = settings.refine_solvent;
    rs.dictionary = settings.restraints;
    rs.cancel = settings.cut;
    // The free set is drawn by the merge: a model placed as given has most likely been refined against all of it
    rs.as_given_competes = out.placement != "RIGID_BODY";
    out.refinement = RefinePlacedModel(*out.placed_model->model, out.merged, out.cell, out.space_group, wavelength_A, rs,
                                       logger);
    out.refinement_s = SecondsSince(t1);
    return out;
}

ProcessResult ModelStepReport(const ModelStepResult &result) {
    ProcessResult r;
    r.model_validation = result.validation;
    r.model_prior = result.mr;
    r.model_placement = result.placement;
    r.refinement = result.refinement;
    return r;
}

std::optional<UniformCellScale> ModelCellUniformScale(const gemmi::UnitCell &model_cell, const gemmi::SpaceGroup &model_group,
                                                      const gemmi::UnitCell &data_cell, const gemmi::SpaceGroup &data_group) {
    gemmi::GruberVector model_reduced(model_cell, &model_group);
    gemmi::GruberVector data_reduced(data_cell, &data_group);
    model_reduced.niggli_reduce();
    data_reduced.niggli_reduce();
    const auto m = model_reduced.cell_parameters(), d = data_reduced.cell_parameters();
    UniformCellScale u{std::cbrt(model_reduced.get_cell().volume / data_reduced.get_cell().volume), 0.0, 0.0};
    for (int i = 0; i < 3; ++i) {
        u.length_spread = std::max(u.length_spread, std::fabs(m[i] / d[i] - u.scale));
        u.angle_spread = std::max(u.angle_spread, std::fabs(m[i + 3] - d[i + 3]));
    }
    const double departure = std::fabs(u.scale - 1.0);
    if (departure >= 0.01 && u.length_spread < 0.25 * departure && u.angle_spread < 1.0)
        return u;
    return std::nullopt;
}
