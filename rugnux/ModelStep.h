// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <atomic>
#include <functional>
#include <optional>
#include <string>
#include <vector>

#include "Rugnux.h"
#include "../image_analysis/structure_refinement/MolecularReplacement.h"
#include "../image_analysis/structure_refinement/Refinement.h"

// The model step: a model placed against a merge - by its rigid body where it fits, by molecular replacement where
// it does not - then its maps and its refinement. No file is read or written here.
//
// A rotation run takes these parts one at a time, in Rugnux::ScaleMergeAndSymmetry, because each decision there moves what the
// run writes (the integrated observations, the twin hypothesis' merge, a rival refined beside it) and a space group,
// free set or merge it may search beside is its own. RunModelStep takes them in one go on a merge that is all there is
// of the run: the live stills of the broker, which make the step at each provisional merge and after the last frame.
// What to reuse from an earlier step and when to stop is the caller's.

// A model's cell as this lattice's scaled uniformly: wavelength and cell scale are exactly degenerate in every
// geometric observable, so a header wavelength the beamline did not measure scales the cell this way and nothing
// on the diffraction can see it. Both cells Niggli-reduced; `scale` is the cube root of the primitive volume ratio
// (model over data, i.e. the true wavelength over the header's, were the model's cell right). Set where the scale
// departs from 1 by a percent or more, the three lengths within a quarter of that departure of it and the angles
// within a degree: two crystals of one form differ less, and not uniformly.
struct UniformCellScale {
    double scale;
    double length_spread;   // the largest |a_model / a_data - scale| over the three reduced lengths
    double angle_spread;    // deg, the largest angle difference
};
std::optional<UniformCellScale> ModelCellUniformScale(const gemmi::UnitCell &model_cell, const gemmi::SpaceGroup &model_group,
                                                      const gemmi::UnitCell &data_cell, const gemmi::SpaceGroup &data_group);

// The merge moved to the setting `cob` takes its group to: the indices, the cell, the group and, as the free set is a
// function of the written index (RfreeFlags.h), the free set. False, with nothing moved, where it reaches no setting.
bool MergeIntoBasis(std::vector<MergedReflection> &merged, UnitCell &cell, gemmi::SpaceGroup &space_group,
                    const gemmi::Op &cob, bool merge_friedel, double rfree_fraction, size_t nthreads);

// The placement `placed` validated against the merge it was chosen on, for its maps, R-factors and CC(model, data), with
// nothing left for the validation to decide. `rigid_body`, where there is one, keeps its verdict on the model as given.
ModelValidationResult ValidatePlacement(const std::vector<MergedReflection> &merged, const UnitCell &cell,
                                        const gemmi::SpaceGroup &space_group, const RugnuxModel &model,
                                        const gemmi::Structure &placed, double wavelength_A,
                                        const std::vector<float> &report_shell_d_min, size_t nthreads,
                                        size_t gpu_resident_bytes, const ModelValidationResult *rigid_body,
                                        Logger &logger);

// Sorted rotation parts of a group's operations: two groups with the same are one point group on the same axes.
std::vector<gemmi::Op::Rot> SortedRotations(const gemmi::GroupOps &g);

// A placement as it is refined against a merge in `merge_sg`, cell `cell`: in the model's own group where that
// has the merge's rotations - the model's screws, which the merge's label may leave open, unless the anomalous
// map at its atoms is inverted; expanded into the merge's group where the model's group has more rotations,
// every symmetry image the merge's group lacks an independent copy (ExpandIntoSubgroup), as a crystal of the
// merge's group; as it is otherwise, which the merge's group holds only in part (`holds` false).
struct RefinablePlacement {
    std::shared_ptr<gemmi::Structure> model;
    gemmi::SpaceGroup space_group;
    bool holds = false;
};
RefinablePlacement RefinableIn(const std::shared_ptr<gemmi::Structure> &placed, const UnitCell &cell,
                               const gemmi::SpaceGroup &merge_sg, bool hands_disagree);

// The settings a run's placed model is refined with (--mode mx and --mode scale alike), from what the run found: the
// twin evidence of its merge and how the model was placed against which free set.
RefinementSettings PlacedModelRefinementSettings(const ProcessResult &result, size_t nthreads, bool solvent,
                                                 const RestraintDictionary &restraints, size_t gpu_resident_bytes);

// The refinement of a placed model. It decides nothing for the run, so one that fails is reported, in the result.
RefinementResult RefinePlacedModel(const gemmi::Structure &placed, const std::vector<MergedReflection> &merged,
                                   const UnitCell &cell, const gemmi::SpaceGroup &space_group, double wavelength_A,
                                   const RefinementSettings &settings, Logger &logger);

// A group of a split run against the run's placed model (`placed`, on the axes and in the indexing the group's merge is
// written in): the model's maps on the group's merge, and, with `refine`, the model refined against it - from where it
// was placed, as the merge of all frames was, so the groups' models differ by their data only. The reflections the
// model's group extinguishes are left out where it is not the group's merge's own (RefinableIn).
GroupModelOutput GroupModel(const MergedOutput &group, const PlacedModelOutput &placed, const RugnuxModel &model,
                            double wavelength_A, const RefinementSettings *refine, size_t nthreads,
                            size_t gpu_resident_bytes, Logger &logger);

// The isomorphous difference map of each group of a split run and the reference group (the one named
// `reference_suffix`; IsomorphousDifferenceMap), on the phases of the reference group's model - refined against the
// reference's merge where it was, as placed otherwise - into `models` (`difference`, one per group, in the order of
// `groups`), and its peaks of either sign in the log. The cells of the two groups' frames are compared in the log too:
// the map is in the reference's fractional coordinates, so a cell change moves an atom r from the model's centre by
// about r times the relative change. `reference_halves`, the reference's frames merged as two halves (HalvesOf), give
// the null: the same map between the two, whose highest and deepest peaks are what the noise reaches.
void GroupDifferenceMaps(const std::vector<MergedOutput> &groups, std::vector<GroupModelOutput> &models,
                         const std::string &reference_suffix, const PlacedModelOutput &placed, double wavelength_A,
                         const std::vector<MergedOutput> &reference_halves, Logger &logger);

// The group a merge is merged in where a model is given and no determination of the group was made (serial frames): the collection's, where it states
// one; else the model's own, where the model's cell describes the run's consensus cell on the same axes
// (CellsCorrespond); else none, and `reason` says why the model is left out.
struct ModelStepGroup {
    std::optional<gemmi::SpaceGroup> space_group;
    std::string reason;
};
ModelStepGroup ModelStepSpaceGroup(const std::optional<gemmi::SpaceGroup> &collection, const UnitCell &consensus,
                                       const RugnuxModel &model);

struct ModelStepSettings {
    size_t nthreads = 1;
    size_t gpu_resident_bytes = 0;   // held on the card meanwhile (the analysis's indexers)
    double rfree_fraction = 0.05;    // of a free set drawn again in the model's setting
    bool refine = true;
    bool refine_solvent = false;     // the refinement builds the solvent (RefinementSettings::solvent)
    RestraintDictionary restraints;  // the user's, over the embedded one (RefinementSettings::dictionary)
    // Set from any thread: the step is cut - a refinement that runs is cut short, keeping the trials that ran
    // (RefinementSettings::cancel), and a molecular replacement or a refinement that has not started is left out.
    const std::atomic<bool> *cut = nullptr;
    // Called as each part starts: "Model validation", "Molecular replacement", "Refinement"
    std::function<void(const std::string &)> step;
};

struct ModelStepResult {
    // The merge in the model's frame - the indexing the model chose (AdoptModelFrame) on the axes the model is
    // written on, labelled in the group the model was placed in (its enantiomorph, where it was taken) - and its cell.
    std::vector<MergedReflection> merged;
    UnitCell cell{};
    gemmi::SpaceGroup space_group;
    gemmi::Op to_model_setting = gemmi::Op::identity();   // the change of basis that took the merge to those axes
    std::string placement = "NOT_PLACED";   // RIGID_BODY | MR | NOT_PLACED
    bool warm = false;                       // placed from an earlier step's placement
    std::optional<ModelValidationResult> validation;   // its maps moved to `maps`
    std::optional<MolecularReplacementResult> mr;
    // Where the model was placed: the maps of the placement and the model as placed, in the merge's frame
    std::shared_ptr<ModelMaps> maps;
    std::optional<PlacedModelOutput> placed_model;
    std::optional<RefinementResult> refinement;   // its model, maps and blobs where it ran
    std::vector<std::string> left_out;            // what a cut left out
    double placement_s = 0, refinement_s = 0;
};

// The model placed against `merged` (in `space_group`, the cell `cell`): by its rigid body where it fits these
// data as given, its indexing ambiguity probed and the merge put in the model's indexing and on its axes; by molecular
// replacement where it does not (or is a prediction); then refined, where placed. `earlier`, the result of a
// step on an earlier merge of the same collection, is the warm start: the merge is put in its frame (the
// indexing a later merge happened to take is decided against it, ChooseReindex), the model goes in where it was
// placed there, and the verdict, the indexing and the molecular replacement's choice are its - no null, probe
// or search is made again. Where the warm placement does not validate, the step is made cold.
ModelStepResult RunModelStep(const std::vector<MergedReflection> &merged, const UnitCell &cell,
                                            const gemmi::SpaceGroup &space_group, const RugnuxModel &model,
                                            double wavelength_A, bool merge_friedel,
                                            const std::vector<float> &report_shell_d_min,
                                            const ModelStepSettings &settings, const ModelStepResult *earlier,
                                            Logger &logger);

// The step's outcome in the terms of a ProcessResult (model_validation, model_prior, model_placement and
// refinement), for what reports one (LiveModel).
ProcessResult ModelStepReport(const ModelStepResult &result);
