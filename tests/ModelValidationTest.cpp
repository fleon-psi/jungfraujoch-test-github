// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <utility>

#include <gemmi/mmread_gz.hpp>
#include <gemmi/fourier.hpp>
#include <gemmi/solmask.hpp>

#include "../common/Logger.h"
#include "../image_analysis/structure_refinement/ModelFFT.h"
#include "../image_analysis/structure_refinement/ModelGrid.h"
#include "../image_analysis/structure_refinement/ModelValidation.h"
#include "../image_analysis/structure_refinement/RigidBodyRefine.h"
#ifdef JFJOCH_USE_CUDA
#include "../image_analysis/structure_refinement/ModelStructureFactorsGPU.h"
#include "../image_analysis/structure_refinement/RigidBodyGPU.h"
#include "../image_analysis/structure_refinement/RigidBodyGPUEngine.h"
#include "../common/CUDAWrapper.h"
#endif
#include "../image_analysis/structure_refinement/SigmaA.h"
#include "../writer/WriteModel.h"
#include "../writer/RugnuxModelFile.h"
#include "../image_analysis/scale_merge/ReindexAmbiguity.h"
#include "../rugnux/ModelStep.h"
#include "../rugnux/ModelStage.h"
#include "../image_analysis/scale_merge/CrystalSetting.h"

namespace {
    // A synthetic P1 cell with two carbon atoms - enough for a reader to produce a Structure with
    // atoms, a cell and a space group, which is all these tests are about. Neutral by construction:
    // no real specimen's parameters are involved.
    const char *kMmcif = R"(data_test
_cell.length_a      40.000
_cell.length_b      50.000
_cell.length_c      60.000
_cell.angle_alpha   90.000
_cell.angle_beta    90.000
_cell.angle_gamma   90.000
_symmetry.space_group_name_H-M   'P 1'
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_alt_id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
ATOM 1 C . CA GLY A 1 10.000 12.000 14.000 1.00 20.00
ATOM 2 C . CB GLY A 1 12.000 14.000 16.000 1.00 20.00
)";

    const char *kPdb =
        "CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1\n"
        "ATOM      1  CA  GLY A   1      10.000  12.000  14.000  1.00 20.00           C\n"
        "ATOM      2  CB  GLY A   1      12.000  14.000  16.000  1.00 20.00           C\n"
        "END\n";

    // A synthetic "protein": carbons filling one asymmetric unit of a small cell. The space group
    // matters - in P1 the origin is free in all three directions, so |F| does not change when the
    // whole content is translated and there is no translation to recover. No specimen is involved;
    // the positions come out of a fixed seed.
    const char *kCryst      = "CRYST1   30.000   34.000   38.000  90.00  90.00  90.00 P 21 21 21    4\n";
    // The same cell in a polar group: b is the unique axis, so the origin is free along y alone.
    const char *kPolarCryst = "CRYST1   30.000   34.000   38.000  90.00  90.00  90.00 P 1 2 1       2\n";

    std::string ClusterPdb(const char *cryst = kCryst, unsigned seed = 20260902) {
        std::string pdb = cryst;
        std::mt19937 rng(seed);
        std::uniform_real_distribution<double> x(2, 14), y(2, 16), z(2, 18);
        char line[96];
        for (int i = 1; i <= 150; i++) {
            std::snprintf(line, sizeof line,
                          "ATOM  %5d  C   UNK A   1    %8.3f%8.3f%8.3f  1.00 20.00           C\n",
                          i, x(rng), y(rng), z(rng));
            pdb += line;
        }
        return pdb + "END\n";
    }

    // The same two atoms as kPdb, plus an anisotropic U, a partial occupancy and a water: a written
    // model has to carry what the input carried, not only its coordinates.
    const char *kPdbRich =
        "CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1\n"
        "ATOM      1  CA  GLY A   1      10.000  12.000  14.000  1.00 20.00           C\n"
        "ANISOU    1  CA  GLY A   1     1000   1200   1400    100    200    300       C\n"
        "ATOM      2  CB  GLY A   1      12.000  14.000  16.000  0.60 25.00           C\n"
        "HETATM    3  O   HOH A 101      20.000  22.000  24.000  1.00 30.00           O\n"
        "END\n";

    std::string WriteTemp(const std::string &name, const char *content) {
        std::ofstream f(name);
        f << content;
        f.close();
        return name;
    }

    RugnuxModel ReadModel(const std::string &path) {
        return ReadRugnuxModelFile(path);
    }

    // A model's own intensities as data merged in `data_sg`, a subgroup of its group, on the axes `basis` carries
    // coordinates from to the model's. One reflection in twenty is free.
    std::vector<MergedReflection> IntensitiesInSubgroup(const RugnuxModel &model, const gemmi::Op &basis,
                                                        const gemmi::SpaceGroup &data_sg, double d_min, Logger &logger) {
        const gemmi::GroupOps gops = model.structure.find_spacegroup()->operations(), data_gops = data_sg.operations();
        const gemmi::ReciprocalAsu asu(&data_sg);
        std::map<gemmi::Miller, MergedReflection> unique;
        for (const MergedReflection &r : ModelReferenceIntensities(model, {}, {}, d_min, logger))
            for (const gemmi::Op &op : gops.sym_ops) {
                const gemmi::Miller h = op.apply_to_hkl({{r.h, r.k, r.l}});
                const gemmi::Miller p = asu.to_asu(basis.apply_to_hkl(h), data_gops).first;
                MergedReflection m = r;
                m.h = p[0];
                m.k = p[1];
                m.l = p[2];
                m.F = std::sqrt(std::max(0.0f, r.I));
                unique[p] = m;
            }
        std::vector<MergedReflection> obs;
        for (const auto &[h, r] : unique) {
            obs.push_back(r);
            obs.back().rfree_flag = obs.size() % 20 == 0;
        }
        return obs;
    }
}

// --model used to call gemmi::read_pdb unconditionally, so a deposited model handed over as mmCIF -
// which is how the PDB serves coordinates by default - was refused outright. Both formats now go
// through the same reader, which decides on the file's content.
namespace {
    constexpr size_t GB = 1000000000;

    // A validation's parts, sized as a large-cell case measures: structure factors 1.40 GB to d_min and
    // 0.89 GB to the null's limit, rigid-body engines of 1.88 GB (ten wanted), scale fits of 0.25 GB (four).
    ModelValidationGPUNeed LargeCellNeed(size_t card) {
        ModelValidationGPUNeed need;
        need.card = card;
        need.structure_factors = 1400000000;
        need.null_structure_factors = 890000000;
        need.rigid_body = 1882000000;
        need.rigid_body_engines = 10;
        need.scale_fit = 252500000;
        need.scale_fit_engines = 4;
        return need;
    }
}

TEST_CASE("ModelValidation_GPUPlanOnCardSizes", "[ModelValidation]") {
    size_t last_rb = 0, last_scale = 0;
    for (size_t card : {8 * GB, 16 * GB, 24 * GB, 128 * GB}) {
        const ModelValidationGPUPlan plan = PlanModelValidationGPU(LargeCellNeed(card));
        CAPTURE(card, plan.rigid_body_engines, plan.scale_fit_engines, plan.bytes);
        CHECK(plan.budget == card / 5 * 4);
        CHECK(plan.bytes <= plan.budget);
        // The parts stay on the GPU on every one of these cards; only the engine counts grow with it.
        CHECK(plan.structure_factors);
        CHECK(plan.null_structure_factors);
        CHECK(plan.rigid_body_engines >= std::max<size_t>(last_rb, 1));
        CHECK(plan.scale_fit_engines >= std::max<size_t>(last_scale, 1));
        last_rb = plan.rigid_body_engines;
        last_scale = plan.scale_fit_engines;
    }
    // 8 GB, a 6.40 GB budget: one engine of each, 4.42 GB, already over half of it, so no more engines.
    const ModelValidationGPUPlan small = PlanModelValidationGPU(LargeCellNeed(8 * GB));
    CHECK(small.rigid_body_engines == 1);
    CHECK(small.scale_fit_engines == 1);
    CHECK(small.bytes == size_t(4424500000));
    // 16 GB, half of the 12.8 GB budget: a second rigid-body engine, 6.31 GB, and no second scale fit.
    const ModelValidationGPUPlan mid = PlanModelValidationGPU(LargeCellNeed(16 * GB));
    CHECK(mid.rigid_body_engines == 2);
    CHECK(mid.scale_fit_engines == 1);
    CHECK(!small.may_run_beside);
    // 128 GB: every engine wanted, and room for a second validation of the same size.
    const ModelValidationGPUPlan large = PlanModelValidationGPU(LargeCellNeed(128 * GB));
    CHECK(large.rigid_body_engines == 10);
    CHECK(large.scale_fit_engines == 4);
    CHECK(large.may_run_beside);
}

TEST_CASE("ModelValidation_GPUPlanEnginesOnOtherCards", "[ModelValidation]") {
    // Four cards of 15.6 GB each: this card cannot take a second rigid-body engine within half of its 12.48 GB
    // budget (4.42 + 1.88 GB > 6.24 GB), and the other nine go three to a card on the other three.
    const size_t card = 15600000000;
    const ModelValidationGPUPlan alone = PlanModelValidationGPU(LargeCellNeed(card));
    ModelValidationGPUNeed need = LargeCellNeed(card);
    need.other_cards = {card, card, card};
    const ModelValidationGPUPlan plan = PlanModelValidationGPU(need);
    // This card's parts are those of the card alone.
    CHECK(plan.budget == alone.budget);
    CHECK(plan.bytes == alone.bytes);
    CHECK(plan.structure_factors == alone.structure_factors);
    CHECK(plan.null_structure_factors == alone.null_structure_factors);
    CHECK(plan.scale_fit_engines == alone.scale_fit_engines);
    REQUIRE(plan.rigid_body_per_card.size() == 4);
    CHECK(plan.rigid_body_per_card[0] == alone.rigid_body_engines);
    CHECK(alone.rigid_body_engines == 1);
    CHECK(plan.rigid_body_per_card == std::vector<size_t>{1, 3, 3, 3});
    CHECK(plan.rigid_body_engines == 10);
    CHECK(plan.most_on_a_card == 3 * need.rigid_body);
    CHECK(plan.may_run_beside);
    // Each other card within half of its own budget, less what a validation beside holds there.
    need.beside = plan.most_on_a_card;
    const ModelValidationGPUPlan beside = PlanModelValidationGPU(need);
    for (size_t k = 1; k < 4; k++)
        CHECK(beside.rigid_body_per_card[k] * need.rigid_body
              <= std::min(plan.budget / 2, plan.budget - need.beside));
    // What is resident is counted on every card: a merge holding most of each leaves no room for extra engines.
    need.beside = 0;
    need.resident = 8 * GB;
    const ModelValidationGPUPlan full = PlanModelValidationGPU(need);
    CHECK(full.rigid_body_per_card == std::vector<size_t>{1, 1, 1, 1});
    // One card alone: the plan as it was.
    CHECK(alone.rigid_body_per_card == std::vector<size_t>{1});
    CHECK(alone.most_on_a_card == alone.bytes);

    // Engines this card alone has room for still go on every card in turn: ten of 0.1 GB on four cards, from the
    // next card and this one last.
    need = LargeCellNeed(card);
    need.other_cards = {card, card, card};
    need.rigid_body = 100000000;
    const ModelValidationGPUPlan small = PlanModelValidationGPU(need);
    CHECK(small.rigid_body_per_card == std::vector<size_t>{3, 3, 2, 2});
    CHECK(small.rigid_body_engines == 10);
    CHECK(small.scale_fit_engines == 4);
    need.other_cards.clear();
    CHECK(PlanModelValidationGPU(need).rigid_body_per_card == std::vector<size_t>{10});
}

TEST_CASE("ModelValidation_GPUPlanPartThatDoesNotFitGoesToTheCPU", "[ModelValidation]") {
    ModelValidationGPUNeed need = LargeCellNeed(8 * GB);
    need.structure_factors = 7 * GB;   // over the 6.4 GB budget on its own
    const ModelValidationGPUPlan plan = PlanModelValidationGPU(need);
    CHECK(!plan.structure_factors);
    CHECK(plan.null_structure_factors);
    CHECK(plan.rigid_body_engines >= 1);
    CHECK(plan.scale_fit_engines >= 1);
    CHECK(plan.bytes <= plan.budget);

    // A part the GPU cannot grid (0 bytes) is never placed.
    need = LargeCellNeed(16 * GB);
    need.null_structure_factors = 0;
    need.rigid_body = 0;
    const ModelValidationGPUPlan no_parts = PlanModelValidationGPU(need);
    CHECK(no_parts.structure_factors);
    CHECK(!no_parts.null_structure_factors);
    CHECK(no_parts.rigid_body_engines == 0);
}

TEST_CASE("ModelValidation_GPUPlanBesideChangesOnlyEngines", "[ModelValidation]") {
    ModelValidationGPUNeed need = LargeCellNeed(24 * GB);
    const ModelValidationGPUPlan alone = PlanModelValidationGPU(need);
    need.beside = alone.budget;   // another validation holding the whole budget
    const ModelValidationGPUPlan beside = PlanModelValidationGPU(need);
    CHECK(beside.structure_factors == alone.structure_factors);
    CHECK(beside.null_structure_factors == alone.null_structure_factors);
    CHECK(beside.rigid_body_engines == 1);
    CHECK(beside.scale_fit_engines == 1);
    CHECK(alone.rigid_body_engines > 1);

    // What is resident does decide: with most of the card held by a merge, 2.2 GB are left, which take
    // the structure factors and the scale fits but not the rigid body or the null's structure factors.
    need = LargeCellNeed(24 * GB);
    need.resident = 17 * GB;
    const ModelValidationGPUPlan full = PlanModelValidationGPU(need);
    CHECK(full.budget == 24 * GB / 5 * 4 - 17 * GB);
    CHECK(full.bytes <= full.budget);
    CHECK(full.structure_factors);
    CHECK(full.rigid_body_engines == 0);
    CHECK(!full.null_structure_factors);
    CHECK(full.scale_fit_engines == 1);
}

// The twin-hypothesis files are named by the subgroup, and a centrosymmetric group's name carries a '/'.
TEST_CASE("TwinFileSuffix_NoPathSeparator", "[ModelValidation]") {
    CHECK(TwinFileSuffix(*gemmi::find_spacegroup_by_name("P 1 21/c 1")) == "_twin_P21c");
    CHECK(TwinFileSuffix(*gemmi::find_spacegroup_by_name("P 4/m")) == "_twin_P4m");
    CHECK(TwinFileSuffix(*gemmi::find_spacegroup_by_name("P 21 21 21")) == "_twin_P212121");
}

TEST_CASE("ModelValidation_ReadsPdbAndMmcif", "[ModelValidation]") {
    Logger logger("ModelValidation_ReadsPdbAndMmcif");

    const auto pdb = WriteTemp("model_validation_test.pdb", kPdb);
    const auto cif = WriteTemp("model_validation_test.cif", kMmcif);

    const auto from_pdb = ModelReferenceIntensities(ReadModel(pdb), {}, {}, 4.0, logger);
    const auto from_cif = ModelReferenceIntensities(ReadModel(cif), {}, {}, 4.0, logger);

    REQUIRE_FALSE(from_pdb.empty());
    REQUIRE_FALSE(from_cif.empty());
    // The same structure either way, so the same reflections come out of it.
    CHECK(from_cif.size() == from_pdb.size());

    // The extension is not what decides: the same mmCIF under a .pdb name still reads.
    const auto misnamed = WriteTemp("model_validation_test_misnamed.pdb", kMmcif);
    CHECK_FALSE(ModelReferenceIntensities(ReadModel(misnamed), {}, {}, 4.0, logger).empty());

    std::filesystem::remove(pdb);
    std::filesystem::remove(cif);
    std::filesystem::remove(misnamed);
}

// A deposition can hold part of the asymmetric unit and the strict-NCS operators that generate the rest
// (MTRIX without the given flag). The model it describes is the expanded one: here the two atoms and
// their copy half a cell along a, which the explicit four-atom model spells out.
TEST_CASE("ModelValidation_ExpandsStrictNcs", "[ModelValidation]") {
    Logger logger("ModelValidation_ExpandsStrictNcs");

    const char *with_ncs =
        "CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1\n"
        "MTRIX1   1  1.000000  0.000000  0.000000        0.00000    1\n"
        "MTRIX2   1  0.000000  1.000000  0.000000        0.00000    1\n"
        "MTRIX3   1  0.000000  0.000000  1.000000        0.00000    1\n"
        "MTRIX1   2  1.000000  0.000000  0.000000       20.00000\n"
        "MTRIX2   2  0.000000  1.000000  0.000000        0.00000\n"
        "MTRIX3   2  0.000000  0.000000  1.000000        0.00000\n"
        "ATOM      1  CA  GLY A   1      10.000  12.000  14.000  1.00 20.00           C\n"
        "ATOM      2  CB  GLY A   1      12.000  14.000  16.000  1.00 20.00           C\n"
        "END\n";
    const char *expanded =
        "CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1\n"
        "ATOM      1  CA  GLY A   1      10.000  12.000  14.000  1.00 20.00           C\n"
        "ATOM      2  CB  GLY A   1      12.000  14.000  16.000  1.00 20.00           C\n"
        "ATOM      3  CA  GLY B   1      30.000  12.000  14.000  1.00 20.00           C\n"
        "ATOM      4  CB  GLY B   1      32.000  14.000  16.000  1.00 20.00           C\n"
        "END\n";
    const auto ncs_path = WriteTemp("model_validation_test_ncs.pdb", with_ncs);
    const auto full_path = WriteTemp("model_validation_test_ncs_full.pdb", expanded);

    const auto from_ncs = ModelReferenceIntensities(ReadModel(ncs_path), {}, {}, 4.0, logger);
    const auto from_full = ModelReferenceIntensities(ReadModel(full_path), {}, {}, 4.0, logger);
    REQUIRE(from_ncs.size() == from_full.size());
    REQUIRE_FALSE(from_ncs.empty());
    for (size_t i = 0; i < from_ncs.size(); i++) {
        CHECK(from_ncs[i].h == from_full[i].h);
        CHECK(from_ncs[i].I == Catch::Approx(from_full[i].I).margin(1e-3 * from_full[i].I + 1e-6));
    }

    std::filesystem::remove(ncs_path);
    std::filesystem::remove(full_path);
}

// A model that cannot be used must say why. Returning an empty result and logging was enough to lose
// the fact entirely: the run finished successfully with no R-free and no maps, which is exactly what
// a run without --model looks like.
TEST_CASE("ModelValidation_UnusableModelGivesAReason", "[ModelValidation]") {
    Logger logger("ModelValidation_UnusableModelGivesAReason");

    // A file that holds no model is refused where it is read, before anything runs.
    const auto empty_file = WriteTemp("model_validation_test_bogus.pdb", "not a coordinate file\n");
    CHECK_THROWS(ReadModel(empty_file));
    CHECK_THROWS(ReadModel("model_validation_test_does_not_exist.pdb"));
    std::filesystem::remove(empty_file);

    // A model with atoms but no crystal cell to put them in.
    RugnuxModel no_cell;
    no_cell.name = "no_cell.pdb";
    no_cell.structure.models.emplace_back(1);
    const auto result = ValidateAgainstModel({}, UnitCell{.a = 40, .b = 50, .c = 60,
                                                          .alpha = 90, .beta = 90, .gamma = 90},
                                             no_cell, logger);
    CHECK_FALSE(result.ok);
    CHECK_FALSE(result.failure_reason.empty());
    CHECK_THAT(result.failure_reason, Catch::Matchers::ContainsSubstring("no_cell.pdb"));
}

// A rigid-body step is only worth taking if it can find a shift it was not told about. The check is
// closed: the "observed" amplitudes are the model's own, so the answer is known to be zero shift.
TEST_CASE("ModelValidation_RigidBodyRecoversASmallShift", "[ModelValidation]") {
    Logger logger("ModelValidation_RigidBodyRecoversASmallShift");

    const auto path = WriteTemp("rigid_body_test.pdb", ClusterPdb().c_str());
    gemmi::Structure st = gemmi::read_structure_gz(path, gemmi::CoorFormat::Detect);
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    REQUIRE(sg != nullptr);
    st.setup_cell_images();

    // "Observed" amplitudes: the model's own structure factors, so the target's minimum is exactly
    // where the model started.
    const auto ref = ModelReferenceIntensities(ReadModel(path), {}, {}, 3.0, logger);
    REQUIRE_FALSE(ref.empty());
    gemmi::AsuData<gemmi::ValueSigma<float>> fobs;
    fobs.unit_cell_ = st.cell;
    fobs.spacegroup_ = sg;
    for (const auto &r : ref)
        fobs.v.push_back({{{r.h, r.k, r.l}}, {std::sqrt(r.I), 1.0f}});
    fobs.ensure_sorted();

    const std::vector<gemmi::Position> original = ModelPositions(st.models[0]);
    std::vector<gemmi::Position> displaced;
    for (const gemmi::Position &p : original)
        displaced.emplace_back(p.x + 0.40, p.y - 0.30, p.z + 0.20);   // 0.54 A off
    SetModelPositions(st.models[0], displaced);

    const RigidBodyRefineResult result =
        RefineRigidBody(st.models[0], st.cell, *sg, fobs, 3.0, logger);
    CHECK(result.converged);

    const std::vector<gemmi::Position> refined = ModelPositions(st.models[0]);
    double before = 0, after = 0;
    for (size_t i = 0; i < original.size(); i++) {
        before += original[i].dist_sq(displaced[i]);
        after += original[i].dist_sq(refined[i]);
    }
    before = std::sqrt(before / original.size());
    after = std::sqrt(after / original.size());
    logger.Info("Rigid-body test: rmsd from the truth {:.3f} A -> {:.3f} A", before, after);
    CHECK(after < 0.2 * before);

    std::filesystem::remove(path);
}

// A polar space group leaves the origin free along one direction: moving the whole cell content
// along it multiplies every structure factor by a phase and changes no amplitude, so the data
// cannot say where the body sits along it and the refinement must not pretend otherwise. The check
// is closed - the "observed" amplitudes are the model's own - and the model is displaced in all
// three directions at once, so the same run says both what is recovered and what is left alone.
TEST_CASE("ModelValidation_RigidBodyLeavesThePolarDirectionAlone", "[ModelValidation]") {
    Logger logger("ModelValidation_RigidBodyLeavesThePolarDirectionAlone");

    const auto path = WriteTemp("rigid_body_polar_test.pdb", ClusterPdb(kPolarCryst).c_str());
    gemmi::Structure st = gemmi::read_structure_gz(path, gemmi::CoorFormat::Detect);
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    REQUIRE(sg != nullptr);
    st.setup_cell_images();

    const auto ref = ModelReferenceIntensities(ReadModel(path), {}, {}, 3.0, logger);
    REQUIRE_FALSE(ref.empty());
    gemmi::AsuData<gemmi::ValueSigma<float>> fobs;
    fobs.unit_cell_ = st.cell;
    fobs.spacegroup_ = sg;
    for (const auto &r : ref)
        fobs.v.push_back({{{r.h, r.k, r.l}}, {std::sqrt(r.I), 1.0f}});
    fobs.ensure_sorted();

    // b is the unique axis of P 1 2 1, so y is the free direction and x and z are determined.
    const std::vector<gemmi::Position> original = ModelPositions(st.models[0]);
    std::vector<gemmi::Position> displaced;
    for (const gemmi::Position &p : original)
        displaced.emplace_back(p.x + 0.35, p.y + 0.50, p.z - 0.30);
    SetModelPositions(st.models[0], displaced);

    const RigidBodyRefineResult result =
        RefineRigidBody(st.models[0], st.cell, *sg, fobs, 3.0, logger);
    CHECK(result.converged);

    const std::vector<gemmi::Position> refined = ModelPositions(st.models[0]);
    gemmi::Vec3 left;
    for (size_t i = 0; i < original.size(); i++)
        left += gemmi::Vec3(refined[i]) - gemmi::Vec3(original[i]);
    left *= 1.0 / static_cast<double>(original.size());
    logger.Info("Rigid-body polar test: left over ({:.3f}, {:.3f}, {:.3f}) A", left.x, left.y, left.z);
    CHECK(std::fabs(left.x) < 0.10);
    CHECK(std::fabs(left.z) < 0.10);
    // Along b nothing was refined away, because there is nothing there to refine.
    CHECK(left.y == Catch::Approx(0.50).margin(0.02));

    std::filesystem::remove(path);
}

// The bulk solvent the placement is scored through has to stay inside the range a flat solvent model
// means anything in. gemmi's own scaler is an unbounded Levenberg-Marquardt and reaches b_sol of
// hundreds or thousands of A^2, which does not corrupt a reported number here but distorts the target
// that decides where the model goes, at every one of the hundreds of evaluations.
TEST_CASE("ModelValidation_RigidBodySolventStaysPhysical", "[ModelValidation]") {
    Logger logger("ModelValidation_RigidBodySolventStaysPhysical");

    const auto path = WriteTemp("rigid_body_solvent_test.pdb", ClusterPdb().c_str());
    gemmi::Structure st = gemmi::read_structure_gz(path, gemmi::CoorFormat::Detect);
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    REQUIRE(sg != nullptr);
    st.setup_cell_images();

    const auto ref = ModelReferenceIntensities(ReadModel(path), {}, {}, 3.0, logger);
    REQUIRE_FALSE(ref.empty());
    gemmi::AsuData<gemmi::ValueSigma<float>> fobs;
    fobs.unit_cell_ = st.cell;
    fobs.spacegroup_ = sg;
    for (const auto &r : ref)
        fobs.v.push_back({{{r.h, r.k, r.l}}, {std::sqrt(r.I), 1.0f}});
    fobs.ensure_sorted();

    // Turned right around, so the model explains nothing: that is where an unbounded solvent fit
    // has nothing to hold it and runs away.
    std::vector<gemmi::Position> turned = ModelPositions(st.models[0]);
    gemmi::Vec3 centre;
    for (const gemmi::Position &p : turned)
        centre += p;
    centre *= 1.0 / static_cast<double>(turned.size());
    for (gemmi::Position &p : turned)
        p = gemmi::Position(centre - (gemmi::Vec3(p) - centre));
    SetModelPositions(st.models[0], turned);

    const RigidBodyRefineResult result =
        RefineRigidBody(st.models[0], st.cell, *sg, fobs, 3.0, logger);
    logger.Info("Rigid-body solvent test: k_sol {:.3f}, b_sol {:.1f} A^2", result.k_sol, result.b_sol);
    CHECK(result.k_sol >= 0.10);
    CHECK(result.k_sol <= 0.60);
    CHECK(result.b_sol >= 10.0);
    CHECK(result.b_sol <= 80.0);

    std::filesystem::remove(path);
}

// sigma_A is what says how much of the model to believe, so the two ends of its range are what the
// weighting has to get right: a model that explains the data completely, and one that explains none
// of it.
TEST_CASE("ModelValidation_SigmaAWeightsFollowTheModelsAgreement", "[ModelValidation]") {
    gemmi::UnitCell cell(40, 50, 60, 90, 90, 90);
    std::mt19937 rng(12345);
    std::normal_distribution<double> normal(0.0, 1.0);

    auto weights = [&](bool agreeing) {
        std::vector<SigmaAReflection> refl;
        for (int i = 0; i < 2000; i++) {
            SigmaAReflection r;
            r.f_calc = std::fabs(normal(rng)) * 100;
            r.f_obs = agreeing ? r.f_calc : std::fabs(normal(rng)) * 100;
            r.inv_d2 = 0.01 + 0.2 * (i / 2000.0);
            r.free = (i % 20) == 0;                 // the usual 5 %
            refl.push_back(r);
        }
        return EstimateSigmaA(refl, cell);
    };

    const SigmaAResult perfect = weights(true);
    const SigmaAResult useless = weights(false);
    CHECK(perfect.mean_fom > 0.85);
    CHECK(useless.mean_fom < 0.2);
    CHECK(perfect.shells == 2);   // 100 free reflections, 50 to a shell

    // No free reflections to estimate on: the coefficients are left alone rather than weighted by a
    // number that was never measured.
    std::vector<SigmaAReflection> no_free;
    for (int i = 0; i < 100; i++)
        no_free.push_back({100.0, 100.0, 0.05, 1, false, false});
    const SigmaAResult unweighted = EstimateSigmaA(no_free, cell);
    CHECK(unweighted.weight.size() == no_free.size());
    CHECK(unweighted.weight[0].m == 1.0);
    CHECK(unweighted.weight[0].d == 1.0);
}

// The model rugnux scored has to reach disk, or a user overlaying their input model on rugnux's maps
// is wrong by the whole rigid-body shift. Two things have to hold: the file carries what the input
// carried, and it carries the cell and space group the reflection files beside it are written in -
// which, once --model has adopted the model's enantiomorph, is neither the data's original label nor
// necessarily the input model's.
// A depositor's model and rugnux's own reduction routinely describe the SAME lattice on different
// axes - I-centred against C-centred, unique axis b against c, a cyclic permutation of an
// orthorhombic cell - and the space-group NUMBER is identical in every one of those, so nothing that
// compares numbers can notice. Re-fractionalizing straight across such a pair scrambles the model,
// and the rigid body cannot undo it: six parameters about a centroid are not a change of basis. The
// check is closed - the data are the model's own structure factors - so a model that reaches the
// data's description of the lattice comes out at R near zero, and one that does not comes out near
// the 0.6 an unrelated structure gives.
TEST_CASE("ModelValidation_FindsTheDatasDescriptionOfTheLattice", "[ModelValidation]") {
    Logger logger("ModelValidation_FindsTheDatasDescriptionOfTheLattice");

    // The data: the cluster's own |F|^2 in its own frame, 30 x 34 x 38, P 21 21 21.
    const auto data_model = WriteTemp("cob_data_test.pdb", ClusterPdb().c_str());
    auto obs = ModelReferenceIntensities(ReadModel(data_model), {}, {}, 2.5, logger);
    REQUIRE(obs.size() > 500);
    for (size_t i = 0; i < obs.size(); i++) {
        obs[i].F = std::sqrt(std::max(0.0f, obs[i].I));
        obs[i].rfree_flag = (i % 20) == 0;
    }
    const UnitCell data_cell{.a = 30, .b = 34, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const gemmi::SpaceGroup *data_sg = gemmi::find_spacegroup_by_name("P 21 21 21");

    // The same structure as a deposition on permuted axes, a' = b, b' = c, c' = a. The cell is
    // orthogonal, so the Cartesian coordinates permute with the axes.
    std::string permuted = "CRYST1   34.000   38.000   30.000  90.00  90.00  90.00 P 21 21 21    4\n";
    {
        std::istringstream in(ClusterPdb());
        std::string line;
        char buf[96];
        while (std::getline(in, line)) {
            if (line.compare(0, 4, "ATOM") != 0)
                continue;
            std::snprintf(buf, sizeof buf, "%s%8.3f%8.3f%8.3f%s",
                          line.substr(0, 30).c_str(), std::stod(line.substr(38, 8)),
                          std::stod(line.substr(46, 8)), std::stod(line.substr(30, 8)),
                          line.substr(54).c_str());
            permuted += buf;
            permuted += "\n";
        }
        permuted += "END\n";
    }
    const auto other_setting = WriteTemp("cob_model_test.pdb", permuted.c_str());

    const auto moved = ValidateAgainstModel(obs, data_cell, ReadModel(other_setting), logger, data_sg,
                                            /*probe_indexing_ambiguity=*/false, 1, 1.0);
    REQUIRE(moved.ok);
    // The map coefficients come back in memory.
    REQUIRE(moved.maps);
    CHECK(moved.maps->coefficients.columns.size() == 14);
    logger.Info("Change of basis test: took {} out of {}, R-work {:.4f}",
                moved.change_of_basis_op.triplet(), moved.setting_as_read, moved.r_work);
    CHECK_FALSE(moved.change_of_basis_op == gemmi::Op::identity());
    CHECK(moved.r_work < 0.15);

    // The isomorphous case, which is what nearly every run is: the model already describes the
    // lattice the way the data do, the only operators that map its cell are its own symmetry, and
    // nothing is scored or moved.
    const auto same = ValidateAgainstModel(obs, data_cell, ReadModel(data_model), logger, data_sg,
                                           false, 1, 1.0);
    REQUIRE(same.ok);
    CHECK(same.change_of_basis_op == gemmi::Op::identity());
    CHECK(same.setting_as_read.empty());
    CHECK(same.r_work < 0.15);

    std::filesystem::remove(data_model);
    std::filesystem::remove(other_setting);
}

TEST_CASE("ModelValidation_MapCoefficientsCarryTheAnomalousMap", "[ModelValidation]") {
    Logger logger("ModelValidation_MapCoefficientsCarryTheAnomalousMap");
    const auto data_model = WriteTemp("anom_coef_test.pdb", ClusterPdb().c_str());
    auto obs = ModelReferenceIntensities(ReadModel(data_model), {}, {}, 2.5, logger);
    REQUIRE(obs.size() > 500);
    for (size_t i = 0; i < obs.size(); i++) {
        obs[i].F = std::sqrt(std::max(0.0f, obs[i].I));
        obs[i].rfree_flag = (i % 20) == 0;
    }
    const UnitCell data_cell{.a = 30, .b = 34, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const gemmi::SpaceGroup *data_sg = gemmi::find_spacegroup_by_name("P 21 21 21");
    // Some reflections not measured, for the 2mFo-DFc map to be filled at.
    for (size_t i = obs.size(); i-- > 0;)
        if (i % 7 == 3)
            obs.erase(obs.begin() + static_cast<long>(i));

    // Without the Bijvoet split: no anomalous columns.
    const auto plain = ValidateAgainstModel(obs, data_cell, ReadModel(data_model), logger, data_sg, false, 1, 1.0);
    REQUIRE(plain.ok);
    REQUIRE(plain.maps);
    REQUIRE(plain.maps->coefficients.columns.size() == 14);
    const auto &fp = plain.maps->coefficients.columns[3];
    // FWT, FWT_no_fill and DELFWT as amplitude and phase: non-negative, their phases in [0, 360). FWT is filled at
    // the reflections without FP, the other two are missing there.
    size_t filled = 0;
    for (size_t c : {6, 8, 10}) {
        const auto &f = plain.maps->coefficients.columns[c], &phi = plain.maps->coefficients.columns[c + 1];
        CHECK(f.label == (c == 6 ? "FWT" : c == 8 ? "FWT_no_fill" : "DELFWT"));
        for (size_t i = 0; i < f.values.size(); i++) {
            const bool measured = std::isfinite(fp.values[i]);
            if (c == 6)
                filled += measured ? 0 : 1;
            if (c != 6 && !measured) {
                CHECK(std::isnan(f.values[i]));
                continue;
            }
            CHECK(f.values[i] >= 0.0f);
            CHECK(phi.values[i] >= 0.0f);
            CHECK(phi.values[i] < 360.0f);
        }
    }
    CHECK(filled > obs.size() / 10);
    CHECK(filled < obs.size() / 4);

    // With it: ANOM / PHANOM beside the others, missing on the reflections without a pair. The coefficients are
    // sigma-weighted: F(+) - F(-) is 4 % of F here, and every other difference is poorly measured.
    for (size_t i = 0; i < obs.size(); i++)
        if (i % 3 != 0) {
            obs[i].F_plus = obs[i].F * 1.02f;
            obs[i].F_minus = obs[i].F * 0.98f;
            obs[i].sigmaF_plus = obs[i].sigmaF_minus = obs[i].F * (i % 2 == 0 ? 0.01f : 0.1f);
        }
    const auto anom = ValidateAgainstModel(obs, data_cell, ReadModel(data_model), logger, data_sg, false, 1, 1.0);
    REQUIRE(anom.ok);
    REQUIRE(anom.maps);
    const auto &columns = anom.maps->coefficients.columns;
    REQUIRE(columns.size() == 16);
    CHECK(columns[14].label == "ANOM");
    CHECK(columns[15].label == "PHANOM");
    size_t present = 0;
    for (size_t i = 0; i < columns[14].values.size(); i++)
        if (std::isfinite(columns[14].values[i])) {
            ++present;
            CHECK(columns[15].values[i] >= 0.0f);
            CHECK(columns[15].values[i] < 360.0f);
            CHECK(columns[14].values[i] > 0.0f);
            CHECK(columns[14].values[i] < 0.04f * columns[3].values[i]);
        }
    CHECK(present > 0);
    CHECK(present < columns[14].values.size());
    CHECK(static_cast<int>(present) == anom.anomalous_pairs);

    std::filesystem::remove(data_model);
}

TEST_CASE("ModelValidation_AnomalousDifferenceWeights", "[ModelValidation]") {
    // 5000 differences in resolution order: ten shells of 500. The differences of a shell are all of one size,
    // which doubles from shell to shell; every other one is well measured (sigma^2 a tenth of dF^2), the rest
    // poorly (sigma^2 = 3 dF^2).
    std::vector<double> inv_d2;
    std::vector<float> difference, variance;
    for (int i = 0; i < 5000; i++) {
        const float dF = std::ldexp(1.0f, i / 500);
        inv_d2.push_back(0.01 + 1e-5 * i);
        difference.push_back(i % 3 == 0 ? -dF : dF);
        variance.push_back(dF * dF * (i % 2 == 0 ? 0.1f : 3.0f));
    }
    const std::vector<float> w = AnomalousDifferenceWeights(inv_d2, difference, variance);
    REQUIRE(w.size() == 5000);
    // w = <dF^2> / (<dF^2> + sigma^2) with the shell's own <dF^2>: the same in every shell, whatever its scale
    for (int i = 0; i < 5000; i++)
        CHECK(w[i] == Catch::Approx(i % 2 == 0 ? 1.0 / 1.1 : 0.25));

    // The order the differences come in does not matter: the shells are cut by resolution.
    std::reverse(inv_d2.begin(), inv_d2.end());
    std::reverse(difference.begin(), difference.end());
    std::reverse(variance.begin(), variance.end());
    const std::vector<float> reversed = AnomalousDifferenceWeights(inv_d2, difference, variance);
    for (int i = 0; i < 5000; i++)
        CHECK(reversed[i] == w[4999 - i]);

    // Sigmas all twice as large: every weight falls, none to zero, and the order inside a shell stays.
    for (float &v : variance)
        v *= 4;
    const std::vector<float> doubled = AnomalousDifferenceWeights(inv_d2, difference, variance);
    for (int i = 0; i < 5000; i++)
        CHECK(doubled[i] == Catch::Approx((4999 - i) % 2 == 0 ? 1.0 / 1.4 : 1.0 / 13.0));
}

// An alternative indexing is settled by relabelling the DATA into the model's indexing, not by moving
// the model into the data's: that is what puts every dataset of one crystal form in one convention.
// Only where a reference has already fixed the data's indexing is the model moved instead.
TEST_CASE("ModelValidation_ReindexesTheDataIntoTheModelsIndexing", "[ModelValidation]") {
    Logger logger("ModelValidation_ReindexesTheDataIntoTheModelsIndexing");

    // Point group 4 on a tetragonal lattice (4/mmm): one alternative indexing.
    const auto model = WriteTemp("reidx_model_test.pdb",
        ClusterPdb("CRYST1   34.000   34.000   38.000  90.00  90.00  90.00 P 4           4\n").c_str());
    auto own = ModelReferenceIntensities(ReadModel(model), {}, {}, 2.5, logger);
    REQUIRE(own.size() > 500);
    for (size_t i = 0; i < own.size(); i++) {
        own[i].F = std::sqrt(std::max(0.0f, own[i].I));
        own[i].rfree_flag = (i % 20) == 0;
    }
    const UnitCell cell{.a = 34, .b = 34, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const gemmi::SpaceGroup *p4 = gemmi::find_spacegroup_by_name("P 4");
    const auto laws = ReindexAmbiguityOperators(cell, *p4);
    REQUIRE(laws.size() == 1);

    // The data as a run that picked the other indexing would have merged them.
    const auto obs = ReindexReflections(own, laws.front());

    const auto to_model = ValidateAgainstModel(obs, cell, ReadModel(model), logger, p4,
                                               /*probe_indexing_ambiguity=*/true, 1, 1.0);
    REQUIRE(to_model.ok);
    CHECK(to_model.change_of_basis_op == gemmi::Op::identity());
    CHECK(to_model.indexing_decided);
    CHECK(to_model.indexing_op == laws.front());
    CHECK(to_model.r_work < 0.15);

    // A reference already fixed the data's indexing: the data stay, and the model is moved.
    const auto fixed = ValidateAgainstModel(obs, cell, ReadModel(model), logger, p4, false, 1, 1.0);
    REQUIRE(fixed.ok);
    CHECK_FALSE(fixed.change_of_basis_op == gemmi::Op::identity());
    CHECK(fixed.indexing_op == gemmi::Op::identity());
    CHECK(fixed.r_work < 0.15);

    // A near-perfect twin of the mis-indexed data, 45 % of it in the model's indexing: the model
    // prefers that indexing by less than a model in a random orientation prefers one, so it has decided
    // nothing and the data must keep the indexing they were merged in.
    std::vector<MergedReflection> twinned = obs;
    {
        const gemmi::GroupOps gops = p4->operations();
        const gemmi::ReciprocalAsu asu(p4);
        auto key = [&](const gemmi::Miller &h) { return asu.to_asu(h, gops).first; };
        std::map<gemmi::Miller, float> by_hkl;
        for (const auto &r : obs)
            by_hkl[key({{r.h, r.k, r.l}})] = r.I;
        for (auto &r : twinned) {
            const auto mate = by_hkl.find(key(laws.front().apply_to_hkl({{r.h, r.k, r.l}})));
            REQUIRE(mate != by_hkl.end());
            r.I = 0.55f * r.I + 0.45f * mate->second;
            r.F = std::sqrt(std::max(0.0f, r.I));
        }
    }
    const auto twin = ValidateAgainstModel(twinned, cell, ReadModel(model), logger, p4, true, 1, 1.0);
    REQUIRE(twin.ok);
    CHECK_FALSE(twin.indexing_decided);
    CHECK(twin.indexing_op == gemmi::Op::identity());
    CHECK(twin.change_of_basis_op == gemmi::Op::identity());

    // Data already in the model's indexing: nothing moves. The null is run all the same, as on every
    // validation that judges its model (ModelValidationSchedule::fit_test), and the model fits.
    const auto same = ValidateAgainstModel(own, cell, ReadModel(model), logger, p4, true, 1, 1.0);
    REQUIRE(same.ok);
    CHECK(same.change_of_basis_op == gemmi::Op::identity());
    CHECK(same.indexing_op == gemmi::Op::identity());
    CHECK(same.fit_tested);
    CHECK(same.model_fits);
    CHECK(same.r_work < 0.15);

    std::filesystem::remove(model);
}

TEST_CASE("WriteModel_KeepsTheContentAndTakesTheGivenFrame", "[ModelValidation]") {
    Logger logger("WriteModel_KeepsTheContentAndTakesTheGivenFrame");

    const auto input = WriteTemp("write_model_test_input.pdb", kPdbRich);
    gemmi::Structure st = gemmi::read_structure_gz(input, gemmi::CoorFormat::Detect);
    // The model in the data's own group, which is the ordinary case: the frame it is written in is
    // then wholly the caller's. The cell it arrives in (40/50/60) is not the data's and is replaced.
    st.spacegroup_hm = "P 43 21 2";

    // The tetragonal lysozyme cell and one enantiomorph of its group, standing in for what
    // AdoptModelFrame settled.
    const UnitCell data_cell{.a = 79, .b = 79, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const gemmi::SpaceGroup *sg = gemmi::find_spacegroup_by_name("P 43 21 2");
    REQUIRE(sg != nullptr);

    WritePlacedModel(st, data_cell, *sg, "write_model_test", logger);
    const std::string written = "write_model_test_model.cif";
    REQUIRE(std::filesystem::exists(written));

    const gemmi::Structure back = gemmi::read_structure_gz(written, gemmi::CoorFormat::Detect);
    CHECK(back.cell.a == Catch::Approx(79.0));
    CHECK(back.cell.c == Catch::Approx(38.0));
    REQUIRE(back.find_spacegroup() != nullptr);
    CHECK(back.find_spacegroup()->number == 96);

    REQUIRE(back.models.size() == 1);
    REQUIRE(back.models[0].chains.size() == 1);
    const gemmi::Chain &chain = back.models[0].chains[0];
    REQUIRE(chain.residues.size() == 2);           // GLY and the water
    REQUIRE(chain.residues[0].atoms.size() == 2);
    REQUIRE(chain.residues[1].atoms.size() == 1);

    // The coordinates are written as they stand - WritePlacedModel changes the label, not the atoms.
    const gemmi::Atom &ca = chain.residues[0].atoms[0];
    const gemmi::Atom &cb = chain.residues[0].atoms[1];
    CHECK(ca.pos.x == Catch::Approx(10.0));
    CHECK(ca.pos.z == Catch::Approx(14.0));
    CHECK(cb.pos.y == Catch::Approx(14.0));
    // B-factors, occupancies and the anisotropic U survive the round trip.
    CHECK(ca.b_iso == Catch::Approx(20.0));
    CHECK(cb.b_iso == Catch::Approx(25.0));
    CHECK(cb.occ == Catch::Approx(0.60));
    CHECK(ca.aniso.nonzero());
    CHECK(ca.aniso.u11 == Catch::Approx(0.1000).margin(1e-4));
    CHECK(ca.aniso.u12 == Catch::Approx(0.0100).margin(1e-4));
    CHECK(chain.residues[1].name == "HOH");

    std::filesystem::remove(input);
    std::filesystem::remove(written);
}

// A model cannot be labelled with a group its own coordinates do not obey. Where the data were merged
// in a supergroup of the model's - an over-merge across a pseudo-symmetry operation, or the hand the
// model's fit did not earn - that operation would generate atoms the model does not contain, and a
// refinement program acts on it silently. The model keeps its own group and the caller is warned.
TEST_CASE("WriteModel_DoesNotStampAGroupTheCoordinatesDoNotObey", "[ModelValidation]") {
    Logger logger("WriteModel_DoesNotStampAGroupTheCoordinatesDoNotObey");

    const auto input = WriteTemp("write_model_sg_test_input.pdb", kPdbRich);   // P 1
    const gemmi::Structure st = gemmi::read_structure_gz(input, gemmi::CoorFormat::Detect);

    const UnitCell data_cell{.a = 79, .b = 79, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const gemmi::SpaceGroup *sg = gemmi::find_spacegroup_by_name("P 43 21 2");
    REQUIRE(sg != nullptr);

    WritePlacedModel(st, data_cell, *sg, "write_model_sg_test", logger);
    const std::string written = "write_model_sg_test_model.cif";
    REQUIRE(std::filesystem::exists(written));

    const gemmi::Structure back = gemmi::read_structure_gz(written, gemmi::CoorFormat::Detect);
    // The cell is still the data's - the coordinates do sit in it - but the group is the model's own.
    CHECK(back.cell.a == Catch::Approx(79.0));
    CHECK(back.cell.c == Catch::Approx(38.0));
    REQUIRE(back.find_spacegroup() != nullptr);
    CHECK(back.find_spacegroup()->number == 1);

    std::filesystem::remove(input);
    std::filesystem::remove(written);
    std::filesystem::remove("write_model_sg_test_model.pdb");
}

// The other direction is not a mismatch at all: a model whose coordinates obey more symmetry than the
// data were merged in obeys the data's group too - the file simply holds more than one asymmetric unit
// of it, which is what a model in P1 always does. The reflection files' group is kept, as before.
TEST_CASE("WriteModel_KeepsTheDataGroupWhenItIsASubgroup", "[ModelValidation]") {
    Logger logger("WriteModel_KeepsTheDataGroupWhenItIsASubgroup");

    const auto input = WriteTemp("write_model_sub_test_input.pdb", kPdbRich);
    gemmi::Structure st = gemmi::read_structure_gz(input, gemmi::CoorFormat::Detect);
    st.spacegroup_hm = "P 43 21 2";

    const UnitCell data_cell{.a = 79, .b = 79, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const gemmi::SpaceGroup *p1 = gemmi::find_spacegroup_by_name("P 1");
    REQUIRE(p1 != nullptr);

    WritePlacedModel(st, data_cell, *p1, "write_model_sub_test", logger);
    const std::string written = "write_model_sub_test_model.cif";
    REQUIRE(std::filesystem::exists(written));

    const gemmi::Structure back = gemmi::read_structure_gz(written, gemmi::CoorFormat::Detect);
    REQUIRE(back.find_spacegroup() != nullptr);
    CHECK(back.find_spacegroup()->number == 1);

    std::filesystem::remove(input);
    std::filesystem::remove(written);
    std::filesystem::remove("write_model_sub_test_model.pdb");
}

// The records written beside the coordinates describe them. A LINK whose two atoms are nowhere near each
// other in the model written - a bond a program made of a clash in a placed model, a metal's outer-sphere
// contact - claims a bond the next program would restrain, and is left out; one at bonding distance stays. A
// HELIX record's blank length stays blank: read as 0 and written back as 0, it made phenix refuse the file.
TEST_CASE("WriteModel_RecordsDescribeTheModelWritten", "[ModelValidation]") {
    Logger logger("WriteModel_RecordsDescribeTheModelWritten");
    const char *pdb =
        "HELIX    1   1 CYS A    1  ALA A    3  1\n"
        "LINK         SG  CYS A   1                 SG  CYS A   2     1555   1555  2.03\n"
        "LINK         SG  CYS A   1                 CA  ALA A   3     1555   1555  6.00\n"
        "CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1\n"
        "ATOM      1  SG  CYS A   1      10.000  10.000  10.000  1.00 20.00           S\n"
        "ATOM      2  SG  CYS A   2      12.030  10.000  10.000  1.00 20.00           S\n"
        "ATOM      3  CA  ALA A   3      16.000  10.000  10.000  1.00 20.00           C\n"
        "END\n";
    const auto input = WriteTemp("write_model_records_input.pdb", pdb);
    const gemmi::Structure st = gemmi::read_structure_gz(input, gemmi::CoorFormat::Detect);
    REQUIRE(st.connections.size() == 2);
    REQUIRE(st.helices.size() == 1);
    CHECK(st.helices[0].length == -1);

    const UnitCell cell{.a = 40, .b = 50, .c = 60, .alpha = 90, .beta = 90, .gamma = 90};
    const gemmi::SpaceGroup *p1 = gemmi::find_spacegroup_by_name("P 1");
    REQUIRE(p1 != nullptr);
    WritePlacedModel(st, cell, *p1, "write_model_records", logger);

    for (const char *written : {"write_model_records_model.pdb", "write_model_records_model.cif"}) {
        REQUIRE(std::filesystem::exists(written));
        const gemmi::Structure back = gemmi::read_structure_gz(written, gemmi::CoorFormat::Detect);
        REQUIRE(back.connections.size() == 1);
        CHECK(back.connections[0].partner2.res_id.seqid.num == 2);
        REQUIRE(back.helices.size() == 1);
        CHECK(back.helices[0].length == -1);
    }
    std::string line;
    std::ifstream in("write_model_records_model.pdb");
    while (std::getline(in, line) && line.rfind("HELIX", 0) != 0)
        ;
    REQUIRE(line.size() >= 76);
    CHECK(line.substr(71, 5) == "     ");

    for (const char *f : {"write_model_records_input.pdb", "write_model_records_model.pdb", "write_model_records_model.cif"})
        std::filesystem::remove(f);
}

// CC(model, data) has to follow where the signal actually is, or it cannot support the one-sided
// claim it exists for. The check is closed: the "observed" intensities are the model's own with
// Gaussian noise added, and how much noise is chosen per shell - almost none in the first, some in
// the second, enough to bury the signal in the third - so the answer is known before the run.
TEST_CASE("ModelValidation_CCModelFollowsTheSignalByShell", "[ModelValidation]") {
    Logger logger("ModelValidation_CCModelFollowsTheSignalByShell");

    const auto path = WriteTemp("cc_model_test.pdb", ClusterPdb().c_str());
    auto obs = ModelReferenceIntensities(ReadModel(path), {}, {}, 2.5, logger);
    REQUIRE(obs.size() > 1000);

    // The shells the correlation is reported on, coarse to fine, and the noise each one gets as a
    // multiple of the r.m.s. intensity of that shell. Nothing coarser than the first shell is kept:
    // the reference intensities carry the bulk solvent at fixed constants while the validation fits
    // its own, and below about 6 A that difference is a large part of |F| and would decorrelate a
    // shell this test needs to be clean.
    const std::vector<float> shells{5.0f, 3.2f, 2.5f};
    const double noise[3] = {0.02, 1.0, 30.0};

    auto shell_of = [&](float d) {
        for (size_t s = 0; s < shells.size(); s++)
            if (d > shells[s]) return s;
        return shells.size();
    };
    std::erase_if(obs, [&](const MergedReflection &r) { return r.d > 6.0f || shell_of(r.d) >= shells.size(); });
    REQUIRE(obs.size() > 500);

    std::vector<double> sum_i2(shells.size(), 0.0);
    std::vector<int> count(shells.size(), 0);
    for (const auto &r : obs) {
        sum_i2[shell_of(r.d)] += static_cast<double>(r.I) * r.I;
        ++count[shell_of(r.d)];
    }

    std::mt19937 rng(20260907);
    std::normal_distribution<double> normal(0.0, 1.0);
    for (size_t i = 0; i < obs.size(); i++) {
        const size_t bin = shell_of(obs[i].d);
        const double sd = noise[bin] * std::sqrt(sum_i2[bin] / count[bin]);
        obs[i].I = static_cast<float>(obs[i].I + sd * normal(rng));
        obs[i].sigma = static_cast<float>(std::max(1.0, sd));
        obs[i].F = std::sqrt(std::max(0.0f, obs[i].I));
        obs[i].rfree_flag = (i % 20) == 0;
    }

    const auto result =
        ValidateAgainstModel(obs, UnitCell{.a = 30, .b = 34, .c = 38,
                                           .alpha = 90, .beta = 90, .gamma = 90},
                             ReadModel(path), logger, gemmi::find_spacegroup_by_name("P 21 21 21"),
                             /*probe_indexing_ambiguity=*/false, 1, 1.0, shells);
    REQUIRE(result.ok);
    REQUIRE(result.cc_model_shells.size() == shells.size());
    int n_total = 0;
    for (size_t s = 0; s < shells.size(); s++) {
        const auto &sh = result.cc_model_shells[s];
        logger.Info("CC(model,data) {:.2f} A: {:.3f} on {} refl, {:+.1f} sigma",
                    sh.d_min, sh.cc, sh.n, sh.sigma);
        CHECK(sh.d_min == shells[s]);
        CHECK(sh.n > 20);
        n_total += sh.n;
    }
    CHECK(n_total == result.cc_model_n);
    // R-free by shell covers the free set of R-free, and follows the noise
    int n_free = 0;
    for (const auto &sh : result.cc_model_shells)
        n_free += sh.n_free;
    CHECK(n_free == result.n_free);
    CHECK(result.cc_model_shells[0].r_free < result.cc_model_shells[1].r_free);
    CHECK(result.cc_model_shells[1].r_free < result.cc_model_shells[2].r_free);
    // Essentially noiseless: the model is the data, so the correlation is high and hugely significant.
    CHECK(result.cc_model_shells[0].cc > 0.9);
    CHECK(result.cc_model_shells[0].sigma > 10.0);
    // Noise at the shell's own r.m.s. still leaves plenty to see.
    CHECK(result.cc_model_shells[1].cc > 0.25);
    CHECK(result.cc_model_shells[1].sigma > 5.0);
    // Buried: the shell must NOT come out significant, or the one-sided test would fire on noise.
    CHECK(std::fabs(result.cc_model_shells[2].cc) < 0.15);
    CHECK(std::fabs(result.cc_model_shells[2].sigma) < 4.0);

    // No shells asked for, none reported: a run that did not measure it writes no key.
    const auto no_shells =
        ValidateAgainstModel(obs, UnitCell{.a = 30, .b = 34, .c = 38,
                                           .alpha = 90, .beta = 90, .gamma = 90},
                             ReadModel(path), logger, gemmi::find_spacegroup_by_name("P 21 21 21"),
                             false, 1, 1.0);
    CHECK(no_shells.ok);
    CHECK(no_shells.cc_model_shells.empty());

    std::filesystem::remove(path);
}

// A warm-up (WarmUpModelValidation) only loads what the GPU loads on first use: the validation after it,
// which waits for it, gives what it gives without one.
TEST_CASE("ModelValidation_WarmUpChangesNothing", "[ModelValidation]") {
    Logger logger("ModelValidation_WarmUpChangesNothing");

    const auto path = WriteTemp("warm_up_test.pdb", ClusterPdb().c_str());
    auto obs = ModelReferenceIntensities(ReadModel(path), {}, {}, 2.5, logger);
    REQUIRE(obs.size() > 1000);
    std::mt19937 rng(20261019);
    std::normal_distribution<double> normal(0.0, 1.0);
    for (size_t i = 0; i < obs.size(); i++) {
        obs[i].I = static_cast<float>(obs[i].I * (1.0 + 0.1 * normal(rng)));
        obs[i].F = std::sqrt(std::max(0.0f, obs[i].I));
        obs[i].rfree_flag = (i % 20) == 0;
    }
    const UnitCell cell{.a = 30, .b = 34, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const auto model = std::make_shared<const RugnuxModel>(ReadModel(path));
    const gemmi::SpaceGroup *sg = gemmi::find_spacegroup_by_name("P 21 21 21");

    const auto cold = ValidateAgainstModel(obs, cell, *model, logger, sg, false, 4);
    WarmUpModelValidation(model, 4, logger);
    const auto warm = ValidateAgainstModel(obs, cell, *model, logger, sg, false, 4);

    REQUIRE(cold.ok);
    REQUIRE(warm.ok);
    CHECK(warm.r_work == cold.r_work);
    CHECK(warm.r_free == cold.r_free);
    CHECK(warm.rigid_body_angle_deg == cold.rigid_body_angle_deg);
    CHECK(warm.null_r_work_mean == cold.null_r_work_mean);
    CHECK(warm.null_r_work_sd == cold.null_r_work_sd);
    CHECK(warm.r_work_sigma == cold.r_work_sigma);

    std::filesystem::remove(path);
}

// The model path's structure factors come from the CPU FFT (pocketfft); they must be gemmi's own transform to float
// precision, in the same layout, so prepare_asu_data() reads the same reflections from either.

// A wrong model may come in a group that does not keep the data's metric - a cubic group on an
// orthorhombic cell - and then its ASU holds an observation at another resolution than the data's own:
// more of them land inside the rigid body's finest zone than the data put there. The GPU engines are
// reserved for the zone as it is counted, so the validation runs instead of failing on the device.
TEST_CASE("ModelValidation_WrongModelInAGroupOffTheDataMetric", "[ModelValidation]") {
    Logger logger("ModelValidation_WrongModelInAGroupOffTheDataMetric");
    // A cubic model on a cell within the tolerance of the data's orthorhombic one, so that it is scored
    // (a model of another lattice is not: ModelValidation_StopsOnAModelOfAnotherLattice).
    const auto data_path = WriteTemp("off_metric_data.pdb",
        ClusterPdb("CRYST1   36.000   37.000   38.000  90.00  90.00  90.00 P 21 21 21    4\n").c_str());
    const auto wrong_path = WriteTemp("off_metric_wrong.pdb",
        ClusterPdb("CRYST1   37.000   37.000   37.000  90.00  90.00  90.00 I 21 3       24\n", 7).c_str());
    auto obs = ModelReferenceIntensities(ReadModel(data_path), {}, {}, 2.0, logger);
    REQUIRE(obs.size() > 1000);
    for (size_t i = 0; i < obs.size(); i++) {
        obs[i].sigma = std::max(1.0f, 0.05f * obs[i].I);
        obs[i].F = std::sqrt(std::max(0.0f, obs[i].I));
        obs[i].rfree_flag = (i % 20) == 0;
    }
    const auto result =
        ValidateAgainstModel(obs, UnitCell{.a = 36, .b = 37, .c = 38, .alpha = 90, .beta = 90, .gamma = 90},
                             ReadModel(wrong_path), logger, gemmi::find_spacegroup_by_name("P 21 21 21"));
    CHECK(result.ok);
    CHECK(!result.adopted_model_enantiomorph);

    std::filesystem::remove(data_path);
    std::filesystem::remove(wrong_path);
}

// The null's random placements are drawn again where they end near an orientation the crystal cannot tell from the
// model's. Those orientations are the model's group combined with the lattice's, read in the data's cell - and a
// model in a centred cubic group against data merged in P1 on a primitive cell of the same lattice has operators that
// are no rotations there. Taken as orientations they match every draw, and each replicate was placed 1000 times.
TEST_CASE("ModelValidation_NullOfACentredModelOnAPrimitiveCell", "[ModelValidation]") {
    Logger logger("ModelValidation_NullOfACentredModelOnAPrimitiveCell");
    // 70 A across, which keeps the rigid body's reach near 10 degrees.
    std::string pdb = "CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 F 2 3        48\n";
    std::mt19937 rng(20260902);
    std::uniform_real_distribution<double> x(0, 70);
    char line[96];
    for (int i = 1; i <= 300; i++) {
        const double px = x(rng), py = x(rng), pz = x(rng);
        std::snprintf(line, sizeof line, "ATOM  %5d  C   UNK A   1    %8.3f%8.3f%8.3f  1.00 20.00           C\n",
                      i, px, py, pz);
        pdb += line;
    }
    const auto model_path = WriteTemp("centred_model_test.pdb", (pdb + "END\n").c_str());

    // The model's own intensities, expanded to P1 and indexed on a primitive cell of the F lattice:
    // a' = (a-b)/2, b' = (a+b)/2, c' = (a+c)/2, with angles of 60, 60 and 90 degrees.
    const gemmi::SpaceGroup *p1 = gemmi::find_spacegroup_by_name("P 1");
    const auto obs = IntensitiesInSubgroup(ReadModel(model_path), gemmi::parse_triplet("x/2+y/2+z/2,-x/2+y/2,z/2"),
                                           *p1, 4.0, logger);
    REQUIRE(obs.size() > 5000);

    const float edge = 100.0f / std::sqrt(2.0f);
    const auto result = ValidateAgainstModel(
            obs, UnitCell{.a = edge, .b = edge, .c = edge, .alpha = 60, .beta = 60, .gamma = 90},
            ReadModel(model_path), logger, p1, true, 8);
    REQUIRE(result.ok);
    CHECK(result.fit_tested);
    CHECK(result.null_redraws <= result.null_replicates);
    // The crystal's own model, its twelve images independent in P 1.
    CHECK(result.model_fits);
    CHECK(result.r_work < 0.2);
    CHECK(gemmi::count_atom_sites(result.placed_model->models[0]) == 12 * 300);

    // Other models in the same cell and group do not fit. Their images have the crystal's symmetry as the right
    // model's have, and the null's too, so that the symmetry alone is no fit.
    for (unsigned seed : {1, 2, 3}) {
        std::mt19937 other(seed);
        std::string wrong = "CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 F 2 3        48\n";
        for (int i = 1; i <= 300; i++) {
            const double px = x(other), py = x(other), pz = x(other);
            std::snprintf(line, sizeof line, "ATOM  %5d  C   UNK A   1    %8.3f%8.3f%8.3f  1.00 20.00           C\n",
                          i, px, py, pz);
            wrong += line;
        }
        const auto wrong_path = WriteTemp("centred_wrong_test.pdb", (wrong + "END\n").c_str());
        const auto unfit = ValidateAgainstModel(
                obs, UnitCell{.a = edge, .b = edge, .c = edge, .alpha = 60, .beta = 60, .gamma = 90},
                ReadModel(wrong_path), logger, p1, true, 8);
        REQUIRE(unfit.ok);
        CHECK(unfit.fit_tested);
        CHECK_FALSE(unfit.model_fits);
        std::filesystem::remove(wrong_path);
    }
    // In the group it was made in, the same model reaches the same R.
    auto cubic = ModelReferenceIntensities(ReadModel(model_path), {}, {}, 4.0, logger);
    for (size_t i = 0; i < cubic.size(); i++) {
        cubic[i].F = std::sqrt(std::max(0.0f, cubic[i].I));
        cubic[i].rfree_flag = i % 20 == 0;
    }
    const auto own = ValidateAgainstModel(cubic, UnitCell{.a = 100, .b = 100, .c = 100, .alpha = 90, .beta = 90, .gamma = 90},
                                          ReadModel(model_path), logger, gemmi::find_spacegroup_by_name("F 2 3"), true, 8);
    CHECK(std::fabs(own.r_work - result.r_work) < 0.03);
    std::filesystem::remove(model_path);
}

// A model in a higher group than the data were merged in, on axes its own group has no setting on: the data's cell
// is another one of the same lattice, or has the model's axes in another order. The model is expanded into the
// data's group and fits; another model in the same cell and group does not.
TEST_CASE("ModelValidation_ModelInAHigherGroupOnOtherAxes", "[ModelValidation]") {
    Logger logger("ModelValidation_ModelInAHigherGroupOnOtherAxes");
    struct Case {
        const char *cryst;    // the model's cell and group
        const char *basis;    // the data's axes: coordinates on them to coordinates on the model's
        const char *data_group;
        const char *placed_group;
        size_t images;
    };
    const Case cases[] = {
        {"CRYST1   50.000   64.000   38.000  90.00  90.00  90.00 C 2 2 21     8\n", "-x/2+z,x/2,y", "P 1 21 1", "P 1 21 1", 2},
        // merged without the screw: the model's own stays
        {"CRYST1   50.000   64.000   38.000  90.00  90.00  90.00 C 2 2 21     8\n", "-x/2+z,x/2,y", "P 1 2 1", "P 1 21 1", 2},
        // hexagonal axes to rhombohedral ones
        {"CRYST1   64.000   64.000   70.000  90.00  90.00 120.00 R 3 :H       9\n",
         "2/3*x-1/3*y-1/3*z,1/3*x+1/3*y-2/3*z,1/3*x+1/3*y+1/3*z", "R 3 :R", "R 3:R", 1},
        {"CRYST1   64.000   64.000   70.000  90.00  90.00 120.00 R 3 2 :H    18\n",
         "2/3*x-1/3*y-1/3*z,1/3*x+1/3*y-2/3*z,1/3*x+1/3*y+1/3*z", "P 1", "P 1", 6},
        // the two-folds at eighths of the cell
        {"CRYST1   72.000   72.000   90.000  90.00  90.00  90.00 I 41 2 2    16\n", "x-y,x+y,z", "F 2 2 2", "F 2 2 2", 2},
        // the same cell with the four-fold along a, which P 43 21 2 is not written on
        {"CRYST1   60.000   60.000   38.000  90.00  90.00  90.00 P 43 21 2    8\n", "y,z,x", "P 21 21 21", "P 21 21 21", 2}};
    for (const Case &c : cases) {
        CAPTURE(c.cryst, c.data_group);
        const auto path = WriteTemp("higher_group_model.pdb", ClusterPdb(c.cryst).c_str());
        const auto wrong_path = WriteTemp("higher_group_wrong.pdb", ClusterPdb(c.cryst, 7).c_str());
        const gemmi::SpaceGroup &data_sg = gemmi::get_spacegroup_by_name(c.data_group);
        const RugnuxModel model = ReadModel(path);
        const gemmi::Op basis = gemmi::parse_triplet(c.basis);
        const auto obs = IntensitiesInSubgroup(model, basis, data_sg, 2.5, logger);
        REQUIRE(obs.size() > 500);
        // 1 % larger than the model's, as another crystal of the same form is.
        gemmi::UnitCell m = model.structure.cell;
        m = m.changed_basis_backward(basis, false);
        const UnitCell data_cell{.a = static_cast<float>(1.01 * m.a), .b = static_cast<float>(1.01 * m.b),
                                 .c = static_cast<float>(1.01 * m.c), .alpha = static_cast<float>(m.alpha),
                                 .beta = static_cast<float>(m.beta), .gamma = static_cast<float>(m.gamma)};

        const auto right = ValidateAgainstModel(obs, data_cell, model, logger, &data_sg, true, 8);
        REQUIRE(right.ok);
        CHECK(right.model_fits);
        CHECK(right.r_work < 0.15);
        CHECK(right.placed_model->find_spacegroup()->xhm() == c.placed_group);
        CHECK(gemmi::count_atom_sites(right.placed_model->models[0]) == 150 * c.images);
        // The data stay on the axes and in the indexing they were merged on.
        CHECK(right.change_of_basis_op == gemmi::Op::identity());
        CHECK(right.indexing_op == gemmi::Op::identity());

        const auto wrong = ValidateAgainstModel(obs, data_cell, ReadModel(wrong_path), logger, &data_sg, true, 8);
        REQUIRE(wrong.ok);
        CHECK(wrong.fit_tested);
        CHECK_FALSE(wrong.model_fits);
        std::filesystem::remove(path);
        std::filesystem::remove(wrong_path);
    }
}

// The other way round - the data merged in a higher group than the model's, on another cell of the lattice - is not
// tested, and says so: no verdict is given.
TEST_CASE("ModelValidation_ModelInALowerGroupOnAnotherCellIsNotTested", "[ModelValidation]") {
    Logger logger("ModelValidation_ModelInALowerGroupOnAnotherCellIsNotTested");
    const auto data_path = WriteTemp("not_tested_data.pdb",
        ClusterPdb("CRYST1   50.000   64.000   38.000  90.00  90.00  90.00 C 2 2 21     8\n").c_str());
    const auto obs = IntensitiesInSubgroup(ReadModel(data_path), gemmi::Op::identity(),
                                           gemmi::get_spacegroup_by_name("C 2 2 21"), 2.5, logger);
    gemmi::UnitCell c(50, 64, 38, 90, 90, 90);
    c = c.changed_basis_backward(gemmi::parse_triplet("-x/2+z,x/2,y"), false);
    char cryst[96];
    std::snprintf(cryst, sizeof cryst, "CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1 21 1      2\n",
                  c.a, c.b, c.c, c.alpha, c.beta, c.gamma);
    const auto model_path = WriteTemp("not_tested_model.pdb", ClusterPdb(cryst).c_str());
    const auto result = ValidateAgainstModel(obs, UnitCell{.a = 50, .b = 64, .c = 38, .alpha = 90, .beta = 90, .gamma = 90},
                                             ReadModel(model_path), logger, gemmi::find_spacegroup_by_name("C 2 2 21"));
    CHECK(result.ok);
    CHECK_FALSE(result.fit_tested);
    CHECK_FALSE(result.model_fits);
    CHECK(result.indexing_op == gemmi::Op::identity());
    CHECK_THAT(result.fit_not_tested_reason, Catch::Matchers::ContainsSubstring("not a subgroup"));
    std::filesystem::remove(data_path);
    std::filesystem::remove(model_path);
}

// A model whose cell no change of basis carries onto the data's is of another lattice: it is not put into the
// data's cell to be scored, and the reason names both cells. A synthetic cluster; the model's cells are the
// data's with the volume four times as large, and with one axis a third longer.
TEST_CASE("ModelValidation_StopsOnAModelOfAnotherLattice", "[ModelValidation]") {
    Logger logger("ModelValidation_StopsOnAModelOfAnotherLattice");
    const auto data_path = WriteTemp("other_lattice_data.pdb", ClusterPdb().c_str());
    auto obs = ModelReferenceIntensities(ReadModel(data_path), {}, {}, 2.5, logger);
    REQUIRE(obs.size() > 500);
    for (size_t i = 0; i < obs.size(); i++) {
        obs[i].F = std::sqrt(std::max(0.0f, obs[i].I));
        obs[i].rfree_flag = (i % 20) == 0;
    }
    const UnitCell data_cell{.a = 30, .b = 34, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const gemmi::SpaceGroup *data_sg = gemmi::find_spacegroup_by_name("P 21 21 21");

    const std::pair<const char *, const char *> models[] = {
            {"CRYST1   60.000   68.000   38.000  90.00  90.00  90.00 P 21 21 21    4\n", "60.00 68.00 38.00"},
            {"CRYST1   30.000   34.000   52.000  90.00  90.00  90.00 P 21 21 21    4\n", "30.00 34.00 52.00"}};
    for (const auto &[cryst, model_cell] : models) {
        CAPTURE(cryst);
        const auto model_path = WriteTemp("other_lattice_model.pdb", ClusterPdb(cryst).c_str());
        const auto result = ValidateAgainstModel(obs, data_cell, ReadModel(model_path), logger, data_sg,
                                                 /*probe_indexing_ambiguity=*/true, 1, 1.0);
        CHECK_FALSE(result.ok);
        CHECK(result.cell_mismatch);
        CHECK_THAT(result.failure_reason, Catch::Matchers::ContainsSubstring("30.00 34.00 38.00"));
        CHECK_THAT(result.failure_reason, Catch::Matchers::ContainsSubstring(model_cell));
        std::filesystem::remove(model_path);
    }

    // A centred description of a cell of the same primitive volume is not taken for another lattice: it is
    // left to the scoring, as before (where it reads as a model that does not fit).
    const auto centred_path = WriteTemp("other_lattice_centred.pdb",
        ClusterPdb("CRYST1   60.000   34.000   38.000  90.00  90.00  90.00 C 2 2 21     8\n").c_str());
    const auto centred = ValidateAgainstModel(obs, data_cell, ReadModel(centred_path), logger, data_sg, false, 1, 1.0);
    CHECK_FALSE(centred.cell_mismatch);
    std::filesystem::remove(centred_path);

    // The same lattice on other axes is a description of it, and is scored.
    const auto same_path = WriteTemp("other_lattice_same.pdb",
        ClusterPdb("CRYST1   31.000   33.500   38.500  90.00  90.00  90.00 P 21 21 21    4\n").c_str());
    const auto same = ValidateAgainstModel(obs, data_cell, ReadModel(same_path), logger, data_sg, false, 1, 1.0);
    CHECK(same.ok);
    CHECK_FALSE(same.cell_mismatch);

    std::filesystem::remove(data_path);
    std::filesystem::remove(same_path);
}

// The groups a model may relabel the data into: those the merged intensities cannot separate from the
// data's - an enantiomorph, or a group whose screws the centring already hides - and no other.
TEST_CASE("ModelValidation_SameIntensities", "[ModelValidation]") {
    const auto same = [](const char *a, const char *b) {
        return SameIntensities(*gemmi::find_spacegroup_by_name(a), *gemmi::find_spacegroup_by_name(b));
    };
    CHECK(same("I 2 3", "I 21 3"));
    CHECK(same("I 2 2 2", "I 21 21 21"));
    CHECK(same("P 41 21 2", "P 43 21 2"));
    CHECK(same("P 61", "P 65"));
    CHECK(!same("P 2 2 2", "P 21 21 21"));
    CHECK(!same("P 61", "P 62"));
    CHECK(!same("P 2 3", "I 2 3"));
    CHECK(!same("I 4 3 2", "I 2 3"));
}

// A model of something else entirely, scaled to the data, shares their falloff across every shell, and
// by Fisher's transform on independent reflections that alone reads as a significant correlation. Against
// the null of the data at h with the model at h + d - which shares the falloff too - it must not.
TEST_CASE("ModelValidation_CCModelUnrelatedModelConfirmsNothing", "[ModelValidation]") {
    Logger logger("ModelValidation_CCModelUnrelatedModelConfirmsNothing");
    const auto data_path = WriteTemp("cc_null_data.pdb", ClusterPdb().c_str());
    const auto wrong_path = WriteTemp("cc_null_wrong.pdb", ClusterPdb(kCryst, 7).c_str());
    auto obs = ModelReferenceIntensities(ReadModel(data_path), {}, {}, 2.0, logger);
    std::erase_if(obs, [](const MergedReflection &r) { return r.d > 8.0f; });
    REQUIRE(obs.size() > 1000);
    for (size_t i = 0; i < obs.size(); i++) {
        // An anisotropic falloff, B 30 A^2 more along a* than along b* and c*: the validation fits an
        // anisotropic B to the data and puts it on the model, whatever the model is.
        const double s_a = obs[i].h / 30.0;
        obs[i].I = static_cast<float>(obs[i].I * std::exp(-30.0 * s_a * s_a / 2.0));
        obs[i].sigma = std::max(1.0f, 0.05f * obs[i].I);
        obs[i].F = std::sqrt(std::max(0.0f, obs[i].I));
        obs[i].rfree_flag = (i % 20) == 0;
    }
    const std::vector<float> shells{4.0f, 3.0f, 2.5f, 2.2f, 2.0f};
    const auto result =
        ValidateAgainstModel(obs, UnitCell{.a = 30, .b = 34, .c = 38, .alpha = 90, .beta = 90, .gamma = 90},
                             ReadModel(wrong_path), logger, gemmi::find_spacegroup_by_name("P 21 21 21"),
                             /*probe_indexing_ambiguity=*/false, 1, 1.0, shells);
    REQUIRE(result.ok);
    REQUIRE(result.cc_model_shells.size() == shells.size());
    double fisher_max = 0;
    for (const auto &sh : result.cc_model_shells) {
        const double fisher = std::atanh(sh.cc) * std::sqrt(sh.n - 3.0);
        fisher_max = std::max(fisher_max, fisher);
        logger.Info("unrelated model {:.2f} A: CC {:.3f} (null {:.3f}) on {}: {:+.1f} sigma, {:+.1f} by Fisher alone",
                    sh.d_min, sh.cc, sh.cc_null, sh.n, sh.sigma, fisher);
        CHECK(sh.sigma < 3.0);
    }
    // The trap is there: on independent reflections some shell would have read as significant.
    CHECK(fisher_max > 3.0);

    std::filesystem::remove(data_path);
    std::filesystem::remove(wrong_path);
}
TEST_CASE("ModelValidation_MapToFPhiMatchesGemmi", "[ModelValidation]") {
    // An even grid, and an odd one on every axis (FFT libraries split odd lengths differently).
    const auto size = GENERATE(std::array<int, 3>{20, 24, 30}, std::array<int, 3>{15, 21, 27});
    gemmi::Grid<float> map;
    map.unit_cell.set(40.0, 50.0, 60.0, 90.0, 95.0, 90.0);
    map.spacegroup = gemmi::find_spacegroup_by_name("P 1");
    map.set_size(size[0], size[1], size[2]);
    std::mt19937 rng(7);
    std::uniform_real_distribution<float> dist(-1.0f, 1.0f);
    for (auto &x : map.data)
        x = dist(rng);

    gemmi::FPhiGrid<float> ref = gemmi::transform_map_to_f_phi(map, true);
    gemmi::FPhiGrid<float> ours = MapToFPhi(map);
    REQUIRE(ours.nu == ref.nu);
    REQUIRE(ours.nv == ref.nv);
    REQUIRE(ours.nw == ref.nw);
    REQUIRE(ours.half_l == ref.half_l);
    REQUIRE(ours.data.size() == ref.data.size());
    double largest = 0, worst = 0;
    for (size_t i = 0; i < ref.data.size(); i++) {
        largest = std::max(largest, static_cast<double>(std::abs(ref.data[i])));
        worst = std::max(worst, static_cast<double>(std::abs(ours.data[i] - ref.data[i])));
    }
    CHECK(worst <= 1e-5 * largest);

    const auto a = ref.prepare_asu_data(4.0, 0, false, false, false);
    const auto b = ours.prepare_asu_data(4.0, 0, false, false, false);
    REQUIRE(a.v.size() == b.v.size());
    for (size_t i = 0; i < a.v.size(); i++)
        CHECK(a.v[i].hkl == b.v[i].hkl);
}

// The output maps come from the CPU FFT too; each must be gemmi's own map to float precision, point for point
// in the same layout. Coefficients with arbitrary phases, negative indices, expanded by symmetry and
// Friedel, on grids that are odd along u and v (w is even by construction of a half-l grid).
TEST_CASE("ModelValidation_MapFromFPhiMatchesGemmi", "[ModelValidation]") {
    const char *sg_name = GENERATE("P 1", "P 1 21 1", "P 21 21 21");
    const gemmi::SpaceGroup *sg = gemmi::find_spacegroup_by_name(sg_name);
    REQUIRE(sg != nullptr);
    gemmi::AsuData<std::complex<float>> coef;
    coef.unit_cell_.set(31.0, 43.0, 57.0, 90.0, sg->number == 4 ? 104.0 : 90.0, 90.0);
    coef.spacegroup_ = sg;
    const gemmi::ReciprocalAsu asu(sg);
    const gemmi::GroupOps gops = sg->operations();
    std::mt19937 rng(11);
    std::uniform_real_distribution<float> amp(0.1f, 10.0f), phase(-3.14159f, 3.14159f);
    for (int h = -7; h <= 7; h++)
        for (int k = -9; k <= 9; k++)
            for (int l = -11; l <= 11; l++) {
                const gemmi::Op::Miller hkl{{h, k, l}};
                if ((h == 0 && k == 0 && l == 0) || !asu.is_in(hkl) || gops.is_systematically_absent(hkl))
                    continue;
                coef.v.push_back({hkl, std::polar(amp(rng), phase(rng))});
            }
    REQUIRE(coef.v.size() > 500);
    // P 1 takes an odd grid on u and v; the screw axes need even factors.
    const std::array<int, 3> size = sg->number == 1 ? std::array<int, 3>{17, 21, 26}
                                                     : std::array<int, 3>{18, 24, 26};
    gemmi::FPhiGrid<float> grid = gemmi::get_f_phi_on_grid<float>(coef, size, true);
    grid.data[grid.index_n(2, -3, 4)] = std::complex<float>(1.0f, NAN);   // a missing coefficient

    const gemmi::Grid<float> ours = MapFromFPhi(grid);
    const gemmi::Grid<float> ref = gemmi::transform_f_phi_grid_to_map(gemmi::FPhiGrid<float>(grid));
    REQUIRE(ours.nu == ref.nu);
    REQUIRE(ours.nv == ref.nv);
    REQUIRE(ours.nw == ref.nw);
    REQUIRE(ours.axis_order == ref.axis_order);
    REQUIRE(ours.spacegroup == ref.spacegroup);
    REQUIRE(ours.data.size() == ref.data.size());
    double largest = 0, worst = 0;
    for (size_t i = 0; i < ref.data.size(); i++) {
        REQUIRE(std::isfinite(ours.data[i]));
        largest = std::max(largest, static_cast<double>(std::abs(ref.data[i])));
        worst = std::max(worst, static_cast<double>(std::abs(ours.data[i] - ref.data[i])));
    }
    CHECK(largest > 0);
    CHECK(worst <= 1e-5 * largest);
}

// Map -> coefficients -> map is the identity (the V/N and 1/V scales cancel the unnormalised
// transforms), on a grid odd along u and v.
TEST_CASE("ModelValidation_ModelFFTRoundTrip", "[ModelValidation]") {
    gemmi::Grid<float> map;
    map.unit_cell.set(35.0, 45.0, 55.0, 80.0, 95.0, 105.0);
    map.spacegroup = gemmi::find_spacegroup_by_name("P 1");
    map.set_size(15, 21, 28);
    std::mt19937 rng(3);
    std::uniform_real_distribution<float> dist(-1.0f, 1.0f);
    for (auto &x : map.data)
        x = dist(rng);

    const gemmi::Grid<float> back = MapFromFPhi(MapToFPhi(map));
    REQUIRE(back.nu == map.nu);
    REQUIRE(back.nv == map.nv);
    REQUIRE(back.nw == map.nw);
    double worst = 0;
    for (size_t i = 0; i < map.data.size(); i++)
        worst = std::max(worst, static_cast<double>(std::abs(back.data[i] - map.data[i])));
    CHECK(worst <= 1e-5);
}

// The Jacobian's six columns are evaluated in parallel; the placement must be the serial one, bit for
// bit.
TEST_CASE("ModelValidation_RigidBodySameOnAnyNumberOfThreads", "[ModelValidation]") {
    Logger logger("ModelValidation_RigidBodySameOnAnyNumberOfThreads");

    const auto path = WriteTemp("rigid_body_threads_test.pdb", ClusterPdb().c_str());
    gemmi::Structure st = gemmi::read_structure_gz(path, gemmi::CoorFormat::Detect);
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    REQUIRE(sg != nullptr);
    st.setup_cell_images();

    const auto ref = ModelReferenceIntensities(ReadModel(path), {}, {}, 3.0, logger);
    REQUIRE_FALSE(ref.empty());
    gemmi::AsuData<gemmi::ValueSigma<float>> fobs;
    fobs.unit_cell_ = st.cell;
    fobs.spacegroup_ = sg;
    for (const auto &r : ref)
        fobs.v.push_back({{{r.h, r.k, r.l}}, {std::sqrt(r.I), 1.0f}});
    fobs.ensure_sorted();

    std::vector<gemmi::Position> displaced;
    for (const gemmi::Position &p : ModelPositions(st.models[0]))
        displaced.emplace_back(p.x + 0.40, p.y - 0.30, p.z + 0.20);

    gemmi::Model serial = st.models[0], parallel = st.models[0];
    SetModelPositions(serial, displaced);
    SetModelPositions(parallel, displaced);
    const RigidBodyRefineResult r1 = RefineRigidBody(serial, st.cell, *sg, fobs, 3.0, logger, 1);
    const RigidBodyRefineResult r6 = RefineRigidBody(parallel, st.cell, *sg, fobs, 3.0, logger, 6);
    CHECK(r1.evaluations == r6.evaluations);
    CHECK(r1.angle_deg == r6.angle_deg);
    CHECK(r1.shift_A == r6.shift_A);
    const auto p1 = ModelPositions(serial), p6 = ModelPositions(parallel);
    REQUIRE(p1.size() == p6.size());
    for (size_t i = 0; i < p1.size(); i++)
        CHECK((p1[i].x == p6[i].x && p1[i].y == p6[i].y && p1[i].z == p6[i].z));

    std::filesystem::remove(path);
}

// The rigid body puts each probe placement on the grid with its own parallel copy of gemmi's gridding
// (density, solvent mask and their symmetrization). The mask must be gemmi's bit for bit; the density
// gemmi's but for the last bits of its single-precision walk (a point at a radius' edge can also fall on
// the other side, adding or losing a term at the cutoff). Both must be the same on any number of threads,
// for isotropic and anisotropic atoms and for groups with and without centring.
// The bulk-solvent mask's grid: the density's (d_min / 3) where that is fine enough for the mask's 0.8 A shrink,
// and finer where it is not - there the shrink is skipped on the density's grid and the macromolecule keeps the
// whole probe, so less of the cell is solvent; on the mask's own grid the solvent is what a fine grid finds.
TEST_CASE("SolventMaskGrid_ShrinkActsAtLowResolution", "[ModelValidation]") {
    const auto path = WriteTemp("solvent_mask_grid_test.pdb",
                                ClusterPdb("CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 21 21 21    4\n").c_str());
    gemmi::Structure st = gemmi::read_structure_gz(path, gemmi::CoorFormat::Detect);
    std::filesystem::remove(path);
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    REQUIRE(sg != nullptr);
    auto sized = [&](double spacing) {
        gemmi::Grid<float> g;
        g.unit_cell = st.cell;
        g.spacegroup = sg;
        g.set_size_from_spacing(spacing, gemmi::GridSizeRounding::Up);
        return g;
    };
    auto solvent = [&](gemmi::Grid<float> g) {
        g.data.resize(g.point_count());
        PutMaskOnGrid(g, st.models[0], OrbitLeaders(g, 2), 2);
        double sum = 0;
        for (float v : g.data)
            sum += v;
        return sum / static_cast<double>(g.data.size());
    };

    // 1.8 A: the density's grid, 0.6 A
    const gemmi::Grid<float> fine = SolventMaskGrid(st.cell, *sg, 1.8, 1.8 / 3.0);
    const gemmi::Grid<float> density_fine = sized(1.8 / 3.0);
    CHECK(fine.nu == density_fine.nu);
    CHECK(fine.nv == density_fine.nv);
    CHECK(fine.nw == density_fine.nw);
    CHECK(fine.data.empty());

    // 4 A: the density's grid is 1.33 A, the mask's at most MASK_SPACING_SHRINK
    const gemmi::Grid<float> coarse = SolventMaskGrid(st.cell, *sg, 4.0, 4.0 / 3.0);
    for (int i = 0; i < 3; i++)
        CHECK(coarse.spacing[i] <= MASK_SPACING_SHRINK);
    const double on_density = solvent(sized(4.0 / 3.0)), on_mask = solvent(coarse), on_fine = solvent(sized(0.4));
    INFO("solvent fraction on the density's grid " << on_density << ", the mask's " << on_mask << ", 0.4 A " << on_fine);
    CHECK(on_mask > on_density + 0.01);
    CHECK(std::fabs(on_mask - on_fine) < 0.005);
}

TEST_CASE("ModelValidation_ParallelGriddingMatchesGemmi", "[ModelValidation]") {
    const char *crysts[] = {
        "CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1\n",
        "CRYST1   40.000   50.000   60.000  90.00 100.00  90.00 C 1 2 1       4\n",
        "CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 21 21 21    4\n",
        "CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 I 2 3        24\n",
        "CRYST1   80.000   80.000   80.000  90.00  90.00  90.00 F 41 3 2     96\n",
    };
    for (const char *cryst : crysts) {
        const auto path = WriteTemp("parallel_gridding_test.pdb", ClusterPdb(cryst).c_str());
        gemmi::Structure st = gemmi::read_structure_gz(path, gemmi::CoorFormat::Detect);
        std::filesystem::remove(path);
        const gemmi::SpaceGroup *sg = st.find_spacegroup();
        REQUIRE(sg != nullptr);
        int i = 0;
        for (gemmi::Chain &ch : st.models[0].chains)
            for (gemmi::Residue &r : ch.residues)
                for (gemmi::Atom &a : r.atoms)
                    if (i++ % 3 == 0)
                        a.aniso = {0.30f, 0.25f, 0.20f, 0.02f, -0.01f, 0.03f};

        const auto same = [](const gemmi::Grid<float> &a, const gemmi::Grid<float> &b) {
            return a.data.size() == b.data.size() &&
                   std::memcmp(a.data.data(), b.data.data(), a.data.size() * sizeof(float)) == 0;
        };
        // gemmi's density to rounding: relative 1e-5, and the few cutoff-sized terms at a radius' edge.
        const auto close = [](const gemmi::Grid<float> &a, const gemmi::Grid<float> &b, float cutoff) {
            if (a.data.size() != b.data.size())
                return false;
            for (size_t i = 0; i < a.data.size(); i++)
                if (std::fabs(a.data[i] - b.data[i]) > 1e-5f * std::fabs(b.data[i]) + 4 * cutoff)
                    return false;
            return true;
        };
        // 1.5 A: a 0.5 A grid, where the mask's 0.8 A shrink reaches both of its rings of neighbours
        for (double d_min : {6.0, 3.5, 1.5}) {
            gemmi::DensityCalculator<gemmi::IT92<float>, float> gemmi_dc;
            gemmi_dc.d_min = d_min;
            gemmi_dc.rate = 1.5;
            gemmi_dc.grid.unit_cell = st.cell;
            gemmi_dc.grid.spacegroup = sg;
            gemmi_dc.set_refmac_compatible_blur(st.models[0]);
            gemmi_dc.put_model_density_on_grid(st.models[0]);

            gemmi::Grid<float> gemmi_mask;
            gemmi_mask.unit_cell = st.cell;
            gemmi_mask.spacegroup = sg;
            gemmi_mask.set_size_from_spacing(gemmi_dc.requested_grid_spacing(), gemmi::GridSizeRounding::Up);
            gemmi::SolventMasker(gemmi::AtomicRadiiSet::Refmac).put_mask_on_grid(gemmi_mask, st.models[0]);

            std::vector<float> one_thread;
            for (size_t nthreads : {1, 4}) {
                const std::vector<size_t> leaders = OrbitLeaders(gemmi_mask, nthreads);

                gemmi::DensityCalculator<gemmi::IT92<float>, float> dc;
                dc.d_min = d_min;
                dc.rate = 1.5;
                dc.grid.unit_cell = st.cell;
                dc.grid.spacegroup = sg;
                dc.set_refmac_compatible_blur(st.models[0]);
                PutModelDensityOnGrid(dc, st.models[0], leaders, nthreads);
                CHECK(close(dc.grid, gemmi_dc.grid, gemmi_dc.cutoff));
                if (one_thread.empty())
                    one_thread = dc.grid.data;
                else
                    CHECK(dc.grid.data == one_thread);

                gemmi::Grid<float> mask;
                mask.unit_cell = st.cell;
                mask.spacegroup = sg;
                mask.set_size_from_spacing(dc.requested_grid_spacing(), gemmi::GridSizeRounding::Up);
                PutMaskOnGrid(mask, st.models[0], leaders, nthreads);
                CHECK(same(mask, gemmi_mask));
            }
        }
    }
}

// gemmi's radius search starts at an IT92 approximation of the radius, and for some B the density there
// is exactly the cutoff: the search then stopped on that first point and divided 0 by 0. A nitrogen at
// B = 277.64563 is one such B; its NaN radius gave the gridding a box it overran (the heap overflow
// that killed molecular replacement on a large deposited model).
TEST_CASE("ModelValidation_GriddingAnAtomWhoseRadiusStartsAtTheCutoff", "[ModelValidation]") {
    const auto path = WriteTemp("cutoff_radius_test.pdb",
                                ClusterPdb("CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1\n").c_str());
    gemmi::Structure st = gemmi::read_structure_gz(path, gemmi::CoorFormat::Detect);
    std::filesystem::remove(path);
    for (gemmi::Chain &ch : st.models[0].chains)
        for (gemmi::Residue &r : ch.residues)
            for (gemmi::Atom &a : r.atoms) {
                a.element = gemmi::Element(gemmi::El::N);
                a.b_iso = 277.64563f;
            }

    gemmi::DensityCalculator<gemmi::IT92<float>, float> dc;
    dc.d_min = 3.5;
    dc.rate = 1.5;
    dc.grid.unit_cell = st.cell;
    dc.grid.spacegroup = st.find_spacegroup();
    dc.blur = 0;   // the atoms' B is the B gridded
    const auto precal = gemmi::IT92<float>::get(gemmi::El::N, 0, -1).precalculate_density_iso(277.64563f, 0.0f);
    const float radius = dc.estimate_radius(precal, 277.64563f);
    REQUIRE(std::isfinite(radius));
    CHECK(radius == gemmi::it92_radius_approx(277.64563f));
    CHECK(precal.calculate(radius * radius) == dc.cutoff);

    gemmi::DensityCalculator<gemmi::IT92<float>, float> gemmi_dc = dc;
    gemmi_dc.put_model_density_on_grid(st.models[0]);
    PutModelDensityOnGrid(dc, st.models[0], {}, 4);
    REQUIRE(dc.grid.data.size() == gemmi_dc.grid.data.size());
    // gemmi's density but for the last bits of the single-precision walk (see above).
    for (size_t i = 0; i < dc.grid.data.size(); i++)
        CHECK(std::fabs(dc.grid.data[i] - gemmi_dc.grid.data[i]) <= 1e-5f * std::fabs(gemmi_dc.grid.data[i]) + 4 * dc.cutoff);
    CHECK(std::all_of(dc.grid.data.begin(), dc.grid.data.end(), [](float v) { return std::isfinite(v); }));
}

namespace {
    // The five groups of ModelValidation_ParallelGriddingMatchesGemmi: none, a centring, screws, a
    // cubic body centring and a cubic face centring with a diamond glide.
    const char *kRigidBodyCrysts[] = {
        "CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1\n",
        "CRYST1   40.000   50.000   60.000  90.00 100.00  90.00 C 1 2 1       4\n",
        "CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 21 21 21    4\n",
        "CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 I 2 3        24\n",
        "CRYST1   80.000   80.000   80.000  90.00  90.00  90.00 F 41 3 2     96\n",
    };

    // ClusterPdb() in `cryst`, every third atom anisotropic.
    gemmi::Structure AnisoCluster(const char *cryst) {
        const auto path = WriteTemp("rigid_body_composition_test.pdb", ClusterPdb(cryst).c_str());
        gemmi::Structure st = gemmi::read_structure_gz(path, gemmi::CoorFormat::Detect);
        std::filesystem::remove(path);
        st.setup_cell_images();
        int i = 0;
        for (gemmi::Chain &ch : st.models[0].chains)
            for (gemmi::Residue &r : ch.residues)
                for (gemmi::Atom &a : r.atoms)
                    if (i++ % 3 == 0)
                        a.aniso = {0.30f, 0.25f, 0.20f, 0.02f, -0.01f, 0.03f};
        return st;
    }

    // The zone's density calculator, as the rigid body sets it up for `model`.
    gemmi::DensityCalculator<gemmi::IT92<float>, float> ZoneDensity(const gemmi::Structure &st,
                                                                    const gemmi::Model &model, double d_min) {
        gemmi::DensityCalculator<gemmi::IT92<float>, float> dc;
        dc.d_min = d_min;
        dc.rate = 1.5;
        dc.grid.unit_cell = st.cell;
        dc.grid.spacegroup = st.find_spacegroup();
        dc.set_refmac_compatible_blur(model);
        return dc;
    }
}

// The rigid body's Fcalc is composed from the transform of one copy of the model instead of being
// taken from the symmetrized grid. The two are the same sum rearranged, so they must agree to
// rounding, and must give a value to exactly the reflections prepare_asu_data() does - the
// systematic absences of the group and a reflection sitting exactly on d_min (the (10 0 0) of the
// 60 A cubic cell at 6 A) are left out by both.
TEST_CASE("ModelValidation_RigidBodyP1FcalcMatchesSymmetrized", "[ModelValidation]") {
    for (const char *cryst : kRigidBodyCrysts) {
        const gemmi::Structure st = AnisoCluster(cryst);
        const gemmi::Model &model = st.models[0];
        for (double d_min : {6.0, 3.5}) {
            auto sym = ZoneDensity(st, model, d_min);
            sym.put_model_density_on_grid(model);
            gemmi::FPhiGrid<float> sym_f = MapToFPhi(sym.grid);
            const auto ref = sym_f.prepare_asu_data(d_min, sym.blur, false, false, false);
            // Every index of the ASU in the grid's box, whatever its resolution, absences and 000 too.
            std::vector<gemmi::Miller> candidates;
            for (const auto &hv : sym_f.prepare_asu_data(0, 0, true, true, false).v)
                candidates.push_back(hv.hkl);

            auto copy = ZoneDensity(st, model, d_min);
            PutModelDensityOnGrid(copy, model, {}, 4);
            const SymmetryComposition composition(copy.grid, d_min, candidates);
            std::vector<std::complex<double>> f;
            composition.Compose(MapToFPhi(copy.grid), copy.blur, f, nullptr, 4);

            REQUIRE(composition.Hkl().size() == ref.v.size());
            double mean = 0, worst = 0;
            for (size_t i = 0; i < ref.v.size(); i++) {
                REQUIRE(composition.Hkl()[i] == ref.v[i].hkl);
                mean += std::abs(ref.v[i].value) / static_cast<double>(ref.v.size());
                worst = std::max(worst, std::abs(f[i] - std::complex<double>(ref.v[i].value)));
            }
            INFO(cryst << " at " << d_min << " A: worst " << worst / mean << " of the mean |F|");
            CHECK(worst <= 1e-4 * mean);
        }
    }
}

// The derivative of the composed Fcalc with respect to a translation of the body is a phase factor
// per term, exact - against a central difference of the regridded, recomposed Fcalc. Along a
// direction the origin is free in (all three in P1, b in C2) the amplitude does not change at all.
TEST_CASE("ModelValidation_RigidBodyTranslationDerivativeIsExact", "[ModelValidation]") {
    for (const char *cryst : kRigidBodyCrysts) {
        const gemmi::Structure st = AnisoCluster(cryst);
        const double d_min = 3.5;
        const gemmi::DensityCalculator<gemmi::IT92<float>, float> zone = ZoneDensity(st, st.models[0], d_min);
        gemmi::Grid<float> grid;
        grid.unit_cell = zone.grid.unit_cell;
        grid.spacegroup = zone.grid.spacegroup;
        grid.set_size_from_spacing(zone.requested_grid_spacing(), gemmi::GridSizeRounding::Up);
        std::vector<gemmi::Miller> candidates;
        const gemmi::ReciprocalAsu asu(grid.spacegroup);
        for (int h = -25; h <= 25; h++)
            for (int k = -25; k <= 25; k++)
                for (int l = -25; l <= 25; l++)
                    if (asu.is_in({{h, k, l}}))
                        candidates.push_back({{h, k, l}});
        const SymmetryComposition composition(grid, d_min, candidates);
        REQUIRE(composition.Hkl().size() > 200);

        auto fcalc = [&](const gemmi::Vec3 &shift, std::vector<std::array<std::complex<double>, 3>> *df_dt) {
            gemmi::Model model = st.models[0];
            for (gemmi::Chain &ch : model.chains)
                for (gemmi::Residue &r : ch.residues)
                    for (gemmi::Atom &a : r.atoms)
                        a.pos += gemmi::Position(shift);
            auto dc = ZoneDensity(st, model, d_min);
            PutModelDensityOnGrid(dc, model, {}, 4);
            std::vector<std::complex<double>> f;
            composition.Compose(MapToFPhi(dc.grid), dc.blur, f, df_dt, 4);
            return f;
        };
        std::vector<std::array<std::complex<double>, 3>> df_dt;
        const std::vector<std::complex<double>> f = fcalc({}, &df_dt);
        // A five-point difference, whose truncation error goes as eps^4: the grid is float, and at the
        // 1e-3 A of a plain central difference its rounding alone reads as 3e-3 of the derivative. What
        // is left, about 5e-4, is the sampling - an atom gridded after a move is the moved atom only to
        // the accuracy of the grid - which the exact derivative does not have and the difference does.
        const double eps = 0.05;
        const bool p1 = st.find_spacegroup()->number == 1, c2 = st.find_spacegroup()->number == 5;
        for (int k = 0; k < 3; k++) {
            gemmi::Vec3 e;
            e.at(k) = eps;
            const auto p_1 = fcalc(e, nullptr), m_1 = fcalc(-e, nullptr);
            const auto p_2 = fcalc(2 * e, nullptr), m_2 = fcalc(-2 * e, nullptr);
            double diff = 0, norm = 0, amplitude = 0;
            for (size_t m = 0; m < f.size(); m++) {
                const std::complex<double> numeric = (8.0 * (p_1[m] - m_1[m]) - (p_2[m] - m_2[m])) / (12 * eps);
                diff += std::norm(numeric - df_dt[m][k]);
                norm += std::norm(df_dt[m][k]);
                amplitude += gemmi::sq(std::real(std::conj(f[m]) * df_dt[m][k]) / std::abs(f[m]));
            }
            INFO(cryst << " axis " << k << ": relative error " << std::sqrt(diff / norm)
                       << ", amplitude part " << std::sqrt(amplitude / norm));
            CHECK(std::sqrt(diff / norm) <= 1e-3);
            if (p1 || (c2 && k == 1))
                CHECK(std::sqrt(amplitude / norm) <= 1e-5);
        }
    }
}

#ifdef JFJOCH_USE_CUDA
namespace {
    // A pool of `engines`, wherever there is a GPU.
    std::unique_ptr<RigidBodyGPUPool> TestPool(const gemmi::Model &model, const gemmi::UnitCell &cell,
                                               const gemmi::SpaceGroup &sg, double d_min, size_t observations,
                                               size_t engines, Logger &logger) {
        auto pool = RigidBodyGPUPool::Plan(model, cell, sg, d_min, observations, logger);
        REQUIRE(pool);
        pool->Reserve({engines});
        return pool;
    }
}
#endif

namespace {
    // The rigid body's Jacobian at q against a central difference of its own residuals - which
    // re-fit the scale at every evaluation - with the bulk-solvent mask held, as the Jacobian holds
    // it. Per column (those in `columns`): the cosine between the two and the ratio of their norms.
    // Also logged, not checked: how far the difference moves once the mask is let move with the body,
    // which is what holding it costs.
    // The model's own amplitudes to `d_min`: "observed" data whose minimum is where the model is.
    gemmi::AsuData<gemmi::ValueSigma<float>> OwnAmplitudes(const char *cryst, const gemmi::Structure &st,
                                                           double d_min, Logger &logger) {
        const auto path = WriteTemp("rigid_body_own_amplitudes.pdb", ClusterPdb(cryst).c_str());
        const auto ref = ModelReferenceIntensities(ReadModel(path), {}, {}, 3.0, logger);
        std::filesystem::remove(path);
        gemmi::AsuData<gemmi::ValueSigma<float>> fobs;
        fobs.unit_cell_ = st.cell;
        fobs.spacegroup_ = st.find_spacegroup();
        for (const auto &r : ref)
            if (st.cell.calculate_d({{r.h, r.k, r.l}}) >= d_min)
                fobs.v.push_back({{{r.h, r.k, r.l}}, {std::sqrt(r.I), 1.0f}});
        fobs.ensure_sorted();
        return fobs;
    }

    // The rigid body's target on the CPU, or on an engine of `gpu` where it is given.
    std::unique_ptr<RigidBodyTargetBase> MakeTarget(gemmi::Model &model, const gemmi::Structure &st,
                                                    RigidBodyGPUPool *gpu) {
#ifdef JFJOCH_USE_CUDA
        if (gpu != nullptr)
            return std::make_unique<RigidBodyTargetGPU>(*gpu, model, st.cell, *st.find_spacegroup(), 4);
#endif
        return std::make_unique<RigidBodyTarget>(model, st.cell, *st.find_spacegroup(), 4);
    }

    void CheckRigidBodyJacobian(const char *cryst, const double q0[6], const std::vector<int> &columns,
                                double min_cosine, double max_norm_error, bool gpu = false) {
        Logger logger("CheckRigidBodyJacobian");
        const gemmi::Structure st = AnisoCluster(cryst);
        const gemmi::SpaceGroup *sg = st.find_spacegroup();
        // "Observed" amplitudes: the model's own, as placed at q = 0.
        const auto path = WriteTemp("rigid_body_jacobian_test.pdb", ClusterPdb(cryst).c_str());
        const auto ref = ModelReferenceIntensities(ReadModel(path), {}, {}, 3.0, logger);
        std::filesystem::remove(path);
        REQUIRE_FALSE(ref.empty());

        for (double zone : {6.0, 3.5}) {
            gemmi::AsuData<gemmi::ValueSigma<float>> fobs;
            fobs.unit_cell_ = st.cell;
            fobs.spacegroup_ = sg;
            for (const auto &r : ref)
                if (st.cell.calculate_d({{r.h, r.k, r.l}}) >= zone)
                    fobs.v.push_back({{{r.h, r.k, r.l}}, {std::sqrt(r.I), 1.0f}});
            fobs.ensure_sorted();

            gemmi::Model model = st.models[0];
            RigidBodyGPUPool *pool = nullptr;
#ifdef JFJOCH_USE_CUDA
            std::unique_ptr<RigidBodyGPUPool> engines;
            if (gpu) {
                engines = TestPool(model, st.cell, *sg, zone, fobs.v.size(), 1, logger);
                pool = engines.get();
            }
#else
            (void) gpu;
#endif
            const std::unique_ptr<RigidBodyTargetBase> target_backend = MakeTarget(model, st, pool);
            RigidBodyTargetBase &target = *target_backend;
            target.SetZone(fobs, zone);
            const size_t n = target.NumObservations();
            std::vector<double> r(n), jacobian(n * 6);
            REQUIRE(target.Residuals(q0, r.data()));
            REQUIRE(target.Jacobian(q0, jacobian.data()));

            auto difference = [&](int j, double h) {
                double qp[6], qm[6];
                std::copy(q0, q0 + 6, qp);
                std::copy(q0, q0 + 6, qm);
                qp[j] += h;
                qm[j] -= h;
                std::vector<double> rp(n), rm(n), d(n);
                REQUIRE(target.Residuals(qp, rp.data()));
                REQUIRE(target.Residuals(qm, rm.data()));
                for (size_t i = 0; i < n; i++)
                    d[i] = (rp[i] - rm[i]) / (2 * h);
                return d;
            };
            std::vector<std::vector<double>> held(6), moving(6);
            target.hold_mask = true;
            REQUIRE(target.Residuals(q0, r.data()));   // the mask the difference holds is q0's
            for (int j : columns)
                held[j] = difference(j, 0.005);
            // The mask is binary on the grid, so with it moving the difference is taken at the step the
            // Jacobian had when every column moved it (0.01 of the zone's resolution): at 0.005 A it
            // mostly measures which grid points a few atoms happened to cross.
            target.hold_mask = false;
            for (int j : columns)
                moving[j] = difference(j, 0.01 * zone);

            double largest = 0;
            for (int j : columns) {
                double s = 0;
                for (size_t i = 0; i < n; i++)
                    s += gemmi::sq(held[j][i]);
                largest = std::max(largest, std::sqrt(s));
            }
            for (int j : columns) {
                double dot = 0, ours = 0, theirs = 0, dot_moving = 0, norm_moving = 0;
                for (size_t i = 0; i < n; i++) {
                    dot += jacobian[i * 6 + j] * held[j][i];
                    ours += gemmi::sq(jacobian[i * 6 + j]);
                    theirs += gemmi::sq(held[j][i]);
                    dot_moving += moving[j][i] * held[j][i];
                    norm_moving += gemmi::sq(moving[j][i]);
                }
                ours = std::sqrt(ours);
                theirs = std::sqrt(theirs);
                norm_moving = std::sqrt(norm_moving);
                const double cosine = dot / (ours * theirs);
                logger.Info("{} at {:.1f} A, column {}: cosine {:.5f}, norm {:.4f} of the difference's; "
                            "with the mask moving, cosine {:.4f} and norm {:.4f}",
                            std::string(cryst).substr(55, 11), zone, j, cosine, ours / theirs,
                            dot_moving / (norm_moving * theirs), norm_moving / theirs);
                INFO(cryst << " at " << zone << " A, column " << j << ": cosine " << cosine
                           << ", norm ratio " << ours / theirs);
                if (theirs < 1e-3 * largest) {
                    // A direction the origin is free in: |F| does not change, so neither may the column.
                    CHECK(ours < 1e-2 * largest);
                    continue;
                }
                CHECK(cosine >= min_cosine);
                CHECK(std::fabs(ours / theirs - 1) <= max_norm_error);
            }
        }
    }
}

// The rotation columns at a placement already rotated (about 1.4 deg, so the step is taken from a
// rotated body and not from the model as read) with anisotropic atoms, whose U the placement does not
// turn with the body - the columns must differentiate exactly the function the residuals evaluate.
TEST_CASE("ModelValidation_RigidBodyRotationDerivativeMatchesDifferences", "[ModelValidation]") {
    const double q0[6] = {0.12, -0.09, 0.07, 0.15, -0.10, 0.05};
    for (const char *cryst : kRigidBodyCrysts)
        CheckRigidBodyJacobian(cryst, q0, {0, 1, 2}, 0.99, 0.03);
}

// The whole Jacobian - analytic translation, forward-difference rotation, the scale re-fit folded in by
// projection - against the central difference of the residuals it describes. The projection is
// Kaufman's, which leaves out a term that grows with the residuals (the scale's derivatives depend on
// the placement too, weighted by how badly the model fits): with the body 0.07 A off it agrees with the
// difference to about 2e-3 in cosine, with it 0.35 A off to about 2e-2, and the bounds follow.
TEST_CASE("ModelValidation_RigidBodyJacobianMatchesNumericScaleRefit", "[ModelValidation]") {
    const double close[6] = {0.0, 0.0, 0.0, 0.05, -0.04, 0.03};
    const double far[6] = {0.0, 0.0, 0.0, 0.25, -0.20, 0.15};
    for (const char *cryst : kRigidBodyCrysts) {
        CheckRigidBodyJacobian(cryst, close, {0, 1, 2, 3, 4, 5}, 0.99, 0.02);
        CheckRigidBodyJacobian(cryst, far, {0, 1, 2, 3, 4, 5}, 0.975, 0.03);
    }
}

// The null checks where a replicate ENDED against the orientations equivalent to the model's, from the
// rotation the rigid body reports - which must be the rotation it applied: every atom's offset from the
// centroid after the refinement is that rotation of its offset before.
TEST_CASE("ModelValidation_RigidBodyReportsTheRotationItApplied", "[ModelValidation]") {
    Logger logger("ModelValidation_RigidBodyReportsTheRotationItApplied");
    const auto path = WriteTemp("rigid_body_rotation_test.pdb", ClusterPdb().c_str());
    gemmi::Structure st = gemmi::read_structure_gz(path, gemmi::CoorFormat::Detect);
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    REQUIRE(sg != nullptr);
    st.setup_cell_images();
    const auto ref = ModelReferenceIntensities(ReadModel(path), {}, {}, 3.0, logger);
    std::filesystem::remove(path);
    REQUIRE_FALSE(ref.empty());
    gemmi::AsuData<gemmi::ValueSigma<float>> fobs;
    fobs.unit_cell_ = st.cell;
    fobs.spacegroup_ = sg;
    for (const auto &r : ref)
        fobs.v.push_back({{{r.h, r.k, r.l}}, {std::sqrt(r.I), 1.0f}});
    fobs.ensure_sorted();

    // Turned 3 deg about z through the centroid, so there is a rotation to take back.
    std::vector<gemmi::Position> turned = ModelPositions(st.models[0]);
    gemmi::Vec3 centre;
    for (const gemmi::Position &p : turned)
        centre += p;
    centre *= 1.0 / static_cast<double>(turned.size());
    const double a = 3.0 * PI / 180.0;
    const gemmi::Mat33 rz(std::cos(a), -std::sin(a), 0, std::sin(a), std::cos(a), 0, 0, 0, 1);
    for (gemmi::Position &p : turned)
        p = gemmi::Position(rz.multiply(gemmi::Vec3(p) - centre) + centre);
    SetModelPositions(st.models[0], turned);

    const RigidBodyRefineResult result = RefineRigidBody(st.models[0], st.cell, *sg, fobs, 3.0, logger);
    REQUIRE(result.angle_deg > 1.0);
    const std::vector<gemmi::Position> refined = ModelPositions(st.models[0]);
    gemmi::Vec3 moved_centre;
    for (const gemmi::Position &p : refined)
        moved_centre += p;
    moved_centre *= 1.0 / static_cast<double>(refined.size());
    double worst = 0;
    for (size_t i = 0; i < refined.size(); i++) {
        const gemmi::Vec3 expected = result.rotation.multiply(gemmi::Vec3(turned[i]) - centre);
        worst = std::max(worst, (gemmi::Vec3(refined[i]) - moved_centre - expected).length());
    }
    CHECK(worst < 1e-6);
    const double trace = result.rotation[0][0] + result.rotation[1][1] + result.rotation[2][2];
    CHECK(std::acos(std::clamp((trace - 1) / 2, -1.0, 1.0)) * 180 / PI ==
          Catch::Approx(result.angle_deg).margin(1e-6));
}

#ifdef JFJOCH_USE_CUDA

// The gather's bound on the bricks a box falls in along one axis, against every box on small grids -
// wrapped boxes on grids that are not a multiple of the brick included (n = 17: 15, 16, 0 fall in bricks
// 1, 2 and 0). Host arithmetic, no device needed.
TEST_CASE("RigidBodyGPU_AxisBrickBoundCoversWrappedBoxes", "[ModelValidation][gpu]") {
    CHECK(RigidBodyGPUEngine::AxisBrickBound(1, 17) == 3);
    const int brick = 8;
    for (int n = 1; n <= 64; n++)
        for (int d = 0; 2 * d + 1 <= n; d++)
            for (int c = 0; c < n; c++) {
                std::set<int> bricks;
                for (int p = c - d; p <= c + d; p++)
                    bricks.insert(((p % n) + n) % n / brick);
                INFO("n " << n << ", d " << d << ", c " << c);
                CHECK(bricks.size() <= RigidBodyGPUEngine::AxisBrickBound(d, n));
            }
}

// The GPU target is the CPU target's function, computed on the device: at the same placement the two
// give the same residuals and the same Jacobian to rounding (float distances on the device, CudaFFT for
// pocketfft), on every group of the composition tests, both zones, anisotropic atoms included.
TEST_CASE("RigidBodyGPU_MatchesCPU", "[ModelValidation][gpu]") {
    if (get_gpu_count() == 0)
        SKIP("No GPU");
    Logger logger("RigidBodyGPU_MatchesCPU");
    const double q0[6] = {0.12, -0.09, 0.07, 0.15, -0.10, 0.05};
    for (const char *cryst : kRigidBodyCrysts) {
        const gemmi::Structure st = AnisoCluster(cryst);
        const gemmi::SpaceGroup *sg = st.find_spacegroup();
        for (double zone : {6.0, 3.5}) {
            const auto fobs = OwnAmplitudes(cryst, st, zone, logger);
            gemmi::Model cpu_model = st.models[0], gpu_model = st.models[0];
            auto pool = TestPool(gpu_model, st.cell, *sg, zone, fobs.v.size(), 1, logger);
            RigidBodyTarget cpu(cpu_model, st.cell, *sg, 4);
            RigidBodyTargetGPU gpu(*pool, gpu_model, st.cell, *sg, 4);
            cpu.SetZone(fobs, zone);
            gpu.SetZone(fobs, zone);
            const size_t n = cpu.NumObservations();
            REQUIRE(gpu.NumObservations() == n);
            std::vector<double> rc(n), rg(n), jc(6 * n), jg(6 * n);
            REQUIRE(cpu.Residuals(q0, rc.data()));
            REQUIRE(gpu.Residuals(q0, rg.data()));
            REQUIRE(cpu.Jacobian(q0, jc.data()));
            REQUIRE(gpu.Jacobian(q0, jg.data()));
            CHECK(gpu.unmatched == cpu.unmatched);
            CHECK(gpu.k_sol == cpu.k_sol);
            CHECK(gpu.b_sol == cpu.b_sol);

            double worst = 0, rms = 0;
            for (size_t i = 0; i < n; i++) {
                worst = std::max(worst, std::fabs(rc[i] - rg[i]));
                rms += rc[i] * rc[i] / static_cast<double>(n);
            }
            INFO(cryst << " at " << zone << " A: residuals differ by at most " << worst << ", rms residual "
                       << std::sqrt(rms));
            // Most cases agree to a few 1e-6 of <Fobs>. The bound is set by gemmi's scale fit instead: its
            // Levenberg-Marquardt stops at a relative change of 1e-5, so a near-tie in its accept or stop
            // decision - which a 1e-5 change of Fcalc can flip, on the CPU alone - moves the scale by up
            // to about 1e-4 of |F|.
            CHECK(worst <= 2e-4);
            for (int j = 0; j < 6; j++) {
                double diff = 0, norm = 0;
                for (size_t i = 0; i < n; i++) {
                    diff += gemmi::sq(jc[6 * i + j] - jg[6 * i + j]);
                    norm += gemmi::sq(jc[6 * i + j]);
                }
                INFO(cryst << " at " << zone << " A, column " << j << ": relative difference "
                           << std::sqrt(diff / norm));
                // Measured at up to 5e-5 (the rotation columns, a forward difference of float-gridded
                // density; the translation columns agree to about 1e-6). Every column is proportional to
                // the overall scale, which the near-tie above can move by 1e-4, so that is the floor of
                // an honest bound; 5e-4 leaves room for the difference's own rounding on another card.
                CHECK(std::sqrt(diff) <= 5e-4 * std::sqrt(norm) + 1e-9);
            }
        }
    }
}

// The whole Jacobian on the GPU against the central difference of the GPU's own residuals, with the
// bounds of ModelValidation_RigidBodyJacobianMatchesNumericScaleRefit.
TEST_CASE("RigidBodyGPU_JacobianMatchesNumericScaleRefit", "[ModelValidation][gpu]") {
    if (get_gpu_count() == 0)
        SKIP("No GPU");
    const double close[6] = {0.0, 0.0, 0.0, 0.05, -0.04, 0.03};
    const double rotated[6] = {0.12, -0.09, 0.07, 0.15, -0.10, 0.05};
    for (const char *cryst : kRigidBodyCrysts) {
        CheckRigidBodyJacobian(cryst, close, {0, 1, 2, 3, 4, 5}, 0.99, 0.02, true);
        CheckRigidBodyJacobian(cryst, rotated, {0, 1, 2}, 0.99, 0.03, true);
    }
}

namespace {
    // A whole placement on the GPU from the model displaced by 0.54 A and turned 2 deg, against the
    // model's own amplitudes; the model is left where the fit put it.
    RigidBodyRefineResult DisplacedFit(const char *cryst, gemmi::Structure &st, RigidBodyGPUPool *pool,
                                       Logger &logger) {
        const gemmi::SpaceGroup *sg = st.find_spacegroup();
        const auto fobs = OwnAmplitudes(cryst, st, 3.0, logger);
        std::vector<gemmi::Position> moved = ModelPositions(st.models[0]);
        gemmi::Vec3 centre;
        for (const gemmi::Position &p : moved)
            centre += p;
        centre *= 1.0 / static_cast<double>(moved.size());
        const double a = 2.0 * PI / 180.0;
        const gemmi::Mat33 rz(std::cos(a), -std::sin(a), 0, std::sin(a), std::cos(a), 0, 0, 0, 1);
        for (gemmi::Position &p : moved)
            p = gemmi::Position(rz.multiply(gemmi::Vec3(p) - centre) + centre + gemmi::Vec3(0.40, -0.30, 0.20));
        SetModelPositions(st.models[0], moved);
        return RefineRigidBody(st.models[0], st.cell, *sg, fobs, 3.0, logger, 4, pool);
    }
}

// The GPU fit walks where the CPU fit walks: from the same displaced start, to the same placement.
TEST_CASE("RigidBodyGPU_FitAgreesWithCPU", "[ModelValidation][gpu]") {
    if (get_gpu_count() == 0)
        SKIP("No GPU");
    Logger logger("RigidBodyGPU_FitAgreesWithCPU");
    for (const char *cryst : {kCryst, kPolarCryst, kRigidBodyCrysts[3]}) {
        gemmi::Structure cpu_st = AnisoCluster(cryst), gpu_st = AnisoCluster(cryst);
        auto pool = TestPool(gpu_st.models[0], gpu_st.cell, *gpu_st.find_spacegroup(), 3.0, 100000, 1, logger);
        const RigidBodyRefineResult cpu = DisplacedFit(cryst, cpu_st, nullptr, logger);
        const RigidBodyRefineResult gpu = DisplacedFit(cryst, gpu_st, pool.get(), logger);
        CHECK(gpu.converged == cpu.converged);
        const std::vector<gemmi::Position> pc = ModelPositions(cpu_st.models[0]), pg = ModelPositions(gpu_st.models[0]);
        double rmsd = 0;
        for (size_t i = 0; i < pc.size(); i++)
            rmsd += pc[i].dist_sq(pg[i]) / static_cast<double>(pc.size());
        INFO(cryst << ": CPU " << cpu.angle_deg << " deg " << cpu.shift_A << " A, GPU " << gpu.angle_deg << " deg "
                   << gpu.shift_A << " A, " << std::sqrt(rmsd) << " A apart");
        // Measured at up to 5e-7 A: the endpoint moves only by what the residuals differ by (a few
        // 1e-6 of <Fobs>) over the target's curvature. The bound leaves a factor 20 for another card's
        // CudaFFT and float rounding, and is still four orders under anything a placement is judged at.
        CHECK(std::sqrt(rmsd) < 1e-5);
    }
}

// Deterministic: the same fit twice, and on a pool of one engine and of four, gives the same placement
// bit for bit.
TEST_CASE("RigidBodyGPU_Deterministic", "[ModelValidation][gpu]") {
    if (get_gpu_count() == 0)
        SKIP("No GPU");
    Logger logger("RigidBodyGPU_Deterministic");
    const char *cryst = kRigidBodyCrysts[4];
    std::vector<std::vector<gemmi::Position>> placed;
    for (size_t engines : {1, 1, 4}) {
        gemmi::Structure st = AnisoCluster(cryst);
        auto pool = TestPool(st.models[0], st.cell, *st.find_spacegroup(), 3.0, 100000, engines, logger);
        const RigidBodyRefineResult r = DisplacedFit(cryst, st, pool.get(), logger);
        CHECK(r.evaluations > 0);
        placed.push_back(ModelPositions(st.models[0]));
    }
    for (size_t k = 1; k < placed.size(); k++)
        for (size_t i = 0; i < placed[0].size(); i++) {
            CHECK(placed[k][i].x == placed[0][i].x);
            CHECK(placed[k][i].y == placed[0][i].y);
            CHECK(placed[k][i].z == placed[0][i].z);
        }
}

// An engine's calls run on the engine's card and leave the calling thread on its own: every engine of a pool with
// one on each card, all taken at once from one thread, evaluated in turn. A thread left on the last engine's card
// would run what it does next - a search's function, memory it allocates - on that card, beside data on another.
TEST_CASE("RigidBodyGPU_CallsLeaveTheCallerOnItsCard", "[ModelValidation][gpu]") {
    if (get_gpu_count() == 0)
        SKIP("No GPU");
    Logger logger("RigidBodyGPU_CallsLeaveTheCallerOnItsCard");
    const char *cryst = kRigidBodyCrysts[4];
    const gemmi::Structure st = AnisoCluster(cryst);
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    const auto fobs = OwnAmplitudes(cryst, st, 3.5, logger);
    const size_t cards = get_gpu_count();
    std::vector<gemmi::Model> models(cards, st.models[0]);
    auto pool = RigidBodyGPUPool::Plan(models[0], st.cell, *sg, 3.5, fobs.v.size(), logger);
    REQUIRE(pool);
    pool->Reserve(std::vector<size_t>(cards, 1));
    const int caller = RigidBodyGPUEngine::CurrentDevice();
    std::vector<std::unique_ptr<RigidBodyTargetGPU>> targets;
    for (size_t k = 0; k < cards; k++)
        targets.push_back(std::make_unique<RigidBodyTargetGPU>(*pool, models[k], st.cell, *sg, 4));
    CHECK(RigidBodyGPUEngine::CurrentDevice() == caller);
    const double q0[6] = {0.12, -0.09, 0.07, 0.15, -0.10, 0.05};
    for (auto &t : targets) {
        t->SetZone(fobs, 3.5);
        CHECK(RigidBodyGPUEngine::CurrentDevice() == caller);
        std::vector<double> r(t->NumObservations()), j(6 * t->NumObservations());
        REQUIRE(t->Residuals(q0, r.data()));
        REQUIRE(t->Jacobian(q0, j.data()));
        CHECK(RigidBodyGPUEngine::CurrentDevice() == caller);
    }
}

// The model's structure factors on the GPU against the CPU path model validation takes - its density
// (PutModelDensityOnGrid) and gemmi's mask on the symmetrized grid, transformed by the CPU FFT and read off by prepare_asu_data() - in the five groups,
// at a resolution where the mask has a grid of its own (SolventMaskGrid) and at one where it is on the
// density's. The same reflections
// in the same order; F_calc to rounding; F_mask to the few grid points at an atom's mask radius that float
// and double distances put on different sides. The same atoms twice give the same bits.
TEST_CASE("ModelStructureFactorsGPU_MatchesCPU", "[ModelValidation][gpu]") {
    if (get_gpu_count() == 0)
        SKIP("No GPU");
    for (const char *cryst : kRigidBodyCrysts) {
        const gemmi::Structure st = AnisoCluster(cryst);
        const gemmi::Model &model = st.models[0];
        const gemmi::SpaceGroup *sg = st.find_spacegroup();
        for (double d_min : {3.5, 1.5}) {
            // the CPU density model validation grids (PutModelDensityOnGrid), which cuts an anisotropic atom at
            // the radius of its widest axis where gemmi's put_model_density_on_grid() takes its largest diagonal
            // element: against gemmi's own, F_calc differs by the density beyond that radius (1.3e-4 of the mean
            // |F| in F 41 3 2 at 1.5 A), not by rounding
            auto dc = ZoneDensity(st, model, d_min);
            gemmi::Grid<float> sized;
            sized.unit_cell = dc.grid.unit_cell;
            sized.spacegroup = dc.grid.spacegroup;
            sized.set_size_from_spacing(dc.requested_grid_spacing(), gemmi::GridSizeRounding::Up);
            PutModelDensityOnGrid(dc, model, OrbitLeaders(sized, 4), 4);
            const auto ref_fc = MapToFPhi(dc.grid).prepare_asu_data(d_min, dc.blur, false, false, false);
            gemmi::Grid<float> mask = SolventMaskGrid(st.cell, *sg, d_min, dc.requested_grid_spacing());
            mask.data.resize(mask.point_count());
            gemmi::SolventMasker(gemmi::AtomicRadiiSet::Refmac).put_mask_on_grid(mask, model);
            const auto ref_fm = MapToFPhi(mask).prepare_asu_data(d_min, 0);

            ModelStructureFactorsGPU gpu(0, model, st.cell, *sg, d_min);
            REQUIRE(gpu.Supported());
            gpu.Reserve();
            gemmi::AsuData<std::complex<float>> fc, fm, fc2, fm2;
            gpu.Compute(model, fc, fm);
            gpu.Compute(model, fc2, fm2);
            REQUIRE(fc.v.size() == ref_fc.v.size());
            REQUIRE(fm.v.size() == ref_fm.v.size());
            double fc_mean = 0, fc_worst = 0, fm_norm = 0, fm_diff = 0;
            bool repeat_same = true;
            for (size_t i = 0; i < fc.v.size(); i++) {
                REQUIRE(fc.v[i].hkl == ref_fc.v[i].hkl);
                REQUIRE(fm.v[i].hkl == ref_fm.v[i].hkl);
                fc_mean += std::abs(ref_fc.v[i].value) / static_cast<double>(fc.v.size());
                fc_worst = std::max(fc_worst, static_cast<double>(std::abs(fc.v[i].value - ref_fc.v[i].value)));
                fm_norm += std::norm(ref_fm.v[i].value);
                fm_diff += std::norm(fm.v[i].value - ref_fm.v[i].value);
                repeat_same = repeat_same && fc2.v[i].value == fc.v[i].value && fm2.v[i].value == fm.v[i].value;
            }
            INFO(cryst << " at " << d_min << " A: F_calc worst " << fc_worst / fc_mean << " of the mean |F|, F_mask "
                       << std::sqrt(fm_diff / fm_norm) << " relative rms");
            CHECK(fc_worst <= 1e-4 * fc_mean);
            CHECK(std::sqrt(fm_diff) <= 1e-3 * std::sqrt(fm_norm));
            CHECK(repeat_same);
        }
    }
}

// A map from coefficients on the GPU against MapFromFPhi() of gemmi's get_f_phi_on_grid(): the same grid,
// the same values to rounding, the same bits twice.
TEST_CASE("ModelStructureFactorsGPU_MapMatchesCPU", "[ModelValidation][gpu]") {
    if (get_gpu_count() == 0)
        SKIP("No GPU");
    for (const char *cryst : kRigidBodyCrysts) {
        const gemmi::Structure st = AnisoCluster(cryst);
        const gemmi::Model &model = st.models[0];
        const gemmi::SpaceGroup *sg = st.find_spacegroup();
        const double d_min = 2.0;
        ModelStructureFactorsGPU gpu(0, model, st.cell, *sg, d_min);
        REQUIRE(gpu.Supported());
        gpu.Reserve();
        gemmi::AsuData<std::complex<float>> coef, fm;
        gpu.Compute(model, coef, fm);
        // Coefficients on every second reflection only, as a map's are on the observed ones.
        gemmi::AsuData<std::complex<float>> some = coef;
        some.v.clear();
        for (size_t i = 0; i < coef.v.size(); i += 2)
            some.v.push_back(coef.v[i]);

        gemmi::AsuData<std::complex<float>> cpu_coef = some;
        cpu_coef.ensure_sorted();
        const auto size = gemmi::get_size_for_hkl(cpu_coef, {{0, 0, 0}}, 3.0);
        const gemmi::Grid<float> cpu = MapFromFPhi(gemmi::get_f_phi_on_grid<float>(cpu_coef, size, true));
        gemmi::AsuData<std::complex<float>> gpu_coef = some;
        const gemmi::Grid<float> map = gpu.Map(gpu_coef);
        const gemmi::Grid<float> map2 = gpu.Map(gpu_coef);
        REQUIRE(map.nu == cpu.nu);
        REQUIRE(map.nv == cpu.nv);
        REQUIRE(map.nw == cpu.nw);
        double rms = 0, worst = 0;
        for (size_t i = 0; i < cpu.data.size(); i++) {
            rms += gemmi::sq(cpu.data[i]) / static_cast<double>(cpu.data.size());
            worst = std::max(worst, static_cast<double>(std::fabs(map.data[i] - cpu.data[i])));
        }
        INFO(cryst << ": map differs by at most " << worst / std::sqrt(rms) << " of its rms");
        CHECK(worst <= 1e-4 * std::sqrt(rms));
        CHECK(std::memcmp(map.data.data(), map2.data.data(), map.data.size() * sizeof(float)) == 0);
    }
}

#endif


// A model on other axes than the merge's takes the merge to them: its indices, cell, group and free set, as a rotation run
// takes its files. A later merge of the collection follows it there.
TEST_CASE("ModelStep_MergeTakesTheModelsAxes", "[ModelValidation][RugnuxLive]") {
    Logger logger("ModelStep_MergeTakesTheModelsAxes");
    const auto data_model = WriteTemp("step_axes_data_test.pdb", ClusterPdb().c_str());
    auto obs = ModelReferenceIntensities(ReadModel(data_model), {}, {}, 2.5, logger);
    REQUIRE(obs.size() > 500);
    for (size_t i = 0; i < obs.size(); i++) {
        obs[i].F = std::sqrt(std::max(0.0f, obs[i].I));
        obs[i].sigma = 0.02f * obs[i].I + 1.0f;
        obs[i].sigmaF = 0.02f * obs[i].F + 0.1f;
        obs[i].rfree_flag = (i % 20) == 0;
    }
    const UnitCell data_cell{.a = 30, .b = 34, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const gemmi::SpaceGroup data_sg = *gemmi::find_spacegroup_by_name("P 21 21 21");

    // a' = b, b' = c, c' = a
    std::string permuted = "CRYST1   34.000   38.000   30.000  90.00  90.00  90.00 P 21 21 21    4\n";
    std::istringstream in(ClusterPdb());
    std::string line;
    char buf[96];
    while (std::getline(in, line)) {
        if (line.compare(0, 4, "ATOM") != 0)
            continue;
        std::snprintf(buf, sizeof buf, "%s%8.3f%8.3f%8.3f%s", line.substr(0, 30).c_str(), std::stod(line.substr(38, 8)),
                      std::stod(line.substr(46, 8)), std::stod(line.substr(30, 8)), line.substr(54).c_str());
        permuted += buf;
        permuted += "\n";
    }
    permuted += "END\n";
    const auto path = WriteTemp("step_axes_model_test.pdb", permuted.c_str());
    const RugnuxModel model = ReadModel(path);

    ModelStepSettings settings;
    settings.refine = false;
    const ModelStepResult first = RunModelStep(obs, data_cell, data_sg, model, 1.0, true, {}, settings, nullptr, logger);
    CHECK(first.placement == "RIGID_BODY");
    CHECK_FALSE(first.to_model_setting == gemmi::Op::identity());
    CHECK(first.cell.a == Catch::Approx(34.0));
    CHECK(first.cell.b == Catch::Approx(38.0));
    CHECK(first.cell.c == Catch::Approx(30.0));
    REQUIRE(first.placed_model);
    CHECK(first.placed_model->cell.a == Catch::Approx(34.0));
    REQUIRE(first.validation);
    CHECK(first.validation->r_work < 0.15);
    CHECK(first.validation->model_fits);

    const ModelStepResult second = RunModelStep(obs, data_cell, data_sg, model, 1.0, true, {}, settings, &first, logger);
    CHECK(second.warm);
    CHECK(second.to_model_setting == first.to_model_setting);
    CHECK(second.cell.a == Catch::Approx(34.0));
    REQUIRE(second.validation);
    CHECK(second.validation->r_work < 0.15);

    std::filesystem::remove(data_model);
    std::filesystem::remove(path);
}

// The model step of a live serial merge (ModelStep.h). A merge in the other indexing of a P4 crystal is put in the
// model's by the probe; a later merge of the same collection, again in the other indexing, is put in the earlier
// step's frame and placed from where the model was, with no null or probe made again; a cut leaves out what has not
// started. The group a merge without one is merged in is the model's where its cell is the run's.
TEST_CASE("ModelStep_PlacesWarmStartsAndCuts", "[ModelValidation][RugnuxLive]") {
    Logger logger("ModelStep_PlacesWarmStartsAndCuts");
    const auto path = WriteTemp("stills_model_test.pdb",
        ClusterPdb("CRYST1   34.000   34.000   38.000  90.00  90.00  90.00 P 4           4\n").c_str());
    const RugnuxModel model = ReadModel(path);
    auto own = ModelReferenceIntensities(model, {}, {}, 2.5, logger);
    REQUIRE(own.size() > 500);
    for (size_t i = 0; i < own.size(); i++) {
        own[i].F = std::sqrt(std::max(0.0f, own[i].I));
        own[i].sigma = 0.02f * own[i].I + 1.0f;
        own[i].sigmaF = 0.02f * own[i].F + 0.1f;
        own[i].rfree_flag = (i % 20) == 0;
    }
    const UnitCell cell{.a = 34, .b = 34, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const gemmi::SpaceGroup p4 = *gemmi::find_spacegroup_by_name("P 4");
    const auto laws = ReindexAmbiguityOperators(cell, p4);
    REQUIRE(laws.size() == 1);
    const auto other = ReindexMergedIntoAsu(own, laws.front(), p4, true);

    // The group: the collection's, else the model's on the run's cell, else none
    CHECK(ModelStepSpaceGroup(*gemmi::find_spacegroup_by_name("P 4 2 2"), cell, model).space_group->xhm() == "P 4 2 2");
    CHECK(ModelStepSpaceGroup(std::nullopt, cell, model).space_group->xhm() == "P 4");
    const UnitCell longer{.a = 34, .b = 34, .c = 45, .alpha = 90, .beta = 90, .gamma = 90};
    const auto none = ModelStepSpaceGroup(std::nullopt, longer, model);
    CHECK_FALSE(none.space_group);
    CHECK_FALSE(none.reason.empty());

    ModelStepSettings settings;
    settings.refine = false;
    const ModelStepResult first = RunModelStep(other, cell, p4, model, 1.0, true, {}, settings, nullptr,
                                                              logger);
    REQUIRE(first.validation);
    CHECK(first.placement == "RIGID_BODY");
    CHECK_FALSE(first.warm);
    CHECK(first.validation->indexing_op == laws.front());
    REQUIRE(first.maps);
    REQUIRE(first.placed_model);
    // In the model's indexing: the model's own intensities
    CHECK(ReferenceIntensityCC(first.merged, own, p4) > 0.99);
    CHECK(first.validation->r_work < 0.15);

    // A later merge, in the other indexing again, and refined
    settings.refine = true;
    const ModelStepResult second = RunModelStep(other, cell, p4, model, 1.0, true, {}, settings, &first,
                                                               logger);
    REQUIRE(second.validation);
    CHECK(second.warm);
    CHECK(second.placement == "RIGID_BODY");
    CHECK(second.validation->model_fits);
    CHECK(ReferenceIntensityCC(second.merged, own, p4) > 0.99);
    REQUIRE(second.refinement);
    CHECK(second.refinement->ok);
    CHECK(second.refinement->r_free < 0.2);

    // Cut before anything: the refinement is left out; and for data the model does not describe, the molecular
    // replacement too
    std::atomic<bool> cut{true};
    settings.cut = &cut;
    const ModelStepResult cut_placed = RunModelStep(other, cell, p4, model, 1.0, true, {}, settings,
                                                                   &first, logger);
    CHECK_FALSE(cut_placed.refinement);
    CHECK(cut_placed.left_out == std::vector<std::string>{"refinement"});
    const auto unrelated_path = WriteTemp("stills_model_unrelated_test.pdb",
        ClusterPdb("CRYST1   34.000   34.000   38.000  90.00  90.00  90.00 P 4           4\n", 7).c_str());
    auto unrelated = ModelReferenceIntensities(ReadModel(unrelated_path), {}, {}, 2.5, logger);
    for (size_t i = 0; i < unrelated.size(); i++) {
        unrelated[i].F = std::sqrt(std::max(0.0f, unrelated[i].I));
        unrelated[i].sigma = 0.02f * unrelated[i].I + 1.0f;
        unrelated[i].sigmaF = 0.02f * unrelated[i].F + 0.1f;
        unrelated[i].rfree_flag = (i % 20) == 0;
    }
    const ModelStepResult cut_unplaced = RunModelStep(unrelated, cell, p4, model, 1.0, true, {},
                                                                     settings, nullptr, logger);
    CHECK(cut_unplaced.placement == "NOT_PLACED");
    CHECK_FALSE(cut_unplaced.mr);
    CHECK(cut_unplaced.left_out == std::vector<std::string>{"molecular replacement"});
    CHECK_FALSE(cut_unplaced.placed_model);

    std::filesystem::remove(path);
    std::filesystem::remove(unrelated_path);
}

// A model's cell that is this lattice scaled uniformly is a wavelength suspicion; a cell that differs by as much
// but not uniformly, or by less than a percent, is not.
TEST_CASE("ModelCellUniformScale", "[ModelValidation]") {
    const gemmi::SpaceGroup &p212121 = gemmi::get_spacegroup_by_name("P 21 21 21");
    const gemmi::UnitCell data(40, 55, 70, 90, 90, 90);
    const auto u = ModelCellUniformScale(gemmi::UnitCell(41.2, 56.65, 72.1, 90, 90, 90), p212121, data, p212121);
    REQUIRE(u.has_value());
    CHECK(u->scale == Catch::Approx(1.03).margin(1e-4));
    CHECK_FALSE(ModelCellUniformScale(gemmi::UnitCell(41.2, 55, 72.1, 90, 90, 90), p212121, data, p212121));
    CHECK_FALSE(ModelCellUniformScale(gemmi::UnitCell(40.2, 55.3, 70.3, 90, 90, 90), p212121, data, p212121));
}

// The model step of --mode mx and --mode scale (ModelStage.h), on a merge alone as --mode scale runs it: a model on other
// axes than the merge is placed by its rigid body, and the answer - the merge, the cell and the group the caller
// relabels - goes to the model's axes; the maps and the placed model are in the outputs.
TEST_CASE("ModelStage_PlacesAndRelabels", "[ModelValidation][ModelStage]") {
    Logger logger("ModelStage_PlacesAndRelabels");
    const auto data_model = WriteTemp("stage_axes_data_test.pdb", ClusterPdb().c_str());
    auto merged = ModelReferenceIntensities(ReadModel(data_model), {}, {}, 2.5, logger);
    REQUIRE(merged.size() > 500);
    for (size_t i = 0; i < merged.size(); i++) {
        merged[i].F = std::sqrt(std::max(0.0f, merged[i].I));
        merged[i].sigma = 0.02f * merged[i].I + 1.0f;
        merged[i].sigmaF = 0.02f * merged[i].F + 0.1f;
        merged[i].rfree_flag = (i % 20) == 0;
    }
    // The model with a' = b, b' = c, c' = a
    std::string permuted = "CRYST1   34.000   38.000   30.000  90.00  90.00  90.00 P 21 21 21    4\n";
    std::istringstream in(ClusterPdb());
    std::string line;
    char buf[96];
    while (std::getline(in, line)) {
        if (line.compare(0, 4, "ATOM") != 0)
            continue;
        std::snprintf(buf, sizeof buf, "%s%8.3f%8.3f%8.3f%s", line.substr(0, 30).c_str(), std::stod(line.substr(38, 8)),
                      std::stod(line.substr(46, 8)), std::stod(line.substr(30, 8)), line.substr(54).c_str());
        permuted += buf;
        permuted += "\n";
    }
    permuted += "END\n";
    const auto model_path = WriteTemp("stage_axes_model_test.pdb", permuted.c_str());

    DiffractionExperiment experiment;
    experiment.IncidentEnergy_keV(WVL_1A_IN_KEV);
    experiment.SetSpaceGroup(*gemmi::find_spacegroup_by_name("P 21 21 21"));
    ProcessConfig config;
    config.model = std::make_shared<const RugnuxModel>(ReadModel(model_path));
    config.refine = false;
    ProcessResult result;
    result.outputs = std::make_shared<RugnuxOutputs>();
    result.consensus_cell = UnitCell{.a = 30, .b = 34, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const MergeStatistics statistics;
    const std::string ambiguity_text;
    gemmi::Op merge_to_written = gemmi::Op::identity(), determined_to_written = gemmi::Op::identity();
    ModelStage stage(ModelStageContext{
            .config = config, .experiment = experiment, .result = result, .merged = merged,
            .statistics = statistics, .ambiguity_warning_text = ambiguity_text,
            .merge_to_written = merge_to_written, .determined_to_written = determined_to_written,
            .reseat_integrated = [&](const gemmi::Op &cob) {
                result.consensus_cell = CellInBasis(*result.consensus_cell, cob);
            },
            .relabel_output = [&](const gemmi::Op &cob, const char *source, std::vector<MergedReflection> *relabelled) {
                result.setting_source = source;
                const gemmi::SpaceGroup *moved = SpaceGroupInBasis(experiment.GetSpaceGroupOrP1(), cob);
                REQUIRE(moved != nullptr);
                merged = relabelled ? std::move(*relabelled) : ReindexMergedIntoAsu(merged, HklOperator(cob), experiment.GetSpaceGroupOrP1(), *moved, true);
                result.consensus_cell = CellInBasis(*result.consensus_cell, cob);
                experiment.SetSpaceGroup(*moved);
                merge_to_written = merge_to_written.combine(HklOperator(cob));
            },
            .phase = [](const std::string &) {}, .step = [](const std::string &) {},
            .note = [](const std::string &) {},
            .release_merge_engine = [] { return size_t{0}; }, .merge_engine_bytes = [] { return size_t{0}; }},
            logger);
    stage.MakeHypothesisMerges(true);
    stage.StartBeside(true, 0);
    bool analyses_finished = false;
    stage.Place([&] { analyses_finished = true; });
    stage.ReportSymmetryHypotheses();
    stage.Refine();

    CHECK(analyses_finished);
    CHECK(result.model_placement == "RIGID_BODY");
    CHECK(result.model_choice_decided_by == "VALIDATION");
    CHECK(result.setting_source == "MODEL");
    CHECK_FALSE(merge_to_written == gemmi::Op::identity());
    CHECK(result.consensus_cell->a == Catch::Approx(34.0));
    CHECK(result.consensus_cell->b == Catch::Approx(38.0));
    CHECK(result.consensus_cell->c == Catch::Approx(30.0));
    REQUIRE(result.model_validation);
    CHECK(result.model_validation->model_fits);
    CHECK(result.model_validation->r_work < 0.15);
    CHECK(result.outputs->maps);
    REQUIRE(result.outputs->placed_model);
    CHECK(result.outputs->placed_model->cell.a == Catch::Approx(34.0));

    std::filesystem::remove(data_model);
    std::filesystem::remove(model_path);
}
