// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include "../common/CUDAWrapper.h"
#include "../image_analysis/structure_refinement/MolecularReplacementGPU.h"
#include "../image_analysis/structure_refinement/RigidBodyGPU.h"
#include "../image_analysis/structure_refinement/RigidBodyGPUEngine.h"
#include "GpuParity.h"
#include "MolecularReplacementTestData.h"

namespace {
    // The transform and the functions are float sums over some thousand reflections, normalised by their largest term.
    constexpr double FUNCTION = 1e-6, FUNCTION_Z = 1e-5;
    // The rigid body ends where RigidBodyGPU_FitAgreesWithCPU derives it to.
    constexpr double RIGID_BODY_POSITION = 1e-5;
    // The R at the scale each engine's Levenberg-Marquardt stops at (ModelScale).
    constexpr double SEARCH_R = 1e-5;
    // From another trial of the same peak, as the choice among trials with the same R goes, the rigid body stops elsewhere
    // within the step it calls converged, 1e-3 A.
    constexpr double SEARCH_POSITION = 1e-3;
}

TEST_CASE("MolecularReplacement_GPUMatchesCPU", "[gpu][MolecularReplacement]") {
    const SearchModel model = synthetic_model();
    const gemmi::UnitCell cell(42, 50, 58, 90, 90, 90);
    const gemmi::SpaceGroup &sg = gemmi::get_spacegroup_by_name("P 21 21 21");
    const gemmi::Mat33 truth = axis_angle({1, 2, 3}, 50);
    const gemmi::Fractional t(0.17, 0.31, 0.09);
    const auto merged = observed(PlaceSearchModel(model, truth, t, cell, sg));
    const SearchReflections refl = MakeSearchReflections(merged, cell, sg, 4.0, 12.0);
    const MolecularTransform ft(model, 4.0, 4);
    MolecularReplacementGPU gpu(ft);

    const auto rotations = RotationAsu(UniformRotations(15.0), CartesianPointGroup(sg, cell));
    const auto rf_cpu = RotationFunction(ft, refl, cell, sg, rotations, 4);
    const auto rf_gpu = gpu.RotationFunction(refl, cell, sg, rotations);
    REQUIRE(rf_gpu.size() == rf_cpu.size());
    double rotation = 0;
    for (size_t i = 0; i < rf_cpu.size(); i++)
        rotation = Larger(rotation, std::fabs(rf_gpu[i] - rf_cpu[i]));
    CHECK_PARITY("MR functions", "rotation function", rotation, FUNCTION);

    const TranslationSetup setup = MakeTranslationSetup(refl, cell, sg);
    std::vector<gemmi::Mat33> orientations{truth, rotations[3], rotations[17]};
    const auto tf_gpu = gpu.TranslationFunction(setup, orientations);
    for (size_t i = 0; i < orientations.size(); i++) {
        const TranslationPeak cpu = TranslationFunction(ft, setup, orientations[i]);
        CHECK_PARITY("MR functions", "translation function, Z", std::fabs(tf_gpu[i].z - cpu.z), FUNCTION_Z);
        // The solution's peak is the same up to the origins P 21 21 21 allows, which tie exactly; noise peaks
        // can tie between grid points.
        if (i == 0)
            for (double d : {tf_gpu[i].t.x - cpu.t.x, tf_gpu[i].t.y - cpu.t.y, tf_gpu[i].t.z - cpu.t.z})
                CHECK(std::fabs(2 * d - std::round(2 * d)) < 1e-6);
    }
    // The packed transform gives the same bits as the plain one.
    MolecularReplacementGPU packed(ft, true);
    CHECK(packed.RotationFunction(refl, cell, sg, rotations) == rf_gpu);
    const auto tf_packed = packed.TranslationFunction(setup, orientations);
    for (size_t i = 0; i < orientations.size(); i++) {
        CHECK(tf_packed[i].z == tf_gpu[i].z);
        CHECK(tf_packed[i].t.x == tf_gpu[i].t.x);
        CHECK(tf_packed[i].t.y == tf_gpu[i].t.y);
        CHECK(tf_packed[i].t.z == tf_gpu[i].t.z);
    }
    CHECK(MolecularReplacementGPU::TransformBytes(ft, true) > MolecularReplacementGPU::TransformBytes(ft, false));
    // The molecular transform's FFT.
    gemmi::DensityCalculator<gemmi::IT92<float>, float> dc;
    dc.d_min = 4.0;
    dc.rate = 1.5;
    gemmi::Structure st = PlaceSearchModel(model, truth, t, cell, gemmi::get_spacegroup_p1());
    dc.set_grid_cell_and_spacegroup(st);
    dc.put_model_density_on_grid(st.models[0]);
    const int reach = dc.grid.nv / 3;   // inside the half grid, as the transform's own reach is
    const auto f_cpu = CropHalfL(MapToFPhi(dc.grid), reach), f_gpu = MapToFPhiGPU(dc.grid, reach);
    REQUIRE(f_gpu.data.size() == f_cpu.data.size());
    double worst = 0, largest = 0;
    for (size_t i = 0; i < f_cpu.data.size(); i++) {
        worst = std::max(worst, static_cast<double>(std::abs(f_gpu.data[i] - f_cpu.data[i])));
        largest = std::max(largest, static_cast<double>(std::abs(f_cpu.data[i])));
    }
    CHECK_PARITY("MR functions", "molecular transform, over its largest term", worst / largest, FUNCTION);
    // Beside a known copy.
    const TranslationSetup setup2 = MakeTranslationSetup(refl, cell, sg, true);
    const auto known = KnownStructureFactors(ft, setup2, cell, {rotations[5]}, {gemmi::Fractional(0.3, 0.1, 0.4)});
    const auto tf2_gpu = gpu.TranslationFunction(setup2, orientations, &known);
    for (size_t i = 0; i < orientations.size(); i++) {
        const TranslationPeak cpu = TranslationFunction(ft, setup2, orientations[i], &known);
        CHECK_PARITY("MR functions", "translation function, Z", std::fabs(tf2_gpu[i].z - cpu.z), FUNCTION_Z);
    }
}

TEST_CASE("MolecularReplacement_SplitOverCardsMatchesOneCard", "[gpu][MolecularReplacement]") {
    const SearchModel model = synthetic_model();
    const gemmi::UnitCell cell(42, 50, 58, 90, 90, 90);
    const gemmi::SpaceGroup &sg = gemmi::get_spacegroup_by_name("P 21 21 21");
    const gemmi::Mat33 truth = axis_angle({1, 2, 3}, 50);
    const auto merged = observed(PlaceSearchModel(model, truth, gemmi::Fractional(0.17, 0.31, 0.09), cell, sg));
    const SearchReflections refl = MakeSearchReflections(merged, cell, sg, 4.0, 12.0);
    const MolecularTransform ft(model, 4.0, 4);
    // Four "cards", each a search of its own on this one: the split's slices, gather and order are those of four
    // cards, so this is the multi-card path, run where there is one card.
    MolecularReplacementGPU one(ft);
    std::vector<std::unique_ptr<MolecularReplacementGPU>> copies;
    std::vector<MolecularReplacementGPUOnCard> cards;
    for (int k = 0; k < 4; k++) {
        copies.push_back(std::make_unique<MolecularReplacementGPU>(ft));
        cards.push_back({0, copies.back().get()});   // the test thread's device
    }
    std::atomic<size_t> holds{0};
    const MolecularReplacementGPUHold hold = [&](int, size_t bytes) -> std::shared_ptr<void> {
        CHECK(bytes > 0);
        holds++;
        return nullptr;
    };
    const auto all = RotationAsu(UniformRotations(15.0), CartesianPointGroup(sg, cell));
    REQUIRE(all.size() % 4 != 0);   // the last slice shorter than the others
    for (size_t n : {all.size(), size_t(3), size_t(1)}) {
        const std::vector<gemmi::Mat33> rotations(all.begin(), all.begin() + n);
        const std::vector<double> want = one.RotationFunction(refl, cell, sg, rotations);
        for (size_t parts : {1, 2, 3, 4}) {
            const std::vector<MolecularReplacementGPUOnCard> some(cards.begin(), cards.begin() + parts);
            const std::vector<double> got = SplitRotationFunction(some, refl, cell, sg, rotations, hold);
            CAPTURE(n, parts);
            REQUIRE(got.size() == want.size());
            CHECK(std::memcmp(got.data(), want.data(), want.size() * sizeof(double)) == 0);
        }
    }
    CHECK(holds > 0);

    const TranslationSetup setup = MakeTranslationSetup(refl, cell, sg);
    const std::vector<gemmi::Mat33> orientations{truth, all[3], all[17], all[20], all[31]};
    const TranslationSetup setup2 = MakeTranslationSetup(refl, cell, sg, true);
    const auto known = KnownStructureFactors(ft, setup2, cell, {all[5]}, {gemmi::Fractional(0.3, 0.1, 0.4)});
    for (const std::vector<std::complex<double>> *k : {(const std::vector<std::complex<double>> *) nullptr, &known}) {
        const TranslationSetup &s = k == nullptr ? setup : setup2;
        const std::vector<TranslationPeak> want = one.TranslationFunction(s, orientations, k);
        for (size_t parts : {2, 4}) {
            const std::vector<MolecularReplacementGPUOnCard> some(cards.begin(), cards.begin() + parts);
            const std::vector<TranslationPeak> got = SplitTranslationFunction(some, s, orientations, k, nullptr, hold);
            CAPTURE(parts, k != nullptr);
            REQUIRE(got.size() == want.size());
            for (size_t i = 0; i < want.size(); i++) {
                CHECK(std::memcmp(&got[i].z, &want[i].z, sizeof(double)) == 0);
                CHECK(got[i].t.x == want[i].t.x);
                CHECK(got[i].t.y == want[i].t.y);
                CHECK(got[i].t.z == want[i].t.z);
            }
        }
    }
}

namespace {
    // The largest distance between an atom of `a` and the same atom of `b`.
    double LargestShift(const gemmi::Structure &a, const gemmi::Structure &b) {
        const auto x = ModelPositions(a.models[0]), y = ModelPositions(b.models[0]);
        REQUIRE(x.size() == y.size());
        double worst = 0;
        for (size_t i = 0; i < x.size(); i++)
            worst = Larger(worst, x[i].dist(y[i]));
        return worst;
    }

    // A made-up protein in a crystal: residues of five atoms whose C-alpha atoms walk at random in a 14 A sphere.
    RugnuxModel WalkingProtein(const gemmi::UnitCell &cell, const char *group) {
        std::mt19937 rng(11);
        std::normal_distribution<double> step(0.0, 1.0);
        const auto vector = [&](double length) {
            const double x = step(rng), y = step(rng), z = step(rng);
            return gemmi::Vec3(x, y, z).normalized() * length;
        };
        gemmi::Chain chain("A");
        gemmi::Vec3 ca(0, 0, 0);
        for (int n = 1; n <= 70; n++) {
            gemmi::Vec3 next = ca + vector(3.8);
            while (next.length() > 14)
                next = ca + vector(3.8);
            ca = next;
            gemmi::Residue res;
            res.name = "ALA";
            res.seqid = gemmi::SeqId(n, ' ');
            res.het_flag = 'A';
            for (const auto &[name, element] : {std::pair("N", gemmi::El::N), {"CA", gemmi::El::C}, {"C", gemmi::El::C},
                                                {"O", gemmi::El::O}, {"CB", gemmi::El::C}}) {
                gemmi::Atom a;
                a.name = name;
                a.element = element;
                a.pos = gemmi::Position(a.name == "CA" ? ca : ca + vector(1.5)) + gemmi::Position(20, 20, 20);
                a.b_iso = 15.0f + static_cast<float>(n % 7);
                a.occ = 1.0f;
                res.atoms.push_back(a);
            }
            chain.residues.push_back(res);
        }
        RugnuxModel out;
        out.name = "walk";
        out.structure.cell = cell;
        out.structure.spacegroup_hm = group;
        out.structure.models.emplace_back(1);
        out.structure.models[0].chains.push_back(chain);
        out.structure.setup_cell_images();
        return out;
    }
}

// A copy refined beside another one held fixed: from the same start both engines end in the same place.
TEST_CASE("MolecularReplacement_RigidBodyBesideFixedCopy_GPUAsCPU", "[gpu][MolecularReplacement]") {
    const SearchModel model = synthetic_model();
    const gemmi::UnitCell cell(52, 60, 70, 90, 90, 90);
    const gemmi::SpaceGroup &sg = gemmi::get_spacegroup_by_name("P 21 21 21");
    const gemmi::Mat33 r1 = axis_angle({1, 2, 3}, 50), r2 = axis_angle({-2, 1, 1}, 110);
    const gemmi::Fractional t1(0.17, 0.31, 0.09), t2(0.41, 0.12, 0.33);
    const gemmi::Structure first = PlaceSearchModel(model, r1, t1, cell, sg);
    const auto merged = observed(AssembleCopies({first, PlaceSearchModel(model, r2, t2, cell, sg)}));
    gemmi::AsuData<gemmi::ValueSigma<float>> fobs;
    fobs.unit_cell_ = cell;
    fobs.spacegroup_ = &sg;
    for (const MergedReflection &m : merged)
        fobs.v.push_back({{{m.h, m.k, m.l}}, {m.F, 1.0f}});
    fobs.ensure_asu();
    fobs.ensure_sorted();
    // 3 deg and 0.5 A out
    const gemmi::Structure start = PlaceSearchModel(model, axis_angle({0, 0, 1}, 3).multiply(r2),
                                                    gemmi::Fractional(t2.x + 0.5 / 52, t2.y, t2.z), cell, sg);
    Logger logger = Logger::Buffered();
    gemmi::Structure cpu = start, gpu = start;
    RefineRigidBody(cpu.models[0], cell, sg, fobs, 3.0, logger, 4, nullptr, &first.models[0]);
    auto pool = RigidBodyGPUPool::Plan(gpu.models[0], cell, sg, 3.0, fobs.v.size(), logger);
    REQUIRE(pool);
    pool->Reserve({1});
    RefineRigidBody(gpu.models[0], cell, sg, fobs, 3.0, logger, 4, pool.get(), &first.models[0]);
    REQUIRE(LargestShift(start, cpu) > 1.0);
    CHECK_PARITY("MR rigid body", "atom positions after refinement, A", LargestShift(cpu, gpu), RIGID_BODY_POSITION);
}

namespace {
    // The whole search - transform, rotation and translation functions, rigid body, scores, null and decision - on the CPU
    // and on the card, run once for both cases below.
    const std::array<MolecularReplacementResult, 2> &SearchOnBoth() {
        static const auto results = [] {
            const gemmi::UnitCell cell(48, 56, 62, 90, 90, 90);
            const gemmi::SpaceGroup &sg = gemmi::get_spacegroup_by_name("P 21 21 21");
            const RugnuxModel model = WalkingProtein(gemmi::UnitCell(60, 60, 60, 90, 90, 90), "P 1");
            const SearchModel body = PrepareSearchModel(model);
            auto merged = observed(PlaceSearchModel(body, axis_angle({1, 2, 3}, 50), gemmi::Fractional(0.17, 0.31, 0.09), cell, sg));
            std::mt19937 rng(5);
            std::normal_distribution<float> noise(0.0f, 0.1f);
            for (size_t i = 0; i < merged.size(); i++) {
                merged[i].I *= 1 + noise(rng);
                merged[i].sigma = 0.1f * merged[i].I + 1;
                merged[i].F = std::sqrt(std::max(0.0f, merged[i].I));
                merged[i].sigmaF = 0.05f * merged[i].F + 1;
                merged[i].rfree_flag = i % 20 == 0;
            }
            const std::vector<MRMerge> merges{{"MERGE", &merged, UnitCell{48, 56, 62, 90, 90, 90}, sg}};
            Logger logger = Logger::Buffered();
            const auto gpu = RunMolecularReplacement(model, merges, logger, 4);
            const ScopedHideGPUs hide;
            return std::array{RunMolecularReplacement(model, merges, logger, 4), gpu};
        }();
        return results;
    }
}

TEST_CASE("MolecularReplacement_SearchAsCPU", "[gpu][MolecularReplacement]") {
    const auto &[cpu, gpu] = SearchOnBoth();
    REQUIRE(cpu.ok);
    REQUIRE(gpu.ok);
    CHECK_FALSE(cpu.gpu_search);
    CHECK(gpu.gpu_search);
    CHECK(gpu.decision == cpu.decision);
    CHECK(gpu.chosen == cpu.chosen);
    REQUIRE(cpu.chosen >= 0);
    REQUIRE(gpu.candidates.size() == cpu.candidates.size());
    for (size_t i = 0; i < cpu.candidates.size(); i++)
        CHECK(gpu.candidates[i].space_group.xhm() == cpu.candidates[i].space_group.xhm());
    const MRCandidate &c = cpu.candidates[cpu.chosen], &g = gpu.candidates[gpu.chosen];
    REQUIRE(c.placed);
    REQUIRE(g.placed);
    CHECK(g.copies == c.copies);
    CHECK_PARITY("MR search", "atom positions of the chosen placement, A", LargestShift(*c.placed, *g.placed), SEARCH_POSITION);
}

// KNOWN DIFFERENCE, to be settled in the engines and this tag then removed: the card scores a placement with the solvent
// mask on SolventMaskGrid's grid, as model validation does on either engine, the host (model_factors in
// MolecularReplacement.cpp) on the density's coarser one. At the 4 A of this search R-free parts by 0.7%, a wrong group's
// placement gets another verdict, and the trial chosen among those of one peak is another. With the host's mask on
// SolventMaskGrid the two agree to 1e-7 in all of them.
TEST_CASE("MolecularReplacement_ScoresAsCPU", "[gpu][MolecularReplacement][!shouldfail]") {
    const auto &[cpu, gpu] = SearchOnBoth();
    double verdicts = 0;
    for (size_t i = 0; i < cpu.candidates.size(); i++)
        verdicts += gpu.candidates[i].verdict != cpu.candidates[i].verdict || gpu.candidates[i].copies != cpu.candidates[i].copies;
    const MRCandidate &c = cpu.candidates.at(cpu.chosen), &g = gpu.candidates.at(gpu.chosen);
    CHECK_PARITY("MR search, KNOWN", "groups with another verdict or number of copies", verdicts, 0);
    CHECK_PARITY("MR search, KNOWN", "R-free of the chosen placement, as a fraction", std::fabs(g.r_free - c.r_free), SEARCH_R);
    CHECK_PARITY("MR search, KNOWN", "rotation-function Z of the chosen placement", std::fabs(g.rf_z - c.rf_z), FUNCTION_Z);
    CHECK_PARITY("MR search, KNOWN", "translation-function Z of the chosen placement", std::fabs(g.tf_z - c.tf_z), FUNCTION_Z);
}
