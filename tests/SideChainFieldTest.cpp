// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include "SideChainFieldTestData.h"

TEST_CASE("SideChainField_single_precision_likelihood", "[Refinement]") {
    // AmplitudeMisfit is AmplitudeNegLogLikelihood without ln(var), to single precision, from weak to very strong
    for (const bool centric : {false, true})
        for (const double var : {0.5, 30.0, 4e3, 1e6})
            for (double fo = 0; fo < 60; fo += 0.37)
                for (double fc = 0; fc < 60; fc += 0.41) {
                    const double s = std::sqrt(var);
                    double dfc = 0;
                    const double exact = refine_math::AmplitudeNegLogLikelihood<double>(fo * s, fc * s / 0.8, 0.8, var,
                                                                                         centric, dfc) -
                                         (centric ? 0.5 : 1.0) * std::log(var);
                    const double single = refine_math::AmplitudeMisfit(static_cast<float>(fo * s), static_cast<float>(fc * s),
                                                                       static_cast<float>(var), centric);
                    if (std::abs(single - exact) > 1e-6 * (1 + std::abs(exact)) + 2e-7 * std::abs(fo - fc) * (fo + fc))
                        FAIL_CHECK("fo " << fo << " fc " << fc << " var " << var << ": " << single << " " << exact);
                }
}

TEST_CASE("SideChainField_direct_sum_matches_gemmi", "[Refinement]") {
    // the centred groups' translations are not among the operators but in the form factors (FieldFormFactor)
    const gemmi::Structure st = box(lysine(-60, 180, 180, 60), GENERATE("P 21 21 21", "I 2 2 2", "F 2 2 2"));
    const FieldReflections fr = reflections(st);
    REQUIRE(fr.Size() > 200);
    FieldStates states;
    states.Add(all_atoms(st));
    auto cpu = MakeSideChainFieldEvaluatorCPU(fr, FieldOperators(*st.find_spacegroup()), elements(st), 2);
    const std::vector<std::complex<float>> f = cpu->Contribution(states, 0);
    gemmi::StructureFactorCalculator<gemmi::IT92<float>> calc(st.cell);
    double num = 0, den = 0;
    for (size_t m = 0; m < fr.Size(); m++) {
        const gemmi::Miller hkl{static_cast<int>(fr.hkl[m][0]), static_cast<int>(fr.hkl[m][1]), static_cast<int>(fr.hkl[m][2])};
        const std::complex<double> ref = calc.calculate_sf_from_model(st.models[0], hkl);
        num += std::norm(std::complex<double>(f[m]) - ref);
        den += std::norm(ref);
    }
    CHECK(std::sqrt(num / den) < 1e-4);
}

TEST_CASE("SideChainField_recovers_the_rotamer_the_data_hold", "[Refinement]") {
    // the data: |F| of the lysine at one rotamer; the model starts at another
    const gemmi::Structure truth = box(lysine(180, 180, 180, 180));
    FieldReflections fr = reflections(truth);
    FieldStates truth_state;
    truth_state.Add(all_atoms(truth));
    const std::vector<FormFactor> ff = elements(truth);
    const std::vector<std::array<float, 12>> ops = FieldOperators(*truth.find_spacegroup());
    {
        auto e = MakeSideChainFieldEvaluatorCPU(fr, ops, ff, 2);
        const std::vector<std::complex<float>> f = e->Contribution(truth_state, 0);
        for (size_t m = 0; m < fr.Size(); m++)
            fr.fo[m] = std::abs(f[m]);
    }
    const gemmi::Structure start = box(lysine(-60, 180, 60, 180));
    const std::vector<int> element_of = {1, 0, 0, 2, 0, 0, 0, 0, 1};
    const std::vector<char> refinable(9, 1);
    auto run = [&](SideChainFieldEvaluator &e) {
        FieldStates s;
        s.Add(all_atoms(start));
        e.SetTotal(e.Contribution(s, 0));
        return OptimiseSideChainField(start, element_of, refinable, {}, 1.0, fr.Size(), e);
    };
    auto cpu = MakeSideChainFieldEvaluatorCPU(fr, ops, ff, 2);
    const SideChainFieldResult r = run(*cpu);
    REQUIRE(r.candidates == 1);
    REQUIRE(r.moves.size() == 1);
    REQUIRE(!r.moves[0].absent);
    REQUIRE(r.moves[0].chi_after.size() == 4);
    for (double chi : r.moves[0].chi_after)
        CHECK(std::abs(std::remainder(chi - 180.0, 360.0)) < 1.0);
    CHECK(r.energy_after < r.energy_before);
}
