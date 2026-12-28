// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include "../common/CUDAWrapper.h"
#include "GpuParity.h"
#include "SideChainFieldTestData.h"

// The side-chain field sums in one fixed order of the same operations on both engines: the same bits.
TEST_CASE("SideChainField_direct_sum_bit_identical_on_GPU", "[gpu][Refinement]") {
    // the centred groups' translations are not among the operators but in the form factors (FieldFormFactor)
    const gemmi::Structure st = box(lysine(-60, 180, 180, 60), GENERATE("P 21 21 21", "I 2 2 2", "F 2 2 2"));
    const FieldReflections fr = reflections(st);
    FieldStates states;
    states.Add(all_atoms(st));
    const std::vector<std::array<float, 12>> ops = FieldOperators(*st.find_spacegroup());
    CHECK_PARITY("Side-chain field", "direct-sum structure factors that differ in any bit",
                 DifferingBits(MakeSideChainFieldEvaluatorCPU(fr, ops, elements(st), 2)->Contribution(states, 0),
                               MakeSideChainFieldEvaluatorGPU(0, fr, ops, elements(st))->Contribution(states, 0)), 0);
}

TEST_CASE("SideChainField_energies_bit_identical_on_GPUs", "[gpu][Refinement]") {
    const gemmi::Structure st = box(lysine(-60, 180, 180, 60));
    FieldReflections fr = reflections(st);
    for (size_t m = 0; m < fr.Size(); m++) {
        fr.fo[m] = static_cast<float>(m * 37 % 101);
        fr.d[m] = 0.9f;
        fr.var[m] = 4.0f + static_cast<float>(m * 53 % 211);
        fr.k_total[m] = 0.7f;
        fr.fmask[m] = {static_cast<float>(m % 5), static_cast<float>(m % 3)};
        fr.work[m] = m % 20 != 0;
    }
    // the lysine as it is, and combinations of none, one and two of other states
    FieldStates states;
    states.Add(all_atoms(st));
    for (int chi = -150; chi <= 180; chi += 30)
        states.Add(all_atoms(box(lysine(chi, 180, 60, chi))));
    states.current = {0};
    for (int s = 0; s < static_cast<int>(states.Count()); s++)
        states.AddCombo(s == 0 ? std::vector<int>{} : s % 2 ? std::vector<int>{s} : std::vector<int>{s, s - 1});
    const std::vector<std::array<float, 12>> ops = FieldOperators(*st.find_spacegroup());
    auto cpu = MakeSideChainFieldEvaluatorCPU(fr, ops, elements(st), 3);
    // the reflections whole on one card, and split in 2, 3 and 4 among as many cards as there are
    const int n_cards = get_gpu_count();
    std::vector<int> devices;
    const int parts = GENERATE(1, 2, 3, 4);
    for (int k = 0; k < parts; k++)
        devices.push_back(k % n_cards);
    auto gpu = MakeSideChainFieldEvaluatorGPUs(devices, fr, ops, elements(st));
    const std::vector<std::complex<float>> total = cpu->Contribution(states, 0);
    cpu->SetTotal(total);
    gpu->SetTotal(total);
    for (int to : {4, 5}) {
        const std::vector<double> a = cpu->Evaluate(states), b = gpu->Evaluate(states);
        REQUIRE(a.size() == states.Combos());
        REQUIRE(b.size() == a.size());
        CHECK_PARITY("Side-chain field", "energies that differ in any bit", DifferingBits(a, b), 0);
        cpu->Move(states, to);
        gpu->Move(states, to);
    }
}

TEST_CASE("SideChainField_rotamer_GPU_vs_CPU", "[gpu][Refinement]") {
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
    // on one card, and on every card with the reflections split among them
    std::vector<int> cards;
    for (int k = 0; k < get_gpu_count(); k++)
        cards.push_back(k);
    for (const std::vector<int> &on : {std::vector<int>{0}, cards}) {
        auto gpu = MakeSideChainFieldEvaluatorGPUs(on, fr, ops, ff);
        const SideChainFieldResult g = run(*gpu);
        REQUIRE(g.moves.size() == 1);
        CHECK(g.moves[0].chi_after == r.moves[0].chi_after);
        CHECK(g.energy_after == r.energy_after);
    }
}
