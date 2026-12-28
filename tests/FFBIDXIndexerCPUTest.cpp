// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>
#include <chrono>
#include <cmath>
#include <thread>

#include "../common/DiffractionExperiment.h"
#include "../image_analysis/indexing/FFBIDXIndexerCPU.h"
#include "FFBIDXTestData.h"

TEST_CASE("Portable_FFBIDXIndexerCPU_SyntheticStill", "[portable][Indexing]") {
    for (size_t i = 0; i < TestCells().size(); i++) {
        const UnitCell &uc = TestCells()[i];
        const auto lattice_spots = SyntheticStill(uc, 1234 + i, 0);
        auto spots = SyntheticStill(uc, 1234 + i, lattice_spots.size() / 5);
        INFO("cell " << i << ", " << lattice_spots.size() << " lattice spots");
        REQUIRE(lattice_spots.size() > 30);

        DiffractionExperiment experiment;
        experiment.SetUnitCell(uc);
        FFBIDXIndexerCPU indexer;
        indexer.Setup(experiment);
        const auto result = indexer.Run(spots);
        REQUIRE(!result.lattice.empty());
        CHECK(SameLengths(result.lattice[0].GetUnitCell(), uc, 0.01f));
        CHECK(IndexedFraction(lattice_spots, result.lattice[0]) > 0.95f);
    }
}

TEST_CASE("Portable_FFBIDXIndexerCPU_CentredLattices", "[portable][Indexing]") {
    // Centred lattices given as their conventional cells. For R3 in the hexagonal setting the obverse
    // orientation and the reverse one (60 deg about c) share every node of the primitive hexagonal
    // lattice; only the centring tells which of the two the spots are on, and the reverse one indexes
    // only the l = 3n layers. The lattice must come back in the conventional cell, with its spots on
    // nodes the centring allows.
    struct Case { UnitCell uc; int space_group; char centering; };
    const std::vector<Case> cases = {
        {{60, 60, 140, 90, 90, 120}, 146, 'R'},
        {{70, 40, 50, 90, 105, 90}, 5, 'C'},
        // a C cell with b >> a: its plain primitive cell has a 156 deg angle, the reduced one does not
        {{35, 170, 120, 90, 90, 90}, 21, 'C'},
        {{60, 70, 80, 90, 90, 90}, 23, 'I'},
        {{100, 100, 100, 90, 90, 90}, 196, 'F'}
    };
    for (const auto &c: cases) {
        for (uint32_t seed = 0; seed < 10; seed++) {
            const auto spots = SyntheticStill(c.uc, 4321 + seed, 0, c.centering);
            INFO("centring " << c.centering << ", seed " << seed << ", " << spots.size() << " spots");
            REQUIRE(spots.size() > 30);

            DiffractionExperiment experiment;
            experiment.SetUnitCell(c.uc).SpaceGroupNumber(c.space_group);
            REQUIRE(experiment.GetCentering() == c.centering);
            FFBIDXIndexerCPU indexer;
            indexer.Setup(experiment);
            const auto result = indexer.Run(spots);
            REQUIRE(!result.lattice.empty());
            const CrystalLattice &l = result.lattice[0];
            CHECK(SameLengths(l.GetUnitCell(), c.uc, 0.01f));
            size_t n = 0;
            for (const auto &s: spots) {
                const float h = s * l.Vec0(), k = s * l.Vec1(), m = s * l.Vec2();
                const float dh = h - std::round(h), dk = k - std::round(k), dm = m - std::round(m);
                if (dh * dh + dk * dk + dm * dm < 0.01f
                    && !systematic_absence(static_cast<int>(std::round(h)), static_cast<int>(std::round(k)),
                                           static_cast<int>(std::round(m)), c.centering))
                    n++;
            }
            CHECK(static_cast<float>(n) / static_cast<float>(spots.size()) > 0.95f);
        }
    }
}

// Time per call of the CPU indexer, alone and with Refine(), on one thread and on 16 at once
TEST_CASE("FFBIDXIndexerCPU_Benchmark", "[.][ffbidx_bench]") {
    const UnitCell uc(40, 45, 80, 90, 82.5, 90);
    DiffractionExperiment experiment;
    experiment.SetUnitCell(uc);

    for (const size_t n: {30, 80, 250}) {
        auto spots = SyntheticStill(uc, 99, 0);
        const auto lattice_spots = spots.size();
        spots = SyntheticStill(uc, 99, n > lattice_spots ? n - lattice_spots : 0);
        spots.resize(n);

        const int calls = 20;
        auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < calls; i++)
            FFBIDXFindCells(CellMatrix(uc), spots, n);
        const double find_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / calls;

        FFBIDXIndexerCPU indexer;
        indexer.Setup(experiment);
        t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < calls; i++)
            indexer.Run(spots);
        const double run_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / calls;

        const int threads = 16;
        t0 = std::chrono::steady_clock::now();
        std::vector<std::thread> workers;
        for (int t = 0; t < threads; t++)
            workers.emplace_back([&] {
                FFBIDXIndexerCPU w;
                w.Setup(experiment);
                for (int i = 0; i < calls; i++)
                    w.Run(spots);
            });
        for (auto &w: workers)
            w.join();
        const double wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

        WARN(n << " spots: FindCells " << find_ms << " ms, with Refine " << run_ms << " ms; "
             << threads << " threads " << threads * calls / wall_s << " calls/s");
    }
}
