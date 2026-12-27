// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>
#include <cmath>

#include "../reader/SweepLayout.h"
#include "../rugnux/StillsWedges.h"

namespace {
    double Misfit(const CrystalLattice &a, const CrystalLattice &b) {
        const Coord va[3] = {a.Vec0(), a.Vec1(), a.Vec2()}, vb[3] = {b.Vec0(), b.Vec1(), b.Vec2()};
        double m = 0.0;
        for (int i = 0; i < 3; i++)
            m = std::max(m, static_cast<double>((va[i] - vb[i]).Length() / vb[i].Length()));
        return m;
    }
}

TEST_CASE("SweepLayout_Wedges", "[Rugnux][portable]") {
    // Two wedges of one series - the angle goes back - and a third after a frame with no angle (a gap).
    const std::vector<float> angles = {0.0f, 0.1f, 0.2f, 0.0f, 0.1f, NAN, 0.3f, 0.4f};
    CHECK(sweep::Wedges(angles, 0.1) == std::vector<int32_t>{0, 0, 0, 1, 1, -1, 2, 2});
    CHECK(sweep::Wedges(angles, 0.1, 5) == std::vector<int32_t>{5, 5, 5, 6, 6, -1, 7, 7});
    // A series that never turned has no wedges.
    CHECK(sweep::Wedges({1.0f, 1.0f}, 0.0) == std::vector<int32_t>{-1, -1});
}

TEST_CASE("StillsWedgeGroups", "[Rugnux][portable]") {
    const auto groups = StillsWedgeGroups({0, 0, 0, -1, 1, 1, -1});
    REQUIRE(groups.size() == 4);
    CHECK(groups[0] == std::vector<int>{0, 1, 2});
    CHECK(groups[1] == std::vector<int>{3});
    CHECK(groups[2] == std::vector<int>{4, 5});
    CHECK(groups[3] == std::vector<int>{6});
    // A long wedge is cut into groups.
    CHECK(StillsWedgeGroups({0, 0, 0, 0, 0}, 2) == std::vector<std::vector<int>>{{0, 1}, {2, 3}, {4}});
}

// A wedge of ten frames 0.1 deg apart whose last four did not index: each starts from its nearest indexed
// neighbour's lattice turned by the spindle to its own angle - the lattice the frame really has - also where the
// file states the spindle the other way round.
TEST_CASE("SeedWedge_turns_the_neighbour_lattice", "[Rugnux][portable]") {
    const GoniometerAxis spindle("omega", 0.0f, 0.1f, Coord(1, 0, 0), std::nullopt);
    const CrystalLattice zero = CrystalLattice(60.0f, 70.0f, 40.0f, 90.0f, 90.0f, 90.0f)
            .Multiply(GoniometerAxis("x", 0, 1, Coord(0.3f, 0.5f, 0.8f), std::nullopt).GetTransformationAngle(25.0f));
    std::vector<float> angle;
    std::vector<CrystalLattice> truth;
    for (int i = 0; i < 10; i++) {
        angle.push_back(0.1f * static_cast<float>(i));
        truth.push_back(zero.Multiply(spindle.GetTransformationAngle(-angle.back())));
    }

    for (const float sense : {1.0f, -1.0f}) {
        const GoniometerAxis stated("omega", 0.0f, 0.1f, Coord(sense, 0, 0), std::nullopt);
        std::vector<std::optional<CrystalLattice>> lattice(truth.begin(), truth.end());
        for (int i = 6; i < 10; i++)
            lattice[i].reset();
        std::vector<size_t> asked;
        const size_t seeded = SeedWedge(lattice, angle, stated, [&](size_t i, const CrystalLattice &seed)
                -> std::optional<CrystalLattice> {
            asked.push_back(i);
            if (Misfit(seed, truth[i]) < 1e-4)
                return truth[i];
            return std::nullopt;
        });
        CHECK(seeded == 4);
        CHECK(asked == std::vector<size_t>{6, 7, 8, 9});
    }

    // Nothing indexed: nothing to start from.
    std::vector<std::optional<CrystalLattice>> none(3);
    CHECK(SeedWedge(none, {0.0f, 0.1f, 0.2f}, spindle,
                    [](size_t, const CrystalLattice &) -> std::optional<CrystalLattice> { return std::nullopt; }) == 0);
}
