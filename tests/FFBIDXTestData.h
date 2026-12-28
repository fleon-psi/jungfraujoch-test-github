// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// Synthetic stills the CPU and the GPU cases of the fast-feedback indexer share.

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <vector>

#include <Eigen/Geometry>

#include "../common/CrystalLattice.h"
#include "../image_analysis/bragg_integration/SystematicAbsence.h"

namespace {
    // A still of a test cell in a fixed random orientation: the reciprocal lattice points to 2 A that lie
    // within 0.001 1/A of the Ewald sphere of a 1 A beam along z, and then random spots in the same
    // resolution range. The seed is fixed, and the engine scaled by hand, so the frame is the same
    // with every standard library.
    std::vector<Coord> SyntheticStill(const UnitCell &uc, uint32_t seed, size_t noise_spots, char centering = 'P') {
        std::mt19937 rng(seed);
        auto draw = [&rng]() {
            return 2.0f * static_cast<float>(rng()) / static_cast<float>(std::mt19937::max()) - 1.0f;
        };
        const Eigen::Matrix3f rot = Eigen::Quaternionf(draw(), draw(), draw(), draw()).normalized().toRotationMatrix();

        const CrystalLattice l(uc);
        auto rotate = [&rot](const Coord &v) {
            const Eigen::Vector3f x = rot * Eigen::Vector3f(v.x, v.y, v.z);
            return Coord(x.x(), x.y(), x.z());
        };
        const Coord astar = rotate(l.Astar()), bstar = rotate(l.Bstar()), cstar = rotate(l.Cstar());

        const Coord k0(0, 0, 1.0f);
        std::vector<Coord> spots;
        for (int h = -40; h <= 40; h++)
            for (int k = -40; k <= 40; k++)
                for (int m = -40; m <= 40; m++) {
                    if (centering != 'P' && systematic_absence(h, k, m, centering))
                        continue;
                    const Coord r = h * astar + k * bstar + m * cstar;
                    if (r.Length() > 0.5f || r.Length() < 0.02f)
                        continue;
                    if (std::abs((r + k0).Length() - 1.0f) < 0.001f)
                        spots.push_back(r);
                }
        while (noise_spots > 0) {
            const Coord r(0.5f * draw(), 0.5f * draw(), 0.5f * draw());
            if (r.Length() > 0.5f || r.Length() < 0.02f)
                continue;
            spots.push_back(r);
            noise_spots--;
        }
        return spots;
    }

    // Fraction of spots within 0.1 of a lattice point (in Miller index units)
    float IndexedFraction(const std::vector<Coord> &spots, const CrystalLattice &l) {
        size_t n = 0;
        for (const auto &s: spots) {
            const float h = s * l.Vec0(), k = s * l.Vec1(), m = s * l.Vec2();
            const float dh = h - std::round(h), dk = k - std::round(k), dm = m - std::round(m);
            if (dh * dh + dk * dk + dm * dm < 0.01f)
                n++;
        }
        return static_cast<float>(n) / static_cast<float>(spots.size());
    }

    bool SameLengths(const UnitCell &a, const UnitCell &b, float rel_tol) {
        std::array<double, 3> x = {a.a, a.b, a.c}, y = {b.a, b.b, b.c};
        std::sort(x.begin(), x.end());
        std::sort(y.begin(), y.end());
        for (int i = 0; i < 3; i++)
            if (std::abs(x[i] - y[i]) > rel_tol * y[i])
                return false;
        return true;
    }

    // The cell vectors as rows
    Eigen::Matrix3f CellMatrix(const UnitCell &uc) {
        const CrystalLattice l(uc);
        Eigen::Matrix3f m;
        m << l.Vec0().x, l.Vec0().y, l.Vec0().z, l.Vec1().x, l.Vec1().y, l.Vec1().z,
                l.Vec2().x, l.Vec2().y, l.Vec2().z;
        return m;
    }

    const std::vector<UnitCell> &TestCells() {
        static const std::vector<UnitCell> cells = {
            {30, 40, 50, 90, 90, 90},
            {80, 80, 90, 90, 90, 120},
            {40, 45, 80, 90, 82.5, 90},
            {60, 60, 60, 90, 90, 90}
        };
        return cells;
    }
}
