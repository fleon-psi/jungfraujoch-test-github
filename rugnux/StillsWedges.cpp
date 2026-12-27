// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "StillsWedges.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>

std::vector<std::vector<int>> StillsWedgeGroups(const std::vector<int32_t> &wedge_of_ordinal, size_t max_group) {
    std::vector<std::vector<int>> groups;
    for (size_t i = 0; i < wedge_of_ordinal.size(); i++) {
        const int32_t w = wedge_of_ordinal[i];
        if (w < 0 || i == 0 || wedge_of_ordinal[i - 1] != w || groups.back().size() >= max_group)
            groups.emplace_back();
        groups.back().push_back(static_cast<int>(i));
    }
    return groups;
}

CrystalLattice TurnLattice(const CrystalLattice &lattice, const GoniometerAxis &spindle, float from_deg,
                           float to_deg, int sign) {
    // A frame's lattice at angle phi is the zero-angle one turned by GetTransformationAngle(-phi) (as the
    // rotation indexer predicts it), so back by +from and forward by -to.
    return lattice.Multiply(spindle.GetTransformationAngle(static_cast<float>(sign) * (from_deg - to_deg)));
}

namespace {
    // How far apart two lattices are: the largest of the three vectors' differences over its length.
    double Misfit(const CrystalLattice &a, const CrystalLattice &b) {
        const Coord va[3] = {a.Vec0(), a.Vec1(), a.Vec2()}, vb[3] = {b.Vec0(), b.Vec1(), b.Vec2()};
        double m = 0.0;
        for (int i = 0; i < 3; i++)
            m = std::max(m, static_cast<double>((va[i] - vb[i]).Length() / vb[i].Length()));
        return m;
    }
}

int WedgeSpindleSign(const std::vector<std::optional<CrystalLattice>> &lattice,
                     const std::vector<float> &angle_deg, const GoniometerAxis &spindle) {
    int vote = 0;
    for (size_t i = 1; i < lattice.size(); i++) {
        if (!lattice[i - 1] || !lattice[i])
            continue;
        const double plus = Misfit(TurnLattice(*lattice[i - 1], spindle, angle_deg[i - 1], angle_deg[i], 1), *lattice[i]);
        const double minus = Misfit(TurnLattice(*lattice[i - 1], spindle, angle_deg[i - 1], angle_deg[i], -1), *lattice[i]);
        vote += plus < minus ? 1 : minus < plus ? -1 : 0;
    }
    return vote < 0 ? -1 : 1;
}

size_t SeedWedge(std::vector<std::optional<CrystalLattice>> &lattice, const std::vector<float> &angle_deg,
                 const GoniometerAxis &spindle,
                 const std::function<std::optional<CrystalLattice>(size_t, const CrystalLattice &)> &reanalyse) {
    const int sign = WedgeSpindleSign(lattice, angle_deg, spindle);
    size_t seeded = 0;
    for (size_t i = 0; i < lattice.size(); i++) {
        if (lattice[i] || !std::isfinite(angle_deg[i]))
            continue;
        std::optional<size_t> from;
        for (size_t j = 0; j < lattice.size(); j++)
            if (lattice[j] && std::isfinite(angle_deg[j])
                && (!from || std::abs(static_cast<long>(j) - static_cast<long>(i))
                             < std::abs(static_cast<long>(*from) - static_cast<long>(i))))
                from = j;
        if (!from)
            break;   // nothing in the wedge indexed
        lattice[i] = reanalyse(i, TurnLattice(*lattice[*from], spindle, angle_deg[*from], angle_deg[i], sign));
        seeded += lattice[i].has_value();
    }
    return seeded;
}
