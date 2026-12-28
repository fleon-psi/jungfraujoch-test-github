// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// The synthetic box the CPU and the GPU cases of the side-chain field share.

#include <cmath>
#include <complex>
#include <cstring>
#include <vector>

#include "gemmi/it92.hpp"
#include "gemmi/sfcalc.hpp"
#include "gemmi/symmetry.hpp"
#include "../image_analysis/structure_refinement/RefinementMath.h"
#include "../image_analysis/structure_refinement/SideChainField.h"

namespace {

constexpr double EDGE = 24.0;   // A, a box of P 21 21 21 unless told otherwise: the sum runs over four operators
constexpr double D_MIN = 2.0;
constexpr double DEG = 3.14159265358979323846 / 180.0;

// The atom bonded to c at `bond`, at `angle` b-c-x and the torsion a-b-c-x (degrees).
gemmi::Position place(const gemmi::Position &a, const gemmi::Position &b, const gemmi::Position &c, double bond,
                      double angle, double torsion) {
    const gemmi::Vec3 bc = (c - b).normalized();
    const gemmi::Vec3 n = (b - a).cross(bc).normalized();
    const gemmi::Vec3 m = n.cross(bc);
    const double x = -bond * std::cos(angle * DEG);
    const double y = bond * std::sin(angle * DEG) * std::cos(torsion * DEG);
    const double z = bond * std::sin(angle * DEG) * std::sin(torsion * DEG);
    return gemmi::Position(gemmi::Vec3(c) + bc * x + m * y + n * z);
}

// A lysine at these chi angles, its main chain near the middle of the box.
gemmi::Residue lysine(double chi1, double chi2, double chi3, double chi4) {
    gemmi::Residue r;
    r.name = "LYS";
    r.seqid = gemmi::SeqId(1, ' ');
    const gemmi::Position n(10, 10, 10), ca(11.46, 10, 10);
    const gemmi::Position c = place(gemmi::Position(10, 11, 10), n, ca, 1.52, 111, 180);
    const gemmi::Position o = place(n, ca, c, 1.23, 121, 0);
    const gemmi::Position cb = place(c, n, ca, 1.53, 110.5, 122.5);
    const gemmi::Position cg = place(n, ca, cb, 1.52, 114, chi1);
    const gemmi::Position cd = place(ca, cb, cg, 1.52, 111, chi2);
    const gemmi::Position ce = place(cb, cg, cd, 1.52, 111, chi3);
    const gemmi::Position nz = place(cg, cd, ce, 1.49, 112, chi4);
    const std::pair<const char *, gemmi::Position> atoms[] = {{"N", n},   {"CA", ca}, {"C", c},   {"O", o}, {"CB", cb},
                                                              {"CG", cg}, {"CD", cd}, {"CE", ce}, {"NZ", nz}};
    for (const auto &[name, pos] : atoms) {
        gemmi::Atom a;
        a.name = name;
        a.element = gemmi::Element(name[0] == 'N' ? gemmi::El::N : name[0] == 'O' ? gemmi::El::O : gemmi::El::C);
        a.pos = pos;
        a.occ = 1.0f;
        a.b_iso = 20.0f;
        r.atoms.push_back(a);
    }
    return r;
}

gemmi::Structure box(const gemmi::Residue &residue, const char *hm = "P 21 21 21") {
    gemmi::Structure st;
    st.cell = gemmi::UnitCell(EDGE, EDGE, EDGE, 90, 90, 90);
    st.spacegroup_hm = hm;
    st.setup_cell_images();
    st.models.emplace_back(1);
    st.models[0].chains.emplace_back("A");
    st.models[0].chains[0].residues.push_back(residue);
    return st;
}

// The reflections of the box to D_MIN, one per orbit, every one a working reflection, at D = 1 and a small variance.
FieldReflections reflections(const gemmi::Structure &st) {
    const gemmi::SpaceGroup &sg = *st.find_spacegroup();
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::ReciprocalAsu asu(&sg);
    FieldReflections fr;
    const int hmax = static_cast<int>(EDGE / D_MIN);
    for (int h = -hmax; h <= hmax; h++)
        for (int k = -hmax; k <= hmax; k++)
            for (int l = -hmax; l <= hmax; l++) {
                const gemmi::Miller hkl{h, k, l};
                const double inv_d2 = st.cell.calculate_1_d2(hkl);
                if ((h == 0 && k == 0 && l == 0) || inv_d2 > 1.0 / (D_MIN * D_MIN) || !asu.is_in(hkl) ||
                    gops.is_systematically_absent(hkl))
                    continue;
                fr.hkl.push_back({static_cast<float>(h), static_cast<float>(k), static_cast<float>(l)});
                fr.stol2.push_back(static_cast<float>(inv_d2 / 4.0));
                fr.fo.push_back(0);
                fr.d.push_back(1.0f);
                fr.var.push_back(4.0f);
                fr.centric.push_back(gops.is_reflection_centric(hkl));
                fr.work.push_back(1);
                fr.k_total.push_back(1.0f);
                fr.fmask.push_back(0);
            }
    return fr;
}

std::vector<FormFactor> elements(const gemmi::Structure &st) {
    const gemmi::SpaceGroup &sg = *st.find_spacegroup();
    return {FieldFormFactor(gemmi::El::C, sg), FieldFormFactor(gemmi::El::N, sg), FieldFormFactor(gemmi::El::O, sg)};
}
int element_index(gemmi::El el) { return el == gemmi::El::C ? 0 : el == gemmi::El::N ? 1 : 2; }

// Every atom of the residue as a state.
std::vector<FieldAtom> all_atoms(const gemmi::Structure &st) {
    std::vector<FieldAtom> out;
    for (const gemmi::Atom &a : st.models[0].chains[0].residues[0].atoms) {
        const gemmi::Fractional f = st.cell.fractionalize(a.pos);
        out.push_back({static_cast<float>(f.x), static_cast<float>(f.y), static_cast<float>(f.z), a.b_iso, a.occ,
                       element_index(a.element.elem)});
    }
    return out;
}

}  // namespace
