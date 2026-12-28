// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// The synthetic crystals the CPU and the GPU cases of refinement share.

#include <catch2/catch_all.hpp>
#include <Eigen/Dense>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <map>
#include <random>
#include <set>
#include <vector>

#include <gemmi/it92.hpp>
#include <gemmi/mmread_gz.hpp>
#include <gemmi/neighbor.hpp>
#include <gemmi/modify.hpp>
#include <gemmi/sfcalc.hpp>
#include <gemmi/symmetry.hpp>
#include <spdlog/fmt/fmt.h>

#include "../common/CUDAWrapper.h"
#include "../common/HostMemory.h"
#include "../common/Logger.h"
#include "../common/UnitCell.h"
#include "../image_analysis/scale_merge/RfreeFlags.h"
#include "../image_analysis/structure_refinement/ClashRelief.h"
#include "../image_analysis/structure_refinement/ModelGrid.h"
#include "../image_analysis/structure_refinement/MonomerLibrary.h"
#include "../image_analysis/structure_refinement/PortableRandom.h"
#include "../image_analysis/structure_refinement/Refinement.h"
#include "../image_analysis/structure_refinement/RefinementADP.h"
#include "../image_analysis/structure_refinement/RefinementMath.h"
#include "../image_analysis/structure_refinement/RefinementMinimiser.h"
#include "../image_analysis/structure_refinement/RefinementNcs.h"
#include "../image_analysis/structure_refinement/RefinementRestraints.h"
#include "../image_analysis/structure_refinement/RefinementXray.h"

namespace {

// Copies of residue `code` at the embedded dictionary's ideal coordinates (hydrogens left out), each turned and
// moved to a place of its own in the cell.
gemmi::Structure residue_crystal(const std::vector<std::string> &codes, const gemmi::UnitCell &cell, const char *group,
                                 unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> frac(0.0, 1.0), angle(-3.1, 3.1);
    gemmi::Structure st;
    st.cell = cell;
    st.spacegroup_hm = group;
    st.setup_cell_images();
    gemmi::Model model(1);
    gemmi::Chain chain("A");
    int seq = 1;
    for (const std::string &code : codes) {
        const gemmi::ChemComp &cc = EmbeddedMonomerLibrary().monomers.at(code);
        gemmi::Residue res;
        res.name = code;
        res.seqid = gemmi::SeqId(seq++, ' ');
        res.het_flag = 'H';
        res.entity_type = gemmi::EntityType::NonPolymer;
        const gemmi::Position centre = cell.orthogonalize(gemmi::Fractional(frac(rng), frac(rng), frac(rng)));
        const double ax = angle(rng), ay = angle(rng), az = angle(rng);
        const gemmi::Mat33 rot = gemmi::Mat33(1, 0, 0, 0, std::cos(ax), -std::sin(ax), 0, std::sin(ax), std::cos(ax))
                                     .multiply(gemmi::Mat33(std::cos(ay), 0, std::sin(ay), 0, 1, 0, -std::sin(ay), 0, std::cos(ay)))
                                     .multiply(gemmi::Mat33(std::cos(az), -std::sin(az), 0, std::sin(az), std::cos(az), 0, 0, 0, 1));
        for (const gemmi::ChemComp::Atom &ca : cc.atoms) {
            if (ca.is_hydrogen())
                continue;
            gemmi::Atom a;
            a.name = ca.id;
            a.element = ca.el;
            a.pos = gemmi::Position(rot.multiply(ca.xyz)) + centre;
            a.b_iso = 20.0f;
            a.occ = 1.0f;
            res.atoms.push_back(a);
        }
        chain.residues.push_back(res);
    }
    model.chains.push_back(chain);
    st.models.push_back(model);
    return st;
}

// Atoms of a few elements scattered over the cell.
gemmi::Structure random_crystal(const gemmi::UnitCell &cell, const char *group, int n, unsigned seed) {
    std::mt19937 rng(seed);
    const gemmi::El elements[] = {gemmi::El::C, gemmi::El::N, gemmi::El::O, gemmi::El::S};
    gemmi::Structure st;
    st.cell = cell;
    st.spacegroup_hm = group;
    st.setup_cell_images();
    gemmi::Model model(1);
    gemmi::Chain chain("A");
    gemmi::Residue res;
    res.name = "UNK";
    res.seqid = gemmi::SeqId(1, ' ');
    for (int i = 0; i < n; i++) {
        gemmi::Atom a;
        a.name = "X";
        a.element = elements[i % 4];
        // drawn one by one: the order of a call's arguments is not fixed across compilers
        const double x = PortableUniform(rng), y = PortableUniform(rng), z = PortableUniform(rng);
        a.pos = cell.orthogonalize(gemmi::Fractional(x, y, z));
        a.b_iso = static_cast<float>(PortableUniform(rng, 10.0, 40.0));
        a.occ = 1.0f;
        res.atoms.push_back(a);
    }
    chain.residues.push_back(res);
    model.chains.push_back(chain);
    st.models.push_back(model);
    return st;
}

// Every reflection of the group's ASU to d_min, amplitude 1, one in twenty free.
std::vector<MergedReflection> asu_reflections(const gemmi::UnitCell &cell, const gemmi::SpaceGroup &sg, double d_min) {
    std::vector<MergedReflection> out;
    const gemmi::ReciprocalAsu asu(&sg);
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::Miller lim = cell.get_hkl_limits(d_min);
    int i = 0;
    for (int h = -lim[0]; h <= lim[0]; h++)
        for (int k = -lim[1]; k <= lim[1]; k++)
            for (int l = -lim[2]; l <= lim[2]; l++) {
                const gemmi::Miller m{{h, k, l}};
                if ((h == 0 && k == 0 && l == 0) || !asu.is_in(m) || gops.is_systematically_absent(m))
                    continue;
                const double d = cell.calculate_d(m);
                if (d < d_min)
                    continue;
                MergedReflection r;
                r.h = h;
                r.k = k;
                r.l = l;
                r.d = static_cast<float>(d);
                r.F = 1.0f;
                r.sigmaF = 0.05f;
                r.rfree_flag = (i++ % 20) == 0;
                out.push_back(r);
            }
    return out;
}

// The observations set to |F| of `truth`, and a row model with no scale, no solvent and the likelihood's
// parameters estimated against `model`.
void set_observations(RefinementEngine &engine, RefinementReflections &refl, const gemmi::Model &truth,
                      const gemmi::Model &model) {
    std::vector<std::complex<float>> f;
    engine.Fcalc(truth, f);
    for (size_t m = 0; m < refl.Size(); m++)
        refl.fo[m] = std::abs(f[m]);
    engine.Fcalc(model, f);
    XrayRowModel rows;
    rows.k_total.assign(refl.Size(), 1.0f);
    rows.fmask.assign(refl.Size(), {0, 0});
    EstimateLikelihoodParameters(refl, f, rows);
    engine.SetRowModel(rows);
}

gemmi::Model shaken(const gemmi::Model &model, double sigma, double b_sigma, unsigned seed) {
    std::mt19937 rng(seed);
    gemmi::Model out = model;
    for (gemmi::Chain &ch : out.chains)
        for (gemmi::Residue &r : ch.residues)
            for (gemmi::Atom &a : r.atoms) {
                const double dx = PortableNormal(rng, 0, sigma), dy = PortableNormal(rng, 0, sigma),
                             dz = PortableNormal(rng, 0, sigma);
                a.pos += gemmi::Position(dx, dy, dz);
                a.b_iso = static_cast<float>(std::max(5.0, a.b_iso + PortableNormal(rng, 0, b_sigma)));
            }
    return out;
}

std::vector<gemmi::Atom *> atoms_of(gemmi::Model &model) {
    std::vector<gemmi::Atom *> out;
    for (gemmi::Chain &ch : model.chains)
        for (gemmi::Residue &r : ch.residues)
            for (gemmi::Atom &a : r.atoms)
                out.push_back(&a);
    return out;
}

// The engine's gradient of a few atoms against central differences of its own target.
void check_xray_gradient(RefinementEngine &engine, gemmi::Model model, double tolerance) {
    std::vector<std::array<double, 4>> grad;
    engine.Evaluate(model, &grad);
    std::vector<gemmi::Atom *> atoms = atoms_of(model);
    // The target carries noise of about 1e-8 of its value, which a smaller step turns into scatter of the
    // differences; this step keeps it well inside the tolerance.
    const double hx = 4e-3, hb = 4e-2;
    double max_g = 0;
    for (const auto &g : grad)
        for (int c = 0; c < 4; c++)
            max_g = std::max(max_g, std::fabs(g[c]));
    for (size_t i = 0; i < atoms.size(); i += atoms.size() / 7) {
        for (int c = 0; c < 4; c++) {
            const gemmi::Position p0 = atoms[i]->pos;
            const float b0 = atoms[i]->b_iso;
            const double h = c < 3 ? hx : hb;
            auto set = [&](double s) {
                atoms[i]->pos = p0;
                atoms[i]->b_iso = b0;
                if (c < 3)
                    atoms[i]->pos.at(c) += s;
                else
                    atoms[i]->b_iso = static_cast<float>(b0 + s);
            };
            set(h);
            const double fp = engine.Evaluate(model, nullptr);
            set(-h);
            const double fm = engine.Evaluate(model, nullptr);
            set(0);
            const double fd = (fp - fm) / (2 * h);
            CAPTURE(i, c, fd, grad[i][c], max_g);
            CHECK(std::fabs(fd - grad[i][c]) < tolerance * std::max(std::fabs(fd), 0.05 * max_g));
        }
    }
}

// Every other atom anisotropic, its dev random but traceless, up to a third of its B.
std::vector<AtomAniso> random_aniso(const gemmi::Model &model, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> d(-1.0, 1.0);
    std::vector<AtomAniso> out;
    int i = 0;
    for (const gemmi::Chain &ch : model.chains)
        for (const gemmi::Residue &r : ch.residues)
            for (const gemmi::Atom &a : r.atoms) {
                AtomAniso an;
                an.on = (i++ % 2) == 0;
                if (an.on) {
                    const double u = a.b_iso / gemmi::u_to_b() / 3.0;
                    double v[6];
                    for (double &x : v)
                        x = u * d(rng);
                    const double t = (v[0] + v[1] + v[2]) / 3.0;
                    an.dev = {static_cast<float>(v[0] - t), static_cast<float>(v[1] - t), static_cast<float>(v[2] - t),
                              static_cast<float>(v[3] / 2), static_cast<float>(v[4] / 2), static_cast<float>(v[5] / 2)};
                }
                out.push_back(an);
            }
    return out;
}

// The engine's U gradient of a few anisotropic atoms against central differences of its own target.
void check_u_gradient(RefinementEngine &engine, const gemmi::Model &model, std::vector<AtomAniso> &aniso,
                      double tolerance) {
    std::vector<std::array<double, 4>> grad;
    engine.SetAniso(&aniso);
    engine.Evaluate(model, &grad);
    const std::vector<std::array<double, 6>> gu = engine.UGradient();
    REQUIRE(gu.size() == aniso.size());
    double max_g = 0;
    for (size_t i = 0; i < gu.size(); i++)
        for (int c = 0; c < 6; c++)
            max_g = std::max(max_g, std::fabs(gu[i][c]));
    const double h = 2e-3;   // A^2
    for (size_t i = 0; i < aniso.size(); i += 2 * (aniso.size() / 14)) {
        REQUIRE(aniso[i].on);
        for (int c = 0; c < 6; c++) {
            const float v0 = aniso[i].dev[c];
            aniso[i].dev[c] = static_cast<float>(v0 + h);
            const double fp = engine.Evaluate(model, nullptr);
            aniso[i].dev[c] = static_cast<float>(v0 - h);
            const double fm = engine.Evaluate(model, nullptr);
            aniso[i].dev[c] = v0;
            const double fd = (fp - fm) / (2 * h);
            CAPTURE(i, c, fd, gu[i][c], max_g);
            CHECK(std::fabs(fd - gu[i][c]) < tolerance * std::max(std::fabs(fd), 0.05 * max_g));
        }
    }
}

// A twinned test case in P 4, whose lattice adds the twin law: the reflections of the group's ASU to 2.2 A with
// every fourth of the zone l = 1 left out, so that some twin mates are rows of their own, and the free set drawn
// on the lattice's holohedry (AssignRfreeFlags) so that no twin pair is split.
struct TwinCase {
    gemmi::UnitCell cell{30, 30, 40, 90, 90, 90};
    const gemmi::SpaceGroup &sg = *gemmi::find_spacegroup_by_name("P 4");
    gemmi::Op law;
    std::vector<MergedReflection> merged;
    RefinementReflections refl;

    TwinCase() {
        const std::vector<gemmi::Op> laws = RefinementTwinLaws(cell, sg);
        REQUIRE(laws.size() == 1);
        law = laws[0];
        merged = asu_reflections(cell, sg, 2.2);
        int i = 0;
        std::erase_if(merged, [&](const MergedReflection &r) { return r.l == 1 && i++ % 4 == 0; });
        AssignRfreeFlags(merged, sg, 0.05, 0,
                         UnitCell{static_cast<float>(cell.a), static_cast<float>(cell.b), static_cast<float>(cell.c),
                                  90, 90, 90});
        refl = PrepareRefinementReflections(merged, cell, sg, 2.2);
        CHECK(SetTwinLaw(refl, cell, sg, 2.2, law) == 0);
    }
};

}  // namespace
