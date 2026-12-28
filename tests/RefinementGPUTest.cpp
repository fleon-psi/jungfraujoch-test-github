// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RefinementTestData.h"

#include "../image_analysis/structure_refinement/RefinementGPU.h"
#include "../image_analysis/structure_refinement/RefinementNewtonGPU.h"
#include "GpuParity.h"

namespace {
    // F_calc is the FFT of a float density: a float's ulp times the root of the FFT's twenty stages.
    constexpr double FCALC = 1e-6;
    // The target sums the logarithms of thousands of reflections in double, their roundings averaged out; a gradient is a
    // sum over the density around an atom, a few hundred float terms of either sign.
    constexpr double TARGET = 1e-8, GRADIENT = 5e-6;
    // The card evaluates a restraint in float. A distance between atoms up to 128 A from the origin is off by half an ulp of
    // that, 4e-6 A, and its restraint pulls by its deviation, 0.1 A here: 4e-5 of the pull, twice that for both atoms. The
    // energy sums over thousands of them, of either sign.
    constexpr double RESTRAINT_ENERGY = 1e-5, RESTRAINT_GRADIENT = 8e-5;
    // The R of one model at the scale each engine fits.
    constexpr double SCORE = 1e-6;
    // The minimiser stops at a step that gains less than its own threshold, so each engine stops within a few 1e-3 A of the
    // minimum, on either side of it, where R is flat.
    constexpr double RUN_R = 5e-5, RUN_POSITION = 5e-3;

    // The structure factors of `model` from the two engines: the mean difference over the mean amplitude.
    double FcalcDifference(RefinementEngine &cpu, RefinementEngine &gpu, const gemmi::Model &model) {
        std::vector<std::complex<float>> c, g;
        cpu.Fcalc(model, c);
        gpu.Fcalc(model, g);
        REQUIRE(c.size() == g.size());
        double num = 0, den = 0;
        for (size_t m = 0; m < c.size(); m++) {
            num += std::abs(c[m] - g[m]);
            den += std::abs(c[m]);
        }
        return num / den;
    }

    // The largest difference of any component of the two gradients, over the largest component of the CPU's.
    template <size_t N>
    double GradientDifference(const std::vector<std::array<double, N>> &cpu, const std::vector<std::array<double, N>> &gpu,
                              size_t components = N) {
        REQUIRE(cpu.size() == gpu.size());
        double worst = 0, scale = 0;
        for (size_t i = 0; i < cpu.size(); i++)
            for (size_t c = 0; c < components; c++) {
                worst = Larger(worst, std::fabs(gpu[i][c] - cpu[i][c]));
                scale = std::max(scale, std::fabs(cpu[i][c]));
            }
        return worst / scale;
    }

    // The likelihood target and its gradient from the two engines at `model`.
    void CompareTargets(RefinementEngine &cpu, RefinementEngine &gpu, const gemmi::Model &model) {
        std::vector<std::array<double, 4>> gc, gg;
        const double tc = cpu.Evaluate(model, &gc);
        const double tg = gpu.Evaluate(model, &gg);
        CHECK_PARITY("Refinement X-ray", "likelihood target, relative", std::fabs(tg - tc) / std::fabs(tc), TARGET);
        CHECK_PARITY("Refinement X-ray", "gradient, over the largest component", GradientDifference(gc, gg), GRADIENT);
    }

    // The restraints' energy and gradient from the two engines at `xyzb`.
    void CompareRestraints(const gemmi::Model &model, const gemmi::SpaceGroup &sg, const RestraintSet &set,
                           const std::vector<std::array<double, 4>> &xyzb) {
        // the engine is made for a cell wide enough for its gather; the restraints do not read the cell
        const gemmi::UnitCell cell(40, 40, 40, 90, 90, 90);
        const RefinementReflections refl = PrepareRefinementReflections(asu_reflections(cell, sg, 3.0), cell, sg, 3.0);
        auto gpu = MakeRefinementEngineGPU(0, cell, sg, 3.0, refl, model, 100.0, SIZE_MAX);
        REQUIRE(gpu);
        gpu->SetRestraints(0, set);
        std::vector<std::array<double, 4>> gc(xyzb.size(), {0, 0, 0, 0}), gg;
        const double ec = EvaluateRestraints(set, xyzb, &gc);
        const double eg = gpu->EvaluateRestraints(0, xyzb, &gg);
        CHECK_PARITY("Refinement restraints", "energy, relative", std::fabs(eg - ec) / ec, RESTRAINT_ENERGY);
        CHECK_PARITY("Refinement restraints", "gradient, over the largest component", GradientDifference(gc, gg),
                     RESTRAINT_GRADIENT);
    }
}

TEST_CASE("RefinementRestraints_GPU_vs_CPU", "[gpu][Refinement]") {
    const gemmi::UnitCell cell(14, 15, 16, 90, 90, 90);
    gemmi::Structure st = residue_crystal({"TYR", "DG"}, cell, "P 21 21 21", 5);
    st.models[0] = shaken(st.models[0], 0.15, 3.0, 2);
    const RefinementTopology topo = BuildRefinementTopology(st);
    // the geometry, the B similarity and the repulsions (symmetry mates included, at a contact distance that
    // makes every pair within reach count)
    RestraintSet set = topo.geometry;
    set.Append(topo.adp);
    RefinementTopology wide = topo;
    for (float &r : wide.vdw_radius)
        r = 2.5f;
    std::fill(wide.hbond.begin(), wide.hbond.end(), 0);
    const RestraintSet rep = BuildRepulsions(wide, st.models[0], cell, *st.find_spacegroup(), 0.0);
    REQUIRE(rep.records.size() > 10);
    set.Append(rep);
    set.Finalize(atoms_of(st.models[0]).size());

    std::vector<std::array<double, 4>> xyzb;
    for (gemmi::Atom *a : atoms_of(st.models[0]))
        xyzb.push_back({a->pos.x, a->pos.y, a->pos.z, a->b_iso});
    CompareRestraints(st.models[0], *st.find_spacegroup(), set, xyzb);
}

TEST_CASE("RefinementNcs_GPU_vs_CPU", "[gpu][Refinement]") {
    gemmi::Structure st = gemmi::read_structure_gz("../../tests/test_data/ligands/1ehz_psu.pdb.gz");
    st.models.resize(1);
    gemmi::remove_hydrogens(st.models[0]);
    st.cell = gemmi::UnitCell(120, 120, 120, 90, 90, 90);
    st.spacegroup_hm = "P 1";
    st.setup_cell_images();
    gemmi::Chain copy = st.models[0].chains.at(0);
    copy.name = "B";
    const double a = 0.7;
    const gemmi::Mat33 rot(std::cos(a), -std::sin(a), 0, std::sin(a), std::cos(a), 0, 0, 0, 1);
    for (gemmi::Residue &r : copy.residues)
        for (gemmi::Atom &at : r.atoms)
            at.pos = gemmi::Position(rot.multiply(at.pos)) + gemmi::Position(40, 10, -5);
    st.models[0].chains.push_back(copy);
    st.connections.clear();   // the LINK records name chain A only
    const RefinementTopology topo = BuildRefinementTopology(st);
    const NcsCopies ncs = FindNcsCopies(st.models[0], topo);
    REQUIRE(ncs.distances.records.size() > 1000);
    std::vector<std::array<double, 4>> xyzb;
    for (gemmi::Atom *at : atoms_of(st.models[0]))
        xyzb.push_back({at->pos.x, at->pos.y, at->pos.z, at->b_iso});
    RestraintSet set = NcsRestraintsAt(ncs, 0.1);
    set.Finalize(xyzb.size());
    // the second copy shaken
    std::mt19937 rng(7);
    std::normal_distribution<double> d(0, 0.1);
    for (size_t i = xyzb.size() / 2; i < xyzb.size(); i++)
        for (int c = 0; c < 3; c++)
            xyzb[i][c] += d(rng);
    CompareRestraints(st.models[0], *gemmi::find_spacegroup_by_name("P 1"), set, xyzb);
}

TEST_CASE("RefinementNewton_product_GPU_vs_CPU", "[gpu][Refinement]") {
    const gemmi::UnitCell cell(14, 15, 16, 90, 90, 90);
    gemmi::Structure st = residue_crystal({"TYR", "DG"}, cell, "P 21 21 21", 5);
    st.models[0] = shaken(st.models[0], 0.15, 3.0, 2);
    const RefinementTopology topo = BuildRefinementTopology(st);
    RestraintSet set = topo.geometry;
    set.Append(topo.adp);
    set.Append(BuildRepulsions(topo, st.models[0], cell, *st.find_spacegroup(), 0.0));
    const std::vector<gemmi::Atom *> atoms = atoms_of(st.models[0]);
    set.Finalize(atoms.size());
    std::vector<std::array<double, 4>> xyzb;
    for (gemmi::Atom *a : atoms)
        xyzb.push_back({a->pos.x, a->pos.y, a->pos.z, a->b_iso});
    // every atom but each fifth a parameter: the rest drop out
    std::vector<int> params, param_of(atoms.size(), -1);
    for (int a = 0; a < static_cast<int>(atoms.size()); a++)
        if (a % 5 != 4) {
            param_of[a] = static_cast<int>(params.size());
            params.push_back(a);
        }
    const RestraintJacobian jac = RestraintGaussNewton(set, xyzb);
    REQUIRE(jac.start.size() > 100);
    std::mt19937 gen(3);
    std::uniform_real_distribution<double> uniform(-1, 1);
    // a random v, and a smooth one - the same shift of every atom and a thousandth of it at random, J v then the small
    // difference of large terms
    for (const auto [xyz, smooth] : {std::pair{true, false}, {true, true}, {false, false}, {false, true}}) {
        CAPTURE(xyz, smooth);
        const int per = xyz ? 3 : 1, c0 = xyz ? 0 : 3;
        const size_t n = per * params.size();
        std::vector<double> v(n);
        for (size_t i = 0; i < n; i++)
            v[i] = smooth ? 0.3 + 0.2 * (i % per) + 1e-3 * uniform(gen) : uniform(gen);
        // J^T J v and the diagonal on the CPU, each entry in turn
        std::vector<double> hv(n, 0.0), diagonal(n, 0.0);
        for (size_t r = 0; r + 1 < jac.start.size(); r++) {
            double t = 0;
            for (int e = jac.start[r]; e < jac.start[r + 1]; e++)
                if (const int k = param_of[jac.atom[e]]; k >= 0)
                    for (int c = 0; c < per; c++)
                        t += jac.j[e][c0 + c] * v[per * k + c];
            for (int e = jac.start[r]; e < jac.start[r + 1]; e++)
                if (const int k = param_of[jac.atom[e]]; k >= 0)
                    for (int c = 0; c < per; c++)
                        hv[per * k + c] += t * jac.j[e][c0 + c];
        }
        for (size_t e = 0; e < jac.atom.size(); e++)
            if (const int k = param_of[jac.atom[e]]; k >= 0) {
                const std::array<double, 4> &j = jac.j[e];
                for (int c = 0; c < per; c++)
                    diagonal[per * k + c] += j[c0 + c] * j[c0 + c];
            }
        RestraintNormalMatrixGPU gpu(0, params, atoms.size(), xyz);
        gpu.At(set, xyzb);
        std::vector<double> hv_gpu;
        gpu.Multiply(v, hv_gpu);
        const std::vector<double> diagonal_gpu = gpu.Diagonal();
        REQUIRE(hv_gpu.size() == n);
        REQUIRE(diagonal_gpu.size() == n);
        // In float, from float positions: within a few float epsilons of the double product in norm (in refinement
        // its error is 2e-7 on average, 7e-6 at most), each element of the diagonal relative to itself.
        double num = 0, den = 0, worst_diagonal = 0;
        for (size_t i = 0; i < n; i++) {
            num += (hv_gpu[i] - hv[i]) * (hv_gpu[i] - hv[i]);
            den += hv[i] * hv[i];
            if (diagonal[i] > 0)
                worst_diagonal = std::max(worst_diagonal, std::fabs(diagonal_gpu[i] - diagonal[i]) / diagonal[i]);
        }
        CHECK_PARITY("Refinement Newton", "J^T J v, norm of the difference", std::sqrt(num / den), 1e-5);
        CHECK_PARITY("Refinement Newton", "diagonal of J^T J, relative", worst_diagonal, 1e-5);
    }
}

// The conjugate gradients on the card against ConjugateGradients on the CPU, for H = J^T J + diag(h) preconditioned by
// blocks of H: two atoms' x y z per block for the positions, each B alone.
TEST_CASE("RefinementNewton_solve_GPU_vs_CPU", "[gpu][Refinement]") {
    const gemmi::UnitCell cell(14, 15, 16, 90, 90, 90);
    gemmi::Structure st = residue_crystal({"TYR", "DG"}, cell, "P 21 21 21", 5);
    st.models[0] = shaken(st.models[0], 0.15, 3.0, 2);
    const RefinementTopology topo = BuildRefinementTopology(st);
    RestraintSet set = topo.geometry;
    set.Append(topo.adp);
    set.Append(BuildRepulsions(topo, st.models[0], cell, *st.find_spacegroup(), 0.0));
    const std::vector<gemmi::Atom *> atoms = atoms_of(st.models[0]);
    set.Finalize(atoms.size());
    std::vector<std::array<double, 4>> xyzb;
    for (gemmi::Atom *a : atoms)
        xyzb.push_back({a->pos.x, a->pos.y, a->pos.z, a->b_iso});
    std::vector<int> params, param_of(atoms.size(), -1);
    for (int a = 0; a < static_cast<int>(atoms.size()); a++)
        if (a % 5 != 4) {
            param_of[a] = static_cast<int>(params.size());
            params.push_back(a);
        }
    const RestraintJacobian jac = RestraintGaussNewton(set, xyzb);
    std::mt19937 gen(5);
    std::uniform_real_distribution<double> uniform(-1, 1);
    for (const bool xyz : {true, false}) {
        CAPTURE(xyz);
        const int per = xyz ? 3 : 1, c0 = xyz ? 0 : 3;
        const size_t n = per * params.size();
        // H in full, the X-ray diagonal small beside the stiffest restraints
        Eigen::MatrixXd hm = Eigen::MatrixXd::Zero(n, n);
        for (size_t r = 0; r + 1 < jac.start.size(); r++)
            for (int e1 = jac.start[r]; e1 < jac.start[r + 1]; e1++)
                for (int e2 = jac.start[r]; e2 < jac.start[r + 1]; e2++) {
                    const int k1 = param_of[jac.atom[e1]], k2 = param_of[jac.atom[e2]];
                    if (k1 >= 0 && k2 >= 0)
                        for (int a = 0; a < per; a++)
                            for (int c = 0; c < per; c++)
                                hm(per * k1 + a, per * k2 + c) += jac.j[e1][c0 + a] * jac.j[e2][c0 + c];
                }
        std::vector<double> h(n), b(n);
        for (size_t i = 0; i < n; i++) {
            h[i] = xyz ? 10 + 5 * uniform(gen) : 0.01 + 0.005 * uniform(gen);
            hm(i, i) += h[i];
            b[i] = uniform(gen);
        }
        const int block = xyz ? 6 : 1;
        std::vector<int> start{0}, element;
        std::vector<double> inverse;
        std::vector<Eigen::LLT<Eigen::MatrixXd>> llt;
        for (size_t first = 0; first < n; first += block) {
            const int m = static_cast<int>(std::min<size_t>(block, n - first));
            llt.emplace_back(hm.block(first, first, m, m));
            const Eigen::MatrixXd w = llt.back().solve(Eigen::MatrixXd::Identity(m, m));
            for (int i = 0; i < m; i++) {
                element.push_back(static_cast<int>(first) + i);
                for (int k = 0; k <= i; k++)
                    inverse.push_back(w(i, k));
            }
            start.push_back(static_cast<int>(element.size()));
        }
        auto product = [&](const std::vector<double> &v, std::vector<double> &hv) {
            const Eigen::VectorXd out = hm * Eigen::Map<const Eigen::VectorXd>(v.data(), n);
            hv.assign(out.data(), out.data() + n);
        };
        auto precondition = [&](const std::vector<double> &r, std::vector<double> &z) {
            z.resize(n);
            for (size_t g = 0; g < llt.size(); g++) {
                const int m = start[g + 1] - start[g];
                const Eigen::VectorXd zg = llt[g].solve(Eigen::Map<const Eigen::VectorXd>(r.data() + start[g], m));
                std::copy(zg.data(), zg.data() + m, z.begin() + start[g]);
            }
        };
        std::vector<double> x;
        ConjugateGradients(product, precondition, b, x, 20, 0.0);
        RestraintNormalMatrixGPU gpu(0, params, atoms.size(), xyz);
        gpu.At(set, xyzb);
        gpu.SetSolve(h, start, element, inverse);
        std::vector<double> x_gpu, x_again;
        gpu.Solve(b, x_gpu, 20);
        gpu.Solve(b, x_again, 20);
        REQUIRE(x_gpu.size() == n);
        CHECK(x_gpu == x_again);   // a fixed order: the same bits every time
        double num = 0, den = 0;
        for (size_t i = 0; i < n; i++) {
            num += (x_gpu[i] - x[i]) * (x_gpu[i] - x[i]);
            den += x[i] * x[i];
        }
        CHECK_PARITY("Refinement Newton", "conjugate-gradient solution, norm", std::sqrt(num / den), 1e-5);
    }
}

TEST_CASE("RefinementXray_gradient_GPU", "[gpu][Refinement]") {
    for (const char *group : {"P 1", "P 21 21 21", "C 1 2 1", "P 61 2 2"}) {
        CAPTURE(group);
        const gemmi::SpaceGroup &sg = *gemmi::find_spacegroup_by_name(group);
        const gemmi::UnitCell cell = sg.crystal_system() == gemmi::CrystalSystem::Hexagonal
                                         ? gemmi::UnitCell(30, 30, 45, 90, 90, 120)
                                         : gemmi::UnitCell(28, 31, 34, 90, sg.number == 5 ? 104 : 90, 90);
        gemmi::Structure truth = random_crystal(cell, group, 240, 7);
        gemmi::Model model = shaken(truth.models[0], 0.3, 4.0, 8);
        RefinementReflections refl = PrepareRefinementReflections(asu_reflections(cell, sg, 2.2), cell, sg, 2.2);
        auto cpu = MakeRefinementEngineCPU(cell, sg, 2.2, refl, 4);
        cpu->SetBlur(RefinementBlur(cell, sg, 2.2, 5.0));
        set_observations(*cpu, refl, truth.models[0], model);
        // the GPU engine sees the same observations: it is made after they are set
        auto gpu = MakeRefinementEngineGPU(0, cell, sg, 2.2, refl, model, 300.0, SIZE_MAX);
        REQUIRE(gpu);
        gpu->SetBlur(RefinementBlur(cell, sg, 2.2, 5.0));
        std::vector<std::complex<float>> f;
        cpu->Fcalc(model, f);
        XrayRowModel rows;
        rows.k_total.assign(refl.Size(), 1.0f);
        rows.fmask.assign(refl.Size(), {0, 0});
        EstimateLikelihoodParameters(refl, f, rows);
        cpu->SetRowModel(rows);
        gpu->SetRowModel(rows);

        CHECK_PARITY("Refinement X-ray", "Fcalc, mean difference over mean amplitude", FcalcDifference(*cpu, *gpu, model),
                     FCALC);
        CompareTargets(*cpu, *gpu, model);
        check_xray_gradient(*gpu, model, 0.05);
    }
}

TEST_CASE("RefinementXray_aniso_gradient_GPU", "[gpu][Refinement]") {
    const char *group = "P 21 21 21";
    const gemmi::SpaceGroup &sg = *gemmi::find_spacegroup_by_name(group);
    const gemmi::UnitCell cell(28, 31, 34, 90, 90, 90);
    gemmi::Structure truth = random_crystal(cell, group, 240, 7);
    gemmi::Model model = shaken(truth.models[0], 0.3, 4.0, 8);
    RefinementReflections refl = PrepareRefinementReflections(asu_reflections(cell, sg, 2.0), cell, sg, 2.0);
    auto cpu = MakeRefinementEngineCPU(cell, sg, 2.0, refl, 4);
    cpu->SetBlur(RefinementBlur(cell, sg, 2.0, 5.0));
    set_observations(*cpu, refl, truth.models[0], model);
    auto gpu = MakeRefinementEngineGPU(0, cell, sg, 2.0, refl, model, 300.0, SIZE_MAX);
    REQUIRE(gpu);
    gpu->SetBlur(RefinementBlur(cell, sg, 2.0, 5.0));
    std::vector<std::complex<float>> f;
    std::vector<AtomAniso> aniso = random_aniso(model, 9);
    cpu->SetAniso(&aniso);
    gpu->SetAniso(&aniso);
    cpu->Fcalc(model, f);
    XrayRowModel rows;
    rows.k_total.assign(refl.Size(), 1.0f);
    rows.fmask.assign(refl.Size(), {0, 0});
    EstimateLikelihoodParameters(refl, f, rows);
    cpu->SetRowModel(rows);
    gpu->SetRowModel(rows);
    CHECK_PARITY("Refinement X-ray", "Fcalc, mean difference over mean amplitude", FcalcDifference(*cpu, *gpu, model),
                 FCALC);
    CompareTargets(*cpu, *gpu, model);
    CHECK_PARITY("Refinement X-ray", "U gradient, over the largest component",
                 GradientDifference(cpu->UGradient(), gpu->UGradient()), GRADIENT);
    check_u_gradient(*gpu, model, aniso, 0.08);
}

TEST_CASE("RefinementTwin_GPU_vs_CPU", "[gpu][Refinement]") {
    TwinCase t;
    gemmi::Structure truth = random_crystal(t.cell, "P 4", 240, 17);
    const gemmi::Model model = shaken(truth.models[0], 0.3, 4.0, 18);
    auto cpu = MakeRefinementEngineCPU(t.cell, t.sg, 2.2, t.refl, 4);
    cpu->SetBlur(RefinementBlur(t.cell, t.sg, 2.2, 5.0));
    XrayRowModel rows;
    rows.k_total.assign(t.refl.Size(), 1.0f);
    rows.fmask.assign(t.refl.Rows(), {0, 0});
    rows.twin_fractions = {0.3f};
    std::vector<std::complex<float>> f;
    cpu->Fcalc(truth.models[0], f);
    REQUIRE(f.size() == t.refl.Rows());
    const std::vector<std::complex<float>> twinned = TwinnedModel(t.refl, rows, f);
    for (size_t m = 0; m < t.refl.Size(); m++)
        t.refl.fo[m] = std::abs(twinned[m]);
    cpu->Fcalc(model, f);
    EstimateLikelihoodParameters(t.refl, TwinnedModel(t.refl, rows, f), rows);
    cpu->SetRowModel(rows);
    auto gpu = MakeRefinementEngineGPU(0, t.cell, t.sg, 2.2, t.refl, model, 300.0, SIZE_MAX);
    REQUIRE(gpu);
    gpu->SetBlur(RefinementBlur(t.cell, t.sg, 2.2, 5.0));
    gpu->SetRowModel(rows);
    CompareTargets(*cpu, *gpu, model);
}

TEST_CASE("RefinementTwin_domains_GPU_vs_CPU", "[gpu][Refinement]") {
    // P 2 on a tetragonal metric (a = c, beta = 90): three domain operators beside the identity, a two-fold whose
    // square is in the group and two four-fold cosets
    const gemmi::UnitCell cell{30, 40, 30, 90, 90, 90};
    const gemmi::SpaceGroup &sg = *gemmi::find_spacegroup_by_name("P 1 2 1");
    const std::vector<gemmi::Op> laws = RefinementTwinDomains(cell, sg);
    REQUIRE(laws.size() == 3);
    std::vector<MergedReflection> merged = asu_reflections(cell, sg, 2.4);
    int i = 0;
    std::erase_if(merged, [&](const MergedReflection &r) { return r.k == 1 && i++ % 4 == 0; });
    AssignRfreeFlags(merged, sg, 0.05, 0, UnitCell{30, 40, 30, 90, 90, 90});
    RefinementReflections refl = PrepareRefinementReflections(merged, cell, sg, 2.4);
    CHECK(SetTwinLaws(refl, cell, sg, 2.4, laws) == 0);
    REQUIRE(refl.Laws() == 3);
    CHECK(!refl.mate_hkl.empty());
    gemmi::Structure truth = random_crystal(cell, "P 1 2 1", 240, 27);
    const gemmi::Model model = shaken(truth.models[0], 0.3, 4.0, 28);
    auto cpu = MakeRefinementEngineCPU(cell, sg, 2.4, refl, 4);
    cpu->SetBlur(RefinementBlur(cell, sg, 2.4, 5.0));
    XrayRowModel rows;
    rows.k_total.assign(refl.Size(), 1.0f);
    rows.fmask.assign(refl.Rows(), {0, 0});
    rows.twin_fractions = {0.2f, 0.1f, 0.15f};
    std::vector<std::complex<float>> f;
    cpu->Fcalc(truth.models[0], f);
    const std::vector<std::complex<float>> twinned = TwinnedModel(refl, rows, f);
    for (size_t m = 0; m < refl.Size(); m++)
        refl.fo[m] = std::abs(twinned[m]);
    cpu->Fcalc(model, f);
    EstimateLikelihoodParameters(refl, TwinnedModel(refl, rows, f), rows);
    cpu->SetRowModel(rows);
    auto gpu = MakeRefinementEngineGPU(0, cell, sg, 2.4, refl, model, 300.0, SIZE_MAX);
    REQUIRE(gpu);
    gpu->SetBlur(RefinementBlur(cell, sg, 2.4, 5.0));
    gpu->SetRowModel(rows);
    CompareTargets(*cpu, *gpu, model);
}

// Single-atom ions scatter as the ions they are on both engines (Refinement_ion_form_factors has the CPU side).
TEST_CASE("Refinement_ion_form_factors_GPU", "[gpu][Refinement]") {
    const gemmi::UnitCell cell(30, 32, 34, 90, 90, 90);
    const gemmi::SpaceGroup &sg = *gemmi::find_spacegroup_by_name("P 21 21 21");
    gemmi::Structure st = residue_crystal({"LYS", "TRP", "MG", "CL", "HOH"}, cell, "P 21 21 21", 3);
    for (gemmi::Atom &a : st.models[0].chains[0].residues[0].atoms)
        if (a.name == "NZ")
            a.charge = 1;   // as a file may give it
    std::vector<MergedReflection> merged = asu_reflections(cell, sg, 2.0);
    std::mt19937 rng(4);
    std::uniform_real_distribution<float> f(10.0f, 100.0f);
    for (MergedReflection &r : merged) {
        r.F = f(rng);
        r.sigmaF = 1.0f;
    }
    Logger logger = Logger::Buffered();
    RefinementSettings settings;
    settings.score_only = true;
    settings.nthreads = 4;
    settings.gpu = false;
    const RefinementResult cpu = RefineModel(st, merged, cell, sg, 1.0, logger, settings);
    REQUIRE(cpu.ok);
    settings.gpu = true;
    const RefinementResult gpu = RefineModel(st, merged, cell, sg, 1.0, logger, settings);
    REQUIRE(gpu.ok);
    CHECK(gpu.on_gpu);
    CHECK_PARITY("Refinement run", "R-work of the start model, as a fraction",
                 std::fabs(gpu.r_work_start - cpu.r_work_start), SCORE);
}

// A whole refinement - trials, steps, solvent build, map coefficients - run by each engine on the same data. The two go
// their own way in the last bits, and a minimiser carries that on; both end in the same minimum of the same target.
TEST_CASE("Refinement_restrained_GPU_vs_CPU", "[gpu][Refinement]") {
    const gemmi::UnitCell cell(36, 40, 44, 90, 90, 90);
    const gemmi::SpaceGroup &sg = *gemmi::find_spacegroup_by_name("P 21 21 21");
    gemmi::Structure truth = residue_crystal({"PHE", "TRP", "DA", "DG", "TYR", "HOH", "HOH", "HOH"}, cell,
                                             "P 21 21 21", 11);
    gemmi::Structure start = truth;
    start.models[0] = shaken(truth.models[0], 0.25, 5.0, 12);
    std::vector<MergedReflection> merged = asu_reflections(cell, sg, 1.8);
    {
        RefinementReflections refl = PrepareRefinementReflections(merged, cell, sg, 1.8 * 0.999);
        auto cpu = MakeRefinementEngineCPU(cell, sg, 1.8 * 0.999, refl, 4);
        cpu->SetBlur(RefinementBlur(cell, sg, 1.8, 5.0));
        std::vector<std::complex<float>> f;
        cpu->Fcalc(truth.models[0], f);
        std::map<gemmi::Miller, double> amplitude;
        for (size_t m = 0; m < refl.Size(); m++)
            amplitude[refl.hkl[m]] = std::abs(f[m]);
        std::mt19937 rng(3);
        std::normal_distribution<double> noise(0.0, 0.03);
        for (MergedReflection &r : merged) {
            const auto it = amplitude.find(gemmi::Miller{{r.h, r.k, r.l}});
            r.F = it == amplitude.end() ? NAN : static_cast<float>(it->second * (1 + noise(rng)));
            r.sigmaF = 0.03f * r.F + 0.01f;
        }
    }
    Logger logger = Logger::Buffered();
    RefinementSettings settings;
    settings.nthreads = 4;
    settings.weight_ladder = {0.0625};
    settings.adp_ladder = {4.0};
    settings.max_steps = 2;
    settings.final_ladder = {1.0};
    settings.riding_hydrogens = false;   // the data were made without them
    settings.solvent = true;
    settings.gpu = false;
    const RefinementResult cpu = RefineModel(start, merged, cell, sg, 1.0, logger, settings);
    settings.gpu = true;
    const RefinementResult gpu = RefineModel(start, merged, cell, sg, 1.0, logger, settings);
    REQUIRE(cpu.ok);
    REQUIRE(gpu.ok);
    CHECK_FALSE(cpu.on_gpu);
    CHECK(gpu.on_gpu);
    CHECK_PARITY("Refinement run", "R-work of the start model, as a fraction",
                 std::fabs(gpu.r_work_start - cpu.r_work_start), SCORE);
    CHECK_PARITY("Refinement run", "R-free after refinement, as a fraction", std::fabs(gpu.r_free - cpu.r_free), RUN_R);
    CHECK_PARITY("Refinement run", "R-work after refinement, as a fraction", std::fabs(gpu.r_work - cpu.r_work), RUN_R);
    const std::vector<gemmi::Atom *> a = atoms_of(cpu.model->models[0]), b = atoms_of(gpu.model->models[0]);
    REQUIRE(a.size() == b.size());
    double shift = 0;
    for (size_t i = 0; i < a.size(); i++)
        shift = Larger(shift, a[i]->pos.dist(b[i]->pos));
    CHECK_PARITY("Refinement run", "atom positions after refinement, A", shift, RUN_POSITION);
}

// The GPU engine's evaluation with the gradient, timed on a protein-sized case: about 5500 atoms in the asymmetric
// unit of a P 21 21 21 cell at 1.6 A, the density of a protein's atoms with their hydrogens. Run by hand, under a
// profiler for the time of each kernel.
TEST_CASE("RefinementGPU_Benchmark", "[.][refine_bench][gpu][Refinement]") {
    const char *group = "P 21 21 21";
    const gemmi::SpaceGroup &sg = *gemmi::find_spacegroup_by_name(group);
    const gemmi::UnitCell cell(60, 64, 69, 90, 90, 90);
    const double d_min = 1.6;
    gemmi::Structure truth = random_crystal(cell, group, 5500, 7);
    gemmi::Model model = shaken(truth.models[0], 0.3, 4.0, 8);
    RefinementReflections refl = PrepareRefinementReflections(asu_reflections(cell, sg, d_min), cell, sg, d_min);
    auto gpu = MakeRefinementEngineGPU(0, cell, sg, d_min, refl, model, 300.0, SIZE_MAX);
    REQUIRE(gpu);
    gpu->SetBlur(RefinementBlur(cell, sg, d_min, 5.0));
    set_observations(*gpu, refl, truth.models[0], model);
    std::vector<std::array<double, 4>> g;
    gpu->Evaluate(model, &g);
    const int n = 200;
    const auto start = std::chrono::steady_clock::now();
    double t = 0;
    for (int i = 0; i < n; i++)
        t += gpu->Evaluate(model, &g);
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    printf("RefinementGPU_Benchmark: %zu atoms, %zu reflections, %.3f ms per evaluation (target %.6g)\n",
           atoms_of(model).size(), refl.Size(), ms / n, t / n);
}
