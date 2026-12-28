// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include "../common/CUDAWrapper.h"
#include "../image_analysis/structure_refinement/ModelStructureFactorsGPU.h"
#include "../image_analysis/structure_refinement/RigidBodyGPU.h"
#include "../image_analysis/structure_refinement/RigidBodyGPUEngine.h"
#include "GpuParity.h"
#include "ModelValidationTestData.h"

namespace {
    // The scale is fitted by gemmi's Levenberg-Marquardt, which stops once a step gains less than 1e-5 of the residual.
    constexpr double VALIDATION_R = 1e-5;
    // The rigid body ends where RigidBodyGPU_FitAgreesWithCPU derives it to.
    constexpr double VALIDATION_PLACEMENT = 1e-5;
    // F_calc's own difference (ModelStructureFactorsGPU_MatchesCPU), through a sigma-A weight.
    constexpr double VALIDATION_MAP = 5e-5;

    // A pool of `engines`, wherever there is a GPU.
    std::unique_ptr<RigidBodyGPUPool> TestPool(const gemmi::Model &model, const gemmi::UnitCell &cell,
                                               const gemmi::SpaceGroup &sg, double d_min, size_t observations,
                                               size_t engines, Logger &logger) {
        auto pool = RigidBodyGPUPool::Plan(model, cell, sg, d_min, observations, logger);
        REQUIRE(pool);
        pool->Reserve({engines});
        return pool;
    }

    // The model's own amplitudes to `d_min`: "observed" data whose minimum is where the model is.
    gemmi::AsuData<gemmi::ValueSigma<float>> OwnAmplitudes(const char *cryst, const gemmi::Structure &st,
                                                           double d_min, Logger &logger) {
        const auto path = WriteTemp("rigid_body_own_amplitudes.pdb", ClusterPdb(cryst).c_str());
        const auto ref = ModelReferenceIntensities(ReadModel(path), {}, {}, 3.0, logger);
        std::filesystem::remove(path);
        gemmi::AsuData<gemmi::ValueSigma<float>> fobs;
        fobs.unit_cell_ = st.cell;
        fobs.spacegroup_ = st.find_spacegroup();
        for (const auto &r : ref)
            if (st.cell.calculate_d({{r.h, r.k, r.l}}) >= d_min)
                fobs.v.push_back({{{r.h, r.k, r.l}}, {std::sqrt(r.I), 1.0f}});
        fobs.ensure_sorted();
        return fobs;
    }
}

// The gather's bound on the bricks a box falls in along one axis, against every box on small grids -
// wrapped boxes on grids that are not a multiple of the brick included (n = 17: 15, 16, 0 fall in bricks
// 1, 2 and 0). Host arithmetic, no device needed.
TEST_CASE("RigidBodyGPU_AxisBrickBoundCoversWrappedBoxes", "[gpu][ModelValidation]") {
    CHECK(RigidBodyGPUEngine::AxisBrickBound(1, 17) == 3);
    const int brick = 8;
    for (int n = 1; n <= 64; n++)
        for (int d = 0; 2 * d + 1 <= n; d++)
            for (int c = 0; c < n; c++) {
                std::set<int> bricks;
                for (int p = c - d; p <= c + d; p++)
                    bricks.insert(((p % n) + n) % n / brick);
                INFO("n " << n << ", d " << d << ", c " << c);
                CHECK(bricks.size() <= RigidBodyGPUEngine::AxisBrickBound(d, n));
            }
}

// The GPU target is the CPU target's function, computed on the device: at the same placement the two
// give the same residuals and the same Jacobian to rounding (float distances on the device, CudaFFT for
// pocketfft), on every group of the composition tests, both zones, anisotropic atoms included.
TEST_CASE("RigidBodyGPU_MatchesCPU", "[gpu][ModelValidation]") {
    Logger logger = Logger::Buffered();
    const double q0[6] = {0.12, -0.09, 0.07, 0.15, -0.10, 0.05};
    for (const char *cryst : kRigidBodyCrysts) {
        const gemmi::Structure st = AnisoCluster(cryst);
        const gemmi::SpaceGroup *sg = st.find_spacegroup();
        for (double zone : {6.0, 3.5}) {
            const auto fobs = OwnAmplitudes(cryst, st, zone, logger);
            gemmi::Model cpu_model = st.models[0], gpu_model = st.models[0];
            auto pool = TestPool(gpu_model, st.cell, *sg, zone, fobs.v.size(), 1, logger);
            RigidBodyTarget cpu(cpu_model, st.cell, *sg, 4);
            RigidBodyTargetGPU gpu(*pool, gpu_model, st.cell, *sg, 4);
            cpu.SetZone(fobs, zone);
            gpu.SetZone(fobs, zone);
            const size_t n = cpu.NumObservations();
            REQUIRE(gpu.NumObservations() == n);
            std::vector<double> rc(n), rg(n), jc(6 * n), jg(6 * n);
            REQUIRE(cpu.Residuals(q0, rc.data()));
            REQUIRE(gpu.Residuals(q0, rg.data()));
            REQUIRE(cpu.Jacobian(q0, jc.data()));
            REQUIRE(gpu.Jacobian(q0, jg.data()));
            CHECK(gpu.unmatched == cpu.unmatched);
            CHECK(gpu.k_sol == cpu.k_sol);
            CHECK(gpu.b_sol == cpu.b_sol);

            double worst = 0, rms = 0;
            for (size_t i = 0; i < n; i++) {
                worst = std::max(worst, std::fabs(rc[i] - rg[i]));
                rms += rc[i] * rc[i] / static_cast<double>(n);
            }
            INFO(cryst << " at " << zone << " A: residuals differ by at most " << worst << ", rms residual "
                       << std::sqrt(rms));
            // Most cases agree to a few 1e-6 of <Fobs>. The bound is set by gemmi's scale fit instead: its
            // Levenberg-Marquardt stops at a relative change of 1e-5, so a near-tie in its accept or stop
            // decision - which a 1e-5 change of Fcalc can flip, on the CPU alone - moves the scale by up
            // to about 1e-4 of |F|.
            CHECK_PARITY("Model rigid body", "residuals, over <Fobs>", worst, 2e-4);
            for (int j = 0; j < 6; j++) {
                double diff = 0, norm = 0;
                for (size_t i = 0; i < n; i++) {
                    diff += gemmi::sq(jc[6 * i + j] - jg[6 * i + j]);
                    norm += gemmi::sq(jc[6 * i + j]);
                }
                INFO(cryst << " at " << zone << " A, column " << j << ": relative difference "
                           << std::sqrt(diff / norm));
                // Measured at up to 5e-5 (the rotation columns, a forward difference of float-gridded
                // density; the translation columns agree to about 1e-6). Every column is proportional to
                // the overall scale, which the near-tie above can move by 1e-4, so that is the floor of
                // an honest bound; 5e-4 leaves room for the difference's own rounding on another card.
                if (norm > 1e-12)   // a direction the group leaves free has a zero column
                    CHECK_PARITY("Model rigid body", "Jacobian column, relative", std::sqrt(diff / norm), 5e-4);
            }
        }
    }
}

namespace {
    // A whole placement on the GPU from the model displaced by 0.54 A and turned 2 deg, against the
    // model's own amplitudes; the model is left where the fit put it.
    RigidBodyRefineResult DisplacedFit(const char *cryst, gemmi::Structure &st, RigidBodyGPUPool *pool,
                                       Logger &logger) {
        const gemmi::SpaceGroup *sg = st.find_spacegroup();
        const auto fobs = OwnAmplitudes(cryst, st, 3.0, logger);
        std::vector<gemmi::Position> moved = ModelPositions(st.models[0]);
        gemmi::Vec3 centre;
        for (const gemmi::Position &p : moved)
            centre += p;
        centre *= 1.0 / static_cast<double>(moved.size());
        const double a = 2.0 * PI / 180.0;
        const gemmi::Mat33 rz(std::cos(a), -std::sin(a), 0, std::sin(a), std::cos(a), 0, 0, 0, 1);
        for (gemmi::Position &p : moved)
            p = gemmi::Position(rz.multiply(gemmi::Vec3(p) - centre) + centre + gemmi::Vec3(0.40, -0.30, 0.20));
        SetModelPositions(st.models[0], moved);
        return RefineRigidBody(st.models[0], st.cell, *sg, fobs, 3.0, logger, 4, pool);
    }
}

// The GPU fit walks where the CPU fit walks: from the same displaced start, to the same placement.
TEST_CASE("RigidBodyGPU_FitAgreesWithCPU", "[gpu][ModelValidation]") {
    Logger logger = Logger::Buffered();
    for (const char *cryst : {kCryst, kPolarCryst, kRigidBodyCrysts[3]}) {
        gemmi::Structure cpu_st = AnisoCluster(cryst), gpu_st = AnisoCluster(cryst);
        auto pool = TestPool(gpu_st.models[0], gpu_st.cell, *gpu_st.find_spacegroup(), 3.0, 100000, 1, logger);
        const RigidBodyRefineResult cpu = DisplacedFit(cryst, cpu_st, nullptr, logger);
        const RigidBodyRefineResult gpu = DisplacedFit(cryst, gpu_st, pool.get(), logger);
        CHECK(gpu.converged == cpu.converged);
        const std::vector<gemmi::Position> pc = ModelPositions(cpu_st.models[0]), pg = ModelPositions(gpu_st.models[0]);
        double rmsd = 0;
        for (size_t i = 0; i < pc.size(); i++)
            rmsd += pc[i].dist_sq(pg[i]) / static_cast<double>(pc.size());
        INFO(cryst << ": CPU " << cpu.angle_deg << " deg " << cpu.shift_A << " A, GPU " << gpu.angle_deg << " deg "
                   << gpu.shift_A << " A, " << std::sqrt(rmsd) << " A apart");
        // Measured at up to 5e-7 A: the endpoint moves only by what the residuals differ by (a few
        // 1e-6 of <Fobs>) over the target's curvature. The bound leaves a factor 20 for another card's
        // CudaFFT and float rounding, and is still four orders under anything a placement is judged at.
        CHECK_PARITY("Model rigid body", "atoms after the fit, rms A", std::sqrt(rmsd), 1e-5);
    }
}

// Deterministic: the same fit twice, and on a pool of one engine and of four, gives the same placement
// bit for bit.
TEST_CASE("RigidBodyGPU_Deterministic", "[gpu][ModelValidation]") {
    Logger logger = Logger::Buffered();
    const char *cryst = kRigidBodyCrysts[4];
    std::vector<std::vector<gemmi::Position>> placed;
    for (size_t engines : {1, 1, 4}) {
        gemmi::Structure st = AnisoCluster(cryst);
        auto pool = TestPool(st.models[0], st.cell, *st.find_spacegroup(), 3.0, 100000, engines, logger);
        const RigidBodyRefineResult r = DisplacedFit(cryst, st, pool.get(), logger);
        CHECK(r.evaluations > 0);
        placed.push_back(ModelPositions(st.models[0]));
    }
    for (size_t k = 1; k < placed.size(); k++)
        for (size_t i = 0; i < placed[0].size(); i++) {
            CHECK(placed[k][i].x == placed[0][i].x);
            CHECK(placed[k][i].y == placed[0][i].y);
            CHECK(placed[k][i].z == placed[0][i].z);
        }
}

// An engine's calls run on the engine's card and leave the calling thread on its own: every engine of a pool with
// one on each card, all taken at once from one thread, evaluated in turn. A thread left on the last engine's card
// would run what it does next - a search's function, memory it allocates - on that card, beside data on another.
TEST_CASE("RigidBodyGPU_CallsLeaveTheCallerOnItsCard", "[gpu][ModelValidation]") {
    Logger logger = Logger::Buffered();
    const char *cryst = kRigidBodyCrysts[4];
    const gemmi::Structure st = AnisoCluster(cryst);
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    const auto fobs = OwnAmplitudes(cryst, st, 3.5, logger);
    const size_t cards = get_gpu_count();
    std::vector<gemmi::Model> models(cards, st.models[0]);
    auto pool = RigidBodyGPUPool::Plan(models[0], st.cell, *sg, 3.5, fobs.v.size(), logger);
    REQUIRE(pool);
    pool->Reserve(std::vector<size_t>(cards, 1));
    const int caller = RigidBodyGPUEngine::CurrentDevice();
    std::vector<std::unique_ptr<RigidBodyTargetGPU>> targets;
    for (size_t k = 0; k < cards; k++)
        targets.push_back(std::make_unique<RigidBodyTargetGPU>(*pool, models[k], st.cell, *sg, 4));
    CHECK(RigidBodyGPUEngine::CurrentDevice() == caller);
    const double q0[6] = {0.12, -0.09, 0.07, 0.15, -0.10, 0.05};
    for (auto &t : targets) {
        t->SetZone(fobs, 3.5);
        CHECK(RigidBodyGPUEngine::CurrentDevice() == caller);
        std::vector<double> r(t->NumObservations()), j(6 * t->NumObservations());
        REQUIRE(t->Residuals(q0, r.data()));
        REQUIRE(t->Jacobian(q0, j.data()));
        CHECK(RigidBodyGPUEngine::CurrentDevice() == caller);
    }
}

// The model's structure factors on the GPU against the CPU path model validation takes - its density
// (PutModelDensityOnGrid) and gemmi's mask on the symmetrized grid, transformed by the CPU FFT and read off by prepare_asu_data() - in the five groups,
// at a resolution where the mask has a grid of its own (SolventMaskGrid) and at one where it is on the
// density's. The same reflections
// in the same order; F_calc to rounding; F_mask to the few grid points at an atom's mask radius that float
// and double distances put on different sides. The same atoms twice give the same bits.
TEST_CASE("ModelStructureFactorsGPU_MatchesCPU", "[gpu][ModelValidation]") {
    for (const char *cryst : kRigidBodyCrysts) {
        const gemmi::Structure st = AnisoCluster(cryst);
        const gemmi::Model &model = st.models[0];
        const gemmi::SpaceGroup *sg = st.find_spacegroup();
        for (double d_min : {3.5, 1.5}) {
            // the CPU density model validation grids (PutModelDensityOnGrid), which cuts an anisotropic atom at
            // the radius of its widest axis where gemmi's put_model_density_on_grid() takes its largest diagonal
            // element: against gemmi's own, F_calc differs by the density beyond that radius (1.3e-4 of the mean
            // |F| in F 41 3 2 at 1.5 A), not by rounding
            auto dc = ZoneDensity(st, model, d_min);
            gemmi::Grid<float> sized;
            sized.unit_cell = dc.grid.unit_cell;
            sized.spacegroup = dc.grid.spacegroup;
            sized.set_size_from_spacing(dc.requested_grid_spacing(), gemmi::GridSizeRounding::Up);
            PutModelDensityOnGrid(dc, model, OrbitLeaders(sized, 4), 4);
            const auto ref_fc = MapToFPhi(dc.grid).prepare_asu_data(d_min, dc.blur, false, false, false);
            gemmi::Grid<float> mask = SolventMaskGrid(st.cell, *sg, d_min, dc.requested_grid_spacing());
            mask.data.resize(mask.point_count());
            gemmi::SolventMasker(gemmi::AtomicRadiiSet::Refmac).put_mask_on_grid(mask, model);
            const auto ref_fm = MapToFPhi(mask).prepare_asu_data(d_min, 0);

            ModelStructureFactorsGPU gpu(0, model, st.cell, *sg, d_min);
            REQUIRE(gpu.Supported());
            gpu.Reserve();
            gemmi::AsuData<std::complex<float>> fc, fm, fc2, fm2;
            gpu.Compute(model, fc, fm);
            gpu.Compute(model, fc2, fm2);
            REQUIRE(fc.v.size() == ref_fc.v.size());
            REQUIRE(fm.v.size() == ref_fm.v.size());
            double fc_mean = 0, fc_worst = 0, fm_norm = 0, fm_diff = 0;
            bool repeat_same = true;
            for (size_t i = 0; i < fc.v.size(); i++) {
                REQUIRE(fc.v[i].hkl == ref_fc.v[i].hkl);
                REQUIRE(fm.v[i].hkl == ref_fm.v[i].hkl);
                fc_mean += std::abs(ref_fc.v[i].value) / static_cast<double>(fc.v.size());
                fc_worst = std::max(fc_worst, static_cast<double>(std::abs(fc.v[i].value - ref_fc.v[i].value)));
                fm_norm += std::norm(ref_fm.v[i].value);
                fm_diff += std::norm(fm.v[i].value - ref_fm.v[i].value);
                repeat_same = repeat_same && fc2.v[i].value == fc.v[i].value && fm2.v[i].value == fm.v[i].value;
            }
            INFO(cryst << " at " << d_min << " A: F_calc worst " << fc_worst / fc_mean << " of the mean |F|, F_mask "
                       << std::sqrt(fm_diff / fm_norm) << " relative rms");
            CHECK_PARITY("Model structure factors", "F_calc, largest difference over the mean |F|", fc_worst / fc_mean, 5e-5);
            CHECK_PARITY("Model structure factors", "F_mask, relative rms", std::sqrt(fm_diff / fm_norm), 1e-5);
            CHECK(repeat_same);
        }
    }
}

// A map from coefficients on the GPU against MapFromFPhi() of gemmi's get_f_phi_on_grid(): the same grid,
// the same values to rounding, the same bits twice.
TEST_CASE("ModelStructureFactorsGPU_MapMatchesCPU", "[gpu][ModelValidation]") {
    for (const char *cryst : kRigidBodyCrysts) {
        const gemmi::Structure st = AnisoCluster(cryst);
        const gemmi::Model &model = st.models[0];
        const gemmi::SpaceGroup *sg = st.find_spacegroup();
        const double d_min = 2.0;
        ModelStructureFactorsGPU gpu(0, model, st.cell, *sg, d_min);
        REQUIRE(gpu.Supported());
        gpu.Reserve();
        gemmi::AsuData<std::complex<float>> coef, fm;
        gpu.Compute(model, coef, fm);
        // Coefficients on every second reflection only, as a map's are on the observed ones.
        gemmi::AsuData<std::complex<float>> some = coef;
        some.v.clear();
        for (size_t i = 0; i < coef.v.size(); i += 2)
            some.v.push_back(coef.v[i]);

        gemmi::AsuData<std::complex<float>> cpu_coef = some;
        cpu_coef.ensure_sorted();
        const auto size = gemmi::get_size_for_hkl(cpu_coef, {{0, 0, 0}}, 3.0);
        const gemmi::Grid<float> cpu = MapFromFPhi(gemmi::get_f_phi_on_grid<float>(cpu_coef, size, true));
        gemmi::AsuData<std::complex<float>> gpu_coef = some;
        const gemmi::Grid<float> map = gpu.Map(gpu_coef);
        const gemmi::Grid<float> map2 = gpu.Map(gpu_coef);
        REQUIRE(map.nu == cpu.nu);
        REQUIRE(map.nv == cpu.nv);
        REQUIRE(map.nw == cpu.nw);
        double rms = 0, worst = 0;
        for (size_t i = 0; i < cpu.data.size(); i++) {
            rms += gemmi::sq(cpu.data[i]) / static_cast<double>(cpu.data.size());
            worst = std::max(worst, static_cast<double>(std::fabs(map.data[i] - cpu.data[i])));
        }
        INFO(cryst << ": map differs by at most " << worst / std::sqrt(rms) << " of its rms");
        CHECK_PARITY("Model structure factors", "map, largest difference over its rms", worst / std::sqrt(rms), 2e-5);
        CHECK(std::memcmp(map.data.data(), map2.data.data(), map.data.size() * sizeof(float)) == 0);
    }
}

// A warm-up (WarmUpModelValidation) only loads what the GPU loads on first use: the validation after it,
// which waits for it, gives what it gives without one.
TEST_CASE("ModelValidation_WarmUpChangesNothing", "[gpu][ModelValidation]") {
    Logger logger = Logger::Buffered();

    const auto path = WriteTemp("warm_up_test.pdb", ClusterPdb().c_str());
    auto obs = ModelReferenceIntensities(ReadModel(path), {}, {}, 2.5, logger);
    REQUIRE(obs.size() > 1000);
    std::mt19937 rng(20261019);
    std::normal_distribution<double> normal(0.0, 1.0);
    for (size_t i = 0; i < obs.size(); i++) {
        obs[i].I = static_cast<float>(obs[i].I * (1.0 + 0.1 * normal(rng)));
        obs[i].F = std::sqrt(std::max(0.0f, obs[i].I));
        obs[i].rfree_flag = (i % 20) == 0;
    }
    const UnitCell cell{.a = 30, .b = 34, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const auto model = std::make_shared<const RugnuxModel>(ReadModel(path));
    const gemmi::SpaceGroup *sg = gemmi::find_spacegroup_by_name("P 21 21 21");

    const auto cold = ValidateAgainstModel(obs, cell, *model, logger, sg, false, 4);
    WarmUpModelValidation(model, 4, logger);
    const auto warm = ValidateAgainstModel(obs, cell, *model, logger, sg, false, 4);

    REQUIRE(cold.ok);
    REQUIRE(warm.ok);
    CHECK(warm.r_work == cold.r_work);
    CHECK(warm.r_free == cold.r_free);
    CHECK(warm.rigid_body_angle_deg == cold.rigid_body_angle_deg);
    CHECK(warm.null_r_work_mean == cold.null_r_work_mean);
    CHECK(warm.null_r_work_sd == cold.null_r_work_sd);
    CHECK(warm.r_work_sigma == cold.r_work_sigma);

    std::filesystem::remove(path);
}

// The whole validation - rigid body, structure factors, mask, scales, null, maps - on each engine, against data of the
// model itself moved by 2 deg and 0.3 A, with 10% noise.
TEST_CASE("ModelValidation_RunAsCPU", "[gpu][ModelValidation]") {
    Logger logger = Logger::Buffered();
    const auto path = WriteTemp("validation_gpu_test.pdb", ClusterPdb().c_str());
    const RugnuxModel model = ReadModel(path);
    std::filesystem::remove(path);
    RugnuxModel moved = model;
    for (gemmi::Residue &r : moved.structure.models[0].chains[0].residues)
        for (gemmi::Atom &a : r.atoms) {
            const double c = std::cos(0.035), s = std::sin(0.035);
            a.pos = gemmi::Position(c * a.pos.x - s * a.pos.y + 0.3, s * a.pos.x + c * a.pos.y, a.pos.z);
        }
    auto obs = ModelReferenceIntensities(moved, {}, {}, 2.0, logger);
    std::mt19937 rng(20261019);
    std::normal_distribution<double> normal(0.0, 1.0);
    for (size_t i = 0; i < obs.size(); i++) {
        obs[i].I = static_cast<float>(obs[i].I * (1.0 + 0.1 * normal(rng)));
        obs[i].F = std::sqrt(std::max(0.0f, obs[i].I));
        obs[i].rfree_flag = (i % 20) == 0;
    }
    const UnitCell cell{.a = 30, .b = 34, .c = 38, .alpha = 90, .beta = 90, .gamma = 90};
    const gemmi::SpaceGroup *sg = gemmi::find_spacegroup_by_name("P 21 21 21");
    const ModelValidationResult gpu = ValidateAgainstModel(obs, cell, model, logger, sg, false, 4);
    const ModelValidationResult cpu = [&] {
        const ScopedHideGPUs hide;
        return ValidateAgainstModel(obs, cell, model, logger, sg, false, 4);
    }();
    REQUIRE(cpu.ok);
    REQUIRE(gpu.ok);
    CHECK(cpu.rigid_body_applied);
    CHECK(gpu.rigid_body_applied == cpu.rigid_body_applied);
    CHECK_PARITY("Model validation run", "R-work, as a fraction", std::fabs(gpu.r_work - cpu.r_work), VALIDATION_R);
    CHECK_PARITY("Model validation run", "R-free, as a fraction", std::fabs(gpu.r_free - cpu.r_free), VALIDATION_R);
    CHECK_PARITY("Model validation run", "mean R-work of the null, as a fraction",
                 std::fabs(gpu.null_r_work_mean - cpu.null_r_work_mean), VALIDATION_R);
    CHECK_PARITY("Model validation run", "rigid-body angle, deg",
                 std::fabs(gpu.rigid_body_angle_deg - cpu.rigid_body_angle_deg), VALIDATION_PLACEMENT);
    CHECK_PARITY("Model validation run", "rigid-body shift, A", std::fabs(gpu.rigid_body_shift_A - cpu.rigid_body_shift_A),
                 VALIDATION_PLACEMENT);
    REQUIRE(cpu.maps);
    REQUIRE(gpu.maps);
    const auto &a = cpu.maps->coefficients.columns, &b = gpu.maps->coefficients.columns;
    REQUIRE(a.size() == b.size());
    REQUIRE(a[6].label == "FWT");
    REQUIRE(a[6].values.size() == b[6].values.size());
    // the map coefficients as vectors: amplitude and phase together
    double difference = 0, total = 0;
    for (size_t i = 0; i < a[6].values.size(); i++) {
        const auto f = std::polar<double>(a[6].values[i], a[7].values[i] * M_PI / 180);
        const auto g = std::polar<double>(b[6].values[i], b[7].values[i] * M_PI / 180);
        difference += std::norm(f - g);
        total += std::norm(f);
    }
    CHECK_PARITY("Model validation run", "2mFo-DFc coefficients, norm of the difference", std::sqrt(difference / total),
                 VALIDATION_MAP);
}
