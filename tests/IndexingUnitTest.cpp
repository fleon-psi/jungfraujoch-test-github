// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "../image_analysis/indexing/HarmonicContamination.h"
#include <catch2/catch_all.hpp>
#include <optional>
#include <random>
#include "../writer/HDF5Objects.h"
#include "../image_analysis/indexing/IndexerFactory.h"
#include "../image_analysis/indexing/PostIndexingRefinement.h"
#include "../image_analysis/IndexAndRefine.h"
#include "../image_analysis/bragg_prediction/BraggPrediction.h"
#include "../image_analysis/bragg_integration/SystematicAbsence.h"
#include "../common/Logger.h"

inline double round_err(double x) {
    return std::abs(x - std::round(x));
}

#ifdef JFJOCH_USE_CUDA

#include <Eigen/Dense>
#include <Eigen/Geometry>

#include "../image_analysis/indexing/FFTIndexerCPU.h"
#ifdef JFJOCH_USE_CUDA
#include "../image_analysis/indexing/FFTIndexerGPU.h"
#endif

namespace {
    Eigen::Matrix3f MakeRotation(float ax_deg, float ay_deg, float az_deg) {
        const float ax = ax_deg * static_cast<float>(M_PI) / 180.0f;
        const float ay = ay_deg * static_cast<float>(M_PI) / 180.0f;
        const float az = az_deg * static_cast<float>(M_PI) / 180.0f;

        return (Eigen::AngleAxisf(az, Eigen::Vector3f::UnitZ())
              * Eigen::AngleAxisf(ay, Eigen::Vector3f::UnitY())
              * Eigen::AngleAxisf(ax, Eigen::Vector3f::UnitX())).toRotationMatrix();
    }

    CrystalLattice RotateLattice(const CrystalLattice &lattice, const Eigen::Matrix3f &rot) {
        auto apply = [&](const Coord &v) {
            Eigen::Vector3f x(v.x, v.y, v.z);
            x = rot * x;
            return Coord(x.x(), x.y(), x.z());
        };

        return {
            apply(lattice.Vec0()),
            apply(lattice.Vec1()),
            apply(lattice.Vec2())
        };
    }

    std::vector<uint8_t> BuildIndexedMask(const std::vector<Coord> &spots,
                                          const CrystalLattice &lattice,
                                          float tolerance,
                                          int64_t &count) {
        const Coord a = lattice.Vec0();
        const Coord b = lattice.Vec1();
        const Coord c = lattice.Vec2();
        const float tol_sq = tolerance * tolerance;

        std::vector<uint8_t> mask(spots.size(), 0);
        count = 0;

        for (size_t i = 0; i < spots.size(); ++i) {
            const float h_fp = spots[i] * a;
            const float k_fp = spots[i] * b;
            const float l_fp = spots[i] * c;

            const float h_frac = h_fp - std::round(h_fp);
            const float k_frac = k_fp - std::round(k_fp);
            const float l_frac = l_fp - std::round(l_fp);

            const float norm_sq = h_frac * h_frac + k_frac * k_frac + l_frac * l_frac;
            if (norm_sq < tol_sq) {
                mask[i] = 1;
                ++count;
            }
        }

        return mask;
    }

    int64_t MaskOverlap(const std::vector<uint8_t> &a, const std::vector<uint8_t> &b) {
        int64_t overlap = 0;
        for (size_t i = 0; i < a.size(); ++i) {
            if (a[i] && b[i])
                ++overlap;
        }
        return overlap;
    }

    bool MatchesCellLengths(const UnitCell &lhs, const UnitCell &rhs, float rel_tol = 0.08f) {
        std::array<float, 3> a = {
            static_cast<float>(lhs.a),
            static_cast<float>(lhs.b),
            static_cast<float>(lhs.c)
        };
        std::array<float, 3> b = {
            static_cast<float>(rhs.a),
            static_cast<float>(rhs.b),
            static_cast<float>(rhs.c)
        };
        std::sort(a.begin(), a.end());
        std::sort(b.begin(), b.end());

        for (int i = 0; i < 3; ++i) {
            const float denom = std::max(b[i], 1e-6f);
            if (std::abs(a[i] - b[i]) / denom > rel_tol)
                return false;
        }
        return true;
    }

    std::vector<Coord> BuildPredictedReciprocalSpots(const DiffractionExperiment &experiment,
                                                     const CrystalLattice &lattice,
                                                     const BraggPredictionSettings &settings) {
        BraggPrediction prediction(20000);
        const int nref = prediction.Calc(experiment, lattice, settings);
        REQUIRE(nref > 0);

        const auto &refs = prediction.GetReflections();
        const Coord astar = lattice.Astar();
        const Coord bstar = lattice.Bstar();
        const Coord cstar = lattice.Cstar();

        std::vector<Coord> spots;
        spots.reserve(nref);

        for (int i = 0; i < nref; ++i) {
            const auto &r = refs[i];
            spots.emplace_back(static_cast<float>(r.h) * astar
                             + static_cast<float>(r.k) * bstar
                             + static_cast<float>(r.l) * cstar);
        }

        return spots;
    }
} // namespace

TEST_CASE("FastFeedbackIndexer","[Indexing]") {
    std::vector<Coord> hkl;
    for (int i = 1; i < 7; i++)
        for (int j = 1; j<6; j++)
            for (int k = 1; k < 4; k++)
                hkl.emplace_back(i,j,k);

    std::vector<UnitCell> cells;
    cells.emplace_back(30,40,50,90,90,90);
    cells.emplace_back(80,80,90,90,90,120);
    cells.emplace_back(40,45,80,90,82.5,90);

    DiffractionExperiment experiment;
    experiment.SetUnitCell(cells[0]);
    experiment.IndexingAlgorithm(IndexingAlgorithmEnum::FFBIDX);

    REQUIRE(experiment.GetIndexingAlgorithm() == IndexingAlgorithmEnum::FFBIDX);

    std::unique_ptr<Indexer> indexer = CreateIndexer(experiment);

    for (auto &c: cells) {
        CrystalLattice l(c);

        Eigen::Matrix3f m;
        m << l.Vec0().x, l.Vec0().y, l.Vec0().z,
                l.Vec1().x, l.Vec1().y, l.Vec1().z,
                l.Vec2().x, l.Vec2().y, l.Vec2().z;
        auto m1 = m.transpose().inverse();

        CrystalLattice recip_l(Coord(m1(0,0), m1(0,1), m1(0,2)),
                               Coord(m1(1,0), m1(1,1), m1(1,2)),
                               Coord(m1(2,0), m1(2,1), m1(2,2)));

        std::vector<Coord> recip;
        recip.reserve(hkl.size());
        for (const auto &i: hkl)
            recip.emplace_back(i.x * recip_l.Vec0() + i.y * recip_l.Vec1() + i.z * recip_l.Vec2());

        experiment.SetUnitCell(c);

        indexer->Setup(experiment);
        auto ret = indexer->Run(recip);
        REQUIRE(!ret.lattice.empty());

        double err[3] = {0.0, 0.0, 0.0};
        for (const auto &iter: recip) {
            err[0] += round_err(ret.lattice[0].Vec0() * iter);
            err[1] += round_err(ret.lattice[0].Vec1() * iter);
            err[2] += round_err(ret.lattice[0].Vec2() * iter);
        }
        REQUIRE (err[0] < 0.001 * recip.size());
        REQUIRE (err[1] < 0.001 * recip.size());
        REQUIRE (err[2] < 0.001 * recip.size());
    }
}

TEST_CASE("FFTIndexer","[Indexing]") {
    Logger logger("FFTIndexer");

    UnitCell uc(39,45,78,90,90,90);
    CrystalLattice cl(uc);

    DiffractionExperiment experiment;
    IndexingSettings settings;
    // The second sizing takes the longest transform.
    const auto [max_cell, d_min] = GENERATE(table<double, double>({{250.0, 2 * M_PI / 3.0}, {1200.0, 1.0}}));
    settings.Algorithm(IndexingAlgorithmEnum::FFT).FFT_MaxUnitCell_A(max_cell).FFT_HighResolution_A(d_min);
    experiment.ImportIndexingSettings(settings).SetUnitCell(uc);

    REQUIRE(experiment.GetIndexingAlgorithm() == IndexingAlgorithmEnum::FFT);
    REQUIRE(experiment.GetIndexingSettings().GetTolerance() == Catch::Approx(0.1f));
    std::unique_ptr<Indexer> indexer = CreateIndexer(experiment);
    REQUIRE(indexer);

    std::vector<Coord> vec;
    for (int h = -2; h < 10; h++) {
        for (int k = -5; k < 10; k++) {
            for (int l = -3; l < 10; l++) {
                vec.push_back(h * cl.Astar() + k * cl.Bstar() + l * cl.Cstar());
            }
        }
    }
    logger.Info("Spots {}", vec.size());

    auto start = std::chrono::high_resolution_clock::now();
    auto result = indexer->Run(vec);
    auto end = std::chrono::high_resolution_clock::now();

    REQUIRE(result.lattice.size() == 1);

    auto uc_out = result.lattice[0].GetUnitCell();

    // Collect and sort both sets of lengths to compare order-independently
    std::array<float, 3> out_lengths = {
        static_cast<float>(uc_out.a),
        static_cast<float>(uc_out.b),
        static_cast<float>(uc_out.c)
    };
    std::array<float, 3> ref_lengths = {
        static_cast<float>(uc.a),
        static_cast<float>(uc.b),
        static_cast<float>(uc.c)
    };
    std::sort(out_lengths.begin(), out_lengths.end());
    std::sort(ref_lengths.begin(), ref_lengths.end());

    CHECK(out_lengths[0] == Catch::Approx(ref_lengths[0]));
    CHECK(out_lengths[1] == Catch::Approx(ref_lengths[1]));
    CHECK(out_lengths[2] == Catch::Approx(ref_lengths[2]));

    CHECK(uc_out.alpha == Catch::Approx(uc.alpha));
    CHECK(uc_out.beta == Catch::Approx(uc.beta));
    CHECK(uc_out.gamma == Catch::Approx(uc.gamma));

    logger.Info("Time: {} ms", std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count());
}

#ifdef JFJOCH_USE_CUDA
namespace {
    struct FFTPeaks : FFTIndexer {
        static std::vector<FFTResult> Of(FFTIndexer &indexer, const std::vector<Coord> &spots) {
            (indexer.*&FFTPeaks::ExecuteFFT)(spots, spots.size());
            return indexer.*&FFTPeaks::result_fft;
        }
        static float Reach(FFTIndexer &indexer) {   // the length of a vector that fills the histogram
            return indexer.*&FFTPeaks::histogram_spacing * static_cast<float>(indexer.*&FFTPeaks::histogram_size);
        }
    };
}

// The peak of every direction as the CPU's, however much of the histogram the spots reach, which is what the GPU's
// transform starts from, and with the bins in the place of the transform: for want of space where the longest
// histogram is full, and with more spots than 16 bits count.
TEST_CASE("FFTIndexer_GPUPeaksAsCPU", "[Indexing]") {
    if (get_gpu_count() == 0)
        SKIP("No CUDA GPU present");
    const auto [max_cell, d_min, reach, count] = GENERATE(table<float, float, float, int>({
        {500, 2, 0.05, 300}, {500, 2, 0.16, 300}, {500, 2, 0.3, 300}, {500, 2, 0.45, 300}, {500, 2, 0.95, 300},
        {1200, 1, 0.16, 300}, {1200, 1, 0.99, 300}, {500, 2, 0.05, FFT_MAX_SPOTS}}));
    CAPTURE(max_cell, d_min, reach, count);
    IndexingSettings settings;
    settings.Algorithm(IndexingAlgorithmEnum::FFT).FFT_MaxUnitCell_A(max_cell).FFT_HighResolution_A(d_min)
            .FFT_NumVectors(1000);
    FFTIndexerGPU gpu(settings);
    FFTIndexerCPU cpu(settings);

    std::mt19937 rng(1);
    std::normal_distribution<float> normal;
    std::vector<Coord> spots;
    for (int i = 0; i < count; i++) {
        const Coord q(normal(rng), normal(rng), normal(rng));
        spots.push_back(q * (reach * FFTPeaks::Reach(gpu) * (i == 0 ? 1.0f : 0.8f) / q.Length()));
    }
    const std::vector<FFTResult> a = FFTPeaks::Of(gpu, spots), b = FFTPeaks::Of(cpu, spots);
    REQUIRE(a.size() == b.size());
    float largest = 0;
    for (const FFTResult &r : b)
        largest = std::max(largest, r.magnitude);
    int different = 0;   // a few are: the two do not round every spot at the edge of a bin into the same one
    for (size_t i = 0; i < a.size(); i++)
        different += std::abs(a[i].length - b[i].length) > 0.1f || std::abs(a[i].magnitude - b[i].magnitude) > 1e-4f * largest;
    CHECK(different <= 100);
}
#endif

TEST_CASE("FFTIndexer_AxisLongerThanTheBound","[Indexing]") {
    // The projected histogram is sampled at 1/(2*max length), so an axis between the bound and twice it
    // folds back to 2*bound - L: a 360 A axis searched to 250 A peaks at 140 A. The fold must be undone,
    // not built into a cell.
    UnitCell uc(39, 45, 360, 90, 90, 90);
    CrystalLattice cl(uc);

    DiffractionExperiment experiment;
    IndexingSettings settings;
    settings.Algorithm(IndexingAlgorithmEnum::FFT)
            .FFT_MaxUnitCell_A(250.0).FFT_HighResolution_A(2 * M_PI / 3.0);
    experiment.ImportIndexingSettings(settings);
    std::unique_ptr<Indexer> indexer = CreateIndexer(experiment);
    REQUIRE(indexer);

    std::vector<Coord> vec;
    for (int h = -2; h < 8; h++)
        for (int k = -4; k < 8; k++)
            for (int l = -3; l < 60; l++)
                vec.push_back(h * cl.Astar() + k * cl.Bstar() + l * cl.Cstar());

    auto result = indexer->Run(vec);
    REQUIRE(!result.lattice.empty());
    const auto uc_out = result.lattice[0].GetUnitCell();
    std::array<float, 3> out = {uc_out.a, uc_out.b, uc_out.c};
    std::sort(out.begin(), out.end());
    CHECK(out[0] == Catch::Approx(39.0f).epsilon(0.01));
    CHECK(out[1] == Catch::Approx(45.0f).epsilon(0.01));
    CHECK(out[2] == Catch::Approx(360.0f).epsilon(0.01));
}

TEST_CASE("PostIndexingRefinement_SupercellStepsDownToReference","[Indexing]") {
    // A candidate that is a 2x supercell of the given cell (one axis doubled, as the coincidence lattice
    // of a twin or a row reported at its first multiple gives) comes back as the given cell, not refused.
    const UnitCell uc(6.0, 8.0, 11.0, 90, 100, 90);
    const CrystalLattice cl(uc);

    std::vector<Coord> spots;
    for (int h = -5; h <= 5; h++)
        for (int k = -6; k <= 6; k++)
            for (int l = -8; l <= 8; l++)
                if (h != 0 || k != 0 || l != 0)
                    spots.push_back(h * cl.Astar() + k * cl.Bstar() + l * cl.Cstar());

    Eigen::MatrixX3<float> cells(3, 3);
    const Coord a2 = cl.Vec0() * 2.0f, b = cl.Vec1(), c = cl.Vec2();
    cells << a2.x, a2.y, a2.z, b.x, b.y, b.z, c.x, c.y, c.z;
    Eigen::VectorX<float> scores(1);
    scores(0) = 0.2f;

    RefineParameters p{
        .viable_cell_min_spots = 6,
        .dist_tolerance_vs_reference = 0.05f,
        .step_down_to_reference = true,
        .reference_unit_cell = uc,
        .min_length_A = 2.5f,
        .max_length_A = 500.0f,
        .min_angle_deg = 30.0f,
        .max_angle_deg = 150.0f,
        .indexing_tolerance = 0.1f
    };
    const auto out = Refine(spots, spots.size(), cells, scores, p);
    REQUIRE(out.size() == 1);
    CHECK(std::abs(out[0].CalcVolume()) == Catch::Approx(cl.CalcVolume()).epsilon(0.01));
    const auto uc_out = out[0].GetUnitCell();
    std::array<float, 3> lengths = {uc_out.a, uc_out.b, uc_out.c};
    std::sort(lengths.begin(), lengths.end());
    CHECK(lengths[0] == Catch::Approx(6.0f).epsilon(0.01));
    CHECK(lengths[1] == Catch::Approx(8.0f).epsilon(0.01));
    CHECK(lengths[2] == Catch::Approx(11.0f).epsilon(0.01));
}

TEST_CASE("FFTIndexer_CentredReferenceCell","[Indexing]") {
    // A reference cell is quoted the way a deposit states it, which for a centred lattice is the
    // conventional cell - and the indexer's candidates are Niggli-reduced primitive cells, whose
    // edges that description does not have. The two descriptions of one lattice must therefore
    // select the same candidate, or the user who quotes the deposit gets no lattice at all.
    const UnitCell conventional{70.0f, 70.0f, 70.0f, 90.0f, 90.0f, 90.0f};
    const CrystalLattice primitive = CrystalLattice(conventional).ToPrimitive('F');
    const UnitCell primitive_uc = primitive.GetUnitCell();

    std::vector<Coord> vec;
    for (int h = -3; h < 8; h++)
        for (int k = -3; k < 8; k++)
            for (int l = -3; l < 8; l++)
                vec.push_back(h * primitive.Astar() + k * primitive.Bstar() + l * primitive.Cstar());

    auto index_with = [&](const UnitCell &reference) {
        DiffractionExperiment experiment;
        IndexingSettings settings;
        settings.Algorithm(IndexingAlgorithmEnum::FFT)
                .FFT_MaxUnitCell_A(250.0).FFT_HighResolution_A(2 * M_PI / 3.0);
        experiment.ImportIndexingSettings(settings).SetUnitCell(reference);
        std::unique_ptr<Indexer> indexer = CreateIndexer(experiment);
        REQUIRE(indexer);
        return indexer->Run(vec).lattice;
    };

    const auto from_primitive = index_with(primitive_uc);
    const auto from_conventional = index_with(conventional);

    // The first cell is the one asked about; an integer multiple of it may follow (Refine keeps those).
    REQUIRE(!from_primitive.empty());
    REQUIRE(!from_conventional.empty());

    for (const auto &found : {from_primitive[0], from_conventional[0]}) {
        const auto uc_out = found.GetUnitCell();
        CHECK(uc_out.a == Catch::Approx(primitive_uc.a).epsilon(0.01));
        CHECK(uc_out.b == Catch::Approx(primitive_uc.b).epsilon(0.01));
        CHECK(uc_out.c == Catch::Approx(primitive_uc.c).epsilon(0.01));
        CHECK(uc_out.alpha == Catch::Approx(primitive_uc.alpha).epsilon(0.01));
        CHECK(uc_out.beta == Catch::Approx(primitive_uc.beta).epsilon(0.01));
        CHECK(uc_out.gamma == Catch::Approx(primitive_uc.gamma).epsilon(0.01));
    }

}

TEST_CASE("FFTIndexer_SpindleSeverity", "[Indexing][Spindle]") {
    // End to end through the real indexer: a crystal whose shortest row lies on the spindle must
    // come back with a severity of 1 from a normal run, from a severity-only run - which must not
    // index anything - and not at all when the frame is below the spot floor.
    UnitCell uc{39, 45, 78, 90, 90, 90};
    CrystalLattice cl(uc);

    DiffractionExperiment experiment(DetJF4M());
    experiment.DetectorDistance_mm(75).BeamY_pxl(1136).BeamX_pxl(1090).IncidentEnergy_keV(12.4);
    // The 39 A axis of the cell lies along x, and so does the spindle.
    experiment.Goniometer(GoniometerAxis("omega", 0, 0.1f, Coord(1, 0, 0), {}));

    IndexingSettings settings;
    settings.Algorithm(IndexingAlgorithmEnum::FFT)
            .FFT_MaxUnitCell_A(250.0).FFT_HighResolution_A(2 * M_PI / 3.0);
    experiment.ImportIndexingSettings(settings).SetUnitCell(uc);

    std::unique_ptr<Indexer> indexer = CreateIndexer(experiment);
    REQUIRE(indexer);
    indexer->Setup(experiment);

    std::vector<Coord> vec;
    for (int h = -2; h < 10; h++)
        for (int k = -5; k < 10; k++)
            for (int l = -3; l < 10; l++)
                vec.push_back(h * cl.Astar() + k * cl.Bstar() + l * cl.Cstar());

    auto full = indexer->Run(vec);
    REQUIRE(full.spindle_blind_fraction.has_value());
    CHECK_THAT(*full.spindle_blind_fraction, Catch::Matchers::WithinAbs(1.0f, 1e-4));

    auto severity_only = indexer->Run(vec, /*severity_only=*/true);
    CHECK(severity_only.lattice.empty());
    CHECK_FALSE(severity_only.executed);
    REQUIRE(severity_only.spindle_blind_fraction.has_value());
    CHECK_THAT(*severity_only.spindle_blind_fraction, Catch::Matchers::WithinAbs(1.0f, 1e-4));

    // Below the spot floor there is no value - the CANNOT-SAY state - not a middling one.
    const std::vector<Coord> few(vec.begin(), vec.begin() + 40);
    auto starved = indexer->Run(few, /*severity_only=*/true);
    CHECK_FALSE(starved.spindle_blind_fraction.has_value());
}

TEST_CASE("PostIndexingRefinement_MultiLattice_TwoCrystals_BraggPrediction","[Indexing]") {
    Logger logger("PostIndexingRefinement_MultiLattice_TwoCrystals_BraggPrediction");

    UnitCell tetragonal_uc{36.9, 78.95, 78.95, 90.0, 90.0, 90.0};
    CrystalLattice tetragonal_base(tetragonal_uc);

    CrystalLattice crystal_rot_1 = RotateLattice(tetragonal_base, MakeRotation(10.0f, 18.0f, 27.0f));
    CrystalLattice crystal_rot_2 = RotateLattice(tetragonal_base, MakeRotation(66.0f, -14.0f, 101.0f));

    DiffractionExperiment experiment(DetJF4M());
    experiment.DetectorDistance_mm(75)
              .BeamY_pxl(1136)
              .BeamX_pxl(1090)
              .IncidentEnergy_keV(12.4);

    BraggPredictionSettings pred_settings{
        .high_res_A = 2.0f,
        .ewald_dist_cutoff = 0.0010f,
        .max_h = 20, .max_k = 20, .max_l = 20,
        .centering = 'P',
        .wedge_deg = 0.1f,
        .mosaicity_deg = 0.2f,
        .min_zeta = 0.05f,
        .mosaicity_multiplier = 4.0f
    };

    const auto spots_1 = BuildPredictedReciprocalSpots(experiment, crystal_rot_1, pred_settings);
    const auto spots_2 = BuildPredictedReciprocalSpots(experiment, crystal_rot_2, pred_settings);

    logger.Info("Predicted spots lattice 1: {}", spots_1.size());
    logger.Info("Predicted spots lattice 2: {}", spots_2.size());

    std::vector<Coord> spots;
    spots.reserve(spots_1.size() + spots_2.size());
    spots.insert(spots.end(), spots_1.begin(), spots_1.end());
    spots.insert(spots.end(), spots_2.begin(), spots_2.end());

    Eigen::MatrixX3<float> oCell(9, 3);
    Eigen::VectorX<float> scores(3);

    auto put_lattice = [&](int idx, const CrystalLattice &lattice) {
        oCell(idx * 3 + 0, 0) = lattice.Vec0().x;
        oCell(idx * 3 + 0, 1) = lattice.Vec0().y;
        oCell(idx * 3 + 0, 2) = lattice.Vec0().z;

        oCell(idx * 3 + 1, 0) = lattice.Vec1().x;
        oCell(idx * 3 + 1, 1) = lattice.Vec1().y;
        oCell(idx * 3 + 1, 2) = lattice.Vec1().z;

        oCell(idx * 3 + 2, 0) = lattice.Vec2().x;
        oCell(idx * 3 + 2, 1) = lattice.Vec2().y;
        oCell(idx * 3 + 2, 2) = lattice.Vec2().z;
    };

    put_lattice(0, crystal_rot_1);
    put_lattice(1, crystal_rot_2);
    put_lattice(2, crystal_rot_1); // duplicate to verify overlap rejection

    // Keep bootstrap scores tiny to disable candidate drift in iterative re-fitting.
    scores(0) = 1e-6f;
    scores(1) = 1.1e-6f;
    scores(2) = 2e-6f;

    RefineParameters params{
        .viable_cell_min_spots = 12,
        .dist_tolerance_vs_reference = 0.05f,
        .reference_unit_cell = std::nullopt,
        .min_length_A = 20.0f,
        .max_length_A = 120.0f,
        .min_angle_deg = 60.0f,
        .max_angle_deg = 120.0f,
        .indexing_tolerance = 0.05f
    };

    auto refined = Refine(spots, spots.size(), oCell, scores, params);

    REQUIRE(refined.size() >= 2);

    int crystal_count = 0;
    for (const auto &lattice : refined) {
        if (MatchesCellLengths(lattice.GetUnitCell(), tetragonal_uc))
            ++crystal_count;
    }
    CHECK(crystal_count >= 2);

    int64_t count_0 = 0;
    int64_t count_1 = 0;
    auto mask_0 = BuildIndexedMask(spots, refined[0], params.indexing_tolerance, count_0);
    auto mask_1 = BuildIndexedMask(spots, refined[1], params.indexing_tolerance, count_1);
    const int64_t overlap = MaskOverlap(mask_0, mask_1);
    const int64_t max_set = std::max(count_0, count_1);

    logger.Info("Returned lattice 0 indexes {} spots", count_0);
    logger.Info("Returned lattice 1 indexes {} spots", count_1);
    logger.Info("Overlap between returned lattices: {} / {}", overlap, max_set);

    CHECK(overlap <= static_cast<int64_t>(0.2f * static_cast<float>(max_set)));
}

/*
TEST_CASE("FFTIndexer_MultiLattice_TwoCrystals_BraggPrediction","[Indexing]") {
    Logger logger("FFTIndexer_MultiLattice_TwoCrystals_BraggPrediction");

    UnitCell tetragonal_uc{36.9, 78.95, 78.95, 90.0, 90.0, 90.0};
    CrystalLattice tetragonal_base(tetragonal_uc);

    CrystalLattice crystal_rot_1 = RotateLattice(tetragonal_base, MakeRotation(10.0f, 18.0f, 27.0f));
    CrystalLattice crystal_rot_2 = RotateLattice(tetragonal_base, MakeRotation(66.0f, -14.0f, 101.0f));

    DiffractionExperiment experiment(DetJF4M());
    experiment.DetectorDistance_mm(75)
              .BeamY_pxl(1136)
              .BeamX_pxl(1090)
              .IncidentEnergy_keV(12.4);

    BraggPredictionSettings pred_settings{
        .high_res_A = 2.0f,
        .ewald_dist_cutoff = 0.0010f,
        .max_h = 20, .max_k = 20, .max_l = 20,
        .centering = 'P',
        .wedge_deg = 0.1f,
        .mosaicity_deg = 0.2f,
        .min_zeta = 0.05f,
        .mosaicity_multiplier = 4.0f
    };

    auto spots_1 = BuildPredictedReciprocalSpots(experiment, crystal_rot_1, pred_settings);
    auto spots_2 = BuildPredictedReciprocalSpots(experiment, crystal_rot_2, pred_settings);

    logger.Info("Predicted spots lattice 1: {}", spots_1.size());
    logger.Info("Predicted spots lattice 2: {}", spots_2.size());

    std::vector<Coord> spots;
    spots.reserve(spots_1.size() + spots_2.size());
    spots.insert(spots.end(), spots_1.begin(), spots_1.end());
    spots.insert(spots.end(), spots_2.begin(), spots_2.end());

    IndexingSettings settings;
    settings.Algorithm(IndexingAlgorithmEnum::FFT)
            .FFT_MaxUnitCell_A(120.0)
            .FFT_HighResolution_A(2.0f)
            .FFT_NumVectors(1024);
    experiment.ImportIndexingSettings(settings)
              .SetUnitCell(tetragonal_uc);

    REQUIRE(experiment.GetIndexingAlgorithm() == IndexingAlgorithmEnum::FFT);

    std::unique_ptr<Indexer> indexer = CreateIndexer(experiment);
    REQUIRE(indexer);
    indexer->Setup(experiment);

    auto result = indexer->Run(spots);

    logger.Info("FFT returned {} lattices", result.lattice.size());
    REQUIRE(result.lattice.size() >= 2);

    const float tolerance = experiment.GetIndexingSettings().GetTolerance();

    int crystal_count = 0;
    for (size_t i = 0; i < result.lattice.size(); ++i) {
        auto uc = result.lattice[i].GetUnitCell();
        int64_t indexed_count = 0;
        BuildIndexedMask(spots, result.lattice[i], tolerance, indexed_count);
        logger.Info("Lattice {} cell ({:.1f} {:.1f} {:.1f}) indexes {} spots",
                    i, uc.a, uc.b, uc.c, indexed_count);
        if (MatchesCellLengths(uc, tetragonal_uc))
            ++crystal_count;
    }

    CHECK(crystal_count >= 2);

    // Verify the two best crystal lattices are distinct (low overlap)
    if (result.lattice.size() >= 2) {
        int64_t count_0 = 0, count_1 = 0;
        auto mask_0 = BuildIndexedMask(spots, result.lattice[0], tolerance, count_0);
        auto mask_1 = BuildIndexedMask(spots, result.lattice[1], tolerance, count_1);
        const int64_t overlap = MaskOverlap(mask_0, mask_1);
        const int64_t max_set = std::max(count_0, count_1);
        logger.Info("Top-2 overlap: {} / {}", overlap, max_set);
        CHECK(overlap <= static_cast<int64_t>(0.5f * static_cast<float>(max_set)));
    }
}

TEST_CASE("FFBIDXIndexer_MultiLattice_TwoCrystals_BraggPrediction","[Indexing]") {
    Logger logger("FFBIDXIndexer_MultiLattice_TwoCrystals_BraggPrediction");

    UnitCell tetragonal_uc{36.9, 78.95, 78.95, 90.0, 90.0, 90.0};
    CrystalLattice tetragonal_base(tetragonal_uc);

    CrystalLattice crystal_rot_1 = RotateLattice(tetragonal_base, MakeRotation(10.0f, 18.0f, 27.0f));
    CrystalLattice crystal_rot_2 = RotateLattice(tetragonal_base, MakeRotation(66.0f, -14.0f, 101.0f));

    DiffractionExperiment experiment(DetJF4M());
    experiment.DetectorDistance_mm(75)
              .BeamY_pxl(1136)
              .BeamX_pxl(1090)
              .IncidentEnergy_keV(12.4);

    BraggPredictionSettings pred_settings{
        .high_res_A = 2.0f,
        .ewald_dist_cutoff = 0.0010f,
        .max_h = 20, .max_k = 20, .max_l = 20,
        .centering = 'P',
        .wedge_deg = 0.1f,
        .mosaicity_deg = 0.2f,
        .min_zeta = 0.05f,
        .mosaicity_multiplier = 4.0f
    };

    auto spots_1 = BuildPredictedReciprocalSpots(experiment, crystal_rot_1, pred_settings);
    auto spots_2 = BuildPredictedReciprocalSpots(experiment, crystal_rot_2, pred_settings);

    logger.Info("Predicted spots lattice 1: {}", spots_1.size());
    logger.Info("Predicted spots lattice 2: {}", spots_2.size());

    std::vector<Coord> spots;
    spots.reserve(spots_1.size() + spots_2.size());
    spots.insert(spots.end(), spots_1.begin(), spots_1.end());
    spots.insert(spots.end(), spots_2.begin(), spots_2.end());

    experiment.SetUnitCell(tetragonal_uc);
    experiment.IndexingAlgorithm(IndexingAlgorithmEnum::FFBIDX);

    REQUIRE(experiment.GetIndexingAlgorithm() == IndexingAlgorithmEnum::FFBIDX);

    std::unique_ptr<Indexer> indexer = CreateIndexer(experiment);
    REQUIRE(indexer);
    indexer->Setup(experiment);

    auto result = indexer->Run(spots);

    logger.Info("FFBIDX returned {} lattices", result.lattice.size());
    REQUIRE(result.lattice.size() >= 2);

    const float tolerance = experiment.GetIndexingSettings().GetTolerance();

    int crystal_count = 0;
    for (size_t i = 0; i < result.lattice.size(); ++i) {
        auto uc = result.lattice[i].GetUnitCell();
        int64_t indexed_count = 0;
        BuildIndexedMask(spots, result.lattice[i], tolerance, indexed_count);
        logger.Info("Lattice {} cell ({:.1f} {:.1f} {:.1f}) indexes {} spots",
                    i, uc.a, uc.b, uc.c, indexed_count);
        if (MatchesCellLengths(uc, tetragonal_uc))
            ++crystal_count;
    }

    CHECK(crystal_count >= 2);

    // Verify the two best crystal lattices are distinct (low overlap)
    if (result.lattice.size() >= 2) {
        int64_t count_0 = 0, count_1 = 0;
        auto mask_0 = BuildIndexedMask(spots, result.lattice[0], tolerance, count_0);
        auto mask_1 = BuildIndexedMask(spots, result.lattice[1], tolerance, count_1);
        const int64_t overlap = MaskOverlap(mask_0, mask_1);
        const int64_t max_set = std::max(count_0, count_1);
        logger.Info("Top-2 overlap: {} / {}", overlap, max_set);
        CHECK(overlap <= static_cast<int64_t>(0.5f * static_cast<float>(max_set)));
    }
} */


#endif

namespace {
    // A frame of pure noise: reciprocal-space vectors of random direction and length between 50 A
    // and 2.5 A, with no periodicity of any kind in them. The seed is fixed, so the frame is the
    // same on every run and on every machine - a crash that needs a particular junk frame is no use
    // as a regression test if the frame is drawn afresh each time. With a plane normal given, the
    // cloud is flattened onto the plane through the origin, which is what a degenerate net looks
    // like to the indexer.
    std::vector<Coord> NoiseCloud(size_t count, uint32_t seed,
                                  const std::optional<Coord> &plane_normal = {}) {
        // The engine alone, scaled by hand: std::uniform_real_distribution is not specified to give
        // the same numbers in every standard library, and a fixed frame is the whole point here.
        std::mt19937 rng(seed);
        const auto draw = [&rng]() {
            return 2.0f * static_cast<float>(rng()) / static_cast<float>(std::mt19937::max()) - 1.0f;
        };

        const Coord n = plane_normal ? plane_normal->Normalize() : Coord(0, 0, 0);

        std::vector<Coord> vec;
        while (vec.size() < count) {
            Coord q(draw(), draw(), draw());
            if (plane_normal)
                q = q - n * (q * n);
            const float len = q.Length();
            if ((len < 0.05f) || (len > 1.0f))   // a ball, not the cube the three draws fill
                continue;
            vec.push_back(q * 0.4f);             // |q| in [0.02, 0.4] 1/A
        }
        return vec;
    }

    std::vector<IndexingAlgorithmEnum> FFTAlgorithms() {
        std::vector<IndexingAlgorithmEnum> ret;
#ifdef JFJOCH_USE_CUDA
        ret.push_back(IndexingAlgorithmEnum::FFT);
#endif
        ret.push_back(IndexingAlgorithmEnum::FFTW);
        return ret;
    }

    std::unique_ptr<Indexer> MakeFFTIndexer(IndexingAlgorithmEnum algorithm) {
        DiffractionExperiment experiment;
        IndexingSettings settings;
        settings.Algorithm(algorithm).FFT_MaxUnitCell_A(250.0).FFT_HighResolution_A(2 * M_PI / 3.0);
        experiment.ImportIndexingSettings(settings);
        return CreateIndexer(experiment);
    }

    // Fraction of the cloud that sits on the lattice, the same test the indexer's own scoring uses.
    float IndexedFraction(const std::vector<Coord> &spots, const CrystalLattice &lattice, float tolerance) {
        const float tol_sq = tolerance * tolerance;
        size_t indexed = 0;
        for (const auto &q: spots) {
            const float h = q * lattice.Vec0() - std::round(q * lattice.Vec0());
            const float k = q * lattice.Vec1() - std::round(q * lattice.Vec1());
            const float l = q * lattice.Vec2() - std::round(q * lattice.Vec2());
            if (h * h + k * k + l * l < tol_sq)
                indexed++;
        }
        return static_cast<float>(indexed) / static_cast<float>(spots.size());
    }

    // The lattice of the FFTIndexer test above, as spots.
    std::vector<Coord> LatticeSpots(const CrystalLattice &cl) {
        std::vector<Coord> vec;
        for (int h = -2; h < 10; h++)
            for (int k = -5; k < 10; k++)
                for (int l = -3; l < 10; l++)
                    vec.push_back(h * cl.Astar() + k * cl.Bstar() + l * cl.Cstar());
        return vec;
    }
}

TEST_CASE("FFTIndexer_ShortRowsBelowTheFloor","[Indexing]") {
    // Two axes below the 10 A floor, one of them below 5 A. Rotation indexing finds the rows under the
    // multiples the peak search reports past the floor and offers their cell; without it every cell
    // offered has its axes past the floor, so it can only be a supercell.
    const UnitCell uc(4.7, 7.8, 21.0, 90, 90, 90);
    const CrystalLattice cl(uc);

    // With a little positional scatter, as measured spots have: on an exact comb every harmonic of a row
    // is as strong as the row itself, and nothing then tells the two apart.
    std::mt19937 rng(7);
    std::normal_distribution<float> scatter(0.0f, 0.005f);
    std::vector<Coord> vec;
    for (int h = -8; h <= 8; h++)
        for (int k = -14; k <= 14; k++)
            for (int l = -30; l <= 30; l++) {
                const Coord s = h * cl.Astar() + k * cl.Bstar() + l * cl.Cstar();
                if ((h != 0 || k != 0 || l != 0) && s.Length() < 1.0f / 0.8f)
                    vec.push_back(s + Coord(scatter(rng), scatter(rng), scatter(rng)));
            }

    for (const auto algorithm : FFTAlgorithms()) {
        for (const bool rotation : {true, false}) {
            DiffractionExperiment experiment;
            IndexingSettings settings;
            settings.Algorithm(algorithm).RotationIndexing(rotation);
            experiment.ImportIndexingSettings(settings);
            experiment.Goniometer(GoniometerAxis("omega", 0.0f, 0.1f, Coord(1, 0, 0), std::nullopt));
            std::unique_ptr<Indexer> indexer = CreateIndexer(experiment);
            REQUIRE(indexer);

            const auto result = indexer->Run(vec);
            REQUIRE(!result.lattice.empty());
            bool true_cell = false;
            float shortest = 1e9f;
            for (const auto &l : result.lattice) {
                const auto u = l.GetUnitCell();
                std::array<float, 3> out = {u.a, u.b, u.c};
                std::sort(out.begin(), out.end());
                shortest = std::min(shortest, out[0]);
                true_cell |= std::abs(out[0] - 4.7f) < 0.05f && std::abs(out[1] - 7.8f) < 0.09f
                             && std::abs(out[2] - 21.0f) < 0.2f;
            }
            if (rotation)
                CHECK(true_cell);
            else
                CHECK(shortest >= 10.0f);
        }
    }
}

TEST_CASE("PostIndexingRefinement_IntegerMultipleSurvivesTheOverlapTest","[Indexing]") {
    // A cell and its supercell index the same spots; the overlap test must not delete either.
    const UnitCell uc(30.0, 40.0, 50.0, 90, 90, 90);
    const CrystalLattice cl(uc);

    std::vector<Coord> spots;
    for (int h = -6; h <= 6; h++)
        for (int k = -8; k <= 8; k++)
            for (int l = -10; l <= 10; l++)
                if (h != 0 || k != 0 || l != 0)
                    spots.push_back(h * cl.Astar() + k * cl.Bstar() + l * cl.Cstar());

    Eigen::MatrixX3<float> cells(6, 3);
    const Coord a = cl.Vec0(), b = cl.Vec1(), c = cl.Vec2(), a2 = a * 2.0f;
    cells << a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z,
             a2.x, a2.y, a2.z, b.x, b.y, b.z, c.x, c.y, c.z;
    Eigen::VectorX<float> scores(2);
    scores << 0.2f, 0.2f;

    RefineParameters p{
        .viable_cell_min_spots = 6,
        .dist_tolerance_vs_reference = 0.05f,
        .min_length_A = 10.0f,
        .max_length_A = 500.0f,
        .min_angle_deg = 30.0f,
        .max_angle_deg = 150.0f,
        .indexing_tolerance = 0.1f
    };
    const auto out = Refine(spots, spots.size(), cells, scores, p);
    REQUIRE(out.size() == 2);
    // The two index alike, so the smaller cell ranks first.
    CHECK(std::abs(out[0].CalcVolume()) == Catch::Approx(cl.CalcVolume()).epsilon(0.01));
    CHECK(std::abs(out[1].CalcVolume()) == Catch::Approx(2.0 * cl.CalcVolume()).epsilon(0.01));
}

TEST_CASE("FFTIndexer_NoiseFrame", "[Indexing]") {
    // The frame that works the indexer hardest is not a clean crystal but junk. A real lattice
    // prunes the FFT shortlist to four or five distinct directions; noise leaves dozens, which is
    // what drives the length sort and the degenerate-plane fallback - where a production broker
    // segfaulted. The run has to come back, and what it brings back has to be recognisably nothing.
    const auto vec = NoiseCloud(1500, 20260917);

    Logger logger("FFTIndexer_NoiseFrame");

    for (const auto algorithm: FFTAlgorithms()) {
        INFO("algorithm " << static_cast<int>(algorithm));
        auto indexer = MakeFFTIndexer(algorithm);
        REQUIRE(indexer);

        const auto result = indexer->Run(vec);
        logger.Info("algorithm {}: {} candidate lattices from noise", static_cast<int>(algorithm),
                    result.lattice.size());

        // Candidates off a junk frame are spurious by construction, and the indexer is allowed to
        // offer them - the caller scores them. What must not happen is one that looks like a real
        // crystal: a true lattice takes most of its frame, and these take about 1%.
        for (const auto &lattice: result.lattice)
            CHECK(IndexedFraction(vec, lattice, 0.1f) < 0.05f);
    }
}

TEST_CASE("FFTIndexer_CoplanarNoiseFrameLeavesTheIndexerUsable", "[Indexing]") {
    // Noise confined to one plane: a shortlist that is coplanar cannot close a cell whatever is done
    // with it, so the indexer goes looking for the missing row inside a 3 deg cap (SearchCap), which
    // swaps the whole search grid out and back. The indexer is not thrown away afterwards - the
    // broker's pool hands the same object the next image - so the frame after a junk one must index
    // exactly as it would have on its own.
    const auto noise = NoiseCloud(1500, 20260918, Coord(0.3f, -0.5f, 0.81f));

    const UnitCell uc(39, 45, 78, 90, 90, 90);
    const auto lattice_spots = LatticeSpots(CrystalLattice(uc));
    Logger logger("FFTIndexer_CoplanarNoiseFrame");

    for (const auto algorithm: FFTAlgorithms()) {
        INFO("algorithm " << static_cast<int>(algorithm));
        auto indexer = MakeFFTIndexer(algorithm);
        REQUIRE(indexer);

        const auto noise_result = indexer->Run(noise);
        logger.Info("algorithm {}: {} candidate lattices from coplanar noise",
                    static_cast<int>(algorithm), noise_result.lattice.size());
        for (const auto &lattice: noise_result.lattice)
            CHECK(IndexedFraction(noise, lattice, 0.1f) < 0.05f);

        const auto result = indexer->Run(lattice_spots);
        REQUIRE(!result.lattice.empty());
        const auto found = result.lattice[0].GetUnitCell();
        std::array<float, 3> lengths = {static_cast<float>(found.a), static_cast<float>(found.b),
                                        static_cast<float>(found.c)};
        std::sort(lengths.begin(), lengths.end());
        CHECK(lengths[0] == Catch::Approx(uc.a).epsilon(0.01));
        CHECK(lengths[1] == Catch::Approx(uc.b).epsilon(0.01));
        CHECK(lengths[2] == Catch::Approx(uc.c).epsilon(0.01));
    }
}

TEST_CASE("FFTIndexer_ManyNoiseFrames", "[Indexing]") {
    // A grid scan: frame after frame of junk, sparse or dense, through one pooled indexer. Noise
    // leaves dozens of shortlist directions whose lengths fall in the same FFT bins, so the length
    // sort sees many exact ties. When that sort recomputed Length() inside its comparator, an LTO
    // build contracted it into FMAs differently at different inlined sites, a tie flipped by one ulp
    // between comparisons, and std::sort ran off its index array - the broker SEGV. Only about one
    // noise frame in a thousand did it; frame 1632 crashed the rc.172 LTO build
    // (-march=x86-64-v3 -flto=auto) on the GPU FFT path. A non-LTO build never crashed: there Length()
    // stays out of line and rounds the same way at every call.
    constexpr int FIRST_FRAME = 1628, LAST_FRAME = 1636;

    for (const auto algorithm: FFTAlgorithms()) {
        INFO("algorithm " << static_cast<int>(algorithm));
        auto indexer = MakeFFTIndexer(algorithm);
        REQUIRE(indexer);

        size_t lattices = 0;
        for (int frame = FIRST_FRAME; frame <= LAST_FRAME; frame++)
            lattices += indexer->Run(NoiseCloud(20 + (frame * 37) % 1500, 20260923 + frame)).lattice.size();
        SUCCEED(lattices << " candidate lattices from noise frames");
    }
}

TEST_CASE("FitSupercellProbe", "[SupercellProbe]") {
    // A class whose intensity is 3 at any rocking plus 40 times its partiality: the fit separates the
    // two, and the part that rocks is known to the noise the scatter about the line allows.
    SupercellProbeClass c;
    std::mt19937 rng(1);
    std::normal_distribution<double> noise(0.0, 1.0);
    for (int i = 0; i < 20000; i++) {
        const double p = (i % 100) / 100.0;
        const double I = 3.0 + 40.0 * p + noise(rng);
        c.n++;
        c.sum_i += I;
        c.sum_i_over_sigma += I;
        c.sum_p += p;
        c.sum_pp += p * p;
        c.sum_pi += p * I;
        c.sum_ii += I * I;
    }
    const SupercellProbeFit f = FitSupercellProbe(c);
    CHECK(f.b == Catch::Approx(40.0).margin(0.1));
    CHECK(f.a == Catch::Approx(3.0).margin(0.05));
    CHECK(f.b_se == Catch::Approx(1.0 / std::sqrt(20000.0 * (0.9999 / 12.0))).epsilon(0.05));
    CHECK(f.mean_p == Catch::Approx(0.495));

    // Too few reflections to fit a line: nothing.
    CHECK(FitSupercellProbe(SupercellProbeClass{}).b == 0.0);
}

TEST_CASE("DoubledLattice", "[SupercellProbe]") {
    const CrystalLattice prim(Coord(40, 0, 0), Coord(0, 50, 0), Coord(0, 0, 60));
    // Class 0 0 1: the c axis doubled, the others kept.
    const CrystalLattice c2 = DoubledLattice(prim, {0, 0, 1});
    CHECK(c2.Vec0().x == Catch::Approx(40.0));
    CHECK(c2.Vec1().y == Catch::Approx(50.0));
    CHECK(c2.Vec2().z == Catch::Approx(120.0));
    // Class 1 1 0: a centred doubling of the ab plane - twice a, and b plus a - so every vector of the
    // supercell has h + k even, at twice the volume.
    const CrystalLattice ab = DoubledLattice(prim, {1, 1, 0});
    CHECK(std::fabs(ab.CalcVolume()) == Catch::Approx(2.0 * 40 * 50 * 60));
    CHECK(ab.Vec0().x == Catch::Approx(80.0));
    CHECK(ab.Vec1().x == Catch::Approx(40.0));
    CHECK(ab.Vec1().y == Catch::Approx(50.0));
    CHECK(ab.Vec2().z == Catch::Approx(60.0));
}

TEST_CASE("PostIndexingRefinement_CoplanarCandidateIsRejected", "[Indexing]") {
    // A candidate whose three rows lie in one plane passes every length and angle test - three rows
    // 120 deg apart in a plane meet the 30-150 deg window - and every spot along the plane normal
    // indexes as (0,0,0), so the spot count passes too. Such a cell has no reciprocal basis; handed
    // on, it made the online analysis throw "Crystal lattice is coplanar" for the frame instead of
    // leaving the frame unindexed.
    const Coord a(50, 0, 0);
    const Coord b(-25, 25.0f * std::sqrt(3.0f), 0);
    const Coord c(-25, -25.0f * std::sqrt(3.0f), 0);
    REQUIRE(CrystalLattice(a, b, c).VolumeFraction() < MIN_BASIS_VOLUME_FRACTION);

    std::vector<Coord> spots;
    for (int i = 1; i <= 40; i++)
        spots.emplace_back(0.0f, 0.0f, 0.01f * static_cast<float>(i));

    Eigen::MatrixX3<float> cells(3, 3);
    cells << a.x, a.y, a.z,
             b.x, b.y, b.z,
             c.x, c.y, c.z;
    // A score below the refinement's distance floor, so the candidate reaches the filters as given.
    Eigen::VectorX<float> scores(1);
    scores << -10.99f;

    RefineParameters parameters{
        .viable_cell_min_spots = 9,
        .dist_tolerance_vs_reference = 0.05,
        .reference_unit_cell = std::nullopt,
        .min_length_A = 5,
        .max_length_A = 500,
        .min_angle_deg = 30,
        .max_angle_deg = 150,
        .indexing_tolerance = 0.1
    };

    const auto lattices = Refine(spots, spots.size(), cells, scores, parameters);
    CHECK(lattices.empty());
    for (const auto &l: lattices)
        CHECK_NOTHROW(l.GetUBMatrix());
}

namespace {
    // Spots on a centred lattice: every reciprocal node of the conventional cell up to 0.3 1/A that the
    // centring allows.
    std::vector<Coord> CentredReciprocalCloud(const CrystalLattice &l, char centering) {
        std::vector<Coord> spots;
        for (int h = -25; h <= 25; h++)
            for (int k = -25; k <= 25; k++)
                for (int m = -50; m <= 50; m++) {
                    if (systematic_absence(h, k, m, centering))
                        continue;
                    const Coord r = h * l.Astar() + k * l.Bstar() + m * l.Cstar();
                    if (r.Length() < 0.3f)
                        spots.push_back(r);
                }
        return spots;
    }

    // Spots within 0.1 of a node of the lattice
    size_t IndexedCount(const std::vector<Coord> &spots, const CrystalLattice &l) {
        size_t n = 0;
        for (const auto &s: spots) {
            const float h = s * l.Vec0(), k = s * l.Vec1(), m = s * l.Vec2();
            const float dh = h - std::round(h), dk = k - std::round(k), dm = m - std::round(m);
            if (dh * dh + dk * dk + dm * dm < 0.01f)
                n++;
        }
        return n;
    }

    // Refine on two candidates in the PRIMITIVE cell, as FFBIDX hands them over: a wrong orientation,
    // passed first, and the true one.
    std::vector<CrystalLattice> RefineTrueAndWrong(const std::vector<Coord> &spots,
                                                   const CrystalLattice &truth, const CrystalLattice &wrong) {
        Eigen::MatrixX3<float> cells(6, 3);
        int row = 0;
        for (const auto *l: {&wrong, &truth})
            for (const Coord &v: {l->Vec0(), l->Vec1(), l->Vec2()})
                cells.row(row++) << v.x, v.y, v.z;
        Eigen::VectorX<float> scores(2);
        scores << 0.2f, 0.2f;

        RefineParameters p{
            .viable_cell_min_spots = 6,
            .dist_tolerance_vs_reference = 0.05f,
            .reference_unit_cell = truth.GetUnitCell(),
            .min_length_A = 1.0f,
            .max_length_A = 1000.0f,
            .min_angle_deg = 30.0f,
            .max_angle_deg = 150.0f,
            .indexing_tolerance = 0.1f
        };
        return Refine(spots, spots.size(), cells, scores, p);
    }

    bool SameBasis(const CrystalLattice &a, const CrystalLattice &b) {
        return (a.Vec0() - b.Vec0()).Length() < 0.5f && (a.Vec1() - b.Vec1()).Length() < 0.5f
               && (a.Vec2() - b.Vec2()).Length() < 0.5f;
    }
}

TEST_CASE("PostIndexingRefinement_RhombohedralObverseNotReverse", "[Indexing]") {
    // An R lattice in the hexagonal setting: the reverse setting (the obverse one turned 180 deg about c)
    // has every node of the same primitive hexagonal lattice, so in the conventional cell both index all
    // of the spots. In the primitive (rhombohedral) cell the reverse one keeps only the l = 3n layers.
    const UnitCell uc(50.0, 50.0, 120.0, 90, 90, 120);
    const CrystalLattice obverse(uc);
    const CrystalLattice reverse(obverse.Vec0() * -1.0f, obverse.Vec1() * -1.0f, obverse.Vec2());
    const auto spots = CentredReciprocalCloud(obverse, 'R');
    REQUIRE(spots.size() > 1000);

    CHECK(IndexedCount(spots, reverse) == spots.size());
    const CrystalLattice obverse_p = obverse.ToPrimitive('R'), reverse_p = reverse.ToPrimitive('R');
    CHECK(IndexedCount(spots, obverse_p) == spots.size());
    CHECK(static_cast<float>(IndexedCount(spots, reverse_p)) / static_cast<float>(spots.size())
          == Catch::Approx(1.0 / 3.0).margin(0.02));

    const auto out = RefineTrueAndWrong(spots, obverse_p, reverse_p);
    REQUIRE(!out.empty());
    CHECK(SameBasis(out[0], obverse_p));
    CHECK(SameBasis(out[0].FromPrimitive('R'), obverse));
}

TEST_CASE("PostIndexingRefinement_CentredFalseOrientationScoresLower", "[Indexing]") {
    // A C-centred cell with b = c: turning it 90 deg about a keeps the metric and every node of the
    // primitive lattice of the conventional cell, but not the centring - in the conventional cell that
    // orientation indexes every spot, in the primitive cell only half of them.
    const UnitCell uc(70.0, 50.0, 50.0, 90, 90, 90);
    const CrystalLattice truth(uc);
    const CrystalLattice wrong(truth.Vec0(), truth.Vec2(), truth.Vec1() * -1.0f);
    const auto spots = CentredReciprocalCloud(truth, 'C');
    REQUIRE(spots.size() > 1000);

    CHECK(IndexedCount(spots, wrong) == spots.size());
    const CrystalLattice truth_p = truth.ToPrimitive('C'), wrong_p = wrong.ToPrimitive('C');
    CHECK(IndexedCount(spots, truth_p) == spots.size());
    CHECK(static_cast<float>(IndexedCount(spots, wrong_p)) / static_cast<float>(spots.size())
          == Catch::Approx(0.5).margin(0.02));

    const auto out = RefineTrueAndWrong(spots, truth_p, wrong_p);
    REQUIRE(!out.empty());
    CHECK(SameBasis(out[0], truth_p));
}

#ifdef JFJOCH_USE_CUDA
TEST_CASE("IndexAndRefine_StillRhombohedralFFBIDX", "[Indexing]") {
    // The per-frame entry point every stills flow goes through (the broker's FPGA and SIMPLON receivers,
    // live rugnux stills, offline rugnux): an R3 crystal in the hexagonal setting, given as its space group
    // and conventional cell, indexed by FFBIDX on predicted spots. The frame must come back on the obverse
    // lattice - every indexed spot obeying -h+k+l = 3n - not on the reverse one, which shares the l = 3n
    // layers only.
    const UnitCell uc(60.0, 60.0, 140.0, 90, 90, 120);
    DiffractionExperiment experiment(DetJF4M());
    experiment.DetectorDistance_mm(120).BeamX_pxl(1090).BeamY_pxl(1136).IncidentEnergy_keV(12.4);
    experiment.SetUnitCell(uc).SpaceGroupNumber(146);
    experiment.IndexingAlgorithm(IndexingAlgorithmEnum::FFBIDX);
    REQUIRE(experiment.GetCentering() == 'R');

    IndexerThreadPool pool(experiment.GetIndexingSettings());
    IndexAndRefine index_and_refine(experiment, &pool);
    BraggPrediction prediction;
    const BraggPredictionSettings pred_settings{.high_res_A = 2.0f, .ewald_dist_cutoff = 0.001f, .centering = 'R'};
    SpotFindingSettings spot_settings;

    const std::vector<std::array<float, 3>> orientations = {
        {10, 18, 27}, {66, -14, 101}, {-35, 40, 5}, {120, 75, -60}, {5, -80, 33}, {-150, 20, 170}};
    for (const auto &o: orientations) {
        const CrystalLattice truth = RotateLattice(CrystalLattice(uc), MakeRotation(o[0], o[1], o[2]));
        const int n = prediction.Calc(experiment, truth, pred_settings);
        DataMessage msg{};
        for (int i = 0; i < n; i++) {
            SpotToSave s{};
            s.x = prediction.GetReflections().at(i).predicted_x;
            s.y = prediction.GetReflections().at(i).predicted_y;
            s.intensity = 100.0f;
            msg.spots.push_back(s);
        }
        INFO("orientation " << o[0] << " " << o[1] << " " << o[2] << ", " << msg.spots.size() << " spots");
        REQUIRE(msg.spots.size() > 30);

        REQUIRE(index_and_refine.IndexFrameOnly(msg, spot_settings));
        size_t indexed = 0, obeying = 0;
        for (const auto &s: msg.spots) {
            if (!s.indexed)
                continue;
            indexed++;
            if (!systematic_absence(static_cast<int>(s.h), static_cast<int>(s.k), static_cast<int>(s.l), 'R'))
                obeying++;
        }
        CHECK(indexed > 0.75 * msg.spots.size());
        CHECK(obeying == indexed);
    }
}
#endif

TEST_CASE("HarmonicFromEvidence_TripledAxisIsNotAHarmonic", "[Indexing]") {
    // Thirty per cent of the unindexed spots are lattice points at lambda/3 and the null finds one per cent:
    // a second population. Spread over the fractional patterns of all three indices it is a harmonic; all of
    // it fractional along one axis alone it is a tripled axis.
    HarmonicEvidence e;
    e.frames = 100; e.indexed = 50000; e.tested = 1000; e.hits = 300; e.null_hits = 10;
    e.axis_hits[0] = 25; e.axis_hits[1] = 20; e.axis_hits[2] = 25;
    const HarmonicContaminationResult harmonic = HarmonicFromEvidence(e);
    CHECK(harmonic.measurable);
    CHECK(harmonic.detected);
    CHECK(harmonic.superlattice_axis == -1);
    e.axis_hits[0] = 2; e.axis_hits[1] = 3; e.axis_hits[2] = 280;
    const HarmonicContaminationResult tripled = HarmonicFromEvidence(e);
    CHECK(!tripled.detected);
    CHECK(tripled.superlattice_axis == 2);
}
