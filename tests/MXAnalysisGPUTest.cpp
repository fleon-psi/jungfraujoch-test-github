// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <map>
#include <random>

#include "../common/AzimuthalIntegrationMapping.h"
#include "../common/AzimuthalIntegrationProfile.h"
#include "../common/CUDAWrapper.h"
#include "../common/PixelMask.h"
#include "../compression/JFJochCompressor.h"
#include "../image_analysis/IndexAndRefine.h"
#include "../image_analysis/MXAnalysisWithoutFPGA.h"
#include "../image_analysis/bragg_prediction/BraggPrediction.h"
#include "GpuParity.h"

// The whole analysis of a frame - decoding, preprocessing, spot finding, azimuthal and ROI integration, indexing,
// refinement, prediction, Bragg integration - with every engine the CPU's and with every engine the GPU's.

namespace {
    // Refined from the same spots; the two indexers start the refinement 1e-6 of a vector apart, and the vectors are floats.
    constexpr double FRAME_LATTICE = 1e-6;
    // That much of a position up to 1500 pixels from the crystal's axis is half of this, the rest a float's ulp at 1000.
    constexpr double FRAME_POSITION = 5e-4;
    // Moving the profile by 5e-4 of a pixel over spots 1.1 pixels wide changes the strongest, at 60 sigma, by 0.03 sigma.
    constexpr double FRAME_INTENSITY = 0.03;

    constexpr int WIDTH = 1030, HEIGHT = 1064;
    constexpr uint16_t ERROR = UINT16_MAX;

    // A still of `lattice`: a background that falls with the distance from the beam, Poisson-like noise, and a
    // Gaussian spot of its own intensity where each reflection is predicted; pixels in error and saturated ones too.
    std::vector<uint16_t> Still(const DiffractionExperiment &x, const CrystalLattice &lattice, uint32_t seed) {
        std::mt19937 rng(seed);
        std::vector<double> expected(WIDTH * HEIGHT);
        for (int y = 0; y < HEIGHT; y++)
            for (int i = 0; i < WIDTH; i++)
                expected[y * WIDTH + i] = 5 + 30 * std::exp(-std::hypot(i - x.GetBeamX_pxl(), y - x.GetBeamY_pxl()) / 250);
        BraggPrediction prediction(20000);
        const int n = prediction.Calc(x, lattice, {.high_res_A = 1.8f, .ewald_dist_cutoff = 0.0008f});
        REQUIRE(n > 100);
        std::exponential_distribution<double> wilson(1.0);
        for (int k = 0; k < n; k++) {
            const Reflection &r = prediction.GetReflections()[k];
            const double height = 400 * wilson(rng);
            for (int y = std::max(0, static_cast<int>(r.predicted_y) - 5); y < std::min<int>(HEIGHT, r.predicted_y + 6); y++)
                for (int i = std::max(0, static_cast<int>(r.predicted_x) - 5); i < std::min<int>(WIDTH, r.predicted_x + 6); i++)
                    expected[y * WIDTH + i] += height * std::exp(-(std::pow(i - r.predicted_x, 2) + std::pow(y - r.predicted_y, 2)) / 2.4);
        }
        std::vector<uint16_t> image(WIDTH * HEIGHT);
        for (size_t i = 0; i < image.size(); i++)
            image[i] = static_cast<uint16_t>(std::poisson_distribution<int>(expected[i])(rng));
        for (size_t i = 0; i < image.size(); i += 9973)
            image[i] = i % 2 ? ERROR : ERROR - 1;
        return image;
    }
}

TEST_CASE("MXAnalysisWithoutFPGA_GPUAsCPU", "[gpu][MXAnalysis]") {
    DiffractionExperiment x(DetDECTRIS(WIDTH, HEIGHT, "Test", {}));
    x.ImagesPerTrigger(3).PixelSigned(false).BitDepthImage(16).DetectorDistance_mm(75).BeamX_pxl(515.3f).BeamY_pxl(520.7f)
            .IncidentEnergy_keV(12.4f).Compression(CompressionAlgorithm::BSHUF_LZ4);
    x.SetUnitCell(UnitCell{61, 67, 73, 90, 90, 90});
    x.ROI().SetROI(ROIDefinition{.boxes = {ROIBox("box", 100, 420, 200, 333)}, .circles = {ROICircle("beam", 515, 520, 90)}});
    IndexingSettings indexing;
    indexing.Algorithm(IndexingAlgorithmEnum::FFBIDX).IndexingThreads(1);
    x.ImportIndexingSettings(indexing);

    // a masked column and a masked corner
    std::vector<uint32_t> user_mask(x.GetPixelsNum(), 0);
    for (int y = 0; y < HEIGHT; y++)
        user_mask[y * WIDTH + 700] = 1;
    for (int y = 0; y < 60; y++)
        std::fill_n(user_mask.begin() + y * WIDTH, 80, 1);
    PixelMask mask(x);
    mask.LoadUserMask(x, user_mask);
    const AzimuthalIntegrationMapping mapping(x, mask);

    const auto analyze = [&](const std::vector<uint8_t> &compressed, int number) {
        IndexerThreadPool pool(x.GetIndexingSettings());
        IndexAndRefine index_and_refine(x, &pool);
        MXAnalysisWithoutFPGA analysis(x, mapping, mask, index_and_refine);
        DataMessage message{};
        message.number = number;
        message.image = CompressedImage(compressed.data(), compressed.size(), WIDTH, HEIGHT, CompressedImageMode::Uint16,
                                        CompressionAlgorithm::BSHUF_LZ4);
        AzimuthalIntegrationProfile profile(mapping);
        SpotFindingSettings settings = DiffractionExperiment::DefaultDataProcessingSettings();
        settings.indexing = true;
        settings.quick_integration = true;
        settings.high_resolution_limit = 1.8f;
        analysis.Analyze(message, profile, settings);
        return message;
    };

    JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_LZ4);
    const Eigen::Matrix3f turn = Eigen::AngleAxisf(0.7f, Eigen::Vector3f(0.3f, 0.5f, 0.81f).normalized()).toRotationMatrix();
    for (int number = 0; number < 3; number++) {
        CAPTURE(number);
        const Eigen::Matrix3f m = Eigen::AngleAxisf(0.4f * number, Eigen::Vector3f::UnitX()).toRotationMatrix() * turn;
        const auto axis = [&](int c, float length) { return Coord(m(0, c), m(1, c), m(2, c)) * length; };
        const CrystalLattice lattice(axis(0, 61), axis(1, 67), axis(2, 73));
        const std::vector<uint8_t> compressed = compressor.Compress(Still(x, lattice, 100 + number));
        const DataMessage gpu = analyze(compressed, number);
        const DataMessage cpu = [&] {
            const ScopedHideGPUs hide;
            return analyze(compressed, number);
        }();

        // counted in integers
        CHECK(gpu.pixel_sum == cpu.pixel_sum);
        CHECK(gpu.saturated_pixel_count == cpu.saturated_pixel_count);
        CHECK(gpu.error_pixel_count == cpu.error_pixel_count);
        CHECK(gpu.strong_pixel_count == cpu.strong_pixel_count);
        CHECK(gpu.max_viable_pixel_value == cpu.max_viable_pixel_value);
        CHECK(gpu.az_int_profile_count == cpu.az_int_profile_count);
        REQUIRE(cpu.roi.size() == 2);
        for (const auto &[name, r] : cpu.roi) {
            const ROIMessage &g = gpu.roi.at(name);
            CHECK(g.sum == r.sum);
            CHECK(g.sum_square == r.sum_square);
            CHECK(g.pixels == r.pixels);
        }

        REQUIRE(gpu.az_int_profile.size() == cpu.az_int_profile.size());
        CHECK_PARITY("Frame analysis", "azimuthal profile, over its rounding",
                     ProfileDifference(cpu.az_int_profile, gpu.az_int_profile), 1);

        // the same spots, whatever the order the components come out in
        REQUIRE(cpu.spots.size() > 50);
        const auto keys = [](const DataMessage &m) {
            std::vector<std::array<float, 3>> out;
            for (const SpotToSave &s : m.spots)
                out.push_back({s.x, s.y, s.intensity});
            std::sort(out.begin(), out.end());
            return out;
        };
        CHECK_PARITY("Frame analysis", "spots whose position or intensity differs in any bit", DifferingBits(keys(cpu), keys(gpu)),
                     0);

        REQUIRE(cpu.indexing_result.value_or(false));
        REQUIRE(gpu.indexing_result.value_or(false));
        const CrystalLattice a = *cpu.indexing_lattice, b = *gpu.indexing_lattice;
        // an axis and its opposite describe the same orthorhombic crystal, and the engines may end on either
        const std::array<int, 3> sign = {a.Vec0() * b.Vec0() > 0 ? 1 : -1, a.Vec1() * b.Vec1() > 0 ? 1 : -1,
                                         a.Vec2() * b.Vec2() > 0 ? 1 : -1};
        const double lattice_shift = std::max({(a.Vec0() - b.Vec0() * sign[0]).Length() / a.Vec0().Length(),
                                               (a.Vec1() - b.Vec1() * sign[1]).Length() / a.Vec1().Length(),
                                               (a.Vec2() - b.Vec2() * sign[2]).Length() / a.Vec2().Length()});
        CHECK_PARITY("Frame analysis", "refined lattice vectors, relative", lattice_shift, FRAME_LATTICE);
        CHECK(gpu.spot_count_indexed == cpu.spot_count_indexed);

        std::map<std::array<int, 3>, Reflection> of_cpu;
        for (const Reflection &r : cpu.reflections)
            of_cpu[{r.h, r.k, r.l}] = r;
        REQUIRE(of_cpu.size() > 100);
        double matched = 0, intensity = 0, position = 0;
        for (const Reflection &g : gpu.reflections)
            if (const auto it = of_cpu.find({sign[0] * g.h, sign[1] * g.k, sign[2] * g.l}); it != of_cpu.end()) {
                matched++;
                intensity = Larger(intensity, std::fabs(g.I - it->second.I) / it->second.sigma);
                position = Larger(position, std::hypot(g.predicted_x - it->second.predicted_x, g.predicted_y - it->second.predicted_y));
            }
        const double unmatched = std::max(gpu.reflections.size(), of_cpu.size()) - matched;
        CHECK_PARITY("Frame analysis", "integrated reflections only one engine has", unmatched, 0);
        CHECK_PARITY("Frame analysis", "predicted position, pixels", position, FRAME_POSITION);
        CHECK_PARITY("Frame analysis", "integrated I, over its sigma", intensity, FRAME_INTENSITY);
    }
}
