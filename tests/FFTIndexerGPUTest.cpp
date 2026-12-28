// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>
#include "../common/CUDAWrapper.h"

#include <random>
#include <vector>

#include "../common/CrystalLattice.h"
#include "../image_analysis/indexing/FFTIndexerCPU.h"
#include "../image_analysis/indexing/FFTIndexerGPU.h"
#include "GpuParity.h"

namespace {

// Refined from the same spots; the peaks of the two transforms are 1e-6 of a length apart, and the vectors are floats.
constexpr double LATTICE = 1e-6;

class FFTIndexerCPUProbe : public FFTIndexerCPU {
public:
    using FFTIndexerCPU::FFTIndexerCPU;
    void Execute(const std::vector<Coord> &coord) { ExecuteFFT(coord, coord.size()); }
    const std::vector<FFTResult> &Results() const { return result_fft; }
};

class FFTIndexerGPUProbe : public FFTIndexerGPU {
public:
    using FFTIndexerGPU::FFTIndexerGPU;
    void Execute(const std::vector<Coord> &coord) { ExecuteFFT(coord, coord.size()); }
    const std::vector<FFTResult> &Results() const { return result_fft; }
};

}  // namespace

// The CPU engine is the reference for the GPU one: they share the formulas of a spot's bin and of a
// magnitude (FFTPeakSearch.h), but sum the background and round the transform each in its own way.
TEST_CASE("FFTIndexerGPU_MatchesTheCPUEngine", "[gpu][Indexing]") {

    IndexingSettings settings;
    settings.Algorithm(IndexingAlgorithmEnum::FFT).FFT_MaxUnitCell_A(250.0).FFT_HighResolution_A(1.5)
            .FFT_NumVectors(4096);

    // A rotated lattice and random noise spots, enough of both that many land next to a bin edge.
    CrystalLattice cl(UnitCell(39, 45, 78, 90, 90, 90));
    std::mt19937 rng(20261219);
    std::uniform_real_distribution<float> u(-0.6f, 0.6f);
    std::vector<Coord> spots;
    const Coord a = cl.Astar(), b = cl.Bstar(), c = cl.Cstar();
    const Coord ar(0.8f * a.x + 0.6f * a.z, a.y, -0.6f * a.x + 0.8f * a.z);
    const Coord br(0.8f * b.x + 0.6f * b.z, b.y, -0.6f * b.x + 0.8f * b.z);
    const Coord cr(0.8f * c.x + 0.6f * c.z, c.y, -0.6f * c.x + 0.8f * c.z);
    for (int h = -12; h <= 12; h++)
        for (int k = -12; k <= 12; k++)
            for (int l = -6; l <= 6; l++)
                if (u(rng) > 0.3f)
                    spots.push_back(h * ar + k * br + l * cr);
    for (int i = 0; i < 1000; i++)
        spots.emplace_back(u(rng), u(rng), u(rng));
    spots.resize(std::min<size_t>(spots.size(), FFT_MAX_SPOTS));

    FFTIndexerCPUProbe cpu(settings);
    FFTIndexerGPUProbe gpu(settings);
    cpu.Execute(spots);
    gpu.Execute(spots);

    const int D = static_cast<int>(gpu.Results().size());
    REQUIRE(D == static_cast<int>(cpu.Results().size()));

    // The same peak bin in all but the directions where the rounding decides between two nearly equal bins,
    // and the prominences to float rounding.
    size_t len_diff = 0, prom_far = 0;
    for (int d = 0; d < D; d++) {
        const FFTResult &g = gpu.Results()[d], &h = cpu.Results()[d];
        if (g.length != h.length) ++len_diff;
        else if (std::fabs(g.magnitude - h.magnitude) > 1e-4f * std::max(1.0f, std::fabs(h.magnitude))) ++prom_far;
    }
    UNSCOPED_INFO("directions with another peak bin: " << len_diff << ", prominence beyond 1e-4: " << prom_far);
    CHECK_PARITY("Indexer FFT", "directions with another peak or height, of 4096", len_diff + prom_far, 4);
}

// The whole indexer, search to refined lattices, on a crystal's frame with spurious spots among its own, on noise, and on
// the crystal again after a frame of coplanar noise, which has the indexer swap its search grid out and back.
TEST_CASE("FFTIndexerGPU_LatticesAsCPU", "[gpu][Indexing]") {
    IndexingSettings settings;
    settings.Algorithm(IndexingAlgorithmEnum::FFT).FFT_MaxUnitCell_A(250.0).FFT_HighResolution_A(2.0);
    FFTIndexerCPU cpu(settings);
    FFTIndexerGPU gpu(settings);
    DiffractionExperiment experiment;
    experiment.ImportIndexingSettings(settings);
    cpu.Setup(experiment);
    gpu.Setup(experiment);

    std::mt19937 rng(20260917);
    std::uniform_real_distribution<float> u(-0.4f, 0.4f);
    std::vector<Coord> crystal, noise, coplanar;
    const CrystalLattice cl(Coord(31, 20, 8), Coord(-22, 38, 11), Coord(3, -14, 77));
    for (int h = -9; h <= 9; h++)
        for (int k = -9; k <= 9; k++)
            for (int l = -14; l <= 14; l++)
                if (const Coord q = h * cl.Astar() + k * cl.Bstar() + l * cl.Cstar();
                    q.Length() < 0.4f && u(rng) > 0.25f)
                    crystal.push_back(q + Coord(u(rng), u(rng), u(rng)) * 1e-3f);
    const Coord normal = Coord(0.3f, -0.5f, 0.81f).Normalize();
    for (int i = 0; i < 800; i++) {
        noise.emplace_back(u(rng), u(rng), u(rng));
        coplanar.push_back(noise.back() - normal * (noise.back() * normal));
        if (i % 8 == 0)
            crystal.push_back(noise.back());
    }
    REQUIRE(crystal.size() > 300);

    for (const std::vector<Coord> &spots : {crystal, noise, coplanar, crystal}) {
        const auto a = cpu.Run(spots).lattice, b = gpu.Run(spots).lattice;
        CHECK_PARITY("Indexer FFT", "frames with another number of lattices", a.size() != b.size(), 0);
        REQUIRE(a.size() == b.size());
        double difference = 0;
        for (size_t i = 0; i < a.size(); i++)
            for (const auto &[x, y] : {std::pair(a[i].Vec0(), b[i].Vec0()), std::pair(a[i].Vec1(), b[i].Vec1()),
                                       std::pair(a[i].Vec2(), b[i].Vec2())})
                difference = Larger(difference, (x - y).Length() / x.Length());
        CHECK_PARITY("Indexer FFT", "lattice vectors, relative", difference, LATTICE);
    }
    CHECK_FALSE(gpu.Run(crystal).lattice.empty());
}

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
TEST_CASE("FFTIndexer_GPUPeaksAsCPU", "[gpu][Indexing]") {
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
    CHECK_PARITY("Indexer FFT", "directions with another peak or height, of 1000", different, 4);
}
