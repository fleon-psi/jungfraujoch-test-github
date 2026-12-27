// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>
#include "../common/CUDAWrapper.h"

#ifdef JFJOCH_USE_CUDA

#include <random>
#include <vector>

#include "../common/CrystalLattice.h"
#include "../image_analysis/indexing/FFTIndexerCPU.h"
#include "../image_analysis/indexing/FFTIndexerGPU.h"

namespace {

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
TEST_CASE("FFTIndexerGPU_MatchesTheCPUEngine", "[Indexing][gpu]") {
    if (get_gpu_count() == 0)
        SKIP("No CUDA GPU present");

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
    CHECK(len_diff <= D / 1000);
    CHECK(prom_far == 0);
}

#endif
