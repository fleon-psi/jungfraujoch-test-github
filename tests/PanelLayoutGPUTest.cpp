// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "../image_analysis/bragg_integration/BraggIntegrationEngineGPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorBufferGPU.h"
#include "../image_analysis/spot_finding/AdaptiveSpotFinderGPU.h"
#include "../image_analysis/spot_finding/ImageSpotFinderGPU.h"
#include "PanelLayoutTestData.h"
#include "GpuParity.h"

namespace {

std::vector<Reflection> IntegrateGPU(const DiffractionExperiment &x, const PixelMask &mask,
                                     const ImagePreprocessorBuffer &image, const std::vector<Reflection> &predicted) {
    auto stream = std::make_shared<CudaStream>();
    ImagePreprocessorBufferGPU gpu_image(image.size());
    for (size_t i = 0; i < image.size(); i++)
        gpu_image[i] = image[i];
    REQUIRE(cudaMemcpyAsync(gpu_image.getGPUBuffer(), gpu_image.getBuffer().data(), image.size() * sizeof(int32_t),
                            cudaMemcpyHostToDevice, *stream) == cudaSuccess);
    BraggIntegrationEngineGPU engine(x, stream, mask);
    return engine.Run(gpu_image, predicted, predicted.size(), 0);
}

}  // namespace

// The same on the CUDA engine, stacked against assembled on the GPU.
TEST_CASE("PanelLayout_BraggIntegrationGPU", "[gpu][BraggIntegration]") {
    CheckBraggIntegration(IntegrateGPU);
}

// The GPU finders (local box, adaptive, and the device connected components) work panel by panel as the CPU
// ones do: on the stacked edge scene the same components, in the same order, on the same panels.
TEST_CASE("PanelLayout_SpotFinderParity", "[gpu][SpotFinding]") {
    const Scene scene({{40.0, 73.0}, {179.0, 73.0}, {50.3, 40.7}, {40.4, 140.8}});
    const DiffractionExperiment &x = scene.stacked;
    const auto w = static_cast<int32_t>(x.GetXPixelsNum()), h = static_cast<int32_t>(x.GetYPixelsNum());
    ImagePreprocessorBufferGPU buffer(x.GetPixelsNum());
    for (size_t i = 0; i < buffer.size(); i++)
        buffer[i] = scene.stacked_image[i];
    REQUIRE(cudaMemcpy(buffer.getGPUBuffer(), buffer.getBuffer().data(), x.GetPixelsNum() * sizeof(int32_t),
                       cudaMemcpyHostToDevice) == cudaSuccess);
    REQUIRE(cudaDeviceSynchronize() == cudaSuccess);

    const auto same = [&](const std::vector<DiffractionSpot> &cpu, const std::vector<DiffractionSpot> &gpu) {
        CHECK_PARITY("Spot finding, panels", "spots only one engine has", DifferentSpots(cpu, gpu), 0);
        REQUIRE(cpu.size() == gpu.size());
        for (size_t i = 0; i < cpu.size(); i++) {
            CHECK(cpu[i].Panel() == gpu[i].Panel());
            const auto c = cpu[i].RawCoord();
            CHECK(cpu[i].Panel() == x.GetModules().ModuleOfImagePixel(c.x, c.y));
        }
    };
    const std::vector<bool> no_mask(x.GetPixelsNum(), false);
    auto stream = std::make_shared<CudaStream>();

    SpotFindingSettings settings;
    settings.signal_to_noise_threshold = 3.0f;
    settings.photon_count_threshold = 20;
    settings.min_pix_per_spot = 1;
    ImageSpotFinderCPU cpu(w, h);
    ImageSpotFinderGPU gpu(w, h, stream);
    for (ImageSpotFinder *f: {static_cast<ImageSpotFinder *>(&cpu), static_cast<ImageSpotFinder *>(&gpu)}) {
        f->SetPanels(x.GetModules());
        f->SetResolutionMask(no_mask);
    }
    const auto cpu_spots = cpu.Run(buffer, settings);
    CHECK(cpu_spots.size() == 4);
    same(cpu_spots, gpu.Run(buffer, settings));

    const AzimuthalIntegrationMapping mapping(x, scene.stacked_mask);
    SpotFindingSettings adaptive = settings;
    adaptive.adaptive_threshold = true;
    adaptive.false_pixels_per_frame = 10.0f;
    AdaptiveSpotFinderCPU adaptive_cpu(mapping);
    AdaptiveSpotFinderGPU adaptive_gpu(mapping, stream);
    for (ImageSpotFinder *f: {static_cast<ImageSpotFinder *>(&adaptive_cpu), static_cast<ImageSpotFinder *>(&adaptive_gpu)}) {
        f->SetPanels(x.GetModules());
        f->SetResolutionMask(no_mask);
    }
    const auto adaptive_spots = adaptive_cpu.Run(buffer, adaptive);
    CHECK(adaptive_spots.size() == 4);
    same(adaptive_spots, adaptive_gpu.Run(buffer, adaptive));
}
