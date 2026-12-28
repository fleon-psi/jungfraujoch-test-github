// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <random>
#include <vector>

#include "../common/PixelMask.h"
#include "../compression/JFJochCompressor.h"
#include "../compression/bitshuffle/bitshuffle.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorBufferGPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorCPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorGPU.h"

// All three routes through the kernels against the CPU, with a run's shadow over the device mask: the upload, the decode fused with the preprocessing,
// and the two-kernel route of a bitshuffle block too large for the fused one.
TEST_CASE("ImagePreprocessorGPU_PixelSum", "[gpu][ImagePreprocessor]") {

    DiffractionExperiment x(DetDECTRIS(4096, 4096, "Test", {}).BitDepthImage(32));
    x.PixelSigned(true);
    const size_t npixels = x.GetPixelsNum();

    std::vector<uint32_t> user_mask(npixels, 0);
    std::vector<uint32_t> shadow(npixels, 0);
    for (size_t i = 0; i < npixels; i += 997)
        user_mask[i] = 1;
    for (size_t i = 0; i < npixels; i += 501)
        shadow[i] = 1;
    PixelMask mask(x);
    mask.LoadUserMask(x, user_mask);
    mask.LoadBeamStopMask(x, shadow);
    std::vector<uint32_t> inactive(npixels, 0);
    for (size_t i = 0; i < npixels; i += 1003)
        inactive[i] = 1;
    mask.AddDeadPixelMask(x, inactive);

    // Mostly near the limit, so the sum needs far more than 32 bits; negative pixels and markers among them.
    std::mt19937 rng(11);
    const int32_t limit = static_cast<int32_t>(x.GetSaturationLimit());
    std::vector<int32_t> image(npixels);
    for (auto &v: image) {
        const uint32_t r = rng() % 1000;
        v = r == 0 ? INT32_MIN : r == 1 ? limit : r < 100 ? -static_cast<int32_t>(rng() % 100000) : limit - 1 - static_cast<int32_t>(r);
    }

    int64_t expected = 0;
    for (size_t i = 0; i < npixels; i++)
        if (user_mask[i] == 0 && image[i] != INT32_MIN && image[i] < limit)
            expected += image[i];
    REQUIRE(expected > INT32_MAX);

    const auto input = reinterpret_cast<const uint8_t *>(image.data());
    ImagePreprocessorCPU cpu(x, mask);
    ImagePreprocessorBuffer cpu_buffer(npixels);
    CHECK(cpu.Analyze(cpu_buffer, input, CompressedImageMode::Int32).pixel_sum == expected);

    auto stream = std::make_shared<CudaStream>();
    ImagePreprocessorGPU gpu(x, mask, stream, /*copy_image_to_host=*/false);
    ImagePreprocessorBufferGPU gpu_buffer(npixels);

    CHECK(gpu.Analyze(gpu_buffer, input, CompressedImageMode::Int32).pixel_sum == expected);

    JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_LZ4);
    const std::vector<uint8_t> compressed = compressor.Compress(image);
    ImageStatistics fused{};
    REQUIRE(gpu.AnalyzeCompressed(gpu_buffer, CompressedImage(compressed.data(), compressed.size(), x.GetXPixelsNum(),
                                                              x.GetYPixelsNum(), CompressedImageMode::Int32,
                                                              CompressionAlgorithm::BSHUF_LZ4), fused));
    CHECK(fused.pixel_sum == expected);

    // The container by hand, with 32 kB blocks: 64-bit size and 32-bit block size in bytes, big-endian.
    constexpr size_t block_elements = 8192;
    std::vector<uint8_t> large_blocks(12 + bshuf_compress_lz4_bound(npixels, sizeof(int32_t), block_elements));
    const uint64_t total_bytes = npixels * sizeof(int32_t);
    for (int i = 0; i < 8; i++)
        large_blocks[i] = static_cast<uint8_t>(total_bytes >> (56 - 8 * i));
    const uint32_t block_bytes = block_elements * sizeof(int32_t);
    for (int i = 0; i < 4; i++)
        large_blocks[8 + i] = static_cast<uint8_t>(block_bytes >> (24 - 8 * i));
    const int64_t written = bshuf_compress_lz4(image.data(), large_blocks.data() + 12, npixels, sizeof(int32_t),
                                               block_elements);
    REQUIRE(written > 0);
    ImageStatistics two_kernels{};
    REQUIRE(gpu.AnalyzeCompressed(gpu_buffer, CompressedImage(large_blocks.data(), 12 + written, x.GetXPixelsNum(),
                                                              x.GetYPixelsNum(), CompressedImageMode::Int32,
                                                              CompressionAlgorithm::BSHUF_LZ4), two_kernels));
    CHECK(two_kernels.pixel_sum == expected);
}
