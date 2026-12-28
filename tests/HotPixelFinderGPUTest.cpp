// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <cmath>
#include <algorithm>
#include <random>
#include <tuple>
#include <vector>

#include "../common/CUDAWrapper.h"
#include "../common/DetectorSetup.h"
#include "../common/DiffractionExperiment.h"
#include "../common/PixelMask.h"
#include "../image_analysis/hot_pixels/HotPixels.h"
#include "GpuParity.h"

namespace {
    constexpr int W = 257, H = 257, C = 128;
    constexpr int NFRAMES = 60;
    constexpr double OSC_DEG = 0.1, SPACING_DEG = 6.0;   // 60 frames spread over a full turn

    constexpr size_t I(int x, int y) { return static_cast<size_t>(y) * W + x; }
}

// The device path against the host one, on frames that take every branch of both: a background bright
// enough on one annulus that the host reads its rings' statistics off the exact selection rather than
// its histogram, negative counts, saturated and error pixels scattered at random, masked pixels, and a
// few hundred planted pixels whose excess and persistence straddle every threshold, and as many read at
// fractions of their counts that straddle the dead rule's, so that a level or a threshold one count off
// would move some of them across. The masks must be identical.
TEST_CASE("HotPixelFinder_DeviceMatchesHost", "[gpu][HotPixels]") {
    DiffractionExperiment x(DetDECTRIS(W, H, "Test detector", ""));
    x.IncidentEnergy_keV(WVL_1A_IN_KEV).DetectorDistance_mm(10.0f);
    x.BeamX_pxl(static_cast<float>(C) + 0.3f).BeamY_pxl(static_cast<float>(C) - 0.6f);
    x.Goniometer(GoniometerAxis("omega", 0.0f, static_cast<float>(OSC_DEG), Coord(1, 0, 0), std::nullopt));
    PixelMask pixel_mask(x);
    std::vector<uint32_t> masked(static_cast<size_t>(W) * H, 0);
    for (int y = 100; y < 110; y++)
        masked[I(30, y)] = 1;
    pixel_mask.LoadUserMask(x, masked);

    HotPixelFinder host(x, pixel_mask, 4), device(x, pixel_mask, 4);
    HotPixelFinderGPU::Frame frame(std::make_shared<CudaStream>());
    CudaDevicePtr<int32_t> device_image(static_cast<size_t>(W) * H);

    std::mt19937 rng(7);
    std::uniform_int_distribution<int> coord(0, W - 1);
    struct Planted { size_t i; int excess; double rate; };
    std::vector<Planted> planted;
    for (int p = 0; p < 300; p++)
        planted.push_back({I(coord(rng), coord(rng)), 5 + p / 3, 0.2 + 0.8 * (p % 7) / 6.0});
    std::vector<std::pair<size_t, double>> dark;
    for (int p = 0; p < 300; p++)
        dark.push_back({I(coord(rng), coord(rng)), 0.3 + 0.3 * (p % 13) / 12.0});
    // On the crest of the 50-count annulus, about half the level: one count of level moves some of them.
    for (int p = 0; p < 100; p++) {
        const double phi = 2.0 * PI * p / 100.0;
        dark.push_back({I(C + static_cast<int>(std::lround(82.0 * std::cos(phi))),
                          C + static_cast<int>(std::lround(82.0 * std::sin(phi)))), 0.44 + 0.12 * (p % 25) / 24.0});
    }

    std::vector<int32_t> image(static_cast<size_t>(W) * H), scratch;
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (int f = 0; f < NFRAMES; f++) {
        for (int y = 0; y < H; y++)
            for (int x_ = 0; x_ < W; x_++) {
                const double r = std::hypot(x_ - C, y - C);
                const double mean = 5.0 + 45.0 * std::exp(-0.5 * (r - 82.0) * (r - 82.0) / 16.0)
                                    + (r > 40.0 && r < 50.0 ? 3000.0 : 0.0);
                int32_t v = std::poisson_distribution<int>(mean)(rng) - (r > 110.0 ? 3 : 0);
                const double d = u(rng);
                if (d < 0.002) v = INT32_MIN;
                else if (d < 0.003) v = INT32_MAX;
                image[I(x_, y)] = v;
            }
        for (const auto &p : planted)
            if (u(rng) < p.rate && image[p.i] != INT32_MIN && image[p.i] != INT32_MAX)
                image[p.i] += p.excess;
        for (const auto &[i, fraction] : dark)
            if (image[i] != INT32_MIN && image[i] != INT32_MAX)
                image[i] = static_cast<int32_t>(fraction * image[i]);
        for (size_t i = 0; i < image.size(); i++)
            if (pixel_mask.GetMask()[i] != 0)
                image[i] = INT32_MIN;   // as the preprocessor leaves a masked pixel

        host.AddImage(image.data(), scratch);
        // On the frame's stream: a plain cudaMemcpy returns once pageable memory is staged, while its DMA
        // may still be landing, and the non-blocking stream's kernels would not wait for it.
        REQUIRE(cudaMemcpyAsync(device_image, image.data(), image.size() * sizeof(int32_t), cudaMemcpyHostToDevice,
                                *frame.stream) == cudaSuccess);
        device.AddDeviceImage(device_image, frame);
        // The frame is queued, not processed: the next copy must not overwrite it before its kernels ran.
        REQUIRE(cudaStreamSynchronize(*frame.stream) == cudaSuccess);
    }

    const auto expected = host.GetMask(OSC_DEG, SPACING_DEG, 4);
    const auto result = device.GetMask(OSC_DEG, SPACING_DEG, 4);
    CHECK(expected.hot > 10);
    CHECK(expected.dead > 3);
    CHECK(result.dead == expected.dead);
    CHECK(result.frames == expected.frames);
    CHECK(result.hot == expected.hot);
    CHECK(result.error == expected.error);
    CHECK_PARITY("Hot pixels", "mask pixels that differ", DifferingBits(result.mask, expected.mask), 0);
}

// The pre-scan keeps one device half per card and folds the cards together when the mask is read. Two
// halves, each given part of the frames, folded into one must give exactly the chance counts and the
// candidates of one half given every frame.
TEST_CASE("HotPixelFinderGPU_FoldedCardsMatchOneCard", "[gpu][HotPixels]") {
    // Four rings of two sectors: a key by band of rows and half of the detector, one column masked.
    constexpr int NRINGS = 4, SECTORS = 2;
    const size_t npixels = static_cast<size_t>(W) * H;
    std::vector<int32_t> key(npixels);
    std::vector<uint32_t> key_begin(NRINGS * SECTORS + 1, 0);
    for (int y = 0; y < H; y++)
        for (int x_ = 0; x_ < W; x_++) {
            const int k = x_ == 7 ? -1 : (y * NRINGS / H) * SECTORS + x_ * SECTORS / W;
            key[I(x_, y)] = k;
            if (k >= 0) key_begin[k + 1]++;
        }
    for (int k = 0; k < NRINGS * SECTORS; k++)
        key_begin[k + 1] += key_begin[k];
    const HotPixelLevelRules rules{HotPixelFinder::MIN_SECTOR_PIXELS, HotPixelFinder::MIN_RING_PIXELS,
                                   HotPixelFinder::LIT_NSIGMA, HotPixelFinder::LIT_OFFSET};
    HotPixelFinderGPU one(key.data(), npixels, key_begin, NRINGS, SECTORS, rules);
    HotPixelFinderGPU first(key.data(), npixels, key_begin, NRINGS, SECTORS, rules);
    HotPixelFinderGPU second(key.data(), npixels, key_begin, NRINGS, SECTORS, rules);
    HotPixelFinderGPU::Frame frame(std::make_shared<CudaStream>());
    CudaDevicePtr<int32_t> device_image(npixels);

    std::mt19937 rng(11);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::vector<int32_t> image(npixels);
    for (int f = 0; f < NFRAMES; f++) {
        for (size_t i = 0; i < npixels; i++) {
            const double d = u(rng);
            image[i] = d < 0.01 ? INT32_MIN : d < 0.015 ? INT32_MAX : std::poisson_distribution<int>(8.0)(rng);
        }
        for (int p = 0; p < 40; p++)
            image[I(20 + p, 30 + p)] += f % 3 == 0 ? 0 : 40;   // lit on most frames
        REQUIRE(cudaMemcpyAsync(device_image, image.data(), npixels * sizeof(int32_t), cudaMemcpyHostToDevice,
                                *frame.stream) == cudaSuccess);
        one.Add(device_image, frame);
        (f % 3 == 0 ? second : first).Add(device_image, frame);
        REQUIRE(cudaStreamSynchronize(*frame.stream) == cudaSuccess);
    }
    first.Fold(second);

    std::vector<int64_t> lit_one, seen_one, lit_folded, seen_folded;
    one.ChanceCounts(lit_one, seen_one);
    first.ChanceCounts(lit_folded, seen_folded);
    CHECK(lit_folded == lit_one);
    CHECK(seen_folded == seen_one);
    const std::vector<int> k_chance(NRINGS, 5);
    const auto expected = one.GetCandidates(NFRAMES, 10, k_chance);
    const auto result = first.GetCandidates(NFRAMES, 10, k_chance);
    CHECK(expected.index.size() >= 40);
    // The candidates are written by atomic slot, so their order is the device's; compare them by pixel.
    const auto by_pixel = [](const HotPixelFinderGPU::Candidates &c) {
        std::vector<std::tuple<uint32_t, uint16_t, uint16_t, uint16_t, int64_t, int64_t>> v;
        for (size_t j = 0; j < c.index.size(); j++)
            v.emplace_back(c.index[j], c.n_lit[j], c.n_error[j], c.n_error_ring_ok[j], c.sum_value[j],
                           c.error_level_sum[j]);
        std::sort(v.begin(), v.end());
        return v;
    };
    CHECK(by_pixel(result) == by_pixel(expected));
    CHECK(result.key_frames == expected.key_frames);
    CHECK(result.key_level_sum == expected.key_level_sum);
    CHECK(result.key_local_level_sum == expected.key_local_level_sum);
}
