// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include "../compression/JFJochCompressor.h"
#include "ShadowFinderTestData.h"
#include "GpuParity.h"

namespace {
    // The mask and the mean projection of the same frames, once from the host projection (the frames
    // handed over uncompressed) and once from the device's (handed over as bitshuffle+LZ4, which is
    // what sends them to the GPU).
    struct HostAndDevice {
        std::vector<uint32_t> host_mask, device_mask;
        std::vector<float> host_mean, device_mean;
    };

    HostAndDevice MaskBothWays(const DiffractionExperiment &x, const std::vector<std::vector<int32_t>> &frames) {
        const PixelMask pixel_mask(x);
        HostAndDevice out;
        std::vector<uint8_t> buffer;
        {
            ShadowFinder finder(x, pixel_mask);
            for (const auto &frame : frames) {
                DataMessage msg{};
                msg.image = CompressedImage(frame, W, H);
                finder.AddImage(msg, buffer);
            }
            out.host_mask = finder.GetMask();
            out.host_mean = finder.GetMeanProjection();
        }
        {
            ShadowFinder finder(x, pixel_mask);
            JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_LZ4);
            std::vector<std::vector<uint8_t>> compressed;
            for (const auto &frame : frames) {
                compressed.push_back(compressor.Compress(frame));
                DataMessage msg{};
                msg.image = CompressedImage(compressed.back().data(), compressed.back().size(), W, H,
                                            CompressedImageMode::Int32, CompressionAlgorithm::BSHUF_LZ4);
                finder.AddImage(msg, buffer);
            }
            out.device_mask = finder.GetMask();
            out.device_mean = finder.GetMeanProjection();
        }
        return out;
    }
}

// The mask is made on the GPU wherever the projection is there. On scenes where no pixel sits within a
// rounding of a threshold the two must agree to the pixel: every step but the polarization factor,
// the Poisson test's logarithm and the arm search's azimuth is exact on both, and these scenes are
// built so that none of the three decides anything at an edge.
TEST_CASE("ShadowFinder_DeviceMaskMatchesHost", "[gpu][BeamStop]") {

    SECTION("a beam stop with a reflection behind it") {
        std::vector<std::vector<int32_t>> frames;
        for (int f = 0; f < NFRAMES; f++)
            frames.push_back(Scene(false, f == 0));
        const auto r = MaskBothWays(TestExperiment(), frames);
        CHECK(std::count(r.host_mask.begin(), r.host_mask.end(), 1u) == 2632);
        CHECK_PARITY("Beam-stop shadow", "mask pixels that differ", DifferingBits(r.device_mask, r.host_mask), 0);
        CHECK_PARITY("Beam-stop shadow", "mean-image pixels that differ in any bit", DifferingBits(r.device_mean, r.host_mean), 0);
    }

    SECTION("an arm that lets part of the beam through, across a module gap") {
        constexpr int32_t BRIGHT = 50;
        constexpr int ARM_HALF_WIDE = 15, GAP_X0 = 200, GAP_X1 = 216, OPAQUE_FROM_X = 232;
        std::vector<std::vector<int32_t>> frames;
        for (int f = 0; f < NFRAMES; f++) {
            frames.emplace_back(static_cast<size_t>(W) * H, BRIGHT);
            auto &frame = frames.back();
            for (int y = 0; y < H; y++)
                for (int xi = 0; xi < W; xi++) {
                    const int dx = xi - C, dy = y - C;
                    if (dx * dx + dy * dy <= STOP_R * STOP_R)
                        frame[I(xi, y)] = 0;
                    else if (dx >= 0 && std::abs(dy) <= ARM_HALF_WIDE)
                        frame[I(xi, y)] = xi >= OPAQUE_FROM_X ? 0 : BRIGHT * 6 / 10;
                    if (xi >= GAP_X0 && xi <= GAP_X1)
                        frame[I(xi, y)] = INT32_MIN;
                }
        }
        const auto r = MaskBothWays(TestExperiment(), frames);
        CHECK(std::count(r.host_mask.begin(), r.host_mask.end(), ShadowFinder::TRANSMITTING) > 0);
        CHECK_PARITY("Beam-stop shadow", "mask pixels that differ", DifferingBits(r.device_mask, r.host_mask), 0);
    }

    SECTION("lit detector framed by the shadow, on a bright background") {
        const auto r = MaskBothWays(TestExperiment(), FramedScene());
        CHECK(r.host_mask[I((FRAME_X0 + FRAME_X1) / 2, (FRAME_Y0 + FRAME_Y1) / 2)] == 0);
        CHECK_PARITY("Beam-stop shadow", "mask pixels that differ", DifferingBits(r.device_mask, r.host_mask), 0);
    }

    SECTION("dark frames, scattered about zero") {
        const auto r = MaskBothWays(TestExperiment(), DarkFrames());
        CHECK(std::count_if(r.host_mask.begin(), r.host_mask.end(), [](uint32_t v) { return v != 0; }) == 0);
        CHECK_PARITY("Beam-stop shadow", "mask pixels that differ", DifferingBits(r.device_mask, r.host_mask), 0);
    }

    SECTION("a stop that lets a little through, read in ADU at the gain") {
        constexpr int32_t gain = 9;
        DiffractionExperiment x = TestExperiment();
        BraggIntegrationSettings bis = x.GetBraggIntegrationSettings();
        bis.PixelGain(static_cast<float>(gain));
        x.ImportBraggIntegrationSettings(bis);
        std::vector<std::vector<int32_t>> frames;
        for (int f = 0; f < NFRAMES; f++) {
            frames.push_back(Scene(false, false));
            for (auto &v : frames.back())
                v = gain * (v == 0 ? 3 : 12);
        }
        const auto r = MaskBothWays(x, frames);
        CHECK(r.host_mask[I(C, C)] == 1);
        CHECK_PARITY("Beam-stop shadow", "mask pixels that differ", DifferingBits(r.device_mask, r.host_mask), 0);
    }
}

// The pre-scan keeps one accumulator per card and folds them together when the mask is read. Two
// accumulators, each given half of the frames, folded into one must hold exactly what one given every
// frame holds - including a pixel whose only valid values are negative and fell all to the second half,
// which the maximum must take although the first half never counted the pixel.
TEST_CASE("ShadowAccumulatorGPU_FoldedCardsMatchOneCard", "[gpu][BeamStop]") {
    constexpr size_t N = static_cast<size_t>(W) * H;
    std::vector<std::vector<int32_t>> frames;
    uint32_t state = 12345;
    const auto next = [&] { state = state * 1664525u + 1013904223u; return state >> 8; };
    for (int f = 0; f < 2 * NFRAMES; f++) {
        frames.emplace_back(N);
        for (auto &v : frames.back())
            v = next() % 50 == 0 ? INT32_MIN : static_cast<int32_t>(next() % 1100) - 100;
        frames.back()[I(3, 3)] = f % 2 == 0 ? INT32_MIN : -7 - f;
        frames.back()[I(5, 5)] = INT32_MIN;
    }
    JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_LZ4);
    std::vector<std::vector<uint8_t>> compressed;
    for (const auto &frame : frames)
        compressed.push_back(compressor.Compress(frame));
    const auto image = [&](size_t f) {
        return CompressedImage(compressed[f].data(), compressed[f].size(), W, H, CompressedImageMode::Int32,
                               CompressionAlgorithm::BSHUF_LZ4);
    };

    ShadowAccumulatorGPU one(N), first(N), second(N);
    for (size_t f = 0; f < frames.size(); f++) {
        one.Add(image(f));
        (f % 2 == 0 ? first : second).Add(image(f));
    }
    first.Fold(second);

    std::vector<int64_t> max_one, sum_one, max_folded, sum_folded;
    std::vector<uint32_t> count_one, count_folded;
    one.Download(max_one, sum_one, count_one);
    first.Download(max_folded, sum_folded, count_folded);
    CHECK(first.GetFrameCount() == one.GetFrameCount());
    CHECK(max_folded[I(3, 3)] == -8);
    CHECK(count_folded[I(5, 5)] == 0);
    CHECK(max_folded == max_one);
    CHECK(sum_folded == sum_one);
    CHECK(count_folded == count_one);
}
