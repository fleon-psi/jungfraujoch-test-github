// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// The synthetic beam stops the CPU and the GPU cases of the shadow finder share.

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>
#include <numbers>
#include <optional>
#include <random>
#include <thread>
#include <vector>

#include "../common/DetectorSetup.h"
#include "../common/DiffractionExperiment.h"
#include "../common/JFJochMessages.h"
#include "../common/PixelMask.h"
#include "../image_analysis/beam_stop/ShadowFinder.h"
#include "../image_analysis/beam_stop/ShadowFinderInternal.h"

namespace {
    // Odd and square, so the beam sits on a pixel and a cross-shaped scene is exactly 4-fold
    // symmetric; deliberately not a multiple of 64, so the column-blocked passes meet a short
    // final block.
    constexpr int W = 257, H = 257, C = 128;
    constexpr int NFRAMES = 12;
    constexpr int32_t BACKGROUND = 2;      // integer and noise-free, so every mean is exact
    constexpr int STOP_R = 22, ARM_HALF = 5;

    constexpr size_t I(int x, int y) { return static_cast<size_t>(y) * W + x; }

    DiffractionExperiment TestExperiment() {
        DiffractionExperiment x(DetDECTRIS(W, H, "Test detector", ""));
        x.IncidentEnergy_keV(WVL_1A_IN_KEV).DetectorDistance_mm(150.0f);
        x.BeamX_pxl(static_cast<float>(C)).BeamY_pxl(static_cast<float>(C));
        return x;
    }

    // Flat background, an opaque disk on the beam, and an arm running off it to the edge - a beam
    // stop. `cross` gives it four arms instead of one, making the scene invariant under a quarter
    // turn. `reflection` puts two clusters bright enough to count as reflections on the disk: one inside
    // it, and one across its edge.
    std::vector<int32_t> Scene(bool cross, bool reflection) {
        std::vector<int32_t> f(static_cast<size_t>(W) * H, BACKGROUND);
        for (int y = 0; y < H; y++) {
            for (int x = 0; x < W; x++) {
                const int dx = x - C, dy = y - C;
                bool blocked = dx * dx + dy * dy <= STOP_R * STOP_R;
                blocked = blocked || (cross ? (std::abs(dy) <= ARM_HALF || std::abs(dx) <= ARM_HALF)
                                            : (std::abs(dy) <= ARM_HALF && dx >= 0));
                if (blocked)
                    f[I(x, y)] = 0;
            }
        }
        if (reflection) {
            for (int y = C - 3; y <= C - 1; y++)
                for (int x = C - 15; x <= C - 13; x++)
                    f[I(x, y)] = 100;
            for (int y = C + 6; y <= C + 10; y++)
                for (int x = C - STOP_R - 5; x <= C - STOP_R + 3; x++)
                    f[I(x, y)] = 100;
        }
        return f;
    }

    // CompressedImage does not own its pixels, so the frames have to outlive the calls.
    void Feed(ShadowFinder &finder, std::vector<std::vector<int32_t>> &frames, bool cross,
              bool reflection_on_first) {
        std::vector<uint8_t> buffer;
        for (int f = 0; f < NFRAMES; f++) {
            frames.push_back(Scene(cross, reflection_on_first && (f == 0)));
            DataMessage msg{};
            msg.image = CompressedImage(frames.back(), W, H);
            finder.AddImage(msg, buffer);
        }
    }
}

namespace {
    // Frames with the shutter closed: the pedestal's scatter about zero rounded to photons, -1 and +1 on
    // 7.6 % of the pixels each (a dark noise of 0.35 photon).
    std::vector<std::vector<int32_t>> DarkFrames() {
        std::vector<std::vector<int32_t>> frames;
        std::mt19937 rng(1);
        for (int f = 0; f < 60; f++) {
            frames.emplace_back(static_cast<size_t>(W) * H, 0);
            for (auto &v : frames.back()) {
                const auto u = rng() % 1000;
                v = u < 76 ? -1 : (u < 152 ? 1 : 0);
            }
        }
        return frames;
    }
}

namespace {
    constexpr int FRAME_X0 = 150, FRAME_X1 = 240, FRAME_Y0 = 20, FRAME_Y1 = 110, FRAME_WALL = 8;

    // The stop, and a hollow square of hardware, on a background of 50 photons.
    std::vector<std::vector<int32_t>> FramedScene() {
        std::vector<std::vector<int32_t>> frames;
        for (int f = 0; f < NFRAMES; f++) {
            frames.push_back(Scene(/*cross=*/false, /*reflection=*/false));
            for (auto &v : frames.back())
                v *= 25;
            for (int y = FRAME_Y0; y <= FRAME_Y1; y++)
                for (int x = FRAME_X0; x <= FRAME_X1; x++)
                    if (x < FRAME_X0 + FRAME_WALL || x > FRAME_X1 - FRAME_WALL
                        || y < FRAME_Y0 + FRAME_WALL || y > FRAME_Y1 - FRAME_WALL)
                        frames.back()[I(x, y)] = 0;
        }
        return frames;
    }
}
