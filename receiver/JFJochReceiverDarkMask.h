// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <vector>

#include "JFJochReceiverStream.h"
#include "../image_analysis/dark_mask_analysis/DarkMaskAnalysis.h"

// The dark frames of the mask sequence: each goes into DarkMaskAnalysis and the image buffer, nothing goes out on any socket.
class JFJochReceiverDarkMask : public JFJochReceiverStream {
    std::vector<std::vector<uint8_t>> mask_buffer;   // per image thread
    DarkMaskAnalysis dark_mask_analysis;

    void OnImage(uint32_t id, DataMessage &message, std::chrono::steady_clock::time_point received) override;
    int64_t ExpectedImages() const override;
public:
    JFJochReceiverDarkMask(const DiffractionExperiment &experiment,
                           const PixelMask &pixel_mask,
                           ImagePuller &image_puller,
                           ImagePusher &image_pusher,
                           Logger &logger, int64_t forward_and_sum_nthreads,
                           const SpotFindingSettings &spot_finding_settings,
                           JFJochReceiverCurrentStatus &current_status,
                           JFJochReceiverPlots &plots,
                           ImageBuffer &image_buffer);
    ~JFJochReceiverDarkMask() override;

    JFJochReceiverOutput GetFinalStatistics() const override;
};
