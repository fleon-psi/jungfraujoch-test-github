// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <memory>
#include <vector>

#include "JFJochReceiverStream.h"
#include "../image_analysis/MXAnalysisWithoutFPGA.h"

class JFJochReceiverLite : public JFJochReceiverStream {
    IndexAndRefine indexer;
    std::vector<std::unique_ptr<MXAnalysisWithoutFPGA>> analysis;   // per image thread

    // Each thread builds a GPU analysis of its own
    static int64_t NumberOfThreads(int64_t requested_thread_number, const DiffractionExperiment &experiment);

    void ImageThread(uint32_t id) override;
    void OnImage(uint32_t id, DataMessage &message, std::chrono::steady_clock::time_point received) override;
    void AddToEndMessage(EndMessage &message) override;
public:
    JFJochReceiverLite(const DiffractionExperiment& experiment,
                       const PixelMask &pixel_mask,
                       ImagePuller &image_puller,
                       ImagePusher &image_pusher,
                       Logger &logger, int64_t forward_and_sum_nthreads,
                       const SpotFindingSettings &spot_finding_settings,
                       JFJochReceiverCurrentStatus &current_status,
                       JFJochReceiverPlots &plots,
                       ImageBuffer &image_buffer,
                       ZMQPreviewSocket *zmq_preview_socket = nullptr,
                       ZMQMetadataSocket *zmq_metadata_socket = nullptr,
                       IndexerThreadPool *indexing_thread_pool = nullptr);
    ~JFJochReceiverLite() override;
};
