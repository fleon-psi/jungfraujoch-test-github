// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <memory>
#include <mutex>
#include <string>

#include "JFJochReceiverStream.h"
#include "RugnuxLiveStatus.h"
#include "StillsGPUAnalysis.h"
#include "StillsSelection.h"

// A serial collection analysed frame by frame at the geometry of a pre-pass, which the start message waits for
class JFJochReceiverRugnuxStills : public JFJochReceiverStream, public StillsSink {
    const std::shared_ptr<const RugnuxModel> model;
    const double deadline_s;   // after the last image, the model step is cut (0 = never)
    const bool refine_solvent;   // the refinement of the placed model builds the solvent
    const int64_t downsample;    // 1 of every this many images analysed on average (StillsImageSelected)
    const int64_t prepass_images;   // the first images held for the pre-pass
    RugnuxLiveStatus &live_status;

    IndexerThreadPool *const indexing_thread_pool;
    const int64_t stills_nthreads;
    // The frames waiting for the analysis stay in a slot of the image buffer each, seen there as images while they
    // wait; they take a slot only while more than half of the slots are free (OnImage)
    int64_t hold_keep_free = 0;

    std::mutex stills_mutex;
    bool cut = false;
    std::unique_ptr<StillsGPUAnalysis> stills;   // under stills_mutex until the frames are in, for Cut

    void OnStart(std::chrono::steady_clock::time_point received) override;
    void OnImage(uint32_t id, DataMessage &message, std::chrono::steady_clock::time_point received) override;
    void FinishCollection() override;
    ZeroCopyReturnValue *AnalysedImageSlot();
    void StillsReady(const StillsSetup &setup) override;
    void SendAnalysedImage(DataMessage &message, const AzimuthalIntegrationProfile &profile) override;
    SpotFindingSettings AnalysisSettings() override;
    void StillsSetupFailed(const JFJochException &error) override;
    void Cut(const std::string &reason) override;
    void AddToEndMessage(EndMessage &message) override;
public:
    JFJochReceiverRugnuxStills(const DiffractionExperiment &experiment,
                               const PixelMask &pixel_mask,
                               ImagePuller &image_puller,
                               ImagePusher &image_pusher,
                               Logger &logger,
                               int64_t forward_nthreads,
                               std::shared_ptr<const RugnuxModel> model,
                               double deadline_s,
                               bool refine_solvent,
                               RugnuxLiveStatus &live_status,
                               const SpotFindingSettings &spot_finding_settings,
                               JFJochReceiverCurrentStatus &current_status,
                               JFJochReceiverPlots &plots,
                               ImageBuffer &image_buffer,
                               ZMQPreviewSocket *zmq_preview_socket = nullptr,
                               ZMQMetadataSocket *zmq_metadata_socket = nullptr,
                               IndexerThreadPool *indexing_thread_pool = nullptr,
                               int64_t downsample = 1,
                               int64_t prepass_images = STILLS_PREPASS_IMAGES);
    ~JFJochReceiverRugnuxStills() override;
};
