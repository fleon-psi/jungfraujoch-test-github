// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <future>
#include <memory>
#include <mutex>
#include <optional>
#include <string>

#include "JFJochReceiverStream.h"
#include "RugnuxLiveStatus.h"
#include "../reader/JFJochImageBufferReader.h"
#include "../rugnux/Rugnux.h"

// A rotation collection forwarded to the writer and analysed by rugnux, which reads it back from the image buffer
class JFJochReceiverRugnuxRotation : public JFJochReceiverStream {
    JFJochImageBufferReader reader;

    const int rugnux_nthreads;
    const size_t host_budget;   // what the main run and the probe plan their host memory against
    const std::shared_ptr<const RugnuxModel> model;
    const double deadline_s;   // after the last image, the analysis is cut (0 = never)
    const bool refine_solvent;   // the refinement of the placed model builds the solvent
    RugnuxLiveStatus &live_status;
    std::string skipped_warning;   // why the collection was not analysed, for the broker's status

    mutable std::mutex rugnux_mutex;
    Rugnux *rugnux = nullptr;   // while it runs, for Cut
    Rugnux *probe = nullptr;    // the same for the lattice probe
    std::optional<ProcessResult> rugnux_result;
    std::string rugnux_report;   // its _report.txt, for the writer
    std::promise<void> rugnux_published;   // rugnux_result is in place, or the run has failed (RugnuxThread)
    bool cut = false;

    // rugnux_out is ready once the run's result is in place, rugnux_done once the run is gone as well.
    std::future<void> rugnux_out;
    std::future<void> probe_done;
    std::future<void> rugnux_done;

    void OnStart(std::chrono::steady_clock::time_point received) override;
    void OnImage(uint32_t id, DataMessage &message, std::chrono::steady_clock::time_point received) override;
    void FinishCollection() override;
    // A failure here is the analysis's alone (live status Failed), never the collection's
    void StartRugnux();
    void RugnuxThread();
    void ProbeThread();
    // Stops rugnux where it is, the end message goes out with what it established; reason "deadline" or "cancel"
    void Cut(const std::string &reason) override;
    void AddToEndMessage(EndMessage &message) override;
public:
    JFJochReceiverRugnuxRotation(const DiffractionExperiment &experiment,
                                 const PixelMask &pixel_mask,
                                 ImagePuller &image_puller,
                                 ImagePusher &image_pusher,
                                 Logger &logger,
                                 int64_t forward_nthreads,
                                 int rugnux_nthreads,
                                 std::shared_ptr<const RugnuxModel> model,
                                 double deadline_s,
                                 bool refine_solvent,
                                 RugnuxLiveStatus &live_status,
                                 const SpotFindingSettings &spot_finding_settings,
                                 JFJochReceiverCurrentStatus &current_status,
                                 JFJochReceiverPlots &plots,
                                 ImageBuffer &image_buffer,
                                 ZMQPreviewSocket *zmq_preview_socket = nullptr,
                                 ZMQMetadataSocket *zmq_metadata_socket = nullptr);
    ~JFJochReceiverRugnuxRotation() override;

    JFJochReceiverOutput GetFinalStatistics() const override;
};
