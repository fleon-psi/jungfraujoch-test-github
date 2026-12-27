// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <future>
#include <latch>
#include <map>
#include <string>
#include <vector>

#include "JFJochReceiver.h"
#include "../image_puller/ImagePuller.h"

// A collection from an ImagePuller; the most-derived class starts the threads last and joins them first thing
class JFJochReceiverStream : public JFJochReceiver {
protected:
    using JFJochReceiver::Cancel;

    ImagePuller &image_puller;
    std::atomic<bool> end_message_received{false};

    // A silent cancel: the detector reads back idle. Images still being processed go on.
    std::atomic<bool> detector_finished{false};

    // How long a start message may still be in flight after the detector reported it had finished
    constexpr static auto StartMessageGrace = std::chrono::seconds(5);
    // How long the stream may be silent after the detector reported it had finished, before the end message is taken as lost
    constexpr static auto EndMessageGrace = std::chrono::seconds(10);
    // The later of the last message taken from the puller and the detector finishing
    std::atomic<std::chrono::steady_clock::time_point> last_message{};
    std::atomic<bool> end_message_lost{false};

    const int64_t nthreads;
    std::latch measurement_started;
private:
    std::latch images_started;
    std::vector<std::future<void>> image_futures;
    std::future<void> measurement;
    std::map<std::string, std::vector<uint64_t>> end_adu_histogram;

    void JoinFuture(std::future<void> &future);
    void MeasurementThread();
protected:
    void StartThreads();
    void JoinThreads();
    void WaitForImages();                     // what an image thread does before it takes images
    void PollImages(uint32_t id);             // the rest of an image thread, until the end message
    void CheckIfImagesSent();                 // throws if the pusher did not return every image buffer it held
    void WriterFinalize();

    virtual void ImageThread(uint32_t id);
    virtual void OnStart(std::chrono::steady_clock::time_point received);
    virtual void OnImage(uint32_t id, DataMessage &message, std::chrono::steady_clock::time_point received) = 0;
    virtual void FinishCollection();          // all images are in: end message, writer, status
    virtual int64_t ExpectedImages() const;
    virtual void Cut(const std::string &reason) {}   // the analysis that goes on after the images, if there is one

    void AddToEndMessage(EndMessage &message) override;
public:
    // Takes what the detector's start message decides into the experiment.
    static void ApplyStartMessage(DiffractionExperiment &experiment, const StartMessage &message);

    JFJochReceiverStream(const DiffractionExperiment &experiment,
                         const PixelMask &pixel_mask,
                         ImagePuller &image_puller,
                         ImagePusher &image_pusher,
                         Logger &logger,
                         int64_t nthreads,
                         const SpotFindingSettings &spot_finding_settings,
                         JFJochReceiverCurrentStatus &current_status,
                         JFJochReceiverPlots &plots,
                         ImageBuffer &image_buffer,
                         ZMQPreviewSocket *zmq_preview_socket = nullptr,
                         ZMQMetadataSocket *zmq_metadata_socket = nullptr);

    void StopReceiver() override;
    void Cancel(bool silent) override;

    float GetEfficiency() const override;
    float GetProgress() const override;
};
