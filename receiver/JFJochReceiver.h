// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <mutex>
#include <atomic>
#include <chrono>

#include "../common/DiffractionExperiment.h"
#include "../image_analysis/spot_finding/SpotFindingSettings.h"
#include "JFJochReceiverOutput.h"
#include "../common/ImageBuffer.h"
#include "../image_pusher/ImagePusher.h"
#include "../preview/ZMQPreviewSocket.h"
#include "../preview/ZMQMetadataSocket.h"
#include "../common/JFJochReceiverPlots.h"
#include "LossyFilter.h"
#include "../common/MovingAverage.h"
#include "../common/ScanResultGenerator.h"

class IndexAndRefine;

// The broker's spot-finding settings in the stored units of the images, units_per_quantum of them to a photon or
// electron: the photon count threshold, given in photons, as the FPGA and the spot finders on the host apply it,
// and the units per photon for the adaptive threshold's noise model
SpotFindingSettings InStoredUnits(SpotFindingSettings settings, float units_per_quantum);

class JFJochReceiver {
protected:
    Logger &logger;

    DiffractionExperiment experiment;

    SpotFindingSettings spot_finding_settings;
    std::mutex spot_finding_settings_mutex;
    // The broker's settings, in the stored units of the images (InStoredUnits)
    SpotFindingSettings GetSpotFindingSettings();
    // Stored units per photon or electron of the images: a JUNGFRAU's converted at an energy per count other
    // than the beam's leave several per particle (RugnuxJungfrauGain); one otherwise
    float units_per_quantum = 1.0f;

    std::atomic<bool> writer_queue_full{false};
    std::atomic<bool> cancelled{false};
    bool push_images_to_writer;

    std::atomic<size_t> compressed_size{0};
    std::atomic<uint64_t> uncompressed_size{0};
    std::atomic<size_t> images_sent{0};
    std::atomic<size_t> images_collected{0};
    std::atomic<double> collection_efficiency_sum{0.0}; // a partial image counts as its fraction; a stream without the key counts each as whole
    std::atomic<size_t> images_skipped{0};

    std::chrono::time_point<std::chrono::system_clock> start_time;
    std::chrono::time_point<std::chrono::system_clock> end_time;

    // After END, how long the image pusher may take to return every image buffer it still holds
    constexpr static auto SendFinalizeTimeout = std::chrono::seconds(30);

    int64_t max_image_number_sent = 0;
    std::mutex max_image_number_sent_mutex;
    void UpdateMaxImageSent(int64_t image_number);

    int64_t max_image_number_received = 0;
    std::mutex max_image_number_received_mutex;
    void UpdateMaxImageReceived(int64_t image_number);

    ImageBuffer &image_buffer;
    ImagePusher &image_pusher;

    ZMQPreviewSocket *zmq_preview_socket;
    ZMQMetadataSocket *zmq_metadata_socket;

    JFJochReceiverCurrentStatus &current_status;
    JFJochReceiverPlots &plots;

    ScanResultGenerator scan_result;

    LossyFilter serialmx_filter;

    MovingAverage saturated_pixels{1000};
    MovingAverage error_pixels{1000};
    MovingAverage roi_beam_npixel{1000};
    MovingAverage roi_beam_sum{1000};

    std::vector<std::unique_ptr<ADUHistogram>> adu_histogram_module;
    PixelMask pixel_mask;

    std::unique_ptr<AzimuthalIntegrationMapping> az_int_mapping;

    std::optional<uint64_t> max_delay;
    std::mutex max_delay_mutex;

    std::string writer_error;

    void UpdateMaxDelay(uint64_t delay);
    JFJochReceiverStatus GetStatus() const;
    // The start message of this collection, stating that experiment, mask and azimuthal mapping.
    StartMessage MakeStartMessage(const DiffractionExperiment &experiment, const PixelMask &mask,
                                  const AzimuthalIntegrationMapping &mapping);
    void SendStartMessage();
    void SendStartMessage(StartMessage message);
    void SendEndMessage();
    void SaveStartMessageToImageBuffer(const StartMessage &msg);

    static bool SerializeImageOrDrop(CBORStream2Serializer &serializer, DataMessage &msg,
                                     ZeroCopyReturnValue &loc, size_t slot_size, Logger &logger);
    void CountImage(const DataMessage &message);
    // What the receiver states about an image from a stream
    void StampImage(DataMessage &message, size_t fifo_delay);
    void AddToAverages(const DataMessage &message);
    // Serializes into the slot and sends it on; false if there is no slot or the image does not fit
    bool ForwardImage(DataMessage &message, ZeroCopyReturnValue *loc);

    // The last word on the end message: a receiver with an analysis of its own fills in what it found
    virtual void AddToEndMessage(EndMessage &message) {}
    // For the receivers that index: the consensus cell, and how often the indexer failed
    void AddIndexingToEndMessage(EndMessage &message, const IndexAndRefine &indexer);
    virtual uint64_t GetImagesDropped() const { return 0; }
    virtual void Cancel(const JFJochException &e);
public:
    JFJochReceiver(const DiffractionExperiment& experiment,
                   ImageBuffer &image_buffer,
                   ImagePusher &image_pusher,
                   JFJochReceiverCurrentStatus &current_status,
                   JFJochReceiverPlots &plots,
                   const SpotFindingSettings &spot_finding_settings,
                   Logger &logger,
                   const PixelMask &pixel_mask,
                   ZMQPreviewSocket *zmq_preview_socket = nullptr,
                   ZMQMetadataSocket *zmq_metadata_socket = nullptr);
    virtual ~JFJochReceiver();

    virtual void StopReceiver() = 0;

    virtual float GetEfficiency() const = 0;
    virtual void Cancel(bool silent);
    virtual float GetProgress() const = 0;

    virtual void SetSpotFindingSettings(const SpotFindingSettings &spot_finding_settings);

    virtual JFJochReceiverOutput GetFinalStatistics() const;
};



