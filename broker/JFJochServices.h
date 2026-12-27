// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <shared_mutex>
#include "../common/DiffractionExperiment.h"
#include "../jungfrau/JFCalibration.h"
#include "../common/Logger.h"
#include "../receiver/JFJochReceiverService.h"
#include "../detector_control/DetectorWrapper.h"

struct JFJochServicesOutput {
    JFJochReceiverOutput receiver_output;
};

struct RugnuxLiveSettings {
    bool enable = false;
    int64_t reserved_cpus = 4;
    double deadline_s = 60;   // the analysis is cut this long after the last image (0 = never)
    bool refine_solvent = false;   // the refinement of a placed model builds the solvent (rugnux --refine-solvent)
    bool force_still = false;      // rotation collections are processed as stills (rugnux --force-still)
    int64_t stills_downsample = 1; // serial collections: 1 of every this many images analysed on average
    int64_t stills_prepass_images = STILLS_PREPASS_IMAGES;   // serial collections: the first images the pre-pass looks at
    std::shared_ptr<const RugnuxModel> model;   // null = no model
    int64_t model_size_bytes = 0;                // as uploaded
};

class JFJochServices {
    mutable std::shared_timed_mutex detector_mutex;

    JFJochReceiverService *receiver = nullptr;
    std::unique_ptr<DetectorWrapper> detector;
    std::shared_ptr<ZMQImagePuller> image_puller;

    std::atomic<bool> cannot_stop_detector = false;

    RugnuxLiveSettings rugnux;
    Logger &logger;
public:
    explicit JFJochServices(Logger &in_logger);
    void On(DiffractionExperiment& experiment);
    void Off();
    void ConfigureDetector(const DiffractionExperiment& experiment);
    // Refuse a run the writer could not write, while refusing it is still free: this runs before
    // the receiver is created and before the detector is armed, so a rejected run leaves nothing
    // to tear down. Does nothing for transports without a back-channel (ZeroMQ).
    void Preflight(const DiffractionExperiment& experiment);
    void Start(const DiffractionExperiment& experiment,
               const PixelMask &pixel_mask,
               const JFCalibration *calibration = nullptr);
    JFJochServicesOutput Stop();
    void Cancel();
    void Trigger();

    void LoadInternalGeneratorImage(const DiffractionExperiment &experiment,
                                    const std::vector<uint16_t> &image,
                                    uint64_t image_number);
    std::optional<JFJochReceiverStatus> GetReceiverStatus() const;
    std::optional<float> GetReceiverProgress() const;
    MultiLinePlot GetPlots(const PlotRequest &request);
    void GetPlotRaw(std::vector<float> &v, PlotType type, const std::string &roi);

    void SetSpotFindingSettings(const SpotFindingSettings &settings);
    JFJochServices& Receiver(JFJochReceiverService *input);

    std::optional<DetectorStatus> GetDetectorStatus() const;

    std::string GetPreviewJPEG(const PreviewImageSettings &settings, int64_t image_number) const;
    std::string GetPreviewTIFF(int64_t image_number) const;

    void GetXFELPulseID(std::vector<uint64_t> &v) const;
    void GetXFELEventCode(std::vector<uint64_t> &v) const;

    std::vector<DeviceStatus> GetDeviceStatus() const;

    void SetPreviewSocketSettings(const ZMQPreviewSettings &input);
    ZMQPreviewSettings GetPreviewSocketSettings();

    void SetMetadataSocketSettings(const ZMQMetadataSettings &input);
    ZMQMetadataSettings GetMetadataSocketSettings();

    void GetStartMessageFromBuffer(std::vector<uint8_t> &v);
    bool GetImageFromBuffer(std::vector<uint8_t> &v, int64_t image_number = -1);
    ImageBufferStatus GetImageBufferStatus() const;
    void ClearImageBuffer() const;
    void ClearResults() const;
    void ClearRugnuxStatus() const;   // previous run's status, plots, live rugnux status and buffered images

    void LoadDetectorPixelMask(PixelMask &mask);

    void SetupIndexing(const IndexingSettings& input);

    void SetRugnuxLive(const RugnuxLiveSettings &input);
    RugnuxLiveSettings GetRugnuxLive() const;
    // The model is kept in memory, parsed, for every following collection; nullptr removes it
    void SetRugnuxModel(std::shared_ptr<const RugnuxModel> model, int64_t size_bytes);
    RugnuxLiveSnapshot GetRugnuxStatus() const;

    ImagePusherStatus GetImagePusherStatus() const;
};

