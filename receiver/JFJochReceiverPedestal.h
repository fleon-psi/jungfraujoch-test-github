// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <future>
#include <latch>
#include <memory>
#include <vector>

#include "JFJochReceiver.h"
#include "../acquisition_device/AcquisitionDeviceGroup.h"
#include "../jungfrau/JFPedestalCalc.h"

// A pedestal run: raw frames from the devices go into JFPedestalCalc; no image buffer slots, nothing goes out on any socket
class JFJochReceiverPedestal : public JFJochReceiver {
    std::vector<std::unique_ptr<JFPedestalCalc>> pedestal;

    std::vector<std::future<void>> pedestal_futures;
    std::vector<std::future<void>> data_acquisition_futures;

    std::future<void> measurement;

    AcquisitionDeviceGroup &acquisition_device;
    uint16_t ndatastreams{0};

    const int64_t pedestal_nthreads;

    int64_t expected_packets_per_image;
    bool only_2nd_sc_pedestal = false; // special mode used for pedestal G1/G2 with storage cells

    std::latch data_acquisition_ready;

    void AcquireThread(uint16_t data_stream);
    void MeasurePedestalThread(uint16_t data_stream,
                               uint16_t module_number,
                               uint16_t storage_cell,
                               uint32_t threadid,
                               bool ignore);
    void Cancel(const JFJochException &e) override;
    void FinalizeMeasurement();
public:
    JFJochReceiverPedestal(const DiffractionExperiment &experiment,
                           const PixelMask &pixel_mask,
                           AcquisitionDeviceGroup &acquisition_devices,
                           ImagePusher &image_pusher,
                           Logger &logger,
                           const SpotFindingSettings &spot_finding_settings,
                           JFJochReceiverCurrentStatus &current_status,
                           JFJochReceiverPlots &plots,
                           ImageBuffer &image_buffer);
    ~JFJochReceiverPedestal() override;
    JFJochReceiverPedestal(const JFJochReceiverPedestal &other) = delete;
    JFJochReceiverPedestal &operator=(const JFJochReceiverPedestal &other) = delete;

    void StopReceiver() override;

    float GetEfficiency() const override;
    void Cancel(bool silent) override;
    float GetProgress() const override;

    JFJochReceiverOutput GetFinalStatistics() const override;
};
