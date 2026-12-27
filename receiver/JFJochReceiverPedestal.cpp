// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "JFJochReceiverPedestal.h"

JFJochReceiverPedestal::JFJochReceiverPedestal(const DiffractionExperiment &in_experiment,
                                               const PixelMask &in_pixel_mask,
                                               AcquisitionDeviceGroup &in_aq_device,
                                               ImagePusher &in_image_sender,
                                               Logger &in_logger,
                                               const SpotFindingSettings &in_spot_finding_settings,
                                               JFJochReceiverCurrentStatus &in_current_status,
                                               JFJochReceiverPlots &in_plots,
                                               ImageBuffer &in_send_buf_ctrl)
    : JFJochReceiver(in_experiment,
                     in_send_buf_ctrl,
                     in_image_sender,
                     in_current_status,
                     in_plots,
                     in_spot_finding_settings,
                     in_logger,
                     in_pixel_mask),
      acquisition_device(in_aq_device),
      ndatastreams(experiment.GetDataStreamsNum()),
      pedestal_nthreads((experiment.GetStorageCellNumber() > 2) ? 1 : 4),
      data_acquisition_ready(ndatastreams) {
    image_buffer.StartMeasurement(experiment);

    if (acquisition_device.size() < ndatastreams)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Number of acquisition devices has to match data streams");

    expected_packets_per_image = 0;
    for (int d = 0; d < ndatastreams; d++) {
        acquisition_device[d].PrepareAction(experiment);
        expected_packets_per_image += acquisition_device[d].Counters().GetExpectedPacketsPerImage();

        logger.Debug("Acquisition device {} prepared", d);
    }

    logger.Debug("Data acquisition devices ready");

    switch (experiment.GetDetectorMode()) {
        case DetectorMode::PedestalG1:
            only_2nd_sc_pedestal = !experiment.IsFixedGainG1() && (experiment.GetStorageCellNumber() == 2);
            break;
        case DetectorMode::PedestalG2:
            only_2nd_sc_pedestal = (experiment.GetStorageCellNumber() == 2);
            break;
        default:
            only_2nd_sc_pedestal = false;
            break;
    }

    int64_t pedestal_count = (only_2nd_sc_pedestal)
                                 ? experiment.GetModulesNum()
                                 : experiment.GetModulesNum() * experiment.GetStorageCellNumber();
    for (int i = 0; i < pedestal_count; i++)
        pedestal.emplace_back(std::make_unique<JFPedestalCalc>(experiment));

    for (int s = 0; s < experiment.GetStorageCellNumber(); s++) {
        bool ignore = only_2nd_sc_pedestal && (s == 0);
        for (int d = 0; d < ndatastreams; d++)
            for (int m = 0; m < experiment.GetModulesNum(d); m++)
                for (int n = 0; n < pedestal_nthreads; n++)
                    pedestal_futures.emplace_back(std::async(std::launch::async,
                                                             &JFJochReceiverPedestal::MeasurePedestalThread,
                                                             this, d, m, s, n, ignore));
    }
    logger.Debug("Pedestal threads ready ({} threads/module*SC)", pedestal_nthreads);

    for (int d = 0; d < ndatastreams; d++)
        data_acquisition_futures.emplace_back(std::async(std::launch::async, &JFJochReceiverPedestal::AcquireThread,
                                                         this, d));

    data_acquisition_ready.wait();
    start_time = std::chrono::system_clock::now();
    measurement = std::async(std::launch::async, &JFJochReceiverPedestal::FinalizeMeasurement, this);
    logger.Info("Receiving data started");
}

void JFJochReceiverPedestal::AcquireThread(uint16_t data_stream) {
    try {
        acquisition_device[data_stream].InitializeEmptyPixelMask(experiment);
        logger.Debug("Device thread {} start action", data_stream);
        acquisition_device[data_stream].StartAction(experiment);
    } catch (const JFJochException &e) {
        Cancel(e);
        data_acquisition_ready.count_down();
        logger.ErrorException(e);
        logger.Warning("Device thread {} done due to an error", data_stream);
        return;
    }

    data_acquisition_ready.count_down();

    try {
        logger.Debug("Device thread {} wait for action complete", data_stream);
        acquisition_device[data_stream].WaitForActionComplete();
    } catch (const JFJochException &e) {
        logger.ErrorException(e);
        Cancel(e);
        logger.ErrorException(e);
        logger.Warning("Device thread {} done due to an error", data_stream);
        return;
    }
    logger.Debug("Device thread {} done", data_stream);
}

void JFJochReceiverPedestal::MeasurePedestalThread(uint16_t data_stream, uint16_t module_number, uint16_t storage_cell,
                                                   uint32_t threadid, bool ignore) {
    JFPedestalCalc pedestal_calc(experiment);

    uint64_t starting_frame = storage_cell + threadid * experiment.GetStorageCellNumber();
    uint64_t frame_stride = experiment.GetStorageCellNumber() * pedestal_nthreads;
    uint32_t storage_cell_header = UINT32_MAX;

    try {
        for (size_t frame = starting_frame; frame < experiment.GetFrameNum(); frame += frame_stride) {
            // Frame will be processed only if one already collects frame+2
            acquisition_device[data_stream].Counters().WaitForFrame(frame + 2, module_number);
            if (acquisition_device[data_stream].Counters().IsFullModuleCollected(frame, module_number) && !ignore) {
                auto output = acquisition_device[data_stream].GetDeviceOutput(frame, module_number);
                // Partial packets will bring more problems, than benefit
                pedestal_calc.AnalyzeImage((uint16_t *) output->pixels);
                storage_cell_header = (output->module_statistics.debug >> 8) & 0xF;
            }
            acquisition_device[data_stream].FrameBufferRelease(frame, module_number);

            UpdateMaxDelay(acquisition_device[data_stream].Counters().CalculateDelay(frame, module_number));
            current_status.SetProgress(GetProgress());
            current_status.SetStatus(GetStatus());
        }

        uint64_t offset = experiment.GetFirstModuleOfDataStream(data_stream) + module_number;
        if (!only_2nd_sc_pedestal)
            offset += experiment.GetModulesNum() * storage_cell;

        if (!ignore)
            *pedestal[offset] += pedestal_calc;
    } catch (const JFJochException &e) {
        Cancel(e);
    }
    logger.Debug("Pedestal calculation thread for data stream {} module {} storage cell {} -> header {} done",
                 data_stream, module_number, storage_cell, storage_cell_header);
}

float JFJochReceiverPedestal::GetEfficiency() const {
    uint64_t expected_packets = expected_packets_per_image * experiment.GetFrameNum();
    uint64_t received_packets = 0;

    for (int d = 0; d < ndatastreams; d++) {
        received_packets += acquisition_device[d].Counters().GetTotalPackets();
    }

    if ((expected_packets == received_packets) || (expected_packets == 0))
        return 1.0;
    return received_packets / static_cast<double>(expected_packets);
}

void JFJochReceiverPedestal::Cancel(bool silent) {
    JFJochReceiver::Cancel(silent);

    for (int d = 0; d < ndatastreams; d++)
        acquisition_device[d].Cancel();
}

void JFJochReceiverPedestal::Cancel(const JFJochException &e) {
    JFJochReceiver::Cancel(e);

    for (int d = 0; d < ndatastreams; d++)
        acquisition_device[d].Cancel();
}

float JFJochReceiverPedestal::GetProgress() const {
    int64_t frames = experiment.GetFrameNum();
    if ((frames == 0) || (acquisition_device[0].Counters().IsAcquisitionFinished()))
        return 1.0;

    return static_cast<float>(acquisition_device[0].Counters().GetSlowestFrameNumber()) / static_cast<float>(frames);
}

void JFJochReceiverPedestal::FinalizeMeasurement() {
    for (auto &future: pedestal_futures)
        future.get();

    logger.Debug("All processing threads done");

    current_status.SetProgress(1.0);
    current_status.SetStatus(GetStatus());

    end_time = std::chrono::system_clock::now();

    for (auto &future: data_acquisition_futures)
        future.get();

    logger.Debug("Devices stopped");
    logger.Info("Receiving data done");

    current_status.SetProgress({});
    current_status.SetStatus(GetStatus());
}

void JFJochReceiverPedestal::StopReceiver() {
    if (measurement.valid()) {
        measurement.get();
        logger.Debug("Receiver stopped");
    }
}

JFJochReceiverPedestal::~JFJochReceiverPedestal() {
    try {
        if (measurement.valid())
            measurement.get();
    } catch (const std::exception &e) {
        logger.Error("ReceiverPedestal teardown failed: {}", e.what());
    } catch (...) {
        logger.Error("ReceiverPedestal teardown failed with unknown exception");
    }
}

JFJochReceiverOutput JFJochReceiverPedestal::GetFinalStatistics() const {
    JFJochReceiverOutput ret = JFJochReceiver::GetFinalStatistics();
    for (int d = 0; d < ndatastreams; d++) {
        for (int m = 0; m < acquisition_device[d].Counters().GetModuleNumber(); m++) {
            ret.expected_packets.push_back(acquisition_device[d].Counters().GetTotalExpectedPacketsPerModule());
            ret.received_packets.push_back(acquisition_device[d].Counters().GetTotalPackets(m));
        }
    }

    time_t curr_time = std::chrono::system_clock::to_time_t(start_time);
    for (const auto &pc: pedestal) {
        JFModulePedestal mp;
        if (experiment.GetDetectorMode() == DetectorMode::PedestalG0)
            pc->Export(mp, PEDESTAL_G0_WRONG_GAIN_ALLOWED_COUNT);
        else
            pc->Export(mp);
        mp.SetCollectionTime(curr_time);
        ret.pedestal_result.emplace_back(std::move(mp));
    }
    return ret;
}
