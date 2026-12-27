// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <thread>
#include <deque>
#include <atomic>

#include "FPGAAcquisitionDevice.h"

// Behavioural mock of the FPGA card, for tests and for the broker without hardware. The card is a black
// box: the mock computes nothing (no conversion, summation, spot finding, integration or ROI), it
// reproduces what the host sees of the card - which module is written to which host buffer and when, the
// order of completions, packet counts and masks, frames that are missing or late, summation groups,
// counters, the end of the data collection, cancel and the internal frame generator with its refusals.
//
// The packets are given with CreateJFPacket() etc., or come from the internal frame generator; their
// pixel content is ignored. What the card writes for a module - pixels, spot finder, integration, ADU
// histogram, ROI and pixel statistics - is given ready-made with SetOutput(): the module written for
// frame (after summation) F and module M is the output set for image F % (number of images set) and M.
// Without one, the pixels are the frame the internal generator sent for it (as loaded with
// SetInternalGeneratorFrame(), 16-bit, not reordered), or zeros for a packet made by a test, and every
// result is zero. The header part of ModuleStatistics (frame number, timestamp, pulse ID, exposure time,
// debug, detector type, module number, packet count and mask) is filled by the mock from the packets.
//
// Any number of these devices can run at the same time.
class MockAcquisitionDevice : public FPGAAcquisitionDevice {
    struct alignas(4096) FrameBuffer { uint8_t data[FPGA_BUFFER_LOCATION_SIZE]; };
    std::vector<std::unique_ptr<FrameBuffer>> buffers;

    // Header of one UDP packet, as the network cores of the card see it
    struct Packet {
        uint64_t frame_number; // as in the detector header, i.e. counted from one
        uint32_t packet_number;
        uint16_t udp_port;
        uint16_t column;
        uint8_t detector_type;
        uint32_t exptime;
        uint64_t bunchid;
        uint64_t timestamp;
        uint32_t debug;
        bool eth_error;
        bool len_error;
        bool bunchid_packet;
        uint32_t generator_slot; // frame of the internal generator the packet carries, NoGeneratorSlot if none
    };
    static constexpr uint32_t NoGeneratorSlot = UINT32_MAX;

    // axis_completion in fpga/hls/hls_jfjoch.h
    struct ModuleCompletion {
        uint64_t packet_mask[8];
        uint64_t frame_number;
        uint64_t exptime;
        uint64_t timestamp;
        uint64_t bunchid;
        uint32_t debug;
        uint16_t packet_count;
        uint32_t module;
        uint32_t detector_type;
        bool ignore;
        uint32_t generator_slot;
    };

    const uint32_t card_memory_bytes;
    std::vector<std::vector<std::unique_ptr<DeviceOutput>>> outputs;
    // The frames of the internal generator, by slot (module frame of the card memory)
    std::vector<std::vector<uint16_t>> generator_frames;

    std::mutex packets_mutex;
    std::deque<Packet> packets;

    ThreadSafeFIFO<uint32_t> work_requests;
    ThreadSafeFIFO<uint32_t> completions;

    DataCollectionConfig cfg{};
    // The spot finder's registers, as the card holds them
    std::mutex spot_finder_mutex;
    SpotFinderParameters spot_finder_parameters{};

    // save_to_hbm.cpp: module being collected, for each module and frame parity
    std::vector<ModuleCompletion> collected_modules;

    // frame_summation_reorder_compl.cpp and frame_summation.cpp
    std::vector<ModuleCompletion> summation_completions;
    std::vector<std::vector<bool>> summation_mask;
    std::vector<uint32_t> summation_count;
    std::vector<uint64_t> summation_frame_prefix;
    uint32_t frames_in_group = 0;
    ModuleCompletion group_completion{};

    // host_writer.cpp
    uint32_t handle_to_complete = HANDLE_START;

    std::thread action_thread;
    std::future<void> frame_generator_future;
    std::atomic<bool> cancel = false;
    std::atomic<bool> stop_frame_generator = false;
    std::atomic<int> frame_generator_result = 0;
    std::atomic<bool> idle = true;

    uint32_t run_counter = 0;
    std::atomic<uint64_t> current_pulse_id = UINT64_MAX;
    std::atomic<uint64_t> udp_packets = 0;
    std::atomic<uint64_t> sls_packets = 0;
    std::atomic<uint64_t> stalls_host = 0;

    void HW_ReadActionRegister(DataCollectionConfig *job) override;
    void HW_WriteActionRegister(const DataCollectionConfig *job) override;
    void FPGA_StartAction(const DiffractionExperiment &experiment) override;
    void FPGA_EndAction() override;
    bool HW_IsIdle() const override;
    bool HW_ReadMailbox(uint32_t *values) override;
    bool HW_SendWorkRequest(uint32_t handle) override;
    void HW_LoadCalibration(const LoadCalibrationConfig &config) override;
    void HW_SetSpotFinderParameters(const SpotFinderParameters &params) override;
    void HW_RunInternalGenerator(const FrameGeneratorConfig &config) override;

    void AddPacket(const Packet &packet);
    // frame_generator.cpp: its return code, 0 when it ran
    int FrameGenerator(FrameGeneratorConfig config);

    void DataCollectionThread();
    bool ReceivePacket(const Packet &packet);
    void SendCompletion(const ModuleCompletion &c);
    void SendSummationGroup(uint32_t module);
    void LoadModule(const ModuleCompletion &c);
    void WriteToHost(const ModuleCompletion &c);
    void EndDataCollection();
public:
    // Memory of one HBM interface, as the HLS simulation had it: 64 module frames for the internal generator
    static constexpr uint32_t DefaultCardMemoryBytes = 32 * 1024 * 1024;

    MockAcquisitionDevice(uint16_t data_stream, size_t in_frame_buffer_size_modules,
                          uint32_t card_memory_bytes = DefaultCardMemoryBytes);
    ~MockAcquisitionDevice() override;

    void SetOutput(uint64_t image, uint32_t module_number, const DeviceOutput &output);
    // Read back, as JungfraujochDevice::GetSpotFinderParameters reads the card's registers
    SpotFinderParameters GetSpotFinderParameters();

    void CreateJFPacket(const DiffractionExperiment& experiment, uint64_t frame_number, uint32_t eth_packet,
                        uint32_t module_number, const uint16_t *data, int8_t adjust_axis = 0, uint8_t user = 0);
    void CreateJFPackets(const DiffractionExperiment& experiment, uint64_t frame_number_0, uint64_t frames,
                         uint32_t module_number, const uint16_t *data);
    void CreateEIGERPacket(const DiffractionExperiment& experiment, uint64_t frame_number, uint32_t eth_packet,
                           uint32_t module_number, uint32_t col, uint32_t row,
                           const uint16_t *data);
    void CreateXfelBunchIDPacket(double bunchid, uint32_t event_code);
    void CreateFinalPacket(const DiffractionExperiment& experiment);
    DataCollectionStatus GetDataCollectionStatus() const override;
    void Cancel() override;
    DeviceStatus GetDeviceStatus() const override;
};
