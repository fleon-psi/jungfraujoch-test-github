// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// The host side of the card - FPGAAcquisitionDevice and its AcquisitionCounters - on the mock of the card: what
// arrived, where it went, delays, the end of the data collection. The card itself is compared with the mock in
// MockAcquisitionDeviceTest.cpp.

#include <map>
#include <catch2/catch_all.hpp>

#include "../acquisition_device/MockAcquisitionDevice.h"

TEST_CASE("FPGAAcquisitionDevice_InternalPacketGenerator", "[FPGAAcquisitionDevice]") {
    const uint16_t nmodules = 4;
    DiffractionExperiment x(DetJF(nmodules));
    x.Raw();
    x.UseInternalPacketGenerator(true).ImagesPerTrigger(4).PedestalG0Frames(0);

    MockAcquisitionDevice test(0, 64);
    REQUIRE_NOTHROW(test.StartAction(x));
    REQUIRE_NOTHROW(test.WaitForActionComplete());

    REQUIRE(test.GetBytesReceived() == 128 * nmodules * 4 * JUNGFRAU_PACKET_SIZE_BYTES);
    for (int image = 0; image < 4; image++) {
        for (int m = 0; m < nmodules; m++) {
            const auto &stats = test.GetDeviceOutput(image, m)->module_statistics;
            CHECK(stats.frame_number == image);
            CHECK(stats.module_number == m);
            CHECK(stats.timestamp == INT_PKT_GEN_EXPTTIME * image);
            CHECK(stats.pulse_id == INT_PKT_GEN_BUNCHID + image);
            CHECK(stats.exptime == INT_PKT_GEN_EXPTTIME);
            CHECK(stats.detector_type == SLS_DETECTOR_TYPE_JUNGFRAU);
        }
    }
    REQUIRE(test.GetExpectedDescriptorsPerModule() == DMA_DESCRIPTORS_PER_MODULE);
}

// Of four data streams, the card of the last one generates only its own module
TEST_CASE("FPGAAcquisitionDevice_InternalPacketGenerator_DataStream", "[FPGAAcquisitionDevice]") {
    const uint16_t nmodules = 4;
    DiffractionExperiment x(DetJF(nmodules));
    x.DataStreams(4);
    x.Raw();
    x.UseInternalPacketGenerator(true).ImagesPerTrigger(4).PedestalG0Frames(0);

    MockAcquisitionDevice test(3, 64);
    REQUIRE_NOTHROW(test.StartAction(x));
    REQUIRE_NOTHROW(test.WaitForActionComplete());

    REQUIRE(test.GetBytesReceived() == 128 * 4 * JUNGFRAU_PACKET_SIZE_BYTES);
    for (int image = 0; image < 4; image++)
        REQUIRE(test.Counters().IsFullModuleCollected(image, 0));
}

// Module 0 runs on, module 1 stops after 3 frames, modules 2 and 3 never come: the slowest frame moves on once the
// fastest module is far enough ahead
TEST_CASE("FPGAAcquisitionDevice_MissingModules", "[FPGAAcquisitionDevice]") {
    const uint16_t nmodules = 4;
    const uint64_t nframes = AcquisitionCounters::ThresholdFramesLost + 5;

    DiffractionExperiment x(DetJF(nmodules));
    x.Raw();
    x.PedestalG0Frames(0).ImagesPerTrigger(nframes).NumTriggers(1);

    MockAcquisitionDevice test(0, nframes + 2);
    test.CreateJFPackets(x, 1, nframes, 0, nullptr);
    test.CreateJFPackets(x, 1, 3, 1, nullptr);
    test.CreateFinalPacket(x);
    REQUIRE_NOTHROW(test.StartAction(x));
    REQUIRE_NOTHROW(test.WaitForActionComplete());

    REQUIRE(test.Counters().GetSlowestFrameNumber() == 5 - 1);
    REQUIRE(test.Counters().GetBufferHandle(0, 0) != AcquisitionCounters::HandleNotFound);
    REQUIRE(test.Counters().GetBufferHandle(0, 1) == AcquisitionCounters::HandleNotFound);
    REQUIRE(test.Counters().GetBufferHandle(0, 2) == AcquisitionCounters::HandleNotFound);
    REQUIRE(test.GetBytesReceived() == nframes * 128 * JUNGFRAU_PACKET_SIZE_BYTES);
}

TEST_CASE("FPGAAcquisitionDevice_Delay", "[FPGAAcquisitionDevice]") {
    const uint16_t nmodules = 4;
    DiffractionExperiment x(DetJF(nmodules));
    x.Raw();
    x.PedestalG0Frames(0).ImagesPerTrigger(3).NumTriggers(1);

    MockAcquisitionDevice test(0, 64);
    for (int f = 1; f <= 3; f++)
        for (int m = 0; m < nmodules; m++)
            test.CreateJFPacket(x, f, 0, m, nullptr);
    test.CreateFinalPacket(x);

    REQUIRE_NOTHROW(test.StartAction(x));
    REQUIRE_NOTHROW(test.WaitForActionComplete());

    REQUIRE(test.Counters().CalculateDelay(0) == 2);
    REQUIRE(test.Counters().CalculateDelay(0, 0) == 2);
    REQUIRE(test.Counters().CalculateDelay(1) == 1);
    REQUIRE(test.Counters().CalculateDelay(1, 0) == 1);
    REQUIRE(test.Counters().CalculateDelay(2) == 0);
    REQUIRE(test.Counters().CalculateDelay(2, 0) == 0);
}

// A single packet of one module: that module of that frame is there, nothing else is
TEST_CASE("FPGAAcquisitionDevice_LostFrame", "[FPGAAcquisitionDevice]") {
    const uint16_t nmodules = 4;
    DiffractionExperiment x(DetJF(nmodules));
    x.Raw();
    x.PedestalG0Frames(0).ImagesPerTrigger(3).NumTriggers(1);

    MockAcquisitionDevice test(0, 64);
    test.CreateJFPacket(x, 1, 0, 0, nullptr);
    test.CreateFinalPacket(x);

    REQUIRE_NOTHROW(test.StartAction(x));
    REQUIRE_NOTHROW(test.WaitForActionComplete());

    REQUIRE(test.GetBytesReceived() == JUNGFRAU_PACKET_SIZE_BYTES);
    REQUIRE_NOTHROW(test.GetDeviceOutput(0, 0));
    REQUIRE(!test.Counters().IsFullModuleCollected(0, 0));
    REQUIRE_THROWS(test.GetDeviceOutput(0, 1));
    REQUIRE_THROWS(test.GetDeviceOutput(1, 0));
    REQUIRE_THROWS(test.GetDeviceOutput(2, 1));
}

TEST_CASE("FPGAAcquisitionDevice_OneFrame", "[FPGAAcquisitionDevice]") {
    const uint16_t nmodules = 4;
    DiffractionExperiment x(DetJF(nmodules));
    x.PedestalG0Frames(0).NumTriggers(1).ImagesPerTrigger(1);

    MockAcquisitionDevice test(0, 64);
    test.CreateJFPackets(x, 1, 1, 0, nullptr);
    test.CreateFinalPacket(x);

    REQUIRE_NOTHROW(test.StartAction(x));
    test.WaitForActionComplete();
    REQUIRE(test.Counters().IsAcquisitionFinished());

    // address properly aligned
    REQUIRE((uint64_t) test.GetDeviceOutput(0, 0)->pixels % 128 == 0);

    REQUIRE(test.Counters().GetSlowestFrameNumber() == 0);
    REQUIRE(test.Counters().GetCurrFrameNumber(0) == 0);
    REQUIRE(test.GetBytesReceived() == 128 * JUNGFRAU_PACKET_SIZE_BYTES);
}

// A frame far past the last one ends the data collection
TEST_CASE("FPGAAcquisitionDevice_DetectLastFrame", "[FPGAAcquisitionDevice]") {
    const uint16_t nmodules = 4;
    DiffractionExperiment x(DetJF(nmodules));
    x.PedestalG0Frames(0).NumTriggers(2).ImagesPerTrigger(5);

    MockAcquisitionDevice test(0, 64);
    REQUIRE_NOTHROW(test.StartAction(x));
    REQUIRE(!test.Counters().IsAcquisitionFinished());

    test.CreateJFPacket(x, 15, 0, 0, nullptr);
    test.WaitForActionComplete();
    REQUIRE(test.Counters().IsAcquisitionFinished());
}

TEST_CASE("FPGAAcquisitionDevice_BunchID", "[FPGAAcquisitionDevice]") {
    const uint64_t bunchid = 0xAAAAAAAA87345600;
    DiffractionExperiment x(DetJF(4));
    x.Raw();
    x.PedestalG0Frames(0).ImagesPerTrigger(3).NumTriggers(1);

    MockAcquisitionDevice test(0, 64);
    test.CreateXfelBunchIDPacket(bunchid, 0);
    test.CreateFinalPacket(x);

    REQUIRE_NOTHROW(test.StartAction(x));
    REQUIRE_NOTHROW(test.WaitForActionComplete());

    REQUIRE(test.GetBytesReceived() == 0);
    REQUIRE(test.GetDataCollectionStatus().current_pulseid == bunchid);
}

TEST_CASE("FPGAAcquisitionDevice_InternalGeneratorMemory", "[FPGAAcquisitionDevice]") {
    // 64 module frames in the card memory; the generator takes 63 at most
    DiffractionExperiment x(DetJF(2));
    x.UseInternalPacketGenerator(true).ImagesPerTrigger(1).NumTriggers(1);
    MockAcquisitionDevice test(0, 64);

    x.InternalPacketGeneratorImages(31);
    REQUIRE_NOTHROW(test.PrepareAction(x));

    x.InternalPacketGeneratorImages(32);
    REQUIRE_THROWS(test.PrepareAction(x));

    std::vector<uint16_t> frame(RAW_MODULE_SIZE);
    REQUIRE_NOTHROW(test.SetInternalGeneratorFrame(frame.data(), 62));
    REQUIRE_THROWS(test.SetInternalGeneratorFrame(frame.data(), 63));
}

// The generator's frames are what the card writes when no output was set for a module
TEST_CASE("FPGAAcquisitionDevice_InternalGeneratorFrames", "[FPGAAcquisitionDevice]") {
    const uint16_t nmodules = 2;
    DiffractionExperiment x(DetJF(nmodules));
    x.Raw();
    x.UseInternalPacketGenerator(true).InternalPacketGeneratorImages(2).ImagesPerTrigger(5).PedestalG0Frames(0);

    MockAcquisitionDevice test(0, 64);
    std::vector<uint16_t> frame(RAW_MODULE_SIZE);
    for (int slot = 0; slot < 4; slot++) {
        std::fill(frame.begin(), frame.end(), 100 + slot);
        test.SetInternalGeneratorFrame(frame.data(), slot);
    }
    REQUIRE_NOTHROW(test.StartAction(x));
    REQUIRE_NOTHROW(test.WaitForActionComplete());

    for (int image = 0; image < 5; image++) {
        for (int m = 0; m < nmodules; m++) {
            const auto pixels = reinterpret_cast<const uint16_t *>(test.GetDeviceOutput(image, m)->pixels);
            CHECK(pixels[0] == 100 + (image % 2) * nmodules + m);
            CHECK(pixels[RAW_MODULE_SIZE - 1] == 100 + (image % 2) * nmodules + m);
        }
    }
}

// Keeps the first pixel of every gain and pedestal map the host loads into the card
class CalibrationRecordingDevice : public MockAcquisitionDevice {
    void HW_LoadCalibration(const LoadCalibrationConfig &config) override {
        const DeviceOutput *input = buffer_device[config.handle];
        const auto &stats = input->module_statistics;
        if (stats.load_calibration_destination <= LOAD_CALIBRATION_DEST_GAIN_G2)
            gain[{stats.load_calibration_destination, stats.module_number}] = *reinterpret_cast<const float *>(input->pixels);
        else if (stats.load_calibration_destination <= LOAD_CALIBRATION_DEST_PEDESTAL_G2)
            pedestal[{stats.load_calibration_destination, stats.module_number}] = input->pixels[0];
    }
public:
    using MockAcquisitionDevice::MockAcquisitionDevice;
    std::map<std::pair<uint32_t, uint32_t>, float> gain;       // by destination and module of the card
    std::map<std::pair<uint32_t, uint32_t>, uint16_t> pedestal;
};

// The card of the second data stream gets the gain and the pedestal of its own modules, numbered from zero
TEST_CASE("FPGAAcquisitionDevice_Calibration_DataStream", "[FPGAAcquisitionDevice]") {
    const uint16_t nmodules = 4;
    DiffractionExperiment x(DetJF(nmodules));
    x.DataStreams(2);

    JFCalibration calib(x);
    for (int m = 0; m < nmodules; m++) {
        // Gain of module m: 1 / (m + 1) in G0, 1 / (m + 11) in G1, 1 / (m + 21) in G2, so 1/gain is a whole number
        std::vector<double> gain(3 * RAW_MODULE_SIZE);
        for (int g = 0; g < 3; g++)
            std::fill_n(gain.begin() + g * RAW_MODULE_SIZE, RAW_MODULE_SIZE, 1.0 / (m + 1 + 10 * g));
        calib.GainCalibration(m) = JFModuleGainCalibration(gain);
        for (int g = 0; g < 3; g++)
            calib.Pedestal(m, g, 0) = JFModulePedestal(1000 * (g + 1) + m);
    }

    for (int stream = 0; stream < 2; stream++) {
        CalibrationRecordingDevice test(stream, 64);
        REQUIRE_NOTHROW(test.InitializeCalibration(x, calib));

        REQUIRE(test.gain.size() == 3 * 2);
        REQUIRE(test.pedestal.size() == 3 * 2);
        for (int m = 0; m < 2; m++) {
            const int module_abs = x.GetFirstModuleOfDataStream(stream) + m;
            CHECK(test.gain[{LOAD_CALIBRATION_DEST_GAIN_G0, m}] == module_abs + 1);
            CHECK(test.gain[{LOAD_CALIBRATION_DEST_GAIN_G1, m}] == module_abs + 11);
            CHECK(test.gain[{LOAD_CALIBRATION_DEST_GAIN_G2, m}] == module_abs + 21);
            CHECK(test.pedestal[{LOAD_CALIBRATION_DEST_PEDESTAL_G0, m}] == 1000 + module_abs);
            CHECK(test.pedestal[{LOAD_CALIBRATION_DEST_PEDESTAL_G1, m}] == 2000 + module_abs);
            CHECK(test.pedestal[{LOAD_CALIBRATION_DEST_PEDESTAL_G2, m}] == 3000 + module_abs);
        }
    }
}
