// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "CompressedImage.h"
#include "DetectorSetup.h"
#include "DiffractionExperiment.h"
#include "../jungfrau/JFCalibration.h"

struct PixelMaskStatistics {
    uint32_t user_mask;
    uint32_t noisy_pixel;
    uint32_t error_pixel;
    uint32_t chip_gap_pixel;
    uint32_t total_masked;
    uint32_t module_gap_pixel;
};

class PixelMask {
    std::vector<uint32_t> mask;
    std::vector<uint32_t> raw_mask;
    // One byte per pixel, non-zero where the pixel is masked at all (see BinaryMaskDevice) - the form
    // the GPU image preprocessor uploads - and the checksum the shared device-table cache keys on (CudaSharedTables.h). Both are
    // pure functions of `mask`, and an analysis engine is built per worker per pass, so they are
    // derived here once instead of in every one of those engines.
    std::vector<uint8_t> binary_mask;
    uint64_t binary_mask_checksum = 0;
    // The same flag packed 32 pixels to a word (pixel i is bit i % 32 of word i / 32) - the form the CPU
    // image preprocessor reads, derived here for the same reason.
    std::vector<uint32_t> packed_mask;
    // Packed the same way: the pixels masked only by what a run found on its own frames.
    std::vector<uint32_t> packed_run_mask;

    uint32_t LoadMask(const std::vector<uint32_t>& mask, uint8_t bit);
    // Everything that follows from the mask, recomputed wherever the mask changes.
    void UpdateDerived(const DiffractionExperiment& experiment);
    void UpdateBinaryMask();

    void CalcEdgePixels_i(const DiffractionExperiment& experiment);

public:
    // NXmx bits
    constexpr static const uint8_t ModuleGapPixelBit = 0;
    constexpr static const uint8_t ErrorPixelBit = 1;
    constexpr static const uint8_t NoisyPixelBit = 4;
    constexpr static const uint8_t UserMaskedPixelBit = 8;
    constexpr static const uint8_t BeamStopPixelBit = 9;
    // Found bad on the run's own frames (rugnux pre-scan, HotPixelFinder): lit above its ring on too
    // many frames, or holding the error value on most of them.
    constexpr static const uint8_t HotPixelBit = 10;
    // Outside a CCD's active area, measured on the run's own frames (RugnuxMeasuredGain::constant).
    constexpr static const uint8_t InactivePixelBit = 11;
    constexpr static const uint8_t ChipGapPixelBit = 31;
    constexpr static const uint8_t ModuleEdgePixelBit = 30;
    // What a run determines on its own frames, as against the detector's and the calibration's mask.
    constexpr static const uint32_t RunMaskBits = (1u << BeamStopPixelBit) | (1u << HotPixelBit)
                                                  | (1u << InactivePixelBit);
    // The values of GetBinaryMask(): masked by the device mask, or only by what the run determined.
    constexpr static const uint8_t BinaryMaskDevice = 1;
    constexpr static const uint8_t BinaryMaskRunOnly = 2;

    PixelMask();
    explicit PixelMask(size_t width, size_t height);
    explicit PixelMask(const DiffractionExperiment& experiment);
    explicit PixelMask(const std::vector<uint32_t> &mask);

    void CalcEdgePixels(const DiffractionExperiment& experiment);
    void LoadUserMask(const DiffractionExperiment& experiment, const std::vector<uint32_t>& mask);
    void LoadUserMask(const DiffractionExperiment& experiment, const CompressedImage& image);
    // A mask drawn as an image: every pixel that is not zero is masked (the layouts and types LoadUserMask
    // takes). AddUserMask adds them to the user mask. ReplaceMask makes them the whole mask: a pixel
    // masked before keeps its bits, so a gap stays a gap, any other becomes a user-masked pixel, and the
    // pixels the image leaves at zero are used.
    void AddUserMask(const DiffractionExperiment& experiment, const CompressedImage& image);
    void ReplaceMask(const DiffractionExperiment& experiment, const CompressedImage& image);
    void LoadBeamStopMask(const DiffractionExperiment& experiment, const std::vector<uint32_t>& mask);
    // The beam-stop shadow belongs to the run that found it, not to the dataset, so a mask read back
    // from a file that carries one starts clear. The user mask (bit 8) is deliberately left alone.
    void ClearBeamStopMask(const DiffractionExperiment& experiment);
    void LoadHotPixelMask(const DiffractionExperiment& experiment, const std::vector<uint32_t>& mask);
    // Pixels that record nothing (InactivePixelBit), added to whatever the bit already holds.
    void AddDeadPixelMask(const DiffractionExperiment& experiment, const std::vector<uint32_t>& mask);
    void LoadDECTRISBadPixelMask(const std::vector<uint32_t>& mask);
    void LoadDarkBadPixelMask(const DiffractionExperiment& experiment, const std::vector<uint32_t>& mask);
    void LoadDetectorBadPixelMask(const DiffractionExperiment& experiment, const JFCalibration *calib);

    [[nodiscard]] const std::vector<uint32_t> &GetMaskRaw() const;
    [[nodiscard]] const std::vector<uint32_t> &GetMask(const DiffractionExperiment& experiment) const;
    [[nodiscard]] const std::vector<uint32_t> &GetMask() const;
    [[nodiscard]] const std::vector<uint8_t> &GetBinaryMask() const;
    [[nodiscard]] const std::vector<uint32_t> &GetPackedMask() const;
    [[nodiscard]] const std::vector<uint32_t> &GetPackedRunMask() const;
    [[nodiscard]] uint64_t GetBinaryMaskChecksum() const;

    [[nodiscard]] std::vector<uint32_t> GetUserMask(const DiffractionExperiment& experiment) const;
    [[nodiscard]] std::vector<uint32_t> GetUserMask() const;
    [[nodiscard]] PixelMaskStatistics GetStatistics() const;
};
