// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "../common/DiffractionExperiment.h"
#include "JFJochCompressor.h"
#include "../common/JFJochMessages.h"
#include "../fpga/pcie_driver/jfjoch_fpga.h"

class FrameTransformation {
    const DiffractionExperiment& experiment;
    JFJochBitShuffleCompressor compressor;

    std::vector<char> precompression_buffer;
    std::vector<char> compressed_buffer;
    std::vector<char> err_value;

    const size_t pixel_depth;
    const CompressedImageMode image_mode;
public:
    explicit FrameTransformation(const DiffractionExperiment &experiment);
    void ProcessModule(const DeviceOutput *output, int data_stream);
    void ProcessModule(const void *input, uint16_t module_number, int data_stream);
    void FillNotCollectedModule(uint16_t module_number, int data_stream);
    // Allocates and writes the buffer GetCompressedImage() compresses into, so its pages are not first touched there
    void ReserveCompressedBuffer();
    CompressedImage GetCompressedImage();
    // Throws CompressionBufferTooSmallException if the image does not fit output_size.
    size_t CompressImage(void *output, size_t output_size);
    const void *GetImage() const;
};
