// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>
#include <vector>

#include "JFJochReader.h"

// Shows a plain TIFF - one image, one channel of 8-, 16- or 32-bit integers, such as the pixel mask
// rugnux writes as <prefix>_detector.tiff - as a single picture in the viewer. Only to look at: the
// file states no geometry, so the detector is a generic one of the image's size, with no goniometer
// and nothing masked. A marCCD file is a TIFF too, so this is tried only after the marCCD reader.
class JFJochTIFFReader : public JFJochReader {
    std::vector<uint8_t> pixels_;
    CompressedImage image_;

    bool LoadImage_i(std::shared_ptr<JFJochReaderDataset> &dataset,
                     DataMessage &message,
                     std::vector<uint8_t> &buffer,
                     int64_t image_number,
                     bool update_dataset) override;

public:
    ~JFJochTIFFReader() override = default;

    // True if the file starts with the TIFF signature.
    static bool CanRead(const std::string &path);

    void ReadFile(const std::string &path);

    [[nodiscard]] uint64_t GetNumberOfImages() const override;
    void Close() override;

    bool ReadRawImage(int64_t image_number, JFJochReaderRawImage &image) override;
    [[nodiscard]] std::vector<SpotToSave> ReadSpots(int64_t image) const override;
};
