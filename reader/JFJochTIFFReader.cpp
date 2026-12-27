// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "JFJochTIFFReader.h"

#include <cstring>
#include <fstream>
#include <iterator>

#include "../common/JFJochException.h"
#include "../preview/JFJochTIFF.h"

bool JFJochTIFFReader::CanRead(const std::string &path) {
    std::ifstream f(path, std::ios::binary);
    char magic[4] = {};
    f.read(magic, 4);
    return f && (std::memcmp(magic, "II*\0", 4) == 0 || std::memcmp(magic, "MM\0*", 4) == 0);
}

void JFJochTIFFReader::ReadFile(const std::string &path) {
    std::ifstream f(path, std::ios::binary);
    const std::string content((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    image_ = ReadTIFF(content, pixels_);
    if (image_.GetMode() == CompressedImageMode::Float16 || image_.GetMode() == CompressedImageMode::Float32
        || image_.GetMode() == CompressedImageMode::Float64)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              path + " is a floating-point TIFF; only integer images can be shown");

    auto dataset = std::make_shared<JFJochReaderDataset>();
    dataset->experiment = default_experiment;
    dataset->experiment.Detector(DetDECTRIS(static_cast<int64_t>(image_.GetWidth()),
                                            static_cast<int64_t>(image_.GetHeight()), "TIFF", {}));
    dataset->experiment.ImagesPerTrigger(1);
    dataset->pixel_mask = std::make_shared<const PixelMask>(image_.GetWidth(), image_.GetHeight());
    SetStartMessage(dataset);
}

uint64_t JFJochTIFFReader::GetNumberOfImages() const {
    return pixels_.empty() ? 0 : 1;
}

void JFJochTIFFReader::Close() {
    pixels_.clear();
    image_ = CompressedImage();
}

bool JFJochTIFFReader::LoadImage_i(std::shared_ptr<JFJochReaderDataset> &dataset,
                                   DataMessage &message,
                                   std::vector<uint8_t> &buffer,
                                   int64_t image_number,
                                   bool update_dataset) {
    (void) update_dataset;
    if (!dataset || image_number != 0 || pixels_.empty())
        return false;
    buffer = pixels_;
    message.image = CompressedImage(buffer, image_.GetWidth(), image_.GetHeight(), image_.GetMode());
    message.number = 0;
    return true;
}

bool JFJochTIFFReader::ReadRawImage(int64_t image_number, JFJochReaderRawImage &image) {
    if (image_number != 0 || pixels_.empty())
        return false;
    image.image_buffer.assign(pixels_.begin(), pixels_.end());
    image.image = CompressedImage(image.image_buffer.data(), image.image_buffer.size(),
                                  image_.GetWidth(), image_.GetHeight(), image_.GetMode(),
                                  CompressionAlgorithm::NO_COMPRESSION);
    return true;
}

std::vector<SpotToSave> JFJochTIFFReader::ReadSpots(int64_t) const {
    return {};   // a plain TIFF stores no analysis results
}
