// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ImagePusher.h"

void PrepareCBORImage(DataMessage& message,
                      const DiffractionExperiment &experiment,
                      void *image, size_t image_size) {
    message.image = CompressedImage(image, image_size,
                                    experiment.GetXPixelsNum(),
                                    experiment.GetYPixelsNum(),
                                    experiment.GetImageMode(),
                                    experiment.GetCompressionAlgorithm());
}

ImagePusher::ImagePusher()
: serialization_buffer(MESSAGE_SIZE_FOR_START_END),
serializer(serialization_buffer.data(), serialization_buffer.size()) {}

std::string ImagePusher::Finalize() {
    return "";
}

std::string ImagePusher::GetWriterNotificationSocketAddress() const {
    return "";
}

bool ImagePusher::SendImage(ZeroCopyReturnValue &z) {
    const bool accepted = SendImage((uint8_t *) z.GetImage(), z.GetImageSize(), z.GetImageNumber());
    z.release();
    return accepted;
}
