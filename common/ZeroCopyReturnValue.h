// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "ImageBuffer.h"
#include "ThreadSafeFIFO.h"

class ImageBuffer;

class ZeroCopyReturnValue {
    void *ptr;
    size_t payload_size;
    int64_t image_number;
    ImageBuffer &buf_ctrl;
    uint32_t handle;
    bool indexed;
    ImageBufferEntryStatus status = ImageBufferEntryStatus::InPreparation;
public:
    ZeroCopyReturnValue(void *in_ptr, ImageBuffer &in_ctrl, uint32_t in_handle);

    void SetImageNumber(int64_t image_number);
    void SetImageSize(size_t payload_size);
    void SetIndexed(bool input);

    void *GetImage() const;
    [[nodiscard]] uint32_t GetHandle() const;
    [[nodiscard]] size_t GetImageSize() const;
    [[nodiscard]] int64_t GetImageNumber() const;
    [[nodiscard]] bool IsIndexed() const;
    void ReadyToSend();
    void release();
    // Back to the buffer without being sent, and forgotten there (ImageBuffer::DiscardSlot)
    void discard();
};
