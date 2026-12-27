// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "ImagePuller.h"

class TestImagePuller : public ImagePuller {
public:
    TestImagePuller(size_t fifo_size = DefaultQueueSize);
    void Put(const ImagePullerOutput& output);
    void Disconnect() override;
};


