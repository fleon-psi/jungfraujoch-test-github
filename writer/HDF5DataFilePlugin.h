// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "../common/JFJochMessages.h"
#include "HDF5Objects.h"

class HDF5DataFilePlugin {
protected:
    size_t max_image_number = 0;
public:
    virtual void OpenFile(HDF5File &data_file, const DataMessage& msg, size_t images_per_file) = 0;
    virtual void Write(const DataMessage& msg, uint64_t image_number) = 0;
    // images: how many images the file holds, the lost ones included; every per-image array gets that length
    virtual void WriteFinal(HDF5File &data_file, size_t images) = 0;
    virtual ~HDF5DataFilePlugin() = default;
};
