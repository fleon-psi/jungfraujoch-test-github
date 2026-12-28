// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once


#include "HDF5DataFilePlugin.h"
#include "../common/AutoIncrVector.h"

class HDF5DataFilePluginImageStats : public HDF5DataFilePlugin {
    AutoIncrVector<int64_t> max_value;
    AutoIncrVector<int64_t> min_value;
    AutoIncrVector<int64_t> error_pixels;
    AutoIncrVector<int64_t> saturated_pixels;
    AutoIncrVector<int64_t> pixel_sum;
public:
    void OpenFile(HDF5File &data_file, const DataMessage& msg, size_t images_per_file) override;
    void Write(const DataMessage& msg, uint64_t image_number) override;
    void WriteFinal(HDF5File &data_file, size_t images) override;

    ~HDF5DataFilePluginImageStats() override = default;
};
