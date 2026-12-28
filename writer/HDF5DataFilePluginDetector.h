// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "HDF5DataFilePlugin.h"
#include "../common/AutoIncrVector.h"

class HDF5DataFilePluginDetector : public HDF5DataFilePlugin {
    bool integrated_format = false;
    AutoIncrVector<uint64_t> jf_info;
    AutoIncrVector<uint8_t> storage_cell;
    AutoIncrVector<uint64_t> receiver_aq_dev_delay;
    AutoIncrVector<uint64_t> receiver_free_buffers;
    AutoIncrVector<float> efficiency;
    AutoIncrVector<uint64_t> packets_received;
    AutoIncrVector<uint64_t> packets_expected;
public:
    HDF5DataFilePluginDetector(const StartMessage& msg);
    void OpenFile(HDF5File &data_file, const DataMessage& msg, size_t images_per_file) override;
    void Write(const DataMessage& msg, uint64_t image_number) override;
    void WriteFinal(HDF5File &data_file, size_t images) override;
};
