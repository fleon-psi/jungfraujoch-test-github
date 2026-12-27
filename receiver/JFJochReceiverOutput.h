// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <vector>

#include "../jungfrau/JFModulePedestal.h"
#include "JFJochReceiverCurrentStatus.h"
#include "../common/JFJochReceiverPlots.h"
#include "../common/ScanResult.h"

struct JFJochReceiverOutput {
    std::vector<JFModulePedestal> pedestal_result;
    std::vector<uint32_t> dark_mask_result;
    ScanResult scan_result;
    std::vector<uint64_t> received_packets;
    std::vector<uint64_t> expected_packets;
    uint64_t start_time_ms;
    uint64_t end_time_ms;
    float efficiency;
    bool writer_queue_full_warning;
    JFJochReceiverStatus status;
    std::string writer_err;
    MeanProcessingTime processing_time;
    // Why a live rugnux run was skipped, for the broker's status
    std::string analysis_warning;
};


