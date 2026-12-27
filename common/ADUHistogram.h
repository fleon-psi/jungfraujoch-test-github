// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <vector>
#include <mutex>
#include "MultiLinePlot.h"
#include "../fpga/pcie_driver/jfjoch_fpga.h" // DeviceOutput

class ADUHistogram {
    mutable std::mutex m;
    std::vector<uint64_t> histogram;
public:
    explicit ADUHistogram();
    void Add(const std::vector<uint64_t>& input);
    void Add(const DeviceOutput &output);
    std::vector<uint64_t> GetHistogram() const;
    MultiLinePlot GetPlot() const;
    void Restart();
};
