// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <vector>
#include <mutex>
#include "MultiLinePlot.h"

#include "AzimuthalIntegrationMapping.h"
#include "../fpga/pcie_driver/jfjoch_fpga.h" // DeviceOutput

class AzimuthalIntegrationProfile {
    mutable std::mutex m;
    std::vector<float> sum;
    std::vector<float> sum2;
    std::vector<uint64_t> count;
    std::vector<float> bin_to_q;
    std::vector<float> bin_to_d;
    std::vector<float> bin_to_2theta;
    std::vector<float> bin_to_phi;
    std::vector<float> bin_to_q_1d;

    int32_t q_bins;
    int32_t azim_bins;
    std::string title;

    const std::vector<float>& GetXAxis(PlotAzintUnit unit) const;
public:
    explicit AzimuthalIntegrationProfile(const AzimuthalIntegrationMapping &mapping);
    void Clear(const AzimuthalIntegrationMapping &mapping);
    void SetTitle(const std::string& input);
    void Add(const DeviceOutput &result);
    void Add(const std::vector<float> &sum,
        const std::vector<float> &sum2,
        const std::vector<uint32_t> &count);
    void Add(int64_t bin, int64_t value);

    std::vector<float> GetResult() const;
    std::vector<float> GetStd() const;
    std::vector<uint64_t> GetPixelCount() const;

    std::vector<float> GetResult1D() const;

    float GetMeanValueOfBins(uint16_t min_bin, uint16_t max_bin) const;
    float GetBkgEstimate(const AzimuthalIntegrationSettings& settings) const;
    // Single per-image ice indicator: the strongest hexagonal-ice ring's intensity relative to the smooth
    // radial background interpolated under it (1 = no ice, >1 = ice). See the .cpp for the background fit.
    float GetIceRingScore(const AzimuthalIntegrationSettings& settings, float half_width_q) const;
    // The same score for a radial profile that is not this object's: the adaptive spot finder computes a
    // peak-excluded per-ring background in these same bins, which is a much cleaner input (see the .cpp).
    // profile is q_bins long, or q_bins x azimuthal bins, in which case it is averaged over azimuth first.
    static float IceRingScore(const std::vector<float>& profile, int32_t q_bins,
                              const AzimuthalIntegrationSettings& settings, float half_width_q);
    MultiLinePlot GetPlot(bool force_1d = false, PlotAzintUnit plot_unit = PlotAzintUnit::Q_recipA) const;
    AzimuthalIntegrationProfile& operator+=(const AzimuthalIntegrationProfile& profile); // Not thread safe
};
