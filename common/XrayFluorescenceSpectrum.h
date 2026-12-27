// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <vector>

class XrayFluorescenceSpectrum {
    std::vector<float> energy_eV;
    std::vector<float> data;
public:
    XrayFluorescenceSpectrum() = default;
    XrayFluorescenceSpectrum(const std::vector<float> &energy_eV, const std::vector<float> &data);
    [[nodiscard]] const std::vector<float> &GetEnergy_eV() const;
    [[nodiscard]] const std::vector<float> &GetData() const;
    [[nodiscard]] bool empty() const;
};


