// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <sls/Detector.h>
#include "../common/DiffractionExperiment.h"
#include "../common/Logger.h"
#include "DetectorWrapper.h"

// PSI detectors (JUNGFRAU and EIGER), the only user of the slsDetectorPackage
class SLSDetectorWrapper : public DetectorWrapper {
    Logger logger{"SLSDetectorWrapper"};
    DetectorType det_type = DetectorType::JUNGFRAU;
    sls::Detector det;

    // Inactive half-modules (empty hostname) are unknown to the slsDetectorPackage, but keep
    // their place in the logical (Jungfraujoch) numbering, so geometry and UDP ports of the
    // other modules do not change.
    std::vector<int> sls_to_logical; // logical index of each module known to the slsDetectorPackage
    int n_logical_units = 0;         // modules (JUNGFRAU) or half-modules (EIGER), with inactive ones

    [[nodiscard]] std::vector<int64_t> MapToLogical(const sls::Result<int> &sls_values) const;

    void InternalStop();
public:
    SLSDetectorWrapper();
    [[nodiscard]] DetectorState GetState() const override;
    void Initialize(DiffractionExperiment& experiment,
                    const std::vector<AcquisitionDeviceNetConfig>& net_config) override;
    void Configure(const DiffractionExperiment& experiment) override;
    void Start(const DiffractionExperiment& experiment) override;
    void Stop() override;
    void Trigger() override;
    void Deactivate() override;
    void LoadPixelMask(PixelMask &mask) override;
    DetectorStatus GetStatus() const override;
};
