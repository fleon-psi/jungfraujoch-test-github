// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ROIIntegrationCPU.h"

ROIIntegrationCPU::ROIIntegrationCPU(const DiffractionExperiment &experiment)
    : ROIIntegration(experiment) {}

void ROIIntegrationCPU::Run(const ImagePreprocessorBuffer &image, std::map<std::string, ROIMessage> &out) {
    RunROI(image, out);
}
