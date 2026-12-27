// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "AzIntEngineCPU.h"

AzIntEngineCPU::AzIntEngineCPU(const AzimuthalIntegrationMapping &integration)
    : AzIntEngine(integration) {}

void AzIntEngineCPU::Run(const ImagePreprocessorBuffer &image, AzimuthalIntegrationProfile &profile){
   RunAzint(image, profile);
}
