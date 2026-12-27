// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "AzIntEngine.h"

AzIntEngine::AzIntEngine(const AzimuthalIntegrationMapping &integration)
: integration(integration),
azint_bins(integration.GetBinNumber()),
npixel(integration.GetPixelToBin().size()),
azint_sum(integration.GetBinNumber(), 0.0f),
azint_sum2(integration.GetBinNumber(), 0.0f),
azint_count(integration.GetBinNumber(), 0u){}
