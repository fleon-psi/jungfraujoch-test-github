// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <vector>

#include "ErrorModel.h"

// FitErrorModel (ErrorModel.h) on the GPU. The bins hold the same samples in the same order, every
// normalised deviation and so every bin median is the host's to the bit, each bin's two sums are added
// up in the host's fixed shape, and the update step is the host's own (ErrorModelUpdate): the same fit
// to the bit. Only built with CUDA;
// a device without room for about 72 bytes a sample throws (run on the CPU then: rugnux --no-gpu).
ErrorModelFit FitErrorModelGPU(const std::vector<ErrorModelSample> &pool);
