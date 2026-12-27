// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <vector>

#include "WilsonOutliers.h"

// WilsonOutliers (WilsonOutliers.h) on the GPU: the same test, step for step, with the same result to
// the last bit - the sorts are on total orders, every sum is taken by one thread in the host's order,
// every product the host rounds on its own is rounded on its own here, and the few scalars that need a
// logarithm are taken on the host. Only built with CUDA.
//
// Device memory is about 96 bytes per observation at the peak; a device that cannot hold it throws
// (run on the CPU then: rugnux --no-gpu).
WilsonOutlierResult WilsonOutliersGPU(const std::vector<WilsonObservation> &obs, double alpha);
