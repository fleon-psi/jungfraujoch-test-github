// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "BraggPrediction.h"

std::unique_ptr<BraggPrediction> CreateBraggPrediction(bool rotation_indexing = false,
    int max_reflections = BraggPrediction::kPredictionCapacity);

