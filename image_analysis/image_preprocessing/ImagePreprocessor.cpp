// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ImagePreprocessor.h"

ImagePreprocessor::ImagePreprocessor(const DiffractionExperiment &experiment)
    : npixels(experiment.GetPixelsNum()),
      experiment(experiment),
      saturation_limit(experiment.GetSaturationLimit()) {}
