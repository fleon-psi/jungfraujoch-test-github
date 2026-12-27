// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// Which images rugnux reads for a sample, public so that the viewer's beam-stop detection reads the
// same frames a run does. Defined in Rugnux.cpp and RugnuxPreScan.cpp.

#include <vector>

namespace rugnux_internal {
    std::vector<int> select_equally_spaced_image_ordinals(int images_to_process, int requested_images);
    // The blocks a stills sample is read in (select_image_blocks).
    constexpr int SAMPLE_BLOCKS = 32;
    std::vector<int> select_image_blocks(int images_to_process, int requested_images);
}

// The end of the first part of a rotation sweep [start_image, end_image) (Rugnux::PrepassEnd): its first
// prepass_fraction, but at least PREPASS_MIN_ROTATION_DEG of rotation at the file's increment (0 = none).
int PrepassEndImage(int start_image, int end_image, double prepass_fraction, float increment_deg);

// The ordinals of [0, images_to_process) the pre-scan projects (Rugnux::PreScan): frame_count of them,
// both ends left out, spread over the angles of a rotation sweep and in blocks on stills.
std::vector<int> PreScanSample(int images_to_process, int frame_count, bool rotation);
