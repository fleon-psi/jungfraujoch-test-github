// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>
#include <vector>

#include "../common/ColorScale.h"
#include "../common/DiffractionExperiment.h"
#include "../common/PixelMask.h"

// The files a person reads to check by eye what the run decided, written next to the reflections:
// the detector as the pipeline saw it - a picture, and its pixel mask - and one row per image.

// The mean projection the pre-scan built, coloured with the viewer's own default map
// (common/ColorScale.h): white-to-indigo for the counts, grey for the module and chip gaps, coral
// for the detected shadow, magenta for everything else the mask holds. The shadow is a place where
// the background is missing, so drawing the mask on top of the very projection the detection tested
// is what makes a wrong shadow visible - a coral patch over unbroken background, or a dark patch
// left uncoloured.
std::vector<rgb> DetectorDiagnosticRGB(const PixelMask &pixel_mask,
                                       const std::vector<float> &mean_projection);

// The same picture as JPEG bytes, at the detector's own pixel count.
std::string RenderDetectorDiagnostic(const DiffractionExperiment &experiment,
                                     const PixelMask &pixel_mask,
                                     const std::vector<float> &mean_projection);

// <prefix>_detector.tiff: the pixel mask the run used, in the layout the frames are stored in - one
// 32-bit word per pixel, zero where the pixel is used and otherwise the bits of docs/PIXEL_MASK.md.
// Deflate-compressed. Read back as a mask (rugnux --mask, the viewer's Mask menu), every non-zero
// pixel is masked.
std::string RenderDetectorMask(const DiffractionExperiment &experiment, const PixelMask &pixel_mask);

// The columns of <prefix>_plot.txt. Every vector is indexed by the processed-image ordinal - the
// numbering of every per-image array rugnux writes - and a value nothing measured is NAN.
// dataset and image say which input (from 1, in the order given) and which of its own images a row is,
// so a run made of several files - stills masters read as one, a joint merge of sweeps - plots per file.
// frame_disposition holds FrameDisposition (Merge.h) and is empty when the sweep-quality diagnostic
// did not run; merged (MergeStatistics::image_merged) is empty when no merge ran, indexed when the run
// indexed no image itself (--mode scale).
struct PerImagePlot {
    std::vector<std::string> dataset_files;     // the file of dataset k + 1, for the header
    std::vector<int> dataset;
    std::vector<int64_t> image;
    std::vector<float> angle_deg;               // at mid-exposure; NAN without a goniometer
    std::vector<float> bkg_estimate;
    std::vector<float> resolution_A;
    std::vector<float> spot_count;
    std::vector<float> scale_g;
    std::vector<float> mosaicity_deg;
    std::vector<float> cc_to_merge;
    std::vector<int> cc_n;
    std::vector<uint8_t> frame_disposition;
    std::vector<uint8_t> merged;
    std::vector<float> indexed;
    size_t image_count = 0;                     // the rows
};

// The rows a joint merge of sweeps (--sweeps joint) holds of one sweep, from `first_row` on: which input
// and image each is, its angle and its per-image analysis, all from that sweep's own run (`own`). The
// scaling columns stay the joint merge's.
void FillJointPlotRows(PerImagePlot &joint, size_t first_row, int dataset, const PerImagePlot &own);

// The text of <prefix>_plot.txt: '#' lines saying what each column is, the last of them naming the
// columns over their own fields, then one whitespace-separated row per image, so
// `plot '<f>' using 1:5` works with nothing in between.
std::string PerImagePlotText(const PerImagePlot &plot);
