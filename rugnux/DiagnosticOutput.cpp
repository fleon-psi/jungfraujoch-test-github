// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "DiagnosticOutput.h"

#include <algorithm>
#include <cmath>

#include <spdlog/fmt/fmt.h>

#include "../common/AssembleToPlane.h"
#include "../common/ColorScale.h"
#include "../common/CompressedImage.h"
#include "../common/JFJochException.h"
#include "../image_analysis/scale_merge/Merge.h"
#include "../preview/JFJochJPEG.h"
#include "../preview/JFJochTIFF.h"

namespace {
    // The top of the ramp is eight times the MEDIAN of the measured pixels, not the brightest 0.1 %
    // the preview and the viewer saturate at (preview/PreviewImage.cpp). That percentile belongs to
    // the Bragg peaks, and with it setting the range the background lands in the first few per cent
    // of the scale and reads as a flat white - which is exactly what the picture has to be read for,
    // since a shadow is a place the background is MISSING. The median is pure background whatever
    // the crystal, and eight times it lands between the 94th and the 99th percentile of the
    // projection on every test set measured, which is the top of the background: the background
    // spans the ramp radially, and the spots clip, which costs nothing here as they are not what is
    // being judged. Twice the median - the first value tried - lands at the 73rd to 90th percentile
    // instead and floods the whole inner half of the detector to a flat indigo, hiding the deficit
    // just as the old contrast did, at the other end of the scale.
    float SaturationValue(const std::vector<float> &projection, const std::vector<uint32_t> &mask) {
        std::vector<float> valid;
        valid.reserve(projection.size());
        for (size_t i = 0; i < projection.size(); i++)
            if (mask[i] == 0 && std::isfinite(projection[i]))
                valid.push_back(projection[i]);
        if (valid.empty())
            return 1.0f;
        const size_t mid = valid.size() / 2;
        std::nth_element(valid.begin(), valid.begin() + mid, valid.end());
        return std::max(8.0f * valid[mid], 1.0f);
    }

    float Element(const std::vector<float> &v, size_t i) {
        return i < v.size() ? v[i] : NAN;
    }

    int Element(const std::vector<int> &v, size_t i) {
        return i < v.size() ? v[i] : 0;
    }
}

std::vector<rgb> DetectorDiagnosticRGB(const PixelMask &pixel_mask,
                                       const std::vector<float> &mean_projection) {
    constexpr uint32_t gap_bits = (1u << PixelMask::ModuleGapPixelBit)
                                  | (1u << PixelMask::ChipGapPixelBit)
                                  | (1u << PixelMask::ModuleEdgePixelBit);
    constexpr uint32_t beam_stop_bit = 1u << PixelMask::BeamStopPixelBit;

    const auto &mask = pixel_mask.GetMask();
    if (mask.size() != mean_projection.size())
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Mask and projection are of different size");

    // Untouched: the viewer's defaults are the point, so that the JPEG and the picture the user
    // knows from jfjoch_viewer say the same thing with the same colours.
    ColorScale scale;
    const rgb gap_color = scale.Apply(ColorScaleSpecial::Gap);
    const rgb bad_color = scale.Apply(ColorScaleSpecial::BadPixel);
    const rgb beam_stop_color = scale.Apply(ColorScaleSpecial::BeamStop);

    const auto &lut = scale.LUTData();
    const auto lut_size = static_cast<int64_t>(lut.size());
    const float inv_range = static_cast<float>(lut_size - 1) / SaturationValue(mean_projection, mask);

    // The shadow is tested BEFORE the rest of the mask, so a pixel the detection claims is never
    // hidden under a noisy- or user-masked bit it also carries - the whole point is to see what
    // the detection did. Gaps come first because nothing can be shadowed there: they carry no
    // background for the comparison to miss.
    std::vector<rgb> image(mean_projection.size());
    for (size_t i = 0; i < image.size(); i++) {
        if ((mask[i] & gap_bits) != 0)
            image[i] = gap_color;
        else if ((mask[i] & beam_stop_bit) != 0)
            image[i] = beam_stop_color;
        else if (mask[i] != 0 || !std::isfinite(mean_projection[i]))
            image[i] = bad_color;
        else {
            const auto idx = static_cast<int64_t>(mean_projection[i] * inv_range + 0.5f);
            image[i] = lut[std::clamp<int64_t>(idx, 0, lut_size - 1)];
        }
    }

    return image;
}

std::string RenderDetectorDiagnostic(const DiffractionExperiment &experiment,
                                     const PixelMask &pixel_mask,
                                     const std::vector<float> &mean_projection) {
    // The picture is of the detector as it is: with panels, the stored layout put together on the plane
    // raster, the space between panels in the gap colour. Without, the image itself.
    const DetectorModules &modules = experiment.GetModules();
    const int64_t width = experiment.GetXPixelsNumConv(), height = experiment.GetYPixelsNumConv();
    const PlaneRaster raster = PlaneRasterOf(modules, width, height);
    const rgb gap_color = ColorScale().Apply(ColorScaleSpecial::Gap);
    // Named, because CompressedImage does not own the pixels it is handed.
    const std::vector<rgb> image = AssembleToPlane(modules, DetectorDiagnosticRGB(pixel_mask, mean_projection),
                                                   width, height, raster, gap_color);
    const CompressedImage rgb_image(image, raster.width, raster.height);
    return WriteJPEGToMem(rgb_image, 85);
}

std::string RenderDetectorMask(const DiffractionExperiment &experiment, const PixelMask &pixel_mask) {
    const CompressedImage image(pixel_mask.GetMask(), experiment.GetXPixelsNumConv(),
                                experiment.GetYPixelsNumConv());
    return WriteTIFFToString(image, true);
}

void FillJointPlotRows(PerImagePlot &joint, size_t first_row, int dataset, const PerImagePlot &own) {
    for (auto *v : {&joint.angle_deg, &joint.bkg_estimate, &joint.resolution_A, &joint.spot_count, &joint.indexed})
        v->resize(joint.image_count, NAN);
    for (size_t f = 0; f < own.image_count; f++) {
        const size_t row = first_row + f;
        joint.dataset[row] = dataset;
        joint.image[row] = own.image[f];
        joint.angle_deg[row] = Element(own.angle_deg, f);
        joint.bkg_estimate[row] = Element(own.bkg_estimate, f);
        joint.resolution_A[row] = Element(own.resolution_A, f);
        joint.spot_count[row] = Element(own.spot_count, f);
        joint.indexed[row] = Element(own.indexed, f);
    }
}

std::string PerImagePlotText(const PerImagePlot &plot) {
    std::string file;

    // What each column is, then one comment line with the names over their own columns - nothing a
    // plotting program has to be told to skip, as gnuplot and numpy pass over '#' lines. The '#' takes
    // the first character of the ordinal field.
    file += "# ordinal: row of the run, the numbering of every per-image array rugnux writes\n"
            "# dataset: input file or sweep, from 1 in the order given\n"
            "# image: image of that input, from 0 (with -s/--stride: start + ordinal * stride)\n"
            "# angle_deg: spindle angle at mid-exposure\n"
            "# bkg: background estimate from the azimuthal profile\n"
            "# resolution_A: how far the image's spots reach\n"
            "# spots: spots found\n"
            "# scale_G: per-image scale factor fitted by scaling\n"
            "# sigma_M_deg: mosaicity, the rocking-curve standard deviation\n"
            "# cc_to_merge: correlation of the image's observations with the merged data\n"
            "# cc_n: observations that correlation was taken over\n"
            "# merged: 1 where the image's observations are in the merged data, 0 where not\n"
            "# disposition: 1 merged, 0.5 downgraded, 0 rejected\n"
            "# indexed: 1 where the per-image indexer indexed the image, 0 where not\n";
    for (size_t k = 0; k < plot.dataset_files.size(); k++)
        file += fmt::format("# dataset {}: {}\n", k + 1, plot.dataset_files[k]);
    file += "#" + fmt::format("{:>7} {:>7} {:>7} {:>10} {:>12} {:>12} {:>8} {:>12} {:>13} {:>12} {:>8}"
                               " {:>7} {:>11} {:>7}\n",
                               "ordinal", "dataset", "image", "angle_deg", "bkg", "resolution_A", "spots",
                               "scale_G", "sigma_M_deg", "cc_to_merge", "cc_n", "merged", "disposition", "indexed");

    // With no merge behind the run - --no-merge, or a sweep nothing indexed on - "merged" has nothing to
    // answer: a column of zeros would read as a run every image of which was thrown out, which is a
    // different statement from "no merge was made".
    const bool merge_ran = !plot.merged.empty();

    for (size_t i = 0; i < plot.image_count; i++) {
        const float scale_g = Element(plot.scale_g, i);
        const bool merged = merge_ran && i < plot.merged.size() && plot.merged[i];
        // The same answer graded, to plot directly: 1 merged, 0.5 downgraded, 0 rejected. 0.5 marks
        // "downgraded" and is not a weight - the merge applies no factor of its own to those frames,
        // they are carried at whatever weight their scale and sigmas give them. A frame that never got
        // a scale never reached the merge at all and is nan, like any other value nothing measured.
        float disposition = NAN;
        if (merge_ran && i < plot.frame_disposition.size()) {
            switch (static_cast<FrameDisposition>(plot.frame_disposition[i])) {
                case FrameDisposition::Merged:     disposition = 1.0f; break;
                case FrameDisposition::Downgraded: disposition = 0.5f; break;
                case FrameDisposition::Rejected:   disposition = std::isfinite(scale_g) ? 0.0f : NAN; break;
            }
        } else if (merge_ran)
            disposition = merged ? 1.0f : std::isfinite(scale_g) ? 0.0f : NAN;
        const float indexed = Element(plot.indexed, i);

        file += fmt::format("{:>8} {:>7} {:>7} {:>10.4f} {:>12.4g} {:>12.4g} {:>8.0f} {:>12.5g} {:>13.4f}"
                            " {:>12.4f} {:>8} {:>7} {:>11} {:>7}\n",
                            i, plot.dataset[i], plot.image[i], Element(plot.angle_deg, i), Element(plot.bkg_estimate, i), Element(plot.resolution_A, i),
                            Element(plot.spot_count, i), scale_g, Element(plot.mosaicity_deg, i),
                            Element(plot.cc_to_merge, i), Element(plot.cc_n, i),
                            merge_ran ? std::to_string(static_cast<int>(merged)) : "nan", disposition,
                            std::isfinite(indexed) ? std::to_string(static_cast<int>(indexed > 0.0f)) : "nan");
    }
    return file;
}
