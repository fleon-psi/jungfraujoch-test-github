// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RingCentre.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "../../common/JFJochMath.h"
#include "RingBackground.h"

namespace {

constexpr size_t MAX_APERTURES = 20000;
constexpr uint16_t NO_BIN = UINT16_MAX;

// The mean of every ring, without the pixels more than 3 sigma above it (Bragg spots).
RingBackground Curve(const std::vector<float> &image, const AzimuthalIntegrationMapping &mapping) {
    const auto &bin = mapping.GetPixelToBin();
    const size_t nbins = mapping.GetBinNumber();
    std::vector<float> mean(nbins, NAN), limit(nbins, std::numeric_limits<float>::infinity());
    for (int pass = 0; pass < 3; ++pass) {
        std::vector<double> sum(nbins, 0.0), sum2(nbins, 0.0);
        std::vector<size_t> n(nbins, 0);
        for (size_t i = 0; i < image.size(); ++i)
            if (bin[i] != NO_BIN && image[i] <= limit[bin[i]]) {   // false for NAN
                sum[bin[i]] += image[i];
                sum2[bin[i]] += static_cast<double>(image[i]) * image[i];
                ++n[bin[i]];
            }
        for (size_t k = 0; k < nbins; ++k)
            if (n[k] > 0) {
                const double m = sum[k] / static_cast<double>(n[k]);
                mean[k] = static_cast<float>(m);
                limit[k] = static_cast<float>(
                        m + 3.0 * std::sqrt(std::max(sum2[k] / static_cast<double>(n[k]) - m * m, 0.0)));
            }
    }
    return {mean, mapping.Settings().GetQBinCentres_recipA()};
}

}   // namespace

DiffractionExperiment RingsAbout(const DiffractionExperiment &x, const AzimuthalIntegrationMapping &run,
                                 float beam_x_pxl, float beam_y_pxl) {
    DiffractionExperiment rings = x;
    rings.BeamX_pxl(beam_x_pxl).BeamY_pxl(beam_y_pxl);
    rings.QRangeForAzimInt_recipA(run.Settings().GetLowQ_recipA(), run.Settings().GetHighQ_recipA());
    return rings;
}

RingCentreComparison CompareRingCentres(const std::vector<float> &mean_image, const AzimuthalIntegrationMapping &a,
                                        const AzimuthalIntegrationMapping &b, float r1, float r2, float r3) {
    const RingBackground curve_a = Curve(mean_image, a), curve_b = Curve(mean_image, b);
    if (curve_a.empty() || curve_b.empty())
        return {};

    const int64_t width = static_cast<int64_t>(a.GetWidth()), height = static_cast<int64_t>(a.GetHeight());
    const int64_t half = static_cast<int64_t>(std::ceil(r3));
    const int64_t step = std::max<int64_t>(half, std::lround(std::sqrt(static_cast<double>(width * height)
                                                                       / MAX_APERTURES)));
    double sum_a = 0.0, sum_b = 0.0, sum_diff2 = 0.0;
    size_t n = 0;
    for (int64_t cy = half; cy + half < height; cy += step)
        for (int64_t cx = half; cx + half < width; cx += step) {
            // The image and the two curves, over the disk [0] and the ring [1].
            double image[2] = {}, ca[2] = {}, cb[2] = {};
            int count[2] = {};
            bool readable = true;
            for (int64_t dy = -half; dy <= half && readable; ++dy)
                for (int64_t dx = -half; dx <= half; ++dx) {
                    const float d2 = static_cast<float>(dx * dx + dy * dy);
                    if (d2 >= r3 * r3 || (d2 >= r1 * r1 && d2 < r2 * r2))
                        continue;
                    const size_t i = (cy + dy) * width + cx + dx;
                    if (!std::isfinite(mean_image[i]) || a.GetPixelToBin()[i] == NO_BIN
                        || b.GetPixelToBin()[i] == NO_BIN) {
                        readable = false;
                        break;
                    }
                    const int in_ring = d2 >= r1 * r1;
                    image[in_ring] += mean_image[i];
                    ca[in_ring] += curve_a.At(2.0 * PI / a.Resolution()[i]);
                    cb[in_ring] += curve_b.At(2.0 * PI / b.Resolution()[i]);
                    ++count[in_ring];
                }
            if (!readable)
                continue;
            const auto disk_minus_ring = [&](const double (&v)[2]) { return v[0] / count[0] - v[1] / count[1]; };
            const double error_a = std::fabs(disk_minus_ring(image) - disk_minus_ring(ca));
            const double error_b = std::fabs(disk_minus_ring(image) - disk_minus_ring(cb));
            sum_a += error_a;
            sum_b += error_b;
            sum_diff2 += (error_a - error_b) * (error_a - error_b);
            ++n;
        }
    if (n < 2)
        return {};
    const double nd = static_cast<double>(n), mean = (sum_a - sum_b) / nd;
    const double var = std::max(sum_diff2 / nd - mean * mean, 0.0);
    return {n, sum_a / nd, sum_b / nd, var > 0.0 ? mean / std::sqrt(var / nd) : 0.0};
}
