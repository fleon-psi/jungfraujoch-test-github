// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "FFTIndexerCPU.h"
#include "FFTPeakSearch.h"

#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <cassert>
#include <vector>

#include "../../common/CpuFFT.h"
#include "../../common/ParallelFor.h"

FFTIndexerCPU::FFTIndexerCPU(const IndexingSettings& settings)
        : FFTIndexer(settings) {

    // Allocate host buffers
    h_input_fft.resize(input_size, 0.0);
    h_output_fft.resize(output_size);

    // Validate allocations vs. expected sizes
    if (h_input_fft.size() != input_size)
        throw std::runtime_error("FFTIndexerCPU: input buffer size mismatch");
    if (h_output_fft.size() != output_size)
        throw std::runtime_error("FFTIndexerCPU: output buffer size mismatch");
}

void FFTIndexerCPU::ExecuteFFT(const std::vector<Coord> &coord, size_t nspots) {
    // Build histograms: one per direction
    const int H = static_cast<int>(histogram_size);
    const int D = nDirections;
    const int out_len = (H / 2) + 1;

    std::fill(h_input_fft.begin(), h_input_fft.end(), 0.0);

    // Every direction has a histogram and a spectrum of its own, so the directions are split over the
    // refinement threads; each one is still filled and scanned in the same order.
    const size_t nthreads = std::max(1u, refine_threads);
    ParallelChunks(D, nthreads, [&](int d0, int d1) {
        for (int d = d0; d < d1; ++d) {
            float* hist = h_input_fft.data() + static_cast<size_t>(d) * H;

            const Coord &dir = direction_vectors[d];
            for (size_t i = 0; i < nspots; i++) {
                const auto& r = coord[i];
                const int64_t bin = FFTHistogramBin(dir.x, dir.y, dir.z, r.x, r.y, r.z, histogram_spacing);
                if (bin >= 0 && bin < H) {
                    hist[bin] += 1.0;
                }
            }
        }
    });

    // One real transform per direction, all in one call.
    cpu_fft::R2C({static_cast<size_t>(D), static_cast<size_t>(H)}, {1}, h_input_fft.data(), h_output_fft.data());

    // Post-process: pick the peak past min_length_A by PROMINENCE above a local background
    // (FFTPeakSearch.h, the same search the GPU engine runs). The prominence is also reported as the
    // magnitude so FilterFFTResults ranks directions by real-peak strength, not by envelope.
    // Background half-window ~15 A (in length, so it is independent of the histogram sizing); wide
    // enough to span the envelope yet narrow enough not to smooth real peaks. Validated optimum on
    // serial-still jet data (de-novo indexing improved markedly vs FFBIDX); a second dataset unchanged.
    const double len_coeff = 2.0 * static_cast<double>(max_length_A) / static_cast<double>(H);
    constexpr double BG_HALF_WIDTH_A = 15.0;
    const int bg_half = std::max(1, static_cast<int>(std::lround(BG_HALF_WIDTH_A / len_coeff)));

    ParallelChunks(D, nthreads, [&](int d0, int d1) {
        std::vector<float> mag(out_len);

        for (int d = d0; d < d1; ++d) {
            const auto* spec = h_output_fft.data() + static_cast<size_t>(d) * out_len;
            for (int j = 0; j < out_len; ++j)
                mag[j] = FFTMagnitude(spec[j].real(), spec[j].imag());

            const auto mag_at = [&](int k) { return mag[k]; };
            FFTPeak best{0.0f, -1.0f};
            for (int run = 0; run < FFT_PEAK_CHUNKS; ++run)
                FFTPeakCombine(best, FFTPeakInRun(mag_at, H, max_length_A, min_length_A, bg_half, run));

            result_fft[d] = FFTResult{
                    .magnitude = best.prominence,
                    .direction = d,
                    .length    = best.length
            };
        }
    });
}
