// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "FFTIndexerGPU.h"
#include "FFTPeakSearch.h"
#include "../../common/CudaFFTStages.h"
#include <cmath>
#include <algorithm>

using namespace cuda_fft;

// How a spectrum is searched for its peak, see direction_peaks. Bins count from 0.
struct PeakSearch {
    int first;          // the first bin longer than the shortest cell
    int half;           // the background of bin j is the mean over the bins j - half ... j - half + width, slid inward
    int width;          // at the ends of the spectrum
    float len_coeff;    // A a bin
    float unit;         // the magnitudes are summed as integers, in units of 1 / unit, a power of two
    double units;       // of a window's sum, that make a background of 1
    double inv_units;
    int run;            // bins a thread
    unsigned inv_run;
};

// What a block can have of shared memory on every card; above 48 kB it has to be asked for.
constexpr int MAX_SHARED_WORDS = 64 * 1024 / sizeof(float);

// The shared memory of direction_peaks, in 4-byte words: the transform in place (`length` words), and after its
// magnitudes the sums over the runs, 8 bytes each, and the best bin.
__host__ __device__ inline int SumsAt(int length) { return (length / 2 + 2) / 2 * 2; }
__host__ __device__ inline int SharedWords(int length, int threads) {
    return max(length, SumsAt(length) + 2 * threads + 4);
}

// A block takes one direction from the spots to the peak, all in shared memory: the histogram of the spots' projections,
// its transform, the magnitudes and the search. Global memory is touched only for the spots, the direction and the result.
//
// The bins are counts, so they are integers: an integer atomicAdd is a real shared-memory instruction on Turing and Ada,
// where the float one compiles to a compare-and-swap retry loop. The division by histogram_spacing stays a division -
// turning it into a multiply by the reciprocal would move a spot across a bin edge. Only the first `filled` bins can hold
// a spot. They lie behind the rest, from word bins_at on, two to a word, so that a Turing card's multiprocessor has the
// shared memory for four blocks. Where bins_at is 0 they lie one to a word where the transform's first stage works on them.
__global__ __launch_bounds__(MAX_THREADS, 2)
void direction_peaks(const float4 *__restrict__ spots, int nspots,
                     const float *__restrict__ dir_x,
                     const float *__restrict__ dir_y,
                     const float *__restrict__ dir_z,
                     float histogram_spacing, int filled, int bins_at, CudaFFTRow fft, PeakSearch search,
                     FFTResult *__restrict__ results) {
    extern __shared__ float s[];
    const int threads = blockDim.x, t = threadIdx.x, direction = blockIdx.x;
    const int length = fft.lines.length, out_len = length / 2 + 1;

    unsigned *bins = reinterpret_cast<unsigned *>(s);
    const unsigned short *halves = reinterpret_cast<const unsigned short *>(bins + bins_at);
#pragma unroll 1
    for (int i = t; i < (bins_at > 0 ? (filled + 1) / 2 : length); i += threads)
        bins[bins_at + i] = 0;
    __syncthreads();
    const float dx = dir_x[direction], dy = dir_y[direction], dz = dir_z[direction];
#pragma unroll 1
    for (int i = t; i < nspots; i += threads) {
        const int64_t bin = FFTHistogramBin(dx, dy, dz, spots[i].x, spots[i].y, spots[i].z, histogram_spacing);
        if (bin < filled) {
            const int k = static_cast<int>(bin);
            if (bins_at > 0)
                atomicAdd(&bins[bins_at + k / 2], k % 2 ? 1u << 16 : 1u);
            else
                atomicAdd(&bins[FirstPlace(fft.lines, fft.order, k)], 1u);
        }
    }
    __syncthreads();

    // The transform overwrites its input, and a point's magnitude takes the place of its real part.
    const auto load = [&](int, int k) {
        if (k >= filled)
            return 0.0f;
        return static_cast<float>(bins_at > 0 ? halves[k] : bins[FirstPlace(fft.lines, fft.order, k)]);
    };
    const auto store = [&](int, int k, float2 x) { s[k] = FFTMagnitude(x.x, x.y); };
    Transform(s, fft.lines, fft.roots, fft.order, 0, 1, load, store);

    // The peak is the bin of highest PROMINENCE above a running-mean background, the first of them if equal:
    // the projected histogram has a broad low-frequency envelope whose magnitude can
    // exceed the true lattice peaks, so a plain argmax|spec| returns a short envelope
    // vector on weak/pink-beam frames. Subtracting the local mean removes that envelope
    // while sharp lattice peaks keep their height (mirrors FFTIndexerCPU).
    //
    // The window has a constant width, slid inward at the ends instead of truncated (see
    // FFTIndexerCPU): a peak within `half` of either end - where the LONGEST cells sit - otherwise
    // gets a one-sided background and a biased prominence. A spectrum shorter than the window
    // averages over all of itself.
    //
    // A window's sum comes from the sums over runs of bins, a run a thread, and the odd bins at its ends.
    // The sums are of integers, which are exact in any order and need none of the few FP64 units of a consumer card.
    // Sums over many runs may wrap around; a window's, a difference of two, is below 2^62. What a magnitude loses to the
    // integer is below 2^-61 of the largest sum there can be.
    //
    // The loops are not unrolled: four blocks at different places of this long a kernel fight for the instruction cache.
    const auto magnitude = [&](int k) { return static_cast<unsigned long long>(s[k] * search.unit); };
    unsigned long long *sums = reinterpret_cast<unsigned long long *>(s + SumsAt(length));
    const int run = search.run, begin = t * run, end = min(begin + run, out_len);
    unsigned long long sum = 0;
    float highest = 0.0f;
#pragma unroll 1
    for (int k = begin; k < end; k++) {
        sum += magnitude(k);
        if (k >= search.first)
            highest = max(highest, s[k]);
    }
    sums[t] = sum;
    __syncthreads();
#pragma unroll 1
    for (int d = 1; d < threads; d *= 2) {   // sums[t] becomes the sum over the runs up to t
        const unsigned long long before = t >= d ? sums[t - d] : 0;
        __syncthreads();
        sums[t] += before;
        __syncthreads();
    }
    const auto run_of = [&](int bin) { return run == 1 ? bin : Quotient(bin, search.inv_run); };
    const auto sum_of_runs = [&](int runs) { return runs > 0 ? sums[runs - 1] : 0; };
    const auto sum_below = [&](int bin) {
        const int runs = run_of(bin);
        unsigned long long below = sum_of_runs(runs);
#pragma unroll 1
        for (int k = runs * run; k < bin; k++)
            below += magnitude(k);
        return below;
    };
    const auto window_lo = [&](int j) { return min(max(j - search.half, 0), out_len - 1 - search.width); };

    // The backgrounds of a thread's bins lie between that of the runs all their windows hold and that of the runs any of
    // them touches. So the best prominence is at least `floor`, the highest certain one, and few bins can reach it.
    unsigned long long &best = sums[threads];
    unsigned &floor = reinterpret_cast<unsigned &>(sums[threads + 1]);
    if (t == 0)
        best = floor = 0;
    __syncthreads();
    constexpr float ROUNDING = 0x1p-20f;
    float bg_least = 0.0f;
    if (begin < end) {
        const int lo = window_lo(begin), last_lo = window_lo(end - 1);
        const int from = run_of(last_lo + run - 1), to = run_of(lo + search.width + 1);
        const unsigned long long held = from < to ? sum_of_runs(to) - sum_of_runs(from) : 0;
        const unsigned long long touched = sum_of_runs(run_of(last_lo + search.width + run)) - sum_of_runs(run_of(lo));
        const float mean = static_cast<float>(search.inv_units);
        bg_least = static_cast<float>(held) * mean * (1 - ROUNDING);
        const float bg_most = static_cast<float>(touched) * mean * (1 + ROUNDING);
        atomicMax(&floor, __float_as_uint(max(0.0f, highest - bg_most)));
    }
    __syncthreads();
    const float at_least = __uint_as_float(floor);
#pragma unroll 1
    for (int j = max(begin, search.first); j < end; j++) {
        if (s[j] - bg_least < at_least)
            continue;
        const int lo = window_lo(j);
        const double window = static_cast<double>(sum_below(lo + search.width + 1) - sum_below(lo));
        // A division, correctly rounded, without its many instructions (Markstein (1990) IBM J. Res. Dev. 34, 111-119).
        const double q = window * search.inv_units;
        const double bg = __fma_rn(__fma_rn(-q, search.units, window), search.inv_units, q);
        const float prominence = s[j] - static_cast<float>(bg);
        // In the low half the bin counted down, so that among equal ones the first bin wins.
        if (prominence > 0.0f)
            atomicMax(&best, static_cast<unsigned long long>(__float_as_uint(prominence)) << 32 | ~static_cast<unsigned>(j));
    }
    __syncthreads();
    if (t == 0)
        results[direction] = {.magnitude = __uint_as_float(static_cast<unsigned>(best >> 32)), .direction = direction,
                              .length = best > 0 ? search.len_coeff * static_cast<float>(~static_cast<unsigned>(best)) : -1.0f};
}

inline void cuda_err(cudaError_t val) {
    if (val != cudaSuccess)
        throw JFJochException(JFJochExceptionCategory::GPUCUDAError, cudaGetErrorString(val));
}

FFTIndexerGPU::FFTIndexerGPU(const IndexingSettings &settings)
    : FFTIndexer(settings), d_dir_x(nDirections), d_dir_y(nDirections), d_dir_z(nDirections), d_spot(FFT_MAX_SPOTS),
      spot(FFT_MAX_SPOTS), d_result_fft(nDirections), result_fft_reg(result_fft),
      plan({.n = {static_cast<int>(histogram_size)}}, stream) {
    cuda_err(cudaFuncSetAttribute(direction_peaks, cudaFuncAttributeMaxDynamicSharedMemorySize,
                                  MAX_SHARED_WORDS * sizeof(float)));
    DirectionsChanged();
}

size_t FFTIndexerGPU::DeviceBytes() const {
    return FFT_MAX_SPOTS * sizeof(float4) + nDirections * (3 * sizeof(float) + sizeof(FFTResult));
}

void FFTIndexerGPU::DirectionsChanged() {
    std::vector<float> dir_x(nDirections), dir_y(nDirections), dir_z(nDirections);
    for (int i = 0; i < nDirections; i++) {
        dir_x[i] = direction_vectors.at(i).x;
        dir_y[i] = direction_vectors.at(i).y;
        dir_z[i] = direction_vectors.at(i).z;
    }
    // Checked like every other CUDA call here: a silently failed upload leaves the device holding the
    // PREVIOUS grid, so the directions the host reads the results against are not the ones the kernel
    // used - wrong rows reported as good ones, and nothing says so. On the engine's stream, which the
    // kernels reading them run on: a cudaMemcpy on the NULL stream is not ordered before those.
    cuda_err(cudaMemcpyAsync(d_dir_x, dir_x.data(), nDirections * sizeof(float), cudaMemcpyHostToDevice, stream));
    cuda_err(cudaMemcpyAsync(d_dir_y, dir_y.data(), nDirections * sizeof(float), cudaMemcpyHostToDevice, stream));
    cuda_err(cudaMemcpyAsync(d_dir_z, dir_z.data(), nDirections * sizeof(float), cudaMemcpyHostToDevice, stream));
}

void FFTIndexerGPU::ExecuteFFT(const std::vector<Coord> &coord, size_t nspots) {
    float longest = 0.0f;
    for (int i = 0; i < nspots; i++) {
        spot[i] = {coord[i].x, coord[i].y, coord[i].z, 0.0f};
        longest = std::max(longest, coord[i].Length());
    }
    // No projection is longer than the longest vector, but for rounding, which the second bin added is for.
    const int filled = static_cast<int>(std::min(longest / histogram_spacing + 2.0f,
                                                 static_cast<float>(histogram_size)));
    cuda_err(cudaMemcpyAsync(d_spot, spot, nspots * sizeof(float4), cudaMemcpyHostToDevice, stream));

    // Background half-window ~15 A (length-based, so independent of histogram sizing); see
    // FFTIndexerCPU for the prominence-vs-envelope rationale and the validated optimum.
    PeakSearch search{};
    search.half = std::max(1, static_cast<int>(std::lround(15.0 / (2.0 * static_cast<double>(max_length_A)
                                                                   / static_cast<double>(histogram_size)))));
    search.width = std::min(2 * search.half, static_cast<int>(histogram_size / 2));
    search.len_coeff = 2.0f * max_length_A / static_cast<float>(histogram_size);
    while (search.len_coeff * static_cast<float>(search.first) <= min_length_A)
        search.first++;
    // No magnitude is above the number of spots: the sum of a window is below 2^62 units.
    search.unit = std::exp2(62.0f - std::ceil(std::log2(static_cast<float>((nspots + 1) * (search.width + 1)))));
    search.units = static_cast<double>(search.unit) * (search.width + 1);
    search.inv_units = 1.0 / search.units;
    const int threads = histogram_size >= LONG_ROW ? MAX_THREADS : THREADS;
    search.run = static_cast<int>(histogram_size / 2 + 1 + threads - 1) / threads;
    search.inv_run = Inverse(search.run);

    const int words = SharedWords(static_cast<int>(histogram_size), threads);
    // Half a word counts to 65535. Bins in the place of the transform's input need a transform of all points.
    const int bin_words = (filled + 1) / 2;
    const bool beside = nspots < 65536 && words + bin_words <= MAX_SHARED_WORDS;
    direction_peaks<<<nDirections, threads, (words + (beside ? bin_words : 0)) * sizeof(float), stream>>>(
        d_spot, static_cast<int>(nspots), d_dir_x, d_dir_y, d_dir_z, histogram_spacing, filled, beside ? words : 0,
        plan.Row(beside ? filled : static_cast<int>(histogram_size)), search, d_result_fft);
    cuda_err(cudaGetLastError());

    cuda_err(cudaMemcpyAsync(result_fft.data(), d_result_fft, nDirections * sizeof(FFTResult),
                             cudaMemcpyDeviceToHost, stream));
    cuda_err(cudaStreamSynchronize(stream));
}
