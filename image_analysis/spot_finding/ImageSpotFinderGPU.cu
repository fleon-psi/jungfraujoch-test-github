// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// GPU Spot finding developed by Hans-Christian Stadler (PSI)
// Copyright (2019-2023) Paul Scherrer Institute

#include <algorithm>

#include "ImageSpotFinderGPU.h"
#include "../../common/JFJochException.h"

struct spot_parameters {
    int32_t width;
    int32_t height;
    float strong_pixel_threshold2;
    int64_t count_threshold;
};

// input      X x Y pixels array
// output     X x Y bit array

static constexpr int WARP_SIZE = 32;    // assume warp size of 32 cuda threads per warp

inline void cuda_err(cudaError_t val) {
    if (val != cudaSuccess)
        throw JFJochException(JFJochExceptionCategory::GPUCUDAError, cudaGetErrorString(val));
}

// Write pixel results to bit array
// params: spot finding parameters
// out: pixel result bit array
// pixel: flat pixel index = bit index into bit array
// val: pixel result
// **NOTE**: assumes sizeof(*out) * 8 == WARP_SIZE
__device__ __forceinline__ void write_result(const spot_parameters& params, uint32_t* out, int32_t pixel, uint8_t val)
{
    static_assert(sizeof(*out) * 8 == WARP_SIZE, "Violation of essential implementation assumption: WARP_SIZE must match output array element type bit size!");
    static constexpr unsigned ALL_THREADS = UINT32_MAX;
    const int32_t laneid = threadIdx.x & (WARP_SIZE - 1);
    unsigned result = __ballot_sync(ALL_THREADS, val);
    const int32_t idx = pixel / WARP_SIZE;      // global uint32_t index
    const int32_t bit = pixel % WARP_SIZE;      // local bit index

    if ((bit >= laneid) && (laneid == 0)) {      // write to upper part of uint32_t
        result <<= bit;
        if (result)
            atomicOr(&out[idx], result);
    } else if ((bit < laneid) && (bit == 0)) {   // write to lower part of uint32_t
        result >>= laneid;
        if (result)
            atomicOr(&out[idx], result);
    }
}

// Determine if pixel could be a spot
// params: spot finding parameters
// val: pixel value
// sum: window sum
// sum2: window sum of squares
// count: window valid pixels count
// return the pixel result: 0-no spot / 1-spot candidate
__device__ __forceinline__ uint8_t pixel_result(const spot_parameters& params, const int64_t val, int64_t sum, int64_t sum2, int64_t count)
{
    sum -= val;
    sum2 -= val * val;
    count -= 1;

    const int64_t var = count * sum2 - (sum * sum);   // This should be divided by ((2*NBX+1) * (2*NBY+1)-1)*((2*NBX+1) * (2*NBY+1))
    const int64_t in_minus_mean = val * count - sum;  // Should be divided by ((2*NBX+1) * (2*NBY+1));

    // The CPU's test (StrongInWindow in ImageSpotFinderCPU.cpp), to the bit: the square stays an
    // integer and meets the ceiling of the float threshold. Compared as float, it rounded past 2^24.
    const int64_t tmp1 = in_minus_mean * in_minus_mean;
    const float tmp2 = var * params.strong_pixel_threshold2;
    bool snr_criterion;

    if (params.strong_pixel_threshold2 == 0.0f)
        snr_criterion = true;
    else
        snr_criterion = (count > ImageSpotFinder::MIN_VALID_PIXELS) && (in_minus_mean > 0)
                        && (tmp1 > static_cast<int64_t>(ceilf(tmp2)));

    // As on the CPU, a threshold of 0 still asks for a positive value.
    bool count_criterion = val > params.count_threshold;

    bool strong_pixel = snr_criterion && count_criterion;
    if (val == INT32_MAX)
        strong_pixel = true;
    else if (val == INT32_MIN)
        strong_pixel = false;
    return strong_pixel ? 1 : 0;
}

// Inclusive prefix sum over the lanes of a warp (modular arithmetic).
template <typename T>
__device__ __forceinline__ T warp_inclusive_scan(T v) {
    const int32_t lane = threadIdx.x & (WARP_SIZE - 1);
    for (int offset = 1; offset < WARP_SIZE; offset *= 2) {
        const T t = __shfl_up_sync(UINT32_MAX, v, offset);
        if (lane >= offset)
            v += t;
    }
    return v;
}

// Sum over the 2 * NBX + 1 = 31 columns of each lane's window, the columns held two per lane: a from
// lane i is column i of the warp's 64, b from lane i is column 32 + i (lane 31 holds no b). Lane l's
// window is columns l + 1 .. l + 31: a of lanes l+1..31 plus b of lanes 0..l-1.
template <typename T>
__device__ __forceinline__ T warp_window_sum(T a, T b) {
    static_assert(2 * ImageSpotFinder::NBX + 1 == WARP_SIZE - 1, "the two-columns-per-lane layout needs a 31-pixel window");
    const int32_t lane = threadIdx.x & (WARP_SIZE - 1);
    const T pa = warp_inclusive_scan(a);
    const T pb = warp_inclusive_scan(b);
    const T total_a = __shfl_sync(UINT32_MAX, pa, WARP_SIZE - 1);
    T pb_before = __shfl_up_sync(UINT32_MAX, pb, 1);
    if (lane < 1)
        pb_before = 0;
    return total_a - pa + pb_before;
}

// Find pixels that could be spots
// in: image input values
// out: pixel result bit array, 1 bit per pixel (0:no/1:candidate spot)
// prev_out: result of a previous pass; its pixels read as INT32_MAX (not counted, and strong).
//           nullptr = no previous pass.
// needed: nullptr, or a bit buffer of the pixels whose result will actually be read by someone who
//         looks within NBX pixels of them (analyze_candidates). A warp whose tile holds no pixel that
//         any of them can reach leaves its tile unwritten.
// params: spot finding parameters
// rowsPerWave: rows per band
//
// One warp per 32 output columns and a band of rows (a "wave", gridDim-independent: the warps are
// numbered group-fastest). Each lane keeps the vertical sums (sum, sum2, count) of two input columns
// over the window's rows in registers - 64 columns for the warp, enough for 32 windows of 31 - and
// slides them one row at a time: the row leaving the window is read again from global memory (it was
// read 31 rows earlier and sits in cache) and the row entering it is added. The horizontal window
// sums come from warp prefix scans, so there is no shared memory and no block-wide synchronisation.
// All sums are integer (modular 64-bit), so the result is exact and independent of the order.
//
// Panel by panel (one panel, the whole image, without a module table): the warps are numbered panel after
// panel, each panel tiled the same way, and every window is clipped to the warp's panel - the FPGA's spot
// finder works module by module the same way. Warp-uniform, so the shuffles and ballots stay collective.
__global__ void analyze_pixel(const int32_t *in, const uint32_t *prev_out, uint32_t *out,
                              const uint32_t *needed, const spot_parameters params, int32_t rowsPerWave,
                              const PanelBox *panels, int32_t npanels)
{
    constexpr int32_t NBX = ImageSpotFinder::NBX;
    const int32_t lane = threadIdx.x & (WARP_SIZE - 1);
    int32_t warp = (blockIdx.x * blockDim.x + threadIdx.x) / WARP_SIZE;
    int32_t p = 0;
    for (; p < npanels; p++) {
        const int32_t n = (panels[p].x1 - panels[p].x0 + WARP_SIZE - 1) / WARP_SIZE
                          * ((panels[p].y1 - panels[p].y0 + rowsPerWave - 1) / rowsPerWave);
        if (warp < n)
            break;
        warp -= n;
    }
    if (p == npanels)
        return;
    const PanelBox b = panels[p];
    const int32_t ngroups = (b.x1 - b.x0 + WARP_SIZE - 1) / WARP_SIZE;
    const int32_t group = warp % ngroups;
    const int32_t wave = warp / ngroups;
    const int32_t rmin = b.y0 + wave * rowsPerWave;
    const int32_t rmax = min(rmin + rowsPerWave, b.y1);

    const int32_t out_col = b.x0 + group * WARP_SIZE + lane;          // the column this lane writes
    const int32_t col_a = b.x0 + group * WARP_SIZE - NBX - 1 + lane;  // the two input columns this lane sums
    const int32_t col_b = col_a + WARP_SIZE;
    const bool use_a = col_a >= b.x0 && col_a < b.x1;
    const bool use_b = lane < WARP_SIZE - 1 && col_b >= b.x0 && col_b < b.x1;

    if (needed != nullptr) {
        // Is any needed pixel within NBX of the tile, rows [rmin, rmax) x columns [c0, c0 + 32)?
        // Each lane checks rows of the dilated band, the columns [c0 - NBX, c0 + 32 + NBX) as the
        // (at most three) words they fall in, masked to exactly that range.
        const int64_t c_lo = max(b.x0 + group * WARP_SIZE - NBX, b.x0);
        const int64_t c_hi = min(b.x0 + group * WARP_SIZE + WARP_SIZE + NBX, b.x1);  // past the last
        bool any = false;
        for (int32_t r = max(rmin - NBX, b.y0) + lane; r < min(rmax + NBX, b.y1) && !any; r += WARP_SIZE) {
            const int64_t first = static_cast<int64_t>(r) * params.width + c_lo;
            const int64_t last = static_cast<int64_t>(r) * params.width + c_hi - 1;
            for (int64_t w = first / 32; w <= last / 32; w++) {
                uint32_t bits = needed[w];
                if (w == first / 32)
                    bits &= UINT32_MAX << (first % 32);
                if (w == last / 32 && last % 32 != 31)
                    bits &= (1U << (last % 32 + 1)) - 1;
                any = any || (bits != 0);
            }
        }
        if (!__any_sync(UINT32_MAX, any))
            return;
    }

    const auto value_at = [&](int32_t row, int32_t col) -> int32_t {
        const int32_t npixel = row * params.width + col;
        const bool sat = prev_out != nullptr && ((prev_out[npixel / 32] & (1U << (npixel % 32))) != 0);
        return sat ? INT32_MAX : in[npixel];
    };

    uint64_t sum_a = 0, sum2_a = 0;
    uint64_t sum_b = 0, sum2_b = 0;
    // The count of a window is at most (2 * NBX + 1)^2, so 32 bits hold it - and halve its scans.
    uint32_t count_a = 0, count_b = 0;
    // Row r of column a or b, or the masked sentinel where the lane has no such column - which, like
    // the sentinels in the image, counts as nothing.
    const auto read_a = [&](int32_t row) { return use_a ? value_at(row, col_a) : INT32_MIN; };
    const auto read_b = [&](int32_t row) { return use_b ? value_at(row, col_b) : INT32_MIN; };
    // Add (sign +1) or remove (-1) one value of a column; sentinels count as nothing.
    const auto slide = [](int32_t v, uint64_t sign, uint64_t &sum, uint64_t &sum2, uint32_t &count) {
        if (v != INT32_MAX && v != INT32_MIN) {
            sum += sign * static_cast<uint64_t>(static_cast<int64_t>(v));
            sum2 += sign * static_cast<uint64_t>(static_cast<int64_t>(v) * v);
            count += static_cast<uint32_t>(sign);
        }
    };

    for (int32_t r = max(rmin - NBX, b.y0); r < min(rmin + NBX, b.y1 - 1) + 1; r++) {
        slide(read_a(r), 1, sum_a, sum2_a, count_a);
        slide(read_b(r), 1, sum_b, sum2_b, count_b);
    }

    for (int32_t row = rmin; row < rmax; row++) {
        // The rows leaving and entering the window are read before the window sums are formed, so the
        // loads are in flight while the scans run rather than after them.
        const bool leave = row - NBX >= b.y0;
        const bool enter = row + NBX + 1 < b.y1;
        const int32_t leave_a = leave ? read_a(row - NBX) : INT32_MIN;
        const int32_t leave_b = leave ? read_b(row - NBX) : INT32_MIN;
        const int32_t enter_a = enter ? read_a(row + NBX + 1) : INT32_MIN;
        const int32_t enter_b = enter ? read_b(row + NBX + 1) : INT32_MIN;
        const int32_t value = (out_col < b.x1) ? value_at(row, out_col) : INT32_MIN;

        const auto sum = static_cast<int64_t>(warp_window_sum(sum_a, sum_b));
        const auto sum2 = static_cast<int64_t>(warp_window_sum(sum2_a, sum2_b));
        const auto count = static_cast<int64_t>(warp_window_sum(count_a, count_b));
        uint8_t val = 0;
        if (out_col < b.x1)
            val = pixel_result(params, value, sum, sum2, count);
        write_result(params, out, row * params.width + out_col, val);

        slide(leave_a, UINT64_MAX, sum_a, sum2_a, count_a);    // -1: the row leaving the window
        slide(leave_b, UINT64_MAX, sum_b, sum2_b, count_b);
        slide(enter_a, 1, sum_a, sum2_a, count_a);
        slide(enter_b, 1, sum_b, sum2_b, count_b);
    }
}

// The second pass of analyze_pixel, evaluated only at the candidate pixels (bit set in cand) instead
// of over the whole image. Used where the caller keeps only (pass-2 result & cand), as the adaptive
// finder does with its ring mask: every other pixel of the dense pass-2 result is discarded, and a
// pixel's pass-2 result depends only on the image and the pass-1 bits inside its own window, so this
// yields exactly those bits. The window is summed directly - the same clipped 31 x 31 box, the same
// exclusion of sentinel and pass-1 pixels, integer sums, the same pixel_result - so the result is
// bit-identical to the dense pass followed by the AND.
//
// One warp per candidate: lane dx (0..30) sums column c + dx - NBX over the window's rows, and the
// warp reduces. The candidate words are scanned 32 at a time, one per lane; a word is owned by one
// warp, which writes it whole, so out needs no atomics (it must be zeroed beforehand).
// The window is clipped to the candidate's panel, as in analyze_pixel; a candidate on no panel is not strong.
__global__ void analyze_candidates(const int32_t *in, const uint32_t *prev_out, const uint32_t *cand,
                                   uint32_t *out, const spot_parameters params, size_t nwords,
                                   const PanelBox *panels, int32_t npanels)
{
    constexpr unsigned ALL_THREADS = UINT32_MAX;
    constexpr int NBX = ImageSpotFinder::NBX;
    const int lane = threadIdx.x & (WARP_SIZE - 1);
    const size_t warp = (static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x) / WARP_SIZE;
    const size_t nwarps = static_cast<size_t>(gridDim.x) * blockDim.x / WARP_SIZE;
    const int32_t npix = params.width * params.height;

    const auto value_at = [&](int32_t pixel) -> int32_t {
        const bool sat = ((prev_out[pixel / 32] & (1U << (pixel % 32))) != 0);
        return sat ? INT32_MAX : in[pixel];
    };

    for (size_t base = warp * WARP_SIZE; base < nwords; base += nwarps * WARP_SIZE) {
        const uint32_t my_word = (base + lane < nwords) ? cand[base + lane] : 0;
        unsigned words = __ballot_sync(ALL_THREADS, my_word != 0);
        while (words) {
            const int src = __ffs(words) - 1;
            words &= words - 1;
            uint32_t bits = __shfl_sync(ALL_THREADS, my_word, src);
            const size_t word = base + src;
            uint32_t result = 0;
            while (bits) {
                const int b = __ffs(bits) - 1;
                bits &= bits - 1;
                const int32_t pixel = static_cast<int32_t>(word * 32 + b);
                if (pixel >= npix)
                    break;
                const int32_t row = pixel / params.width;
                const int32_t col = pixel % params.width + lane - NBX;
                int32_t p = 0;
                while (p < npanels && !(pixel % params.width >= panels[p].x0 && pixel % params.width < panels[p].x1
                                        && row >= panels[p].y0 && row < panels[p].y1))
                    p++;
                if (p == npanels)
                    continue;
                const PanelBox box = panels[p];

                int64_t sum = 0, sum2 = 0;
                int32_t count = 0;
                if (lane < 2 * NBX + 1 && col >= box.x0 && col < box.x1) {
                    // Every read of the column first, all of them unconditional (rows past an edge are
                    // read at the edge and dropped below), so the 2 * (2 * NBX + 1) loads are issued
                    // together. Read through value_at, each pixel's load waited for its previous-pass
                    // bit and each row for the one before: a candidate cost a column of memory
                    // latencies, and a warp walks the candidates of its words one after another.
                    int32_t vals[2 * NBX + 1];
                    uint32_t prev[2 * NBX + 1];
                    #pragma unroll
                    for (int k = 0; k < 2 * NBX + 1; k++) {
                        const int32_t r = min(max(row + k - NBX, box.y0), box.y1 - 1);
                        const int32_t pix = r * params.width + col;
                        vals[k] = in[pix];
                        prev[k] = prev_out[pix / 32] >> (pix % 32);
                    }
                    #pragma unroll
                    for (int k = 0; k < 2 * NBX + 1; k++) {
                        const int32_t r = row + k - NBX;
                        // A previous-pass pixel reads as INT32_MAX, so like the sentinels it is not counted.
                        const int32_t val = vals[k];
                        if (r >= box.y0 && r < box.y1 && (prev[k] & 1u) == 0
                            && val != INT32_MAX && val != INT32_MIN) {
                            sum += val;
                            sum2 += static_cast<int64_t>(val) * val;
                            count += 1;
                        }
                    }
                }
                for (int offset = WARP_SIZE / 2; offset > 0; offset /= 2) {
                    sum += __shfl_down_sync(ALL_THREADS, sum, offset);
                    sum2 += __shfl_down_sync(ALL_THREADS, sum2, offset);
                    count += __shfl_down_sync(ALL_THREADS, count, offset);
                }
                if (lane == 0 && pixel_result(params, value_at(pixel), sum, sum2, count))
                    result |= 1u << b;
            }
            if (lane == 0)
                out[word] = result;
        }
    }
}

ImageSpotFinderGPU::ImageSpotFinderGPU(int32_t in_width, int32_t in_height,
                                       std::shared_ptr<CudaStream> in_stream)
    : ImageSpotFinder(in_width, in_height, false),
      stream(in_stream),
      extractor(in_width, in_height, std::move(in_stream)) {
    gpu_out_0 = CudaDevicePtr<uint32_t>(OutputSize());
    gpu_out_1 = CudaDevicePtr<uint32_t>(OutputSize());
    UploadPanels();
    int device;
    cuda_err(cudaGetDevice(&device));
    int sm_count;
    cuda_err(cudaDeviceGetAttribute(&sm_count, cudaDevAttrMultiProcessorCount, device));
    candidateBlocks = 8 * sm_count;
}

void ImageSpotFinderGPU::UploadPanels() {
    gpu_panels = CudaDevicePtr<PanelBox>(panels.size());
    cuda_err(cudaMemcpyAsync(gpu_panels, panels.data(), panels.size() * sizeof(PanelBox),
                             cudaMemcpyHostToDevice, *stream));
    cuda_err(cudaStreamSynchronize(*stream));
}

void ImageSpotFinderGPU::SetPanels(const DetectorModules &modules) {
    ImageSpotFinder::SetPanels(modules);
    extractor.SetPanels(panels);
    UploadPanels();
}

void ImageSpotFinderGPU::SetResolutionMaskBits(const std::vector<uint32_t> &packed_mask) {
    ImageSpotFinder::SetResolutionMaskBits(packed_mask);
    extractor.SetResolutionMask(res_mask_bits);
}

const std::vector<DiffractionSpot> &ImageSpotFinderGPU::ExtractComponents(const ImagePreprocessorBuffer &image,
                                                                          const SpotFindingSettings &settings) {
    extractor.Extract(gpu_out_1, image.getGPUBuffer(), settings, components);
    // The device labels the whole image at once, so its components come in the order of their first
    // pixel; the host labels panel by panel. Put them panel by panel too (a no-op with one panel), and
    // the two lists are the same list.
    std::stable_sort(components.begin(), components.end(),
                     [](const DiffractionSpot &a, const DiffractionSpot &b) { return a.Panel() < b.Panel(); });
    return components;
}

void ImageSpotFinderGPU::Detect(const ImagePreprocessorBuffer &image, const SpotFindingSettings &settings) {
    RunDetect(image, settings, nullptr);
    // The bit buffer stays on the device - ExtractComponents reads it there.
    cuda_err(cudaStreamSynchronize(*stream));
}

void ImageSpotFinderGPU::DetectAt(const ImagePreprocessorBuffer &image, const SpotFindingSettings &settings,
                                  const uint32_t *gpu_candidates) {
    RunDetect(image, settings, gpu_candidates);
}

void ImageSpotFinderGPU::RunDetect(const ImagePreprocessorBuffer &image, const SpotFindingSettings &settings,
                                   const uint32_t *gpu_candidates) {
    spot_parameters spot_params{};
    spot_params.height = height;
    spot_params.width = width;
    spot_params.strong_pixel_threshold2 = settings.signal_to_noise_threshold * settings.signal_to_noise_threshold;
    spot_params.count_threshold = settings.photon_count_threshold;

    if (2 * NBX + 1 > windowSizeLimit)
        throw JFJochException(JFJochExceptionCategory::SpotFinderError, "nbx exceeds window size limit");
    if (2 * NBX + 1 > windowSizeLimit)
        throw JFJochException(JFJochExceptionCategory::SpotFinderError, "nby exceeds window size limit");
    if (windowSizeLimit > numberOfCudaThreads)
        throw JFJochException(JFJochExceptionCategory::SpotFinderError, "window size limit exceeds number of cuda threads");
    if (windowSizeLimit > spot_params.width)
        throw JFJochException(JFJochExceptionCategory::SpotFinderError, "window size limit exceeds number of columns");
    if (windowSizeLimit > spot_params.height)
        throw JFJochException(JFJochExceptionCategory::SpotFinderError, "window size limit exceeds number of height");

    // With candidates the first pass is wanted only near them, and a warp whose tile is not near any
    // returns at once - so its tiles are made short: the work then follows the candidates closely, and
    // each warp's serial run of rows (the pass is bound by that chain, not by memory) is short. Dense,
    // every tile is worked, and long tiles amortise the 2 * NBX rows each one spends filling its window.
    const int32_t rowsPerWave = (gpu_candidates == nullptr) ? (spot_params.height + numberOfWaves - 1) / numberOfWaves
                                                            : sparseRowsPerWave;
    int32_t nWarps = 0;
    for (const auto &b : panels)
        nWarps += (b.x1 - b.x0 + 31) / 32 * ((b.y1 - b.y0 + rowsPerWave - 1) / rowsPerWave);
    const int32_t warpsPerBlock = numberOfCudaThreads / 32;
    const int32_t nBlocks = (nWarps + warpsPerBlock - 1) / warpsPerBlock;
    const auto npanels = static_cast<int32_t>(panels.size());

    cuda_err(cudaMemsetAsync(gpu_out_0, 0, OutputSize() * sizeof(uint32_t), *stream));
    cuda_err(cudaMemsetAsync(gpu_out_1, 0, OutputSize() * sizeof(uint32_t), *stream));
    // The first pass has no previous one (the classic engine used to hand it the zeroed gpu_out_1).
    analyze_pixel<<<nBlocks, numberOfCudaThreads, 0, *stream>>>
            (image.getGPUBuffer(), nullptr, gpu_out_0, gpu_candidates, spot_params, rowsPerWave, gpu_panels, npanels);
    cuda_err(cudaGetLastError());
    if (gpu_candidates == nullptr)
        analyze_pixel<<<nBlocks, numberOfCudaThreads, 0, *stream>>>
                (image.getGPUBuffer(), gpu_out_0, gpu_out_1, nullptr, spot_params, rowsPerWave, gpu_panels, npanels);
    else
        analyze_candidates<<<candidateBlocks, 256, 0, *stream>>>
                (image.getGPUBuffer(), gpu_out_0, gpu_candidates, gpu_out_1, spot_params, OutputSize(),
                 gpu_panels, npanels);
    cuda_err(cudaGetLastError());
}
