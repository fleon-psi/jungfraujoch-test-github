// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "../image_analysis/indexing/CUDAMemHelpers.h"

// Single-precision real transforms on the GPU, in one, two or three dimensions, with the semantics of CpuFFT's:
// arrays row-major, the last axis fastest and halved to n/2 + 1 on the complex side; R2C forward, exp(-2 pi i k.x),
// C2R backward, overwriting its input; both unnormalised. Every length is a product of 2, 3, 5 and 7
// (cpu_fft::SmoothSize), the last one at most CUDA_FFT_MAX_ROW, or half that if odd and C2R.
enum class CudaFFTType { R2C, C2R };

struct CudaFFTShape {
    std::vector<int> n;               // the real array's size
    CudaFFTType type = CudaFFTType::R2C;
    int batch = 1;                    // such arrays, one after the other
    bool in_place = false;            // real and complex array are the same: a real row takes 2 (n/2 + 1) floats
    // Of one two-dimensional array: only this corner of the real array is in memory, corner[0] rows of corner[1]
    // points. R2C takes the rest as zero, C2R does not store it. C2R of an even row stores an even number of points.
    std::vector<int> corner;
    // Of one three-dimensional array where only some coefficients count, for each point of the first two axes how many
    // of the first coefficients of its rows do. Empty: all count.
    std::array<std::vector<int>, 2> counting;

    // Coefficient k, its indices of either sign, counts. Once this is called those it was not called for do not: R2C
    // leaves them undefined, and C2R takes them to be zero, which they must be.
    void Count(const std::array<int, 3> &k);
};

// What the 64 kB of shared memory that a block can have on every card hold.
constexpr int CUDA_FFT_MAX_ROW = 16384;

// Lines of `length` points, transformed in shared memory in stages that each join 2 to 8, 10 or 15 transforms at a time.
struct CudaFFTLines {
    int length = 0;
    int copies = 1;         // only the first length / copies points are not zero, see Stage
    int stages = 0;
    uint64_t radices = 0;   // four bits a stage, the first one's lowest. An array would be copied to local memory.
    int stage_roots = 0;    // where the plan's table holds the roots of unity of the stages,
    int axis_roots = 0;     // and those of the whole axis, exp(-2 pi i k / n)
    int order = 0;          // where the plan's other table holds the order in which the first stage writes,
    int joined = 0;         // and two numbers for each stage: the transforms it leaves, and an Inverse
    int size = 0;           // points of shared memory that a line takes, the gaps among them:
    int gap = 0;            // in a real line, so many unused points
    unsigned unit = 0;      // after every so many of its own (as an Inverse)

    __host__ __device__ int Radix(int stage) const { return static_cast<int>(radices >> (4 * stage) & 15); }
};

// What a kernel needs to transform the plan's rows itself, with cuda_fft::Transform (CudaFFTStages.h).
struct CudaFFTRow {
    CudaFFTLines lines;
    const float2 *roots;
    const int *order;
};

// Lines along an axis other than the last: `inner` neighbouring ones, in `mid` groups, in `outer` arrays.
struct CudaFFTColumns {
    CudaFFTLines lines;
    int inner = 1, mid = 1, outer = 1;
    size_t stride_in = 0, stride_out = 0;   // between the points of a line
    size_t mid_in = 0, mid_out = 0;         // between groups
    size_t outer_stride = 0;                // between arrays
    int filled = 0;                         // points of the axis from this one on are zero and not read
    // Where the plan's table of indices holds how many lines of each array count, and in how many lines point k
    // counts; -1: all.
    int array_lines = -1, point_lines = -1;
    bool twist = false;                     // point k of a line of group j is multiplied by exp(-2 pi i j k / n)
    bool from_work = false, to_work = false;
};

// The transform of `shape` on the current device, on `stream`. Making one compiles nothing: it is a table of roots
// of unity and one of indices, some kB. Its work area is `work_area` (at least WorkBytes() long; only an axis longer
// than 512 other than the last needs one) or, given none, one of its own; transforms that run at the same time need
// one each. It may be the real array, if that is as long: C2R uses it before it writes the result, R2C after it has
// read its input, which is lost.
class CudaFFTPlan {
    CudaFFTShape shape_;
    int rows_ = 0;
    int counting_ = 0;   // the first coefficients of the rows, beyond which none counts
    CudaFFTLines row_;
    std::vector<CudaFFTLines> padded_rows_;   // of a one-dimensional array, by falling `copies`, the last one with 1
    std::vector<CudaFFTColumns> columns_;
    std::vector<float2> host_roots_;   // roots_ is copied from it when the stream gets there
    CudaDevicePtr<float2> roots_;
    std::vector<int> host_order_;      // the same for order_
    CudaDevicePtr<int> order_;
    CudaDevicePtr<char> own_work_;
    void *work_ = nullptr;
    cudaStream_t stream_ = nullptr;

    int RealRow() const;   // floats from one real row to the next
    cudaError_t Columns(float2 *data) const;
public:
    CudaFFTPlan() = default;
    explicit CudaFFTPlan(const CudaFFTShape &shape, cudaStream_t stream = nullptr, void *work_area = nullptr);
    ~CudaFFTPlan();
    CudaFFTPlan(CudaFFTPlan &&) = default;
    CudaFFTPlan &operator=(CudaFFTPlan &&other);

    static size_t WorkBytes(const CudaFFTShape &shape);
    size_t WorkBytes() const { return WorkBytes(shape_); }
    // Of a one-dimensional R2C plan, for rows that are zero from point `filled` on. The bits depend on `filled`, too.
    CudaFFTRow Row(int filled) const;

    // Another work area for the transforms that follow, in a plan made with one.
    void SetWorkArea(void *work_area) { work_ = work_area; }

    cudaError_t R2C(const float *in, float2 *out) const;
    // The result is multiplied by `scale`.
    cudaError_t C2R(float2 *in, float *out, float scale = 1) const;
};
