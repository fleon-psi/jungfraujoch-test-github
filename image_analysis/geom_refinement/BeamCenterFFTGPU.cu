// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "BeamCenterFFTGPU.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include <cuComplex.h>
#include <cuda_runtime.h>

#include "../indexing/CUDAMemHelpers.h"
#include "../../common/CudaFFT.h"

namespace {

constexpr int BLOCK = 256;
// Blocks in the greedy search's reduction. Each returns one candidate, and the last step of the
// reduction is done on the host over that many - a thousand is far below what a download costs and
// far above what the card needs to stay busy.
constexpr int SHORTLIST_BLOCKS = 1024;

// Every buffer here is read by work on the legacy NULL stream - the kernels, the transforms and the
// copies below are all queued there - so none of them may come from the pool. A pooled buffer is
// freed with cudaFreeAsync on the thread's allocation stream, which is non-blocking and so not
// ordered after the NULL stream: the free completed at once while a Suppress or an inverse transform
// was still writing, and the pool handed those bytes to the analysis engines being built on other
// workers at the same moment, or unmapped them. cudaFree synchronises the device first.
constexpr CudaAlloc ALLOC = CudaAlloc::Synchronous;

int Blocks(int64_t n) { return static_cast<int>((n + BLOCK - 1) / BLOCK); }

void Check(cudaError_t err, const char *what) {
    if (err != cudaSuccess)
        throw JFJochException(JFJochExceptionCategory::GPUCUDAError, what);
}

// The size of the transforms of an h x w image: twice the image, and as the CPU engine pads it.
int64_t PaddedRows(int64_t h) { return BeamCenterFFTPadSize(2 * h); }
int64_t PaddedColumns(int64_t w) { return 2 * BeamCenterFFTPadSize(w); }
int64_t SpectrumSize(int64_t h, int64_t w) { return PaddedRows(h) * (PaddedColumns(w) / 2 + 1); }

// They read an image and write its 2h x 2w convolution surface.
CudaFFTPlan PointPlan(CudaFFTType type, int64_t h, int64_t w, void *work_area) {
    const int times = type == CudaFFTType::R2C ? 1 : 2;
    return CudaFFTPlan({.n = {static_cast<int>(PaddedRows(h)), static_cast<int>(PaddedColumns(w))}, .type = type,
                        .corner = {static_cast<int>(times * h), static_cast<int>(times * w)}}, nullptr, work_area);
}

__global__ void SquareInPlace(float *data, int64_t n) {
    const int64_t i = blockIdx.x * static_cast<int64_t>(blockDim.x) + threadIdx.x;
    if (i < n)
        data[i] *= data[i];
}

__global__ void MultiplySpectra(const float2 *u, const float2 *v, float2 *out,
                                int64_t n) {
    const int64_t i = blockIdx.x * static_cast<int64_t>(blockDim.x) + threadIdx.x;
    if (i < n)
        out[i] = cuCmulf(u[i], v[i]);
}

// The masked Pearson, elementwise in double, exactly as BeamCenterPointScore does it on the host -
// the numerator and the denominator are cancellations of large near-equal terms. The score replaces C,
// which nothing wants afterwards.
__global__ void PearsonKernel(float *C, const float *S, const float *D, const float *Q, int64_t n, double lim,
                              double variance_limit) {
    const int64_t i = blockIdx.x * static_cast<int64_t>(blockDim.x) + threadIdx.x;
    if (i >= n)
        return;
    const double d = D[i];
    if (d <= lim) {
        C[i] = -INFINITY;
        return;
    }
    const double q = Q[i];
    const double s = S[i];
    const double num = d * C[i] - s * s;
    const double den = d * q - s * s;
    C[i] = den > d * d * variance_limit ? static_cast<float>(num / den) : -INFINITY;
}

// The host's rule for the greedy search, so the device finds the same peak: a strictly greater
// value wins, among equal values the lower index does, and an index of -1 means "nothing found"
// (which is what a surface of -infinity leaves, and what ends the shortlist).
__device__ bool TakeRight(float lv, int64_t li, float rv, int64_t ri) {
    if (ri < 0)
        return false;
    if (li < 0)
        return true;
    return rv > lv || (rv == lv && ri < li);
}

__global__ void BlockBest(const float *r, int64_t n, float *block_value, int64_t *block_index) {
    __shared__ float sv[BLOCK];
    __shared__ int64_t si[BLOCK];
    float bv = -INFINITY;
    int64_t bi = -1;
    for (int64_t i = blockIdx.x * static_cast<int64_t>(blockDim.x) + threadIdx.x; i < n;
         i += static_cast<int64_t>(gridDim.x) * blockDim.x)
        if (r[i] > bv) {   // increasing i, so the lowest index among equal values is the one kept
            bv = r[i];
            bi = i;
        }
    sv[threadIdx.x] = bv;
    si[threadIdx.x] = bi;
    for (unsigned stride = blockDim.x / 2; stride > 0; stride /= 2) {
        __syncthreads();
        if (threadIdx.x < stride
            && TakeRight(sv[threadIdx.x], si[threadIdx.x], sv[threadIdx.x + stride],
                         si[threadIdx.x + stride])) {
            sv[threadIdx.x] = sv[threadIdx.x + stride];
            si[threadIdx.x] = si[threadIdx.x + stride];
        }
    }
    if (threadIdx.x == 0) {
        block_value[blockIdx.x] = sv[0];
        block_index[blockIdx.x] = si[0];
    }
}

// The non-maximum suppression square around a peak that has been taken.
__global__ void Suppress(float *r, int64_t w, int64_t x0, int64_t x1, int64_t y0, int64_t y1) {
    const int64_t cols = x1 - x0 + 1;
    const int64_t i = blockIdx.x * static_cast<int64_t>(blockDim.x) + threadIdx.x;
    if (i >= (y1 - y0 + 1) * cols)
        return;
    const int64_t y = i / cols;
    r[(y0 + y) * w + x0 + (i - y * cols)] = -INFINITY;
}

void CheckLastKernel(const char *what) {
    Check(cudaGetLastError(), what);
}

// The four convolutions, left on the device: 2h x 2w, normalised, at the start of their buffers.
struct PointSurfacesDevice {
    CudaDevicePtr<float> C, S, D, Q;
};

PointSurfacesDevice TransformPoint(const std::vector<float> &a, const std::vector<float> &m,
                                   int64_t h, int64_t w) {
    const int64_t nspectrum = SpectrumSize(h, w);

    // Five buffers the size of a spectrum are all there is: every inverse transform has one that is no longer
    // needed as its work area, and leaves its surface there.
    const auto buffer = [&] { return CudaDevicePtr<float>(2 * nspectrum, ALLOC); };
    CudaDevicePtr<float> image = buffer(), work = buffer(), A = buffer(), A2 = buffer(), M = buffer();
    const CudaFFTPlan fwd = PointPlan(CudaFFTType::R2C, h, w, work.get());
    CudaFFTPlan inv = PointPlan(CudaFFTType::C2R, h, w, work.get());

    const auto upload = [&](const std::vector<float> &src) {
        Check(cudaMemcpy(image.get(), src.data(), h * w * sizeof(float), cudaMemcpyHostToDevice),
              "BeamCenterFFT: image upload failed");
    };
    const auto spectrum = [](CudaDevicePtr<float> &x) { return reinterpret_cast<float2 *>(x.get()); };
    const auto forward = [&](CudaDevicePtr<float> &out) {
        Check(fwd.R2C(image, spectrum(out)), "BeamCenterFFT: forward transform failed");
    };
    // The product of two spectra goes to `product`, which may be one of them and is lost.
    const float norm = 1.0f / (static_cast<float>(PaddedRows(h)) * static_cast<float>(PaddedColumns(w)));
    const auto convolution = [&](CudaDevicePtr<float> &u, CudaDevicePtr<float> &v, CudaDevicePtr<float> &product,
                                 CudaDevicePtr<float> &surface) {
        MultiplySpectra<<<Blocks(nspectrum), BLOCK>>>(spectrum(u), spectrum(v), spectrum(product), nspectrum);
        CheckLastKernel("BeamCenterFFT: spectrum product failed");
        inv.SetWorkArea(surface.get());
        Check(inv.C2R(spectrum(product), surface, norm), "BeamCenterFFT: inverse transform failed");
    };

    upload(a);
    forward(A);
    SquareInPlace<<<Blocks(h * w), BLOCK>>>(image.get(), h * w);
    CheckLastKernel("BeamCenterFFT: squaring failed");
    forward(A2);
    upload(m);
    forward(M);

    PointSurfacesDevice out;
    convolution(A2, M, A2, image);
    out.Q = std::move(image);
    convolution(A, M, A2, work);
    out.S = std::move(work);
    convolution(A, A, A, A2);
    out.C = std::move(A2);
    convolution(M, M, M, A);
    out.D = std::move(A);
    return out;
}

// The masked Pearson over the four surfaces, leaving the score in `surf.C`.
void ScorePoint(PointSurfacesDevice &surf, int64_t h, int64_t w, float min_pair_fraction,
                double global_variance) {
    const int64_t ncrop = 4 * h * w;
    CudaDevicePtr<float> block_value(SHORTLIST_BLOCKS, ALLOC);
    CudaDevicePtr<int64_t> block_index(SHORTLIST_BLOCKS, ALLOC);
    BlockBest<<<SHORTLIST_BLOCKS, BLOCK>>>(surf.D.get(), ncrop, block_value.get(),
                                           block_index.get());
    CheckLastKernel("BeamCenterFFT: pair-count maximum failed");
    std::vector<float> values(SHORTLIST_BLOCKS);
    Check(cudaMemcpy(values.data(), block_value.get(), values.size() * sizeof(float),
                     cudaMemcpyDeviceToHost),
          "BeamCenterFFT: pair-count maximum download failed");
    float d_max = 0.0f;   // as on the host, where the running maximum starts at zero
    for (float v : values)
        d_max = std::max(d_max, v);

    PearsonKernel<<<Blocks(ncrop), BLOCK>>>(surf.C.get(), surf.S.get(), surf.D.get(), surf.Q.get(), ncrop,
                                            min_pair_fraction * static_cast<double>(d_max),
                                            BEAM_CENTER_VARIANCE_FLOOR * global_variance);
    CheckLastKernel("BeamCenterFFT: masked Pearson failed");
}

} // namespace

BeamCenterConvSurfaces2D BeamCenterFFTGPU::PointSurfaces(const std::vector<float> &a,
                                                         const std::vector<float> &m, int64_t h,
                                                         int64_t w) {
    // The four surfaces brought back as the interface describes them. Nothing in the pipeline asks
    // for this any more - PointShortlist below keeps them on the device - but the shared host code
    // is written on them and the parity test compares them, so the engine still supplies them.
    PointSurfacesDevice surf = TransformPoint(a, m, h, w);
    const size_t ncrop = static_cast<size_t>(4 * h * w);

    BeamCenterConvSurfaces2D out;
    auto download = [&](const CudaDevicePtr<float> &src, std::vector<float> &dst) {
        dst.resize(ncrop);
        Check(cudaMemcpy(dst.data(), src.get(), ncrop * sizeof(float), cudaMemcpyDeviceToHost),
              "BeamCenterFFT: surface download failed");
    };
    download(surf.C, out.C);
    download(surf.S, out.S);
    download(surf.D, out.D);
    download(surf.Q, out.Q);
    return out;
}

std::vector<float> BeamCenterFFTGPU::PointScoreSurface(const std::vector<float> &a,
                                                       const std::vector<float> &m, int64_t h,
                                                       int64_t w, float min_pair_fraction,
                                                       double global_variance) {
    PointSurfacesDevice surf = TransformPoint(a, m, h, w);
    ScorePoint(surf, h, w, min_pair_fraction, global_variance);
    std::vector<float> out(static_cast<size_t>(4 * h * w));
    Check(cudaMemcpy(out.data(), surf.C.get(), out.size() * sizeof(float), cudaMemcpyDeviceToHost),
          "BeamCenterFFT: score download failed");
    return out;
}

std::vector<BeamCenterFFTCandidate>
BeamCenterFFTGPU::PointShortlist(const std::vector<float> &a, const std::vector<float> &m,
                                 int64_t h, int64_t w, const BeamCenterFFTSettings &settings,
                                 double global_variance) {
    PointSurfacesDevice surf = TransformPoint(a, m, h, w);
    ScorePoint(surf, h, w, settings.min_pair_fraction, global_variance);

    // The greedy search, peak by peak, where the surface is. Each round reduces it to one candidate
    // per block and the host picks between those by the same rule, so the answer is the host's and
    // does not depend on how the reduction was split.
    const int64_t surface_h = 2 * h, surface_w = 2 * w;
    const int64_t n = surface_h * surface_w;
    const int64_t d = std::lround(2.0f * settings.nms_radius_pxl);
    CudaDevicePtr<float> block_value(SHORTLIST_BLOCKS, ALLOC);
    CudaDevicePtr<int64_t> block_index(SHORTLIST_BLOCKS, ALLOC);
    std::vector<float> values(SHORTLIST_BLOCKS);
    std::vector<int64_t> indices(SHORTLIST_BLOCKS);

    std::vector<BeamCenterFFTCandidate> out;
    for (int k = 0; k < settings.candidates_point; k++) {
        BlockBest<<<SHORTLIST_BLOCKS, BLOCK>>>(surf.C.get(), n, block_value.get(),
                                               block_index.get());
        CheckLastKernel("BeamCenterFFT: peak search failed");
        Check(cudaMemcpy(values.data(), block_value.get(), values.size() * sizeof(float),
                         cudaMemcpyDeviceToHost),
              "BeamCenterFFT: peak download failed");
        Check(cudaMemcpy(indices.data(), block_index.get(), indices.size() * sizeof(int64_t),
                         cudaMemcpyDeviceToHost),
              "BeamCenterFFT: peak download failed");

        int64_t best = -1;
        float best_v = -std::numeric_limits<float>::infinity();
        for (int b = 0; b < SHORTLIST_BLOCKS; b++)
            if (indices[b] >= 0
                && (values[b] > best_v || (values[b] == best_v && indices[b] < best)))
                best_v = values[b], best = indices[b];
        if (best < 0 || !std::isfinite(best_v))
            break;

        const int64_t iy = best / surface_w, ix = best % surface_w;
        out.push_back({static_cast<float>(ix) / 2.0f, static_cast<float>(iy) / 2.0f, best_v});
        const int64_t y0 = std::max<int64_t>(0, iy - d), y1 = std::min(surface_h - 1, iy + d);
        const int64_t x0 = std::max<int64_t>(0, ix - d), x1 = std::min(surface_w - 1, ix + d);
        Suppress<<<Blocks((y1 - y0 + 1) * (x1 - x0 + 1)), BLOCK>>>(surf.C.get(), surface_w, x0, x1,
                                                                   y0, y1);
        CheckLastKernel("BeamCenterFFT: peak suppression failed");
    }
    return out;
}

size_t BeamCenterFFTGPU::DeviceMemoryNeeded(int64_t width, int64_t height) {
    return 5 * SpectrumSize(height, width) * sizeof(float2);
}

bool BeamCenterFFTGPU::FitsInDeviceMemory(int64_t width, int64_t height) {
    static_assert(2 * MAX_WIDTH == CUDA_FFT_MAX_ROW);
    if (width > MAX_WIDTH)
        return false;
    const size_t needed = DeviceMemoryNeeded(width, height);
    size_t free_bytes = 0, total_bytes = 0;
    Check(cudaMemGetInfo(&free_bytes, &total_bytes), "Beam centre FFT: reading the device memory");
    return needed <= total_bytes / 2;
}
