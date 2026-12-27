// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "WilsonOutliersGPU.h"

#include <algorithm>
#include <cmath>
#include <string>

#include <cub/device/device_radix_sort.cuh>
#include <cub/device/device_segmented_radix_sort.cuh>
#include <cub/device/device_select.cuh>

#include "../indexing/CUDAMemHelpers.h"
#include "../../common/JFJochException.h"

// Each step below is the step of WilsonOutliers.cpp with the same name; read that file for why. What
// this file adds is only how each one is made to give the host's bits:
//  * an order the host sorts into is a total order there (d, then index; unit, then index), so a
//    stable radix sort of the indices in ascending order reaches the same sequence;
//  * a sum is taken by one thread over its shell or its reflection, in the host's order;
//  * nvcc would fuse a product into the add that follows it, which the host build does not
//    (-ffp-contract=off), so every such product is rounded on its own with __dmul_rn;
//  * a median is an order statistic - a value, the same however it is found - and is read off a sort;
//  * the logarithms (t, z, u, the tail scale) are taken on the host, from counts and medians
//    downloaded for it, because the device's log is not the host's.
namespace {
    constexpr int THREADS = 256;
    constexpr size_t OBS_PER_SHELL = 2000;   // WilsonOutliers.cpp
    constexpr CudaAlloc ALLOC = CudaAlloc::SynchronousAfterWorkBeside;

    void cuda_err(cudaError_t val) {
        if (val != cudaSuccess)
            throw JFJochException(JFJochExceptionCategory::GPUCUDAError, cudaGetErrorString(val));
    }

    unsigned Blocks(size_t n) { return static_cast<unsigned>(std::max<size_t>(1, (n + THREADS - 1) / THREADS)); }

    __device__ __forceinline__ bool Judged(const WilsonObservation &o) {
        return o.unit >= 0 && o.d > 0.0f && o.d < WILSON_OUTLIER_D_MAX && isfinite(o.I)
               && o.sigma > 0.0f && isfinite(o.sigma);
    }

    __global__ void JudgedKernel(int n, const WilsonObservation *obs, uint8_t *flag, int32_t *index, float *d) {
        const int i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i >= n) return;
        flag[i] = Judged(obs[i]) ? 1 : 0;
        index[i] = i;
        d[i] = obs[i].d;
    }

    // lower_e2 of WilsonOutliers.cpp.
    __device__ __forceinline__ double LowerE2(float I, float sigma, float epsilon, double z, double mu) {
        return __dadd_rn(double(I), -__dmul_rn(z, double(sigma))) / __dmul_rn(double(epsilon), mu);
    }

    struct Sorted {   // the judged observations in d order, one array per field
        const float *I, *sigma, *epsilon;
        const uint8_t *centric;
    };

    __global__ void GatherKernel(int n, const WilsonObservation *obs, const int32_t *idx, float *I, float *sigma,
                                 float *epsilon, uint8_t *centric) {
        const int j = blockIdx.x * blockDim.x + threadIdx.x;
        if (j >= n) return;
        const WilsonObservation &o = obs[idx[j]];
        I[j] = o.I; sigma[j] = o.sigma; epsilon[j] = o.epsilon; centric[j] = o.centric ? 1 : 0;
    }

    // One thread per shell: <I/epsilon> without the observations the plain bound calls improbable, and
    // whether it is established; plus the shell's acentric count.
    __global__ void ShellMeanKernel(int n_shells, const int64_t *shell_start, Sorted so, double z, double t,
                                    double *mu, uint8_t *valid, int64_t *n_acentric) {
        const int sh = blockIdx.x * blockDim.x + threadIdx.x;
        if (sh >= n_shells) return;
        const int64_t lo = shell_start[sh], hi = shell_start[sh + 1];
        double sum = 0.0;
        size_t cnt = 0;
        for (int64_t j = lo; j < hi; ++j) {
            sum = __dadd_rn(sum, double(__fdiv_rn(so.I[j], so.epsilon[j])));
            ++cnt;
        }
        double sum_kept = 0.0, sum2_kept = 0.0;
        size_t cnt_kept = 0;
        int64_t acentric = 0;
        for (int64_t j = lo; j < hi; ++j) {
            const double bound = so.centric[j] ? 2.0 * t : t;
            if (!so.centric[j]) ++acentric;
            if (sum > 0.0 && LowerE2(so.I[j], so.sigma[j], so.epsilon[j], z, sum / double(cnt)) > bound)
                continue;
            const double x = __fdiv_rn(so.I[j], so.epsilon[j]);
            sum_kept = __dadd_rn(sum_kept, x);
            sum2_kept = __dadd_rn(sum2_kept, __dmul_rn(x, x));
            ++cnt_kept;
        }
        mu[sh] = 0.0;
        valid[sh] = 0;
        n_acentric[sh] = 0;
        if (cnt_kept < 2) return;
        const double nk = double(cnt_kept);
        const double m = sum_kept / nk;
        const double var = fmax(0.0, (sum2_kept - __dmul_rn(__dmul_rn(nk, m), m)) / (nk - 1.0));
        mu[sh] = m;
        valid[sh] = m > 0.0 && m > __dmul_rn(z, sqrt(var / nk));
        n_acentric[sh] = valid[sh] ? acentric : 0;
    }

    // Position j's shell, for the per-observation kernels (shell_of is the inverse of shell_start).
    __global__ void ShellOfKernel(int n_shells, const int64_t *shell_start, int32_t *shell_of) {
        const int sh = blockIdx.x * blockDim.x + threadIdx.x;
        if (sh >= n_shells) return;
        for (int64_t j = shell_start[sh]; j < shell_start[sh + 1]; ++j) shell_of[j] = sh;
    }

    // sigma / (epsilon <I/epsilon>), whose median per shell says whether the shell measures the tail.
    __global__ void NoiseRatioKernel(int n, Sorted so, const int32_t *shell_of, const double *mu, double *v) {
        const int j = blockIdx.x * blockDim.x + threadIdx.x;
        if (j >= n) return;
        v[j] = double(so.sigma[j]) / __dmul_rn(double(so.epsilon[j]), mu[shell_of[j]]);
    }

    __global__ void ShellMedianKernel(int n_shells, const int64_t *shell_start, const double *sorted, double *median) {
        const int sh = blockIdx.x * blockDim.x + threadIdx.x;
        if (sh >= n_shells) return;
        const int64_t lo = shell_start[sh], hi = shell_start[sh + 1];
        median[sh] = hi > lo ? sorted[lo + (hi - lo) / 2] : 0.0;
    }

    // The acentric excess over u in the shells that measure the tail.
    __global__ void ExcessKernel(int n, Sorted so, const int32_t *shell_of, const double *mu,
                                 const uint8_t *measures_tail, double u, double *excess, uint8_t *flag) {
        const int j = blockIdx.x * blockDim.x + threadIdx.x;
        if (j >= n) return;
        const int sh = shell_of[j];
        flag[j] = 0;
        if (!measures_tail[sh] || so.centric[j]) return;
        const double e2 = double(so.I[j]) / __dmul_rn(double(so.epsilon[j]), mu[sh]);
        if (e2 > u) {
            excess[j] = e2 - u;
            flag[j] = 1;
        }
    }

    // e2 and improbable of every observation in a valid shell, at its own index; tested[i] marks it.
    __global__ void ImprobableKernel(int n, Sorted so, const int32_t *idx, const int32_t *shell_of,
                                     const double *mu, const uint8_t *valid, double z, double t,
                                     double tail_scale, float *e2, uint8_t *improbable, uint8_t *tested) {
        const int j = blockIdx.x * blockDim.x + threadIdx.x;
        if (j >= n) return;
        const int sh = shell_of[j];
        if (!valid[sh]) return;
        const int i = idx[j];
        e2[i] = float(double(so.I[j]) / __dmul_rn(double(so.epsilon[j]), mu[sh]));
        const double bound = so.centric[j] ? 2.0 * t : t;
        improbable[i] = LowerE2(so.I[j], so.sigma[j], so.epsilon[j], z, mu[sh]) > __dmul_rn(tail_scale, bound);
        tested[i] = 1;
    }

    __global__ void UnitKeyKernel(int n, const WilsonObservation *obs, const int32_t *tested, uint32_t *unit) {
        const int q = blockIdx.x * blockDim.x + threadIdx.x;
        if (q >= n) return;
        unit[q] = static_cast<uint32_t>(obs[tested[q]].unit);
    }

    __global__ void UnitStartKernel(int n, const uint32_t *unit, uint8_t *starts, int32_t *pos) {
        const int q = blockIdx.x * blockDim.x + threadIdx.x;
        if (q >= n) return;
        starts[q] = q == 0 || unit[q] != unit[q - 1];
        pos[q] = q;
    }

    // One thread per reflection: the decision of WilsonOutliers.cpp on its observations, in its order.
    __global__ void UnitDecisionKernel(int n_units, const int32_t *unit_start, int n_tested, const int32_t *tested,
                                       const WilsonObservation *obs, const uint8_t *improbable, double z,
                                       uint8_t *rejected) {
        const int u = blockIdx.x * blockDim.x + threadIdx.x;
        if (u >= n_units) return;
        const int lo = unit_start[u], hi = u + 1 < n_units ? unit_start[u + 1] : n_tested;
        for (int q = lo; q < hi; ++q) {
            const int i = tested[q];
            if (!improbable[i]) continue;
            const int64_t mate = -obs[i].hkl;
            size_t n_probable = 0, n_others = 0;
            double sw = 0.0, swI = 0.0;
            for (int r = lo; r < hi; ++r) {
                const WilsonObservation &o = obs[tested[r]];
                if (r == q || (improbable[tested[r]] && mate != 0 && o.hkl == mate)) continue;
                ++n_others;
                if (improbable[tested[r]] || o.clipped) continue;
                const double w = 1.0 / __dmul_rn(double(o.sigma), double(o.sigma));
                sw = __dadd_rn(sw, w);
                swI = __dadd_rn(swI, __dmul_rn(w, double(o.I)));
                ++n_probable;
            }
            bool reject = n_others == 0;
            if (2 * n_probable > n_others) {
                const WilsonObservation &o = obs[i];
                reject = fabs(double(o.I) - swI / sw)
                         > __dmul_rn(z, sqrt(__dadd_rn(__dmul_rn(double(o.sigma), double(o.sigma)), 1.0 / sw)));
            }
            if (reject) rejected[i] = 1;
        }
    }

    template <typename T>
    void Download(std::vector<T> &out, const T *src, size_t n, cudaStream_t stream) {
        out.resize(n);
        if (n > 0)
            cuda_err(cudaMemcpyAsync(out.data(), src, n * sizeof(T), cudaMemcpyDeviceToHost, stream));
    }

    // The positions where flag is set, in ascending order (a stable compaction of `in`).
    int Compact(const int32_t *in, const uint8_t *flag, int32_t *out, int n, cudaStream_t stream) {
        CudaDevicePtr<int> n_out(1, ALLOC);
        size_t bytes = 0;
        cuda_err(cub::DeviceSelect::Flagged(nullptr, bytes, in, flag, out, n_out.get(), n, stream));
        CudaDevicePtr<uint8_t> scratch(std::max<size_t>(bytes, 1), ALLOC);
        cuda_err(cub::DeviceSelect::Flagged(scratch.get(), bytes, in, flag, out, n_out.get(), n, stream));
        int h = 0;
        cuda_err(cudaMemcpyAsync(&h, n_out.get(), sizeof(int), cudaMemcpyDeviceToHost, stream));
        cuda_err(cudaStreamSynchronize(stream));
        return h;
    }
}

WilsonOutlierResult WilsonOutliersGPU(const std::vector<WilsonObservation> &obs, double alpha) {
    WilsonOutlierResult out;
    out.rejected.assign(obs.size(), 0);
    out.e2.assign(obs.size(), NAN);
    const int n_obs = static_cast<int>(obs.size());
    if (n_obs == 0)
        return out;

    // Observations (28 bytes) + ~13 more 4-8 byte arrays of the same length, and the sort scratch.
    constexpr size_t BYTES_PER_OBS = 96;
    size_t free_bytes = 0;
    if (!cuda_memory_available(BYTES_PER_OBS * obs.size(), free_bytes))
        throw JFJochException(JFJochExceptionCategory::GPUCUDAError,
                              "Wilson outlier test: " + std::to_string(obs.size()) + " observations need "
                              + std::to_string(BYTES_PER_OBS * obs.size() >> 20) + " MiB of GPU memory, "
                              + std::to_string(free_bytes >> 20) + " MiB free - run on the CPU (rugnux --no-gpu)");

    CudaStream stream;
    CudaDevicePtr<WilsonObservation> d_obs(obs.size(), ALLOC);
    cuda_err(cudaMemcpyAsync(d_obs, obs.data(), obs.size() * sizeof(WilsonObservation), cudaMemcpyHostToDevice,
                             stream));

    // The judged observations, in index order, then sorted by d (descending; ties keep index order).
    CudaDevicePtr<uint8_t> flag(obs.size(), ALLOC);
    CudaDevicePtr<int32_t> all_index(obs.size(), ALLOC), judged(obs.size(), ALLOC), idx(obs.size(), ALLOC);
    CudaDevicePtr<float> d_all(obs.size(), ALLOC), d_judged(obs.size(), ALLOC), d_sorted(obs.size(), ALLOC);
    JudgedKernel<<<Blocks(obs.size()), THREADS, 0, stream>>>(n_obs, d_obs, flag, all_index, d_all);
    cuda_err(cudaGetLastError());
    const int n = Compact(all_index, flag, judged, n_obs, stream);
    if (n == 0)
        return out;
    {
        // d of the judged observations, in the same order as `judged`.
        size_t bytes = 0;
        CudaDevicePtr<int> n_sel(1, ALLOC);
        cuda_err(cub::DeviceSelect::Flagged(nullptr, bytes, d_all.get(), flag.get(), d_judged.get(), n_sel.get(),
                                            n_obs, stream));
        CudaDevicePtr<uint8_t> scratch(std::max<size_t>(bytes, 1), ALLOC);
        cuda_err(cub::DeviceSelect::Flagged(scratch.get(), bytes, d_all.get(), flag.get(), d_judged.get(),
                                            n_sel.get(), n_obs, stream));
        bytes = 0;
        cuda_err(cub::DeviceRadixSort::SortPairsDescending(nullptr, bytes, d_judged.get(), d_sorted.get(),
                                                           judged.get(), idx.get(), n, 0, 32, stream));
        CudaDevicePtr<uint8_t> sort_scratch(std::max<size_t>(bytes, 1), ALLOC);
        cuda_err(cub::DeviceRadixSort::SortPairsDescending(sort_scratch.get(), bytes, d_judged.get(), d_sorted.get(),
                                                           judged.get(), idx.get(), n, 0, 32, stream));
    }

    d_all = CudaDevicePtr<float>(); d_judged = CudaDevicePtr<float>(); d_sorted = CudaDevicePtr<float>();

    const double p = alpha / (2.0 * static_cast<double>(n));
    const double t = std::log(1.0 / p);
    const double z = std::sqrt(2.0 * std::log(1.0 / (2.0 * p)));

    const size_t n_shells = std::max<size_t>(1, static_cast<size_t>(n) / OBS_PER_SHELL);
    std::vector<int64_t> shell_start(n_shells + 1);
    for (size_t sh = 0; sh <= n_shells; ++sh)
        shell_start[sh] = static_cast<int64_t>((sh * static_cast<size_t>(n) + n_shells - 1) / n_shells);
    CudaDevicePtr<int64_t> d_shell_start(n_shells + 1, ALLOC);
    cuda_err(cudaMemcpyAsync(d_shell_start, shell_start.data(), (n_shells + 1) * sizeof(int64_t),
                             cudaMemcpyHostToDevice, stream));

    CudaDevicePtr<float> s_I(n, ALLOC), s_sigma(n, ALLOC), s_eps(n, ALLOC);
    CudaDevicePtr<uint8_t> s_centric(n, ALLOC);
    GatherKernel<<<Blocks(n), THREADS, 0, stream>>>(n, d_obs, idx, s_I, s_sigma, s_eps, s_centric);
    cuda_err(cudaGetLastError());
    const Sorted so{s_I, s_sigma, s_eps, s_centric};
    const int ns = static_cast<int>(n_shells);

    CudaDevicePtr<double> mu(n_shells, ALLOC);
    CudaDevicePtr<uint8_t> valid(n_shells, ALLOC);
    CudaDevicePtr<int64_t> acentric(n_shells, ALLOC);
    CudaDevicePtr<int32_t> shell_of(n, ALLOC);
    ShellMeanKernel<<<Blocks(n_shells), THREADS, 0, stream>>>(ns, d_shell_start, so, z, t, mu, valid, acentric);
    cuda_err(cudaGetLastError());
    ShellOfKernel<<<Blocks(n_shells), THREADS, 0, stream>>>(ns, d_shell_start, shell_of);
    cuda_err(cudaGetLastError());

    // The median noise ratio of each shell: each shell's values sorted on their own.
    CudaDevicePtr<double> v(n, ALLOC), v_sorted(n, ALLOC);
    NoiseRatioKernel<<<Blocks(n), THREADS, 0, stream>>>(n, so, shell_of, mu, v);
    cuda_err(cudaGetLastError());
    {
        size_t bytes = 0;
        cuda_err(cub::DeviceSegmentedRadixSort::SortKeys(nullptr, bytes, v.get(), v_sorted.get(), n, ns,
                                                         d_shell_start.get(), d_shell_start.get() + 1, 0, 64,
                                                         stream));
        CudaDevicePtr<uint8_t> scratch(std::max<size_t>(bytes, 1), ALLOC);
        cuda_err(cub::DeviceSegmentedRadixSort::SortKeys(scratch.get(), bytes, v.get(), v_sorted.get(), n, ns,
                                                         d_shell_start.get(), d_shell_start.get() + 1, 0, 64,
                                                         stream));
    }
    CudaDevicePtr<double> noise_median(n_shells, ALLOC);
    ShellMedianKernel<<<Blocks(n_shells), THREADS, 0, stream>>>(ns, d_shell_start, v_sorted, noise_median);
    cuda_err(cudaGetLastError());
    std::vector<double> h_mu, h_noise_median;
    std::vector<uint8_t> h_valid;
    std::vector<int64_t> h_acentric;
    Download(h_mu, mu.get(), n_shells, stream);
    Download(h_valid, valid.get(), n_shells, stream);
    Download(h_acentric, acentric.get(), n_shells, stream);
    Download(h_noise_median, noise_median.get(), n_shells, stream);
    cuda_err(cudaStreamSynchronize(stream));
    v = CudaDevicePtr<double>(); v_sorted = CudaDevicePtr<double>();

    size_t n_acentric = 0;
    for (size_t sh = 0; sh < n_shells; ++sh)
        n_acentric += static_cast<size_t>(h_acentric[sh]);
    const double u = std::max(0.0, std::log(static_cast<double>(n_acentric) / 100.0));
    std::vector<uint8_t> measures_tail(n_shells, 0);
    for (size_t sh = 0; sh < n_shells; ++sh) {
        const int64_t lo = shell_start[sh], hi = shell_start[sh + 1];
        if (!h_valid[sh] || hi == lo) continue;
        measures_tail[sh] = z * h_noise_median[sh] <= u;
    }
    CudaDevicePtr<uint8_t> d_measures_tail(n_shells, ALLOC);
    cuda_err(cudaMemcpyAsync(d_measures_tail, measures_tail.data(), n_shells, cudaMemcpyHostToDevice, stream));

    // The tail's scale: the median excess, read off the sorted excesses.
    {
        CudaDevicePtr<double> excess(n, ALLOC), kept(n, ALLOC);
        CudaDevicePtr<uint8_t> eflag(n, ALLOC);
        ExcessKernel<<<Blocks(n), THREADS, 0, stream>>>(n, so, shell_of, mu, d_measures_tail, u, excess, eflag);
        cuda_err(cudaGetLastError());
        CudaDevicePtr<int> n_sel(1, ALLOC);
        size_t bytes = 0;
        cuda_err(cub::DeviceSelect::Flagged(nullptr, bytes, excess.get(), eflag.get(), kept.get(), n_sel.get(), n,
                                            stream));
        CudaDevicePtr<uint8_t> scratch(std::max<size_t>(bytes, 1), ALLOC);
        cuda_err(cub::DeviceSelect::Flagged(scratch.get(), bytes, excess.get(), eflag.get(), kept.get(),
                                            n_sel.get(), n, stream));
        int n_excess = 0;
        cuda_err(cudaMemcpyAsync(&n_excess, n_sel.get(), sizeof(int), cudaMemcpyDeviceToHost, stream));
        cuda_err(cudaStreamSynchronize(stream));
        if (n_excess > 0) {
            bytes = 0;
            cuda_err(cub::DeviceRadixSort::SortKeys(nullptr, bytes, kept.get(), excess.get(), n_excess, 0, 64,
                                                    stream));
            CudaDevicePtr<uint8_t> sort_scratch(std::max<size_t>(bytes, 1), ALLOC);
            cuda_err(cub::DeviceRadixSort::SortKeys(sort_scratch.get(), bytes, kept.get(), excess.get(), n_excess,
                                                    0, 64, stream));
            double mid = 0.0;
            cuda_err(cudaMemcpyAsync(&mid, excess.get() + n_excess / 2, sizeof(double), cudaMemcpyDeviceToHost,
                                     stream));
            cuda_err(cudaStreamSynchronize(stream));
            out.tail_scale = std::max(1.0, mid / std::log(2.0));
        }
    }
    out.bound = out.tail_scale * t;

    // Which observations are improbable; the tested ones in index order, then by reflection.
    CudaDevicePtr<float> e2(obs.size(), ALLOC);
    CudaDevicePtr<uint8_t> improbable(obs.size(), ALLOC), tested_flag(obs.size(), ALLOC), rejected(obs.size(), ALLOC);
    cuda_err(cudaMemcpyAsync(e2, out.e2.data(), obs.size() * sizeof(float), cudaMemcpyHostToDevice, stream));
    cuda_err(cudaMemsetAsync(improbable, 0, obs.size(), stream));
    cuda_err(cudaMemsetAsync(tested_flag, 0, obs.size(), stream));
    cuda_err(cudaMemsetAsync(rejected, 0, obs.size(), stream));
    ImprobableKernel<<<Blocks(n), THREADS, 0, stream>>>(n, so, idx, shell_of, mu, valid, z, t, out.tail_scale, e2,
                                                        improbable, tested_flag);
    cuda_err(cudaGetLastError());
    const int n_tested = Compact(all_index, tested_flag, judged, n_obs, stream);
    out.n_tested = static_cast<size_t>(n_tested);
    if (n_tested > 0) {
        CudaDevicePtr<uint32_t> unit(n_tested, ALLOC), unit_sorted(n_tested, ALLOC);
        UnitKeyKernel<<<Blocks(n_tested), THREADS, 0, stream>>>(n_tested, d_obs, judged, unit);
        cuda_err(cudaGetLastError());
        size_t bytes = 0;
        cuda_err(cub::DeviceRadixSort::SortPairs(nullptr, bytes, unit.get(), unit_sorted.get(), judged.get(),
                                                 idx.get(), n_tested, 0, 32, stream));
        CudaDevicePtr<uint8_t> scratch(std::max<size_t>(bytes, 1), ALLOC);
        cuda_err(cub::DeviceRadixSort::SortPairs(scratch.get(), bytes, unit.get(), unit_sorted.get(), judged.get(),
                                                 idx.get(), n_tested, 0, 32, stream));
        // idx now holds `tested` in (unit, index) order.
        UnitStartKernel<<<Blocks(n_tested), THREADS, 0, stream>>>(n_tested, unit_sorted, flag, all_index);
        cuda_err(cudaGetLastError());
        const int n_units = Compact(all_index, flag, judged, n_tested, stream);
        UnitDecisionKernel<<<Blocks(n_units), THREADS, 0, stream>>>(n_units, judged, n_tested, idx, d_obs,
                                                                    improbable, z, rejected);
        cuda_err(cudaGetLastError());
        // all_index was overwritten with 0..n_tested-1 above; nothing reads it after this.
    }
    cuda_err(cudaMemcpyAsync(out.rejected.data(), rejected, obs.size(), cudaMemcpyDeviceToHost, stream));
    cuda_err(cudaMemcpyAsync(out.e2.data(), e2, obs.size() * sizeof(float), cudaMemcpyDeviceToHost, stream));
    cuda_err(cudaStreamSynchronize(stream));
    for (const uint8_t r : out.rejected) out.n_rejected += r;
    return out;
}
