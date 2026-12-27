// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>
#include "../common/CUDAWrapper.h"

#ifdef JFJOCH_USE_CUDA

#include <array>
#include <cmath>
#include <complex>
#include <cstring>
#include <random>

#include "../common/CpuFFT.h"
#include "../common/CudaFFT.h"

namespace {

// The largest difference of `a` from `b`, relative to the RMS of `b`.
double LargestError(const std::vector<float> &a, const std::vector<float> &b) {
    double largest = 0, sum = 0;
    for (size_t i = 0; i < a.size(); i++) {
        largest = std::max(largest, std::abs(static_cast<double>(a[i]) - b[i]));
        sum += static_cast<double>(b[i]) * b[i];
    }
    return largest / std::sqrt(sum / b.size());
}

template <class Transform>
std::vector<float> OnDevice(const std::vector<float> &in, size_t out_size, cudaStream_t stream, Transform transform) {
    CudaDevicePtr<float> d_in(in.size()), d_out(out_size);
    std::vector<float> out(out_size);
    REQUIRE(cudaMemcpyAsync(d_in, in.data(), in.size() * sizeof(float), cudaMemcpyHostToDevice, stream) == cudaSuccess);
    REQUIRE(transform(d_in.get(), d_out.get()) == cudaSuccess);
    REQUIRE(cudaMemcpyAsync(out.data(), d_out, out_size * sizeof(float), cudaMemcpyDeviceToHost, stream) == cudaSuccess);
    REQUIRE(cudaStreamSynchronize(stream) == cudaSuccess);
    return out;
}

} // namespace

// Every radix, odd and even rows, columns in one and in two steps, batches and transforms in place: as CpuFFT's
// to rounding, and the same bits every time.
TEST_CASE("CudaFFT_AsCpuFFT", "[CudaFFT]") {
    if (get_gpu_count() == 0)
        SKIP("No CUDA GPU present");
    const auto [n, batch] = GENERATE(table<std::vector<int>, int>({
        {{1}, 3}, {{2}, 3}, {{3}, 3}, {{4}, 3}, {{15}, 5}, {{1000}, 7},
        {{2187}, 33}, {{3150}, 100}, {{8192}, 5}, {{12250}, 2}, {{7203}, 3}, {{15000}, 3}, {{16384}, 2},
        {{36, 40, 2}, 1}, {{6, 5}, 1}, {{1, 64}, 2}, {{49, 35}, 3}, {{1050, 1029}, 1}, {{1225, 60}, 2},
        {{8, 7, 6}, 1}, {{30, 24, 54}, 4}, {{96, 100, 72}, 1}}));
    CAPTURE(n, batch);

    cpu_fft::Shape shape{static_cast<size_t>(batch)}, axes;
    for (size_t i = 0; i < n.size(); i++) {
        shape.push_back(n[i]);
        axes.push_back(i + 1);
    }
    const size_t nx = n.back(), row = 2 * (nx / 2 + 1);
    size_t rows = batch;
    for (size_t i = 0; i + 1 < n.size(); i++)
        rows *= n[i];

    std::mt19937 rng(1);
    std::vector<float> real(rows * nx), spectrum(rows * row), back(rows * nx);
    for (float &x : real)
        x = static_cast<float>(rng() % 1000) - 499.5f;
    cpu_fft::R2C(shape, axes, real.data(), reinterpret_cast<std::complex<float> *>(spectrum.data()));

    CudaStream stream;
    CudaFFTPlan forward({.n = n, .type = CudaFFTType::R2C, .batch = batch}, stream);
    const auto r2c = [&](float *in, float *out) { return forward.R2C(in, reinterpret_cast<float2 *>(out)); };
    const std::vector<float> d_spectrum = OnDevice(real, spectrum.size(), stream, r2c);
    CHECK(LargestError(d_spectrum, spectrum) < 3e-6);
    CHECK(d_spectrum == OnDevice(real, spectrum.size(), stream, r2c));

    CudaFFTPlan backward({.n = n, .type = CudaFFTType::C2R, .batch = batch}, stream);
    const std::vector<float> d_real = OnDevice(spectrum, real.size(), stream, [&](float *in, float *out) {
        return backward.C2R(reinterpret_cast<float2 *>(in), out);
    });
    std::vector<float> in = spectrum;
    cpu_fft::C2R(shape, axes, reinterpret_cast<std::complex<float> *>(in.data()), back.data());
    CHECK(LargestError(d_real, back) < 3e-6);

    std::vector<float> padded_real(rows * row);
    for (size_t r = 0; r < rows; r++)
        std::copy_n(&real[r * nx], nx, &padded_real[r * row]);
    CudaFFTPlan forward_in_place({.n = n, .type = CudaFFTType::R2C, .batch = batch, .in_place = true}, stream);
    CHECK(d_spectrum == OnDevice(padded_real, spectrum.size(), stream, [&](float *data, float *out) {
        const cudaError_t err = forward_in_place.R2C(data, reinterpret_cast<float2 *>(data));
        return err != cudaSuccess ? err : cudaMemcpyAsync(out, data, spectrum.size() * sizeof(float),
                                                          cudaMemcpyDeviceToDevice, stream);
    }));

    CudaFFTPlan in_place({.n = n, .type = CudaFFTType::C2R, .batch = batch, .in_place = true}, stream);
    const std::vector<float> padded = OnDevice(spectrum, spectrum.size(), stream, [&](float *data, float *out) {
        const cudaError_t err = in_place.C2R(reinterpret_cast<float2 *>(data), data);
        return err != cudaSuccess ? err : cudaMemcpyAsync(out, data, spectrum.size() * sizeof(float),
                                                          cudaMemcpyDeviceToDevice, stream);
    });
    for (size_t r = 0; r < rows; r++)
        REQUIRE(std::memcmp(&padded[r * row], &d_real[r * nx], nx * sizeof(float)) == 0);
}

// A corner of the real array, with the rest zero or not wanted: the same bits as the whole array gives. The real array
// is the work area of both transforms, long enough for it.
TEST_CASE("CudaFFT_Corner", "[CudaFFT]") {
    if (get_gpu_count() == 0)
        SKIP("No CUDA GPU present");
    const auto [n, corner] = GENERATE(table<std::vector<int>, std::vector<int>>({
        {{36, 40}, {17, 19}}, {{36, 40}, {35, 38}}, {{49, 35}, {20, 11}}, {{1050, 1024}, {520, 501}}, {{1029, 60}, {1000, 60}}}));
    CAPTURE(n, corner);
    const size_t whole = n[0] * n[1], spectrum_size = 2 * n[0] * (n[1] / 2 + 1);
    const int stored = corner[1] / 2 * 2;   // what C2R of an even row may store

    std::mt19937 rng(1);
    std::vector<float> part(spectrum_size, NAN), zeroed(whole, 0);
    for (int y = 0; y < corner[0]; y++)
        for (int x = 0; x < corner[1]; x++)
            part[y * corner[1] + x] = zeroed[y * n[1] + x] = static_cast<float>(rng() % 1000) - 499.5f;

    CudaStream stream;
    CudaDevicePtr<char> work(spectrum_size * sizeof(float));
    CudaFFTPlan forward({.n = n}, stream), forward_part({.n = n, .corner = corner}, stream, work.get());
    const std::vector<float> spectrum = OnDevice(zeroed, spectrum_size, stream, [&](float *in, float *out) {
        return forward.R2C(in, reinterpret_cast<float2 *>(out));
    });
    CHECK(spectrum == OnDevice(part, spectrum_size, stream, [&](float *in, float *out) {
        forward_part.SetWorkArea(in);
        return forward_part.R2C(in, reinterpret_cast<float2 *>(out));
    }));

    CudaFFTPlan backward({.n = n, .type = CudaFFTType::C2R}, stream);
    CudaFFTPlan backward_part({.n = n, .type = CudaFFTType::C2R, .corner = {corner[0], stored}}, stream, work.get());
    const std::vector<float> real = OnDevice(spectrum, whole, stream, [&](float *in, float *out) {
        return backward.C2R(reinterpret_cast<float2 *>(in), out);
    });
    const std::vector<float> real_part = OnDevice(spectrum, spectrum_size, stream, [&](float *in, float *out) {
        backward_part.SetWorkArea(out);
        return backward_part.C2R(reinterpret_cast<float2 *>(in), out, 0.3f);
    });
    for (int y = 0; y < corner[0]; y++)
        for (int x = 0; x < stored; x++)
            REQUIRE(real_part[y * stored + x] == 0.3f * real[y * n[1] + x]);
}

// Of a sphere of coefficients: the same bits as the whole transform gives where they count, forward and backward.
TEST_CASE("CudaFFT_Counting", "[CudaFFT]") {
    if (get_gpu_count() == 0)
        SKIP("No CUDA GPU present");
    const std::vector<int> n = GENERATE(std::vector<int>{36, 40, 54}, std::vector<int>{45, 28, 35},
                                        std::vector<int>{1, 60, 48}, std::vector<int>{64, 1, 2},
                                        std::vector<int>{2, 2, 1},
                                        std::vector<int>{1050, 12, 20}, std::vector<int>{12, 1050, 20},
                                        std::vector<int>{800, 6, 30});
    const double reach = GENERATE(0.3, 0.67, 1.0);
    CAPTURE(n, reach);
    const int nxc = n[2] / 2 + 1;
    const size_t rows = static_cast<size_t>(n[0]) * n[1], points = rows * n[2], coefficients = rows * nxc;

    CudaFFTShape whole{.n = n}, whole_back{.n = n, .type = CudaFFTType::C2R};
    CudaFFTShape some = whole, some_back = whole_back;
    std::mt19937 rng(1);
    std::vector<float> spectrum(2 * coefficients), real(points);
    for (float &x : real)
        x = static_cast<float>(rng() % 1000) - 499.5f;
    std::vector<size_t> counted;
    for (int w = -(n[0] / 2); w <= n[0] / 2; w++)
        for (int v = -(n[1] / 2); v <= n[1] / 2; v++)
            for (int u = 0; u < nxc; u++) {
                if (std::hypot(2.0 * w / n[0], 2.0 * v / n[1], 2.0 * u / n[2]) > reach)
                    continue;
                // some by their Friedel mates' indices
                const std::array<int, 3> k = u > 0 && rng() % 2 ? std::array{-w, -v, -u} : std::array{w, v, u};
                some.Count(k);
                some_back.Count(k);
                const size_t row = static_cast<size_t>((w + n[0]) % n[0]) * n[1] + (v + n[1]) % n[1], i = row * nxc + u;
                counted.push_back(i);
                spectrum[2 * i] = static_cast<float>(rng() % 1000) - 499.5f;
                spectrum[2 * i + 1] = static_cast<float>(rng() % 1000) - 499.5f;
            }

    CudaStream stream;
    const auto forward = [&](const CudaFFTShape &shape) {
        CudaFFTPlan plan(shape, stream);
        return OnDevice(real, 2 * coefficients, stream, [&](float *in, float *out) {
            return plan.R2C(in, reinterpret_cast<float2 *>(out));
        });
    };
    const auto backward = [&](const CudaFFTShape &shape) {
        CudaFFTPlan plan(shape, stream);
        return OnDevice(spectrum, points, stream, [&](float *in, float *out) {
            return plan.C2R(reinterpret_cast<float2 *>(in), out);
        });
    };
    const std::vector<float> all = forward(whole), part = forward(some);
    for (const size_t i : counted)
        REQUIRE(std::memcmp(&all[2 * i], &part[2 * i], 2 * sizeof(float)) == 0);
    CHECK(backward(whole_back) == backward(some_back));
}

TEST_CASE("CudaFFT_RefusesOtherLengths", "[CudaFFT]") {
    if (get_gpu_count() == 0) {
        WARN("No CUDA GPU present. Skipping CudaFFT_RefusesOtherLengths");
        return;
    }
    CHECK_NOTHROW(CudaFFTPlan({.n = {CUDA_FFT_MAX_ROW}}));
    CHECK_THROWS(CudaFFTPlan({.n = {CUDA_FFT_MAX_ROW + 1}}));
    CHECK_THROWS(CudaFFTPlan({.n = {16464}}));
    CHECK_THROWS(CudaFFTPlan({.n = {3142}}));
    CHECK_THROWS(CudaFFTPlan({.n = {11, 16}}));
}

#endif
