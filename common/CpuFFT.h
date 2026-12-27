// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <complex>
#include <cstddef>
#include <vector>

// Single-precision CPU FFTs on pocketfft (the header vendored with gemmi). There are no plans to make:
// every call is a whole transform, safe from several threads at once.
//
// Arrays are row-major (the last axis fastest) and the transforms unnormalised, the forward one with
// exp(-2 pi i k.x), as FFTW's. A real transform halves the last axis in `axes` (n/2 + 1 complex values
// along it). Strides count elements of the array they belong to - floats on the real side, complex values
// on the complex side; without them the array is contiguous. `nthreads` splits one transform's lines.
namespace cpu_fft {

using Shape = std::vector<size_t>;
using Strides = std::vector<std::ptrdiff_t>;

// Real -> complex, forward. `shape` is the real array's.
void R2C(const Shape &shape, const Strides &stride_in, const Strides &stride_out, const Shape &axes,
         const float *in, std::complex<float> *out, size_t nthreads = 1);
void R2C(const Shape &shape, const Shape &axes, const float *in, std::complex<float> *out, size_t nthreads = 1);

// Complex -> real, backward (exp(+2 pi i k.x)). `shape` is the real array's. `in` is overwritten, as by
// FFTW's c2r: the complex axes are transformed in place before the real one.
void C2R(const Shape &shape, const Shape &axes, std::complex<float> *in, float *out, size_t nthreads = 1);

// Complex -> complex, in place.
void C2C(const Shape &shape, const Strides &stride, const Shape &axes, bool forward, std::complex<float> *data,
         size_t nthreads = 1);
void C2C(const Shape &shape, const Shape &axes, bool forward, std::complex<float> *data, size_t nthreads = 1);

// The smallest length >= n that is a product of 2, 3, 5 and 7: quick here, and what CudaFFT needs.
size_t SmoothSize(size_t n);

}  // namespace cpu_fft
