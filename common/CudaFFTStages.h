// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "CudaFFT.h"

// The transform of lines in shared memory, on the device, for CudaFFT's own kernels and for a kernel that makes its
// lines or uses their transforms without global memory in between (CudaFFTPlan::Row).
//
// The fused operations are explicit and the compiler makes no others (--fmad=false), so every GPU generation
// computes the same bits.

namespace cuda_fft {

// Threads of a block. The registers of a multiprocessor hold two blocks of MAX_THREADS or four of THREADS.
constexpr int THREADS = 256;
constexpr int MAX_THREADS = 512;
constexpr int LONG_ROW = 6000;   // points of a real row that MAX_THREADS transform faster

__device__ inline float2 operator+(float2 a, float2 b) { return {a.x + b.x, a.y + b.y}; }
__device__ inline float2 operator-(float2 a, float2 b) { return {a.x - b.x, a.y - b.y}; }
__device__ inline float2 Conj(float2 a) { return {a.x, -a.y}; }
__device__ inline float2 MinusI(float2 a) { return {a.y, -a.x}; }   // -i a
__device__ inline float2 Mul(float2 a, float2 b) {
    return {fmaf(a.x, b.x, -(a.y * b.y)), fmaf(a.x, b.y, a.y * b.x)};
}

// cos and sin of 2 pi m / P for m = 1 ... P / 2
template <int P> struct Roots;
template <> struct Roots<3> {
    static constexpr float c[] = {-0.5f};
    static constexpr float s[] = {0.866025403784438647f};
};
template <> struct Roots<5> {
    static constexpr float c[] = {0.309016994374947424f, -0.809016994374947424f};
    static constexpr float s[] = {0.951056516295153572f, 0.587785252292473129f};
};
template <> struct Roots<7> {
    static constexpr float c[] = {0.623489801858733531f, -0.222520933956314404f, -0.900968867902419126f};
    static constexpr float s[] = {0.781831482468029809f, 0.974927912181823607f, 0.433883739117558120f};
};

template <int P> __host__ __device__ constexpr float Cos(int m) { return m % P <= P / 2 ? Roots<P>::c[m % P - 1] : Roots<P>::c[P - m % P - 1]; }
template <int P> __host__ __device__ constexpr float Sin(int m) { return m % P <= P / 2 ? Roots<P>::s[m % P - 1] : -Roots<P>::s[P - m % P - 1]; }

// x0 + sum over j of cos(2 pi j K / P) sum_j and of sin(2 pi j K / P) diff_j
template <int P, int K, int J>
__device__ void OddSum(const float2 *sum, const float2 *diff, float2 &even, float2 &odd) {
    constexpr float c = Cos<P>(J * K), s = Sin<P>(J * K);
    even = {fmaf(c, sum[J].x, even.x), fmaf(c, sum[J].y, even.y)};
    odd = J == 1 ? float2{s * diff[J].x, s * diff[J].y} : float2{fmaf(s, diff[J].x, odd.x), fmaf(s, diff[J].y, odd.y)};
    if constexpr (J < P / 2)
        OddSum<P, K, J + 1>(sum, diff, even, odd);
}

template <int P, int K>
__device__ void OddOutputs(float2 x0, const float2 *sum, const float2 *diff, float2 *x) {
    float2 even = x0, odd;
    OddSum<P, K, 1>(sum, diff, even, odd);
    x[K] = even + MinusI(odd);
    x[P - K] = even - MinusI(odd);
    if constexpr (K < P / 2)
        OddOutputs<P, K + 1>(x0, sum, diff, x);
}

// The forward transform of R points, by definition for an odd R, the terms j and R - j taken together.
// Described in Singleton (1969) IEEE Trans. Audio Electroacoust. 17, 93-103.
template <int R>
__device__ void Butterfly(float2 *x) {
    float2 sum[R / 2 + 1], diff[R / 2 + 1];
    const float2 x0 = x[0];
#pragma unroll
    for (int j = 1; j <= R / 2; j++) {
        sum[j] = x[j] + x[R - j];
        diff[j] = x[j] - x[R - j];
        x[0] = x[0] + sum[j];
    }
    OddOutputs<R, 1>(x0, sum, diff, x);
}

template <>
__device__ inline void Butterfly<1>(float2 *) {}

template <>
__device__ inline void Butterfly<2>(float2 *x) {
    const float2 a = x[0];
    x[0] = a + x[1];
    x[1] = a - x[1];
}

template <>
__device__ inline void Butterfly<4>(float2 *x) {
    const float2 a = x[0] + x[2], b = x[0] - x[2], c = x[1] + x[3], d = MinusI(x[1] - x[3]);
    x[0] = a + c;
    x[1] = b + d;
    x[2] = a - c;
    x[3] = b - d;
}

// A and B without a common factor: B transforms of A points, then A of B points, and no roots of unity in between.
// Good (1958) J. R. Stat. Soc. B 20, 361-372.
template <int A, int B>
__device__ void ButterflyOf(float2 *x) {
    float2 y[B][A], z[B];
#pragma unroll
    for (int b = 0; b < B; b++) {
#pragma unroll
        for (int a = 0; a < A; a++)
            y[b][a] = x[(B * a + A * b) % (A * B)];
        Butterfly<A>(y[b]);
    }
#pragma unroll
    for (int a = 0; a < A; a++) {
#pragma unroll
        for (int b = 0; b < B; b++)
            z[b] = y[b][a];
        Butterfly<B>(z);
#pragma unroll
        for (int k = a; k < A * B; k += A)
            x[k] = z[k % B];
    }
}

template <>
__device__ inline void Butterfly<6>(float2 *x) { ButterflyOf<3, 2>(x); }

template <>
__device__ inline void Butterfly<10>(float2 *x) { ButterflyOf<5, 2>(x); }

template <>
__device__ inline void Butterfly<15>(float2 *x) { ButterflyOf<5, 3>(x); }

template <>
__device__ inline void Butterfly<8>(float2 *x) {
    constexpr float h = 0.707106781186547524f;
    float2 e[4] = {x[0], x[2], x[4], x[6]}, o[4] = {x[1], x[3], x[5], x[7]};
    Butterfly<4>(e);
    Butterfly<4>(o);
    o[1] = {h * (o[1].x + o[1].y), h * (o[1].y - o[1].x)};
    o[2] = MinusI(o[2]);
    o[3] = {h * (o[3].y - o[3].x), -h * (o[3].x + o[3].y)};
#pragma unroll
    for (int k = 0; k < 4; k++) {
        x[k] = e[k] + o[k];
        x[k + 4] = e[k] - o[k];
    }
}

// The inverse of d > 1, 2^32 / d rounded up, and i / d with it: exact as long as i d < 2^32, and both are within a line.
// With an inverse of 0 the quotient is 0.
// Granlund & Montgomery (1994) Proc. ACM SIGPLAN Conf. Program. Lang. Des. Implement., 61-72.
__host__ __device__ inline unsigned Inverse(int d) { return 0xffffffffu / d + 1; }
__device__ inline int Quotient(int i, unsigned inverse) { return static_cast<int>(__umulhi(i, inverse)); }

// One stage: transforms of `done` points are joined, R at a time, in place in shared memory, where point p of
// line l is s[(p << shift) + l]. The first stage takes its points from load(line, point), in their natural
// order, and the last one hands them to store(line, point, value).
// Decimation in time: Cooley & Tukey (1965) Math. Comput. 19, 297-301; with the digits reversed first, in place,
// and radices mixed: Gentleman & Sande (1966) Proc. AFIPS Fall Joint Comput. Conf. 29, 563-578.
// The stage leaves `groups` transforms; `inverse` is that of `done`, and `lines` how many of the 1 << shift lines there
// are.
template <int R, class Load, class Store>
__device__ void Stage(float2 *s, const CudaFFTLines &f, const float2 *roots, const int *order, int shift, int lines,
                      int done, int groups, unsigned inverse, const Load &load, const Store &store) {
    const int m = done * groups;
    for (int i = threadIdx.x; i < m << shift; i += blockDim.x) {
        const int b = i >> shift, line = i & ((1 << shift) - 1);
        if (line >= lines)
            continue;
        const int k = done == 1 ? 0 : b - Quotient(b, inverse) * done;
        const int p = done == 1 ? order[f.order + b] : (b - k) * R + k;
        float2 *t = s + (p << shift) + line, x[R];
        if (done == 1)
#pragma unroll
            for (int j = 0; j < R; j++)
                x[j] = load(line, b + j * m);
        else
#pragma unroll
            for (int j = 0; j < R; j++)
                x[j] = j == 0 ? t[0] : Mul(t[j * done << shift], roots[f.stage_roots + j * done + k]);
        Butterfly<R>(x);
#pragma unroll
        for (int j = 0; j < R; j++) {
            if (groups == 1)
                store(line, p + j * done, x[j]);
            else
                t[j * done << shift] = x[j];
        }
    }
}

// Where point p of a real line is in shared memory. Without gaps, the threads of a warp would ask one bank for the points
// of a line whose length is a multiple of a power of two.
__device__ inline int Place(const CudaFFTLines &f, int p) { return p + Quotient(p, f.unit) * f.gap; }

// The same for real points. The transform of m of them is its first m / 2 + 1 points, the others being their
// conjugates, and stays in the m floats of its input: the real part of point k at k, the imaginary one at m - k.
// Real-valued transforms: Sorensen et al. (1987) IEEE Trans. ASSP 35, 849-863.
// The transform of a point and copies - 1 zeros is that point, `copies` times: of a line that ends in so many zeros
// the first stage starts from such transforms, done = copies, and no stage makes them.
// `inverse` is that of done / 2 + 1.
// Leaving out operations on zeros: Markel (1971) IEEE Trans. Audio Electroacoust. 19, 305-311.
template <int R, class Load>
__device__ void Stage(float *s, const CudaFFTLines &f, const float2 *roots, const int *order, int shift, int lines,
                      int done, int groups, unsigned inverse, const Load &load) {
    const int size = done * R, half = done / 2 + 1, step = Place(f, done) << shift;
    const bool first = done == f.copies;
    for (int i = threadIdx.x; i < groups * half << shift; i += blockDim.x) {
        const int b = i >> shift, line = i & ((1 << shift) - 1);
        if (line >= lines)
            continue;
        const int group = done == 1 ? b : Quotient(b, inverse), k = b - group * half;
        const bool real = k == 0 || 2 * k == done;   // point k of a transform of `done` real points is real
        const int start = first ? order[f.order + group] : group * size;
        // points k and done - k of the first of the R transforms; the others follow at every `step`
        float *up = s + (Place(f, start + k) << shift) + line, *down = s + (Place(f, start + done - k) << shift) + line;
        float2 x[R];
#pragma unroll
        for (int j = 0; j < R; j++)
            x[j] = {first ? load(line, group + j * groups) : up[j * step], 0};
        if (!first && !real)
#pragma unroll
            for (int j = 0; j < R; j++)
                x[j].y = down[j * step];
        if (done > 1)
#pragma unroll
            for (int j = 1; j < R; j++) {
                const float2 root = roots[f.stage_roots + j * done + k];
                x[j] = first ? float2{x[j].x * root.x, x[j].x * root.y} : Mul(x[j], root);
            }
        Butterfly<R>(x);
#pragma unroll
        for (int j = 0; j < R; j++) {
            // x[j] is point j done + k of the result. In the upper half its conjugate, point (R - j) done - k, is stored
            // instead, unless k or done - k has stored that already.
            const bool upper = 2 * j >= R;
            const bool real_out = (k == 0 && (j == 0 || 2 * j == R)) || (2 * k == done && 2 * j + 1 == R);
            float *a = up + j * step, *b = down + (R - 1 - j) * step;
            if (upper && !real) {
                *b = x[j].x;
                *a = -x[j].y;
            } else if (!upper || real_out) {
                *a = x[j].x;
                if (!real_out)
                    *b = x[j].y;
            }
        }
    }
}

// The forward transform of the first `lines` of 1 << shift lines of complex points.
template <class Load, class Store>
__device__ void Transform(float2 *s, const CudaFFTLines &f, const float2 *roots, const int *order, int shift, int lines,
                          const Load &load, const Store &store) {
    int done = 1;
    for (int i = 0; i < f.stages; i++) {
        const int groups = order[f.joined + 2 * i];
        const unsigned inverse = order[f.joined + 2 * i + 1];
        switch (f.Radix(i)) {
            case 1: Stage<1>(s, f, roots, order, shift, lines, done, groups, inverse, load, store); break;
            case 2: Stage<2>(s, f, roots, order, shift, lines, done, groups, inverse, load, store); break;
            case 3: Stage<3>(s, f, roots, order, shift, lines, done, groups, inverse, load, store); break;
            case 4: Stage<4>(s, f, roots, order, shift, lines, done, groups, inverse, load, store); break;
            case 5: Stage<5>(s, f, roots, order, shift, lines, done, groups, inverse, load, store); break;
            case 6: Stage<6>(s, f, roots, order, shift, lines, done, groups, inverse, load, store); break;
            case 7: Stage<7>(s, f, roots, order, shift, lines, done, groups, inverse, load, store); break;
            case 8: Stage<8>(s, f, roots, order, shift, lines, done, groups, inverse, load, store); break;
        }
        __syncthreads();
        done *= f.Radix(i);
    }
}

// The same for real points. Only the points that are not taken to be zero are loaded. The result is stored in a pass of
// its own, which costs less time than to do it in the last stage, whatever its radix. Of a line that starts from copies
// load(line, point) is called several times for a point, and may not take it from where the transform works.
template <class Load, class Store>
__device__ void Transform(float *s, const CudaFFTLines &f, const float2 *roots, const int *order, int shift, int lines,
                          const Load &load, const Store &store) {
    int done = f.copies;
    for (int i = 0; i < f.stages; i++) {
        const int groups = order[f.joined + 2 * i];
        const unsigned inverse = order[f.joined + 2 * i + 1];
        switch (f.Radix(i)) {
            case 1: Stage<1>(s, f, roots, order, shift, lines, done, groups, inverse, load); break;
            case 2: Stage<2>(s, f, roots, order, shift, lines, done, groups, inverse, load); break;
            case 3: Stage<3>(s, f, roots, order, shift, lines, done, groups, inverse, load); break;
            case 4: Stage<4>(s, f, roots, order, shift, lines, done, groups, inverse, load); break;
            case 5: Stage<5>(s, f, roots, order, shift, lines, done, groups, inverse, load); break;
            case 6: Stage<6>(s, f, roots, order, shift, lines, done, groups, inverse, load); break;
            case 7: Stage<7>(s, f, roots, order, shift, lines, done, groups, inverse, load); break;
            case 8: Stage<8>(s, f, roots, order, shift, lines, done, groups, inverse, load); break;
            case 10: Stage<10>(s, f, roots, order, shift, lines, done, groups, inverse, load); break;
            case 15: Stage<15>(s, f, roots, order, shift, lines, done, groups, inverse, load); break;
        }
        __syncthreads();
        done *= f.Radix(i);
    }
    for (int i = threadIdx.x; i < (f.length / 2 + 1) << shift; i += blockDim.x) {
        const int k = i >> shift, line = i & ((1 << shift) - 1);
        if (line >= lines)
            continue;
        const float re = s[(Place(f, k) << shift) + line];
        const bool real = k == 0 || 2 * k == f.length;
        store(line, k, {re, real ? 0 : s[(Place(f, f.length - k) << shift) + line]});
    }
    __syncthreads();
}

// Where the first stage of Transform puts the transform that takes point k of a line, k in its own place in it. A line
// that does not start from copies may lie there before, for load(line, k) to take from.
__device__ inline int FirstPlace(const CudaFFTLines &f, const int *order, int k) {
    const int m = f.length / f.Radix(0), j = k / m;
    return order[f.order + k - j * m] + j;
}

} // namespace cuda_fft
