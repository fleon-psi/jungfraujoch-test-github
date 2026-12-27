// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "CudaFFTStages.h"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "JFJochMath.h"

// Mixed-radix transforms of whole lines in shared memory, a block of neighbouring columns at a time so that
// global memory is read and written coalesced; an axis too long for that is split in two (four-step).
// Following Govindaraju et al. (2008) Proc. ACM/IEEE Conf. Supercomputing, 1-12, in this use of the two memories;
// the steps themselves are credited below.
//
// The fused operations are explicit and the compiler makes no others (--fmad=false), so every GPU generation
// computes the same bits.

using namespace cuda_fft;

namespace {

constexpr int ROW_POINTS = 1024;       // rows a block takes together, in complex points, two real ones each
constexpr int COLUMN_POINTS = 3072;    // the same for columns
constexpr int MOST_COPIES = 15;        // see CudaFFTLines::copies
constexpr int GAP = 5;                 // see Place
constexpr int LONGEST_COLUMN = 512;    // a longer axis is split in two

// Rows, real -> complex. A row's points from `filled` on are zero and not read, and only its first `counting`
// coefficients are written.
__global__ __launch_bounds__(MAX_THREADS, 2)
void RowsR2C(const float *in, float2 *out, CudaFFTLines f, const float2 *__restrict__ roots,
             const int *__restrict__ order, int nx, int real_row, int rows, int shift, int filled,
             int counting) {
    extern __shared__ float reals[];
    const int first = blockIdx.x << shift, lines = min(1 << shift, rows - first), nxc = nx / 2 + 1;
    const auto load = [&](int line, int k) {
        return k >= filled ? 0.0f : in[static_cast<size_t>(first + line) * real_row + k];
    };
    const auto store = [&](int line, int k, float2 x) {
        if (k < counting)
            out[static_cast<size_t>(first + line) * nxc + k] = x;
    };
    Transform(reals, f, roots, order, shift, lines, load, store);
}

// Rows, complex -> real. An even row of n is a transform of n / 2 complex points, whose real and imaginary parts are
// the even and odd real points; an odd row is one of n points with no imaginary part. The backward transform is the
// conjugate of the forward one of the conjugate, which is what is put in. The imaginary part of points 0 and nx / 2
// does not count, and those from `counting` on are zero and not read.
// Even rows are described in Press et al. (1992) Numerical Recipes in C, 2nd ed., 512-514; the conjugation in
// Cochran et al. (1967) Proc. IEEE 55, 1664-1674.
__global__ __launch_bounds__(MAX_THREADS, 2)
void RowsC2R(const float2 *in, float *out, CudaFFTLines f,
             const float2 *__restrict__ roots, const int *__restrict__ order, int nx, int real_row,
             int rows, int shift, int counting, int stored, float scale) {
    extern __shared__ float2 s[];
    const int first = blockIdx.x << shift, lines = min(1 << shift, rows - first);
    const int n = f.length, nxc = nx / 2 + 1;
    const bool even = nx % 2 == 0;
    const auto load = [&](int line, int k) {
        const float2 *row = in + static_cast<size_t>(first + line) * nxc;
        const auto at = [&](int i) { return i < counting ? row[i] : float2{0, 0}; };
        if (!even)
            return k == 0 ? float2{row[0].x, 0} : k < nxc ? Conj(at(k)) : at(n - k);
        float2 x = Conj(at(k)), y = at(n - k);
        if (k == 0)
            x.y = y.y = 0;
        return (x + y) + MinusI(Mul(x - y, roots[f.axis_roots + k]));
    };
    const auto store = [&](int line, int k, float2 x) {
        if ((even ? 2 * k : k) >= stored)
            return;
        float *row = out + static_cast<size_t>(first + line) * real_row;
        if (even)
            reinterpret_cast<float2 *>(row)[k] = {scale * x.x, scale * -x.y};
        else
            row[k] = scale * x.x;
    };
    Transform(s, f, roots, order, shift, lines, load, store);
}

// Columns: 1 << shift neighbouring ones a block.
__global__ __launch_bounds__(MAX_THREADS, 2)
void ColumnsC2C(const float2 *in, float2 *out, const CudaFFTColumns c, const float2 *__restrict__ roots,
                const int *__restrict__ order, int shift, bool backward) {
    extern __shared__ float2 s[];
    const int first = blockIdx.x << shift;
    const int lines = min(1 << shift, (c.array_lines < 0 ? c.inner : order[c.array_lines + blockIdx.z]) - first);
    if (lines <= 0)
        return;
    const int *point_lines = c.point_lines < 0 ? nullptr : order + c.point_lines;
    const float2 *from = in + blockIdx.z * c.outer_stride + blockIdx.y * c.mid_in + first;
    float2 *to = out + blockIdx.z * c.outer_stride + blockIdx.y * c.mid_out + first;
    const size_t stride_in = c.stride_in, stride_out = c.stride_out;
    const float2 *twist_roots = roots + c.lines.axis_roots;
    const bool twist = c.twist;
    const float sign = backward ? -1.0f : 1.0f;   // of the imaginary parts: the conjugate
    const int group = blockIdx.y;
    const int filled = (c.filled + c.mid - 1 - group) / c.mid;   // of this line's points
    const auto load = [=](int line, int k) {
        if (k >= filled || (backward && point_lines != nullptr && first + line >= point_lines[k]))
            return float2{0, 0};
        const float2 x = from[k * stride_in + line];
        return float2{x.x, sign * x.y};
    };
    const auto store = [=](int line, int k, float2 x) {
        if (!backward && point_lines != nullptr && first + line >= point_lines[k])
            return;
        if (twist)
            x = Mul(x, twist_roots[group * k]);
        to[k * stride_out + line] = {x.x, sign * x.y};
    };
    Transform(s, c.lines, roots, order, shift, lines, load, store);
}

// The roots of unity exp(-2 pi i k / n), made in double precision.
// Why not by recurrence: Schatzman (1996) SIAM J. Sci. Comput. 17, 1150-1166.
float2 Root(size_t k, size_t n) {
    const double phase = -2.0 * PI * static_cast<double>(k % n) / static_cast<double>(n);
    return {static_cast<float>(std::cos(phase)), static_cast<float>(std::sin(phase))};
}

// The radices, none above `most`, whose product is n: as few as possible, and of those with the smallest sum. Empty if
// there are none. Descending.
std::vector<int> Radices(int n, bool real, int most = 15) {
    if (n <= 1 && most == 15)
        return {1};   // one stage, which only copies
    std::vector<int> best;
    const auto cost = [](const std::vector<int> &r) { return 100 * r.size() + std::accumulate(r.begin(), r.end(), 0); };
    for (int r : {15, 10, 8, 7, 6, 5, 4, 3, 2}) {
        if (n % r != 0 || r > most || (!real && r > 8))
            continue;
        std::vector<int> radices = r == n ? std::vector<int>() : Radices(n / r, real, r);
        if (r != n && radices.empty())
            continue;
        radices.insert(radices.begin(), r);
        if (best.empty() || cost(radices) < cost(best))
            best = radices;
    }
    return best;
}

// The stages of a line of `length` points, and their roots of unity appended to `table`: those of the stage that
// joins transforms of `done` points R at a time are elements done ... done * R - 1, element j * done + k being
// exp(-2 pi i j k / (done R)). To `order` is appended where the first stage's transform b, of the points b + j m,
// goes: b with its digits reversed; then CudaFFTLines::joined.
CudaFFTLines MakeLines(int length, std::vector<float2> &table, std::vector<int> &order, bool real = false,
                       int copies = 1, bool gaps = false) {
    CudaFFTLines f;
    f.length = length;
    f.copies = copies;
    f.stage_roots = static_cast<int>(table.size());
    table.resize(table.size() + copies);
    std::vector<int> radices = Radices(length / copies, real);
    if (radices.empty())
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "CudaFFT: length with a prime factor over 7");
    std::vector<int> reversed{0}, joined;
    int done = copies, unit = 0;
    for (int r : radices) {
        f.radices |= static_cast<uint64_t>(r) << (4 * f.stages++);
        for (int j = 1; j < r; j++)
            for (int k = 0; k < done; k++)
                table.push_back(Root(static_cast<size_t>(j) * k, static_cast<size_t>(done) * r));
        if (done > copies) {
            std::vector<int> longer;
            for (int p : reversed)
                for (int digit = 0; digit < r; digit++)
                    longer.push_back(p + digit * done);
            reversed = std::move(longer);
        }
        const int divisor = real ? done / 2 + 1 : done;
        done *= r;
        joined.push_back(length / done);
        joined.push_back(divisor == 1 ? 0 : static_cast<int>(Inverse(divisor)));
        if (unit == 0 && done >= 32)
            unit = done;
    }
    f.order = static_cast<int>(order.size());
    order.insert(order.end(), reversed.begin(), reversed.end());
    f.joined = static_cast<int>(order.size());
    order.insert(order.end(), joined.begin(), joined.end());
    f.size = length;
    if (gaps && length % 64 == 0 && length / unit * GAP + length <= CUDA_FFT_MAX_ROW) {
        f.unit = Inverse(unit);
        f.gap = GAP;
        f.size += length / unit * GAP;
    }
    return f;
}

// The base 2 logarithm of how many lines of `length` points a block takes, within `points` points.
int LineShift(int length, int points) {
    int shift = 0;
    while (length << (shift + 1) <= points && shift < 5)
        shift++;
    return shift;
}

// Whether an axis is transformed in two steps, which takes a work area the size of the complex array.
bool IsSplit(int length) { return length > LONGEST_COLUMN; }

} // namespace

void CudaFFTShape::Count(const std::array<int, 3> &k) {
    const int sign = k[2] < 0 ? -1 : 1;
    for (int axis = 0; axis < 2; axis++) {
        counting[axis].resize(n[axis]);
        int &first = counting[axis][((sign * k[axis]) % n[axis] + n[axis]) % n[axis]];
        first = std::max(first, sign * k[2] + 1);
    }
}

size_t CudaFFTPlan::WorkBytes(const CudaFFTShape &shape) {
    if (shape.n.empty() || std::none_of(shape.n.begin(), shape.n.end() - 1, IsSplit))
        return 0;
    size_t points = static_cast<size_t>(shape.batch) * (shape.n.back() / 2 + 1);
    for (size_t i = 0; i + 1 < shape.n.size(); i++)
        points *= shape.n[i];
    return points * sizeof(float2);
}

CudaFFTPlan::CudaFFTPlan(const CudaFFTShape &shape, cudaStream_t stream, void *work_area)
    : shape_(shape), rows_(shape.batch), work_(work_area), stream_(stream) {
    const int nx = shape.n.back();
    std::vector<float2> &roots = host_roots_;
    std::vector<int> &order = host_order_;
    const auto add_axis_roots = [&](CudaFFTLines &f, int length) {
        f.axis_roots = static_cast<int>(roots.size());
        for (int k = 0; k < length; k++)
            roots.push_back(Root(k, length));
    };
    const bool c2r = shape.type == CudaFFTType::C2R;
    row_ = MakeLines(c2r && nx % 2 == 0 ? nx / 2 : nx, roots, order, !c2r, 1, !c2r);
    if (!c2r && shape.n.size() == 1)
        for (int copies = MOST_COPIES; copies > 0; copies--)
            if (nx % copies == 0)   // without gaps, which their user would have to know of
                padded_rows_.push_back(MakeLines(nx, roots, order, true, copies));
    if (row_.length > (c2r ? CUDA_FFT_MAX_ROW / 2 : CUDA_FFT_MAX_ROW))
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "CudaFFT: row too long");
    // More than 48 kB of shared memory a block has to be asked for.
    if (row_.size * (c2r ? sizeof(float2) : sizeof(float)) > 48 * 1024) {
        const int bytes = CUDA_FFT_MAX_ROW * sizeof(float);
        const cudaError_t err = c2r ? cudaFuncSetAttribute(RowsC2R, cudaFuncAttributeMaxDynamicSharedMemorySize, bytes)
                                    : cudaFuncSetAttribute(RowsR2C, cudaFuncAttributeMaxDynamicSharedMemorySize, bytes);
        if (err != cudaSuccess)
            throw JFJochException(JFJochExceptionCategory::GPUCUDAError, cudaGetErrorString(err));
    }
    if (c2r)
        add_axis_roots(row_, nx);

    const std::array<std::vector<int>, 2> &counting = shape.counting;
    counting_ = counting[0].empty() ? nx / 2 + 1 : *std::max_element(counting[0].begin(), counting[0].end());
    const auto add_counting = [&](int axis) {
        order.insert(order.end(), counting[axis].begin(), counting[axis].end());
        return static_cast<int>(order.size() - counting[axis].size());
    };

    size_t stride = nx / 2 + 1;
    for (int axis = static_cast<int>(shape.n.size()) - 2; axis >= 0; axis--) {
        const int length = shape.n[axis];
        rows_ *= length;
        if (length == 1)
            continue;
        CudaFFTColumns c;
        c.inner = static_cast<int>(stride);
        c.outer = shape.batch;
        for (int slower = 0; slower < axis; slower++)
            c.outer *= shape.n[slower];
        c.outer_stride = stride * length;
        c.filled = shape.corner.empty() || c2r ? length : shape.corner[0];
        if (!counting[0].empty()) {
            // The arrays are the planes along the other of the two axes, which is one of coefficients where this axis
            // is the last forward or the first backward: then only some lines of a plane count.
            const int other = 1 - axis;
            c.inner = counting_;
            c.outer = shape.n[other];
            c.outer_stride = axis == 0 ? nx / 2 + 1 : stride * length;
            if ((axis == 0) != c2r)
                c.array_lines = add_counting(other);
            if (!IsSplit(length))
                c.point_lines = add_counting(axis);
        }
        if (!IsSplit(length)) {
            c.lines = MakeLines(length, roots, order);
            c.stride_in = c.stride_out = stride;
            columns_.push_back(c);
        } else {
            // length = a b: b interleaved transforms of a points, a twist, then a transforms of b points.
            // Described in Gentleman & Sande (1966), cited above, and Bailey (1990) J. Supercomput. 4, 23-35.
            int a = static_cast<int>(std::sqrt(length));
            while (length % a != 0)
                a--;
            const int b = length / a;
            CudaFFTColumns second = c;
            c.lines = MakeLines(a, roots, order);
            add_axis_roots(c.lines, length);
            c.mid = b;
            c.mid_in = c.mid_out = stride;
            c.stride_in = c.stride_out = stride * b;
            c.twist = true;
            c.to_work = true;
            second.lines = MakeLines(b, roots, order);
            second.mid = a;
            second.stride_in = second.mid_out = stride;
            second.stride_out = stride * a;
            second.mid_in = stride * b;
            second.from_work = true;
            second.filled = length;
            columns_.push_back(c);
            columns_.push_back(second);
        }
        stride *= length;
    }
    if (!shape.corner.empty())
        rows_ = shape.corner[0];

    if (work_ == nullptr && WorkBytes() > 0) {
        own_work_ = CudaDevicePtr<char>(WorkBytes());
        work_ = own_work_;
    }
    roots_ = CudaDevicePtr<float2>(roots.size());
    order_ = CudaDevicePtr<int>(order.size());
    cudaError_t err = cudaMemcpyAsync(roots_, roots.data(), roots.size() * sizeof(float2), cudaMemcpyHostToDevice,
                                      stream_);
    if (err == cudaSuccess)
        err = cudaMemcpyAsync(order_, order.data(), order.size() * sizeof(int), cudaMemcpyHostToDevice, stream_);
    if (err != cudaSuccess)
        throw JFJochException(JFJochExceptionCategory::GPUCUDAError, cudaGetErrorString(err));
}

CudaFFTPlan::~CudaFFTPlan() {
    if (roots_)
        cudaStreamSynchronize(stream_);
}

CudaFFTPlan &CudaFFTPlan::operator=(CudaFFTPlan &&other) {
    if (roots_)
        cudaStreamSynchronize(stream_);
    shape_ = std::move(other.shape_);
    rows_ = other.rows_;
    counting_ = other.counting_;
    row_ = other.row_;
    padded_rows_ = std::move(other.padded_rows_);
    columns_ = std::move(other.columns_);
    host_roots_ = std::move(other.host_roots_);
    roots_ = std::move(other.roots_);
    host_order_ = std::move(other.host_order_);
    order_ = std::move(other.order_);
    own_work_ = std::move(other.own_work_);
    work_ = other.work_;
    stream_ = other.stream_;
    return *this;
}

cudaError_t CudaFFTPlan::Columns(float2 *data) const {
    float2 *work = static_cast<float2 *>(work_);
    for (const CudaFFTColumns &c : columns_) {
        const int shift = LineShift(c.lines.length, COLUMN_POINTS);
        const dim3 grid(((c.inner - 1) >> shift) + 1, c.mid, c.outer);
        ColumnsC2C<<<grid, THREADS, sizeof(float2) * c.lines.length << shift, stream_>>>(
            c.from_work ? work : data, c.to_work ? work : data, c, roots_, order_, shift,
            shape_.type == CudaFFTType::C2R);
    }
    return cudaGetLastError();
}

CudaFFTRow CudaFFTPlan::Row(int filled) const {
    size_t i = 0;
    while (static_cast<int64_t>(filled) * padded_rows_[i].copies > padded_rows_[i].length)
        i++;
    return {padded_rows_[i], roots_, order_};
}

int CudaFFTPlan::RealRow() const {
    const int nx = shape_.n.back();
    return !shape_.corner.empty() ? shape_.corner[1] : shape_.in_place ? 2 * (nx / 2 + 1) : nx;
}

cudaError_t CudaFFTPlan::R2C(const float *in, float2 *out) const {
    const int nx = shape_.n.back(), shift = LineShift(row_.length, 2 * ROW_POINTS);
    const int threads = nx >= LONG_ROW ? MAX_THREADS : THREADS;
    RowsR2C<<<((rows_ - 1) >> shift) + 1, threads, sizeof(float) * row_.size << shift, stream_>>>(
        in, out, row_, roots_, order_, nx, RealRow(), rows_, shift, shape_.corner.empty() ? nx : shape_.corner[1],
        counting_);
    const cudaError_t err = cudaGetLastError();
    return err != cudaSuccess ? err : Columns(out);
}

cudaError_t CudaFFTPlan::C2R(float2 *in, float *out, float scale) const {
    const cudaError_t err = Columns(in);
    const int nx = shape_.n.back(), shift = LineShift(row_.length, ROW_POINTS);
    RowsC2R<<<((rows_ - 1) >> shift) + 1, THREADS, sizeof(float2) * row_.length << shift, stream_>>>(
        in, out, row_, roots_, order_, nx, RealRow(), rows_, shift, counting_,
        shape_.corner.empty() ? nx : shape_.corner[1], scale);
    return err != cudaSuccess ? err : cudaGetLastError();
}
