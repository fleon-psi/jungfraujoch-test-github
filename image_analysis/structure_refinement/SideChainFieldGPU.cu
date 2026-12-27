// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// The side-chain field's evaluator on the GPU (SideChainField.h): the direct summation of a state's atoms over the
// group's operators at every row, and -ln L over the working rows of the total moved by it. Every sum runs in a
// fixed order: the same states give the same energies, bit for bit.

#include <cuda_runtime.h>

#include "../../common/JFJochException.h"
#include "../bragg_integration/BraggExp.h"
#include "RefinementMath.h"
#include "SideChainField.h"

namespace {

constexpr int THREADS = 256;

void cuda_err(cudaError_t val) {
    if (val != cudaSuccess)
        throw JFJochException(JFJochExceptionCategory::GPUCUDAError, cudaGetErrorString(val));
}

class DeviceGuard {
public:
    explicit DeviceGuard(int device) {
        cuda_err(cudaGetDevice(&previous_));
        cuda_err(cudaSetDevice(device));
    }
    ~DeviceGuard() { cudaSetDevice(previous_); }
    DeviceGuard(const DeviceGuard &) = delete;
    DeviceGuard &operator=(const DeviceGuard &) = delete;

private:
    int previous_ = 0;
};

struct Atom {
    float x, y, z, b, occ;
    int element;
};

// dF of every state at every row: thread per row, block row y the state. `hop`: per row and operator R^T h and
// h . t; `f0`: per element and row its form factor. The arithmetic is EvaluatorCPU::Contribution's, in its order: the
// same values, bit for bit. N_OPS: the number of operators, a row's read once for all the atoms.
template <int N_OPS>
__global__ void contribution_kernel(int rows, const float4 *hop, const float *stol2, const float *f0,
                                    const Atom *atoms, const int *start, float2 *df) {
    const int m = blockIdx.x * blockDim.x + threadIdx.x;
    const int s = blockIdx.y;
    if (m >= rows)
        return;
    const float st = stol2[m];
    float4 h[N_OPS];
#pragma unroll
    for (int k = 0; k < N_OPS; k++)
        h[k] = hop[m * N_OPS + k];
    float re = 0, im = 0;
    for (int a = start[s]; a < start[s + 1]; a++) {
        const Atom at = atoms[a];
        const float f = f0[at.element * static_cast<size_t>(rows) + m] * at.occ * BraggExp(-at.b * st);
#pragma unroll
        for (int k = 0; k < N_OPS; k++) {
            float sn, cs;
            refine_math::SinCos2Pi(h[k].x * at.x + h[k].y * at.y + h[k].z * at.z + h[k].w, sn, cs);
            re += f * cs;
            im += f * sn;
        }
    }
    df[s * rows + m] = make_float2(re, im);
}

// F without the current states: total + fmask - sum of their dF.
__global__ void rest_kernel(int rows, const float2 *total, const float2 *fmask, const float2 *df, const int *current,
                            int n_current, float2 *rest) {
    const int m = blockIdx.x * blockDim.x + threadIdx.x;
    if (m >= rows)
        return;
    float re = total[m].x + fmask[m].x, im = total[m].y + fmask[m].y;
    for (int i = 0; i < n_current; i++) {
        re -= df[current[i] * rows + m].x;
        im -= df[current[i] * rows + m].y;
    }
    rest[m] = make_float2(re, im);
}

// The misfit (AmplitudeMisfit) over the working rows per combination: one block per combination, its threads over the
// rows in strides, reduced in a fixed order. F = rest + sum of the combination's dF. `data`: per row fo, D k_total,
// var, and 0 for a free one, 1 for an acentric, 2 for a centric.
__global__ void nll_kernel(int rows, const float2 *rest, const float2 *df, const int *combo_states,
                           const int *combo_start, const float4 *data, double *nll) {
    __shared__ double partial[THREADS];
    const int c = blockIdx.x;
    double sum = 0;
    for (int m = threadIdx.x; m < rows; m += THREADS) {
        const float4 row = data[m];
        if (row.w == 0)
            continue;
        float re = rest[m].x, im = rest[m].y;
        for (int k = combo_start[c]; k < combo_start[c + 1]; k++) {
            re += df[combo_states[k] * rows + m].x;
            im += df[combo_states[k] * rows + m].y;
        }
        sum += refine_math::AmplitudeMisfit(row.x, row.y * sqrtf(re * re + im * im), row.z, row.w == 2);
    }
    partial[threadIdx.x] = sum;
    __syncthreads();
    for (int stride = THREADS / 2; stride > 0; stride /= 2) {
        if (threadIdx.x < stride)
            partial[threadIdx.x] += partial[threadIdx.x + stride];
        __syncthreads();
    }
    if (threadIdx.x == 0)
        nll[c] = partial[0];
}

__global__ void move_kernel(int rows, const float2 *df, const int *current, int n_current, const int *combo_states,
                            int from, int to, float2 *total) {
    const int m = blockIdx.x * blockDim.x + threadIdx.x;
    if (m >= rows)
        return;
    float re = total[m].x, im = total[m].y;
    for (int i = 0; i < n_current; i++) {
        re -= df[current[i] * rows + m].x;
        im -= df[current[i] * rows + m].y;
    }
    for (int k = from; k < to; k++) {
        re += df[combo_states[k] * rows + m].x;
        im += df[combo_states[k] * rows + m].y;
    }
    total[m] = make_float2(re, im);
}

class EvaluatorGPU : public SideChainFieldEvaluator {
public:
    EvaluatorGPU(int device, const FieldReflections &refl, const std::vector<std::array<float, 12>> &ops,
                 const std::vector<FormFactor> &elements)
        : device_(device), rows_(static_cast<int>(refl.Size())), n_ops_(static_cast<int>(ops.size())) {
        DeviceGuard guard(device_);
        std::vector<float4> hop(refl.Size() * ops.size());
        for (size_t m = 0; m < refl.Size(); m++) {
            const std::array<float, 3> &h = refl.hkl[m];
            for (size_t k = 0; k < ops.size(); k++) {
                const std::array<float, 12> &op = ops[k];
                hop[m * ops.size() + k] = make_float4(op[0] * h[0] + op[3] * h[1] + op[6] * h[2],
                                                      op[1] * h[0] + op[4] * h[1] + op[7] * h[2],
                                                      op[2] * h[0] + op[5] * h[1] + op[8] * h[2],
                                                      op[9] * h[0] + op[10] * h[1] + op[11] * h[2]);
            }
        }
        const std::vector<float> f0 = FieldFormFactorTable(refl, elements);
        std::vector<float4> data(refl.Size());
        for (size_t m = 0; m < refl.Size(); m++)
            data[m] = make_float4(refl.fo[m], refl.d[m] * refl.k_total[m], refl.var[m],
                                  !refl.work[m] ? 0.0f : refl.centric[m] ? 2.0f : 1.0f);
        log_var_ = FieldLogVar(refl);
        cuda_err(cudaStreamCreate(&stream_));
        hop_ = Upload(hop);
        stol2_ = Upload(refl.stol2);
        f0_ = Upload(f0);
        data_ = Upload(data);
        fmask_ = reinterpret_cast<float2 *>(Upload(refl.fmask));
        cuda_err(cudaMalloc(&total_, rows_ * sizeof(float2)));
        cuda_err(cudaMalloc(&rest_, rows_ * sizeof(float2)));
    }
    ~EvaluatorGPU() override {
        int previous = 0;   // the caller's device kept: the field is destroyed on the refinement's thread
        cudaGetDevice(&previous);
        cudaSetDevice(device_);
        for (void *p : {static_cast<void *>(hop_), static_cast<void *>(stol2_), static_cast<void *>(f0_),
                        static_cast<void *>(data_), static_cast<void *>(fmask_), static_cast<void *>(total_),
                        static_cast<void *>(rest_), static_cast<void *>(atoms_),
                        static_cast<void *>(start_), static_cast<void *>(df_), static_cast<void *>(nll_),
                        static_cast<void *>(combo_states_), static_cast<void *>(combo_start_)})
            cudaFree(p);
        cudaStreamDestroy(stream_);
        cudaSetDevice(previous);
    }

    void SetTotal(const std::vector<std::complex<float>> &f) override {
        DeviceGuard guard(device_);
        cuda_err(cudaMemcpyAsync(total_, f.data(), rows_ * sizeof(float2), cudaMemcpyHostToDevice, stream_));
        cuda_err(cudaStreamSynchronize(stream_));
    }

    std::vector<double> Evaluate(const FieldStates &states) override {
        DeviceGuard guard(device_);
        Contributions(states);
        const int n = static_cast<int>(states.Combos());
        rest_kernel<<<(rows_ + THREADS - 1) / THREADS, THREADS, 0, stream_>>>(
                rows_, total_, fmask_, df_, current_, static_cast<int>(states.current.size()), rest_);
        nll_kernel<<<n, THREADS, 0, stream_>>>(rows_, rest_, df_, combo_states_, combo_start_, data_, nll_);
        cuda_err(cudaGetLastError());
        std::vector<double> nll(n);
        cuda_err(cudaMemcpyAsync(nll.data(), nll_, n * sizeof(double), cudaMemcpyDeviceToHost, stream_));
        cuda_err(cudaStreamSynchronize(stream_));
        for (double &x : nll)
            x += log_var_;
        return nll;
    }

    void Move(const FieldStates &states, int to) override {
        DeviceGuard guard(device_);
        Contributions(states);
        move_kernel<<<(rows_ + THREADS - 1) / THREADS, THREADS, 0, stream_>>>(
                rows_, df_, current_, static_cast<int>(states.current.size()), combo_states_, states.combo_start[to],
                states.combo_start[to + 1], total_);
        cuda_err(cudaGetLastError());
        cuda_err(cudaStreamSynchronize(stream_));
    }

    std::vector<std::complex<float>> Contribution(const FieldStates &states, int s) override {
        DeviceGuard guard(device_);
        Contributions(states);
        std::vector<std::complex<float>> f(rows_);
        cuda_err(cudaMemcpyAsync(f.data(), df_ + static_cast<size_t>(s) * rows_, rows_ * sizeof(float2),
                                 cudaMemcpyDeviceToHost, stream_));
        cuda_err(cudaStreamSynchronize(stream_));
        return f;
    }

private:
    template <typename T>
    T *Upload(const std::vector<T> &v) {
        T *p = nullptr;
        cuda_err(cudaMalloc(&p, v.size() * sizeof(T)));
        cuda_err(cudaMemcpyAsync(p, v.data(), v.size() * sizeof(T), cudaMemcpyHostToDevice, stream_));
        cuda_err(cudaStreamSynchronize(stream_));
        return p;
    }
    // dF of every state of `states` into df_ (grown as needed).
    void Contributions(const FieldStates &states) {
        const int n = static_cast<int>(states.Count());
        if (states.atoms.size() > atoms_capacity_) {
            cudaFree(atoms_);
            atoms_capacity_ = states.atoms.size();
            cuda_err(cudaMalloc(&atoms_, atoms_capacity_ * sizeof(Atom)));
        }
        if (static_cast<size_t>(n) > states_capacity_) {
            cudaFree(start_);
            cudaFree(df_);
            states_capacity_ = n;
            cuda_err(cudaMalloc(&start_, (states_capacity_ + 1) * sizeof(int)));
            cuda_err(cudaMalloc(&df_, states_capacity_ * rows_ * sizeof(float2)));
        }
        const size_t combos = states.Combos(), lists = states.combo_states.size() + states.current.size();
        if (combos + 1 > combos_capacity_) {
            cudaFree(combo_start_);
            cudaFree(nll_);
            combos_capacity_ = combos + 1;
            cuda_err(cudaMalloc(&combo_start_, combos_capacity_ * sizeof(int)));
            cuda_err(cudaMalloc(&nll_, combos_capacity_ * sizeof(double)));
        }
        if (lists > lists_capacity_) {
            cudaFree(combo_states_);
            lists_capacity_ = lists;
            cuda_err(cudaMalloc(&combo_states_, lists_capacity_ * sizeof(int)));
        }
        current_ = combo_states_ + states.combo_states.size();
        if (!states.combo_states.empty())
            cuda_err(cudaMemcpyAsync(combo_states_, states.combo_states.data(), states.combo_states.size() * sizeof(int),
                                     cudaMemcpyHostToDevice, stream_));
        if (!states.current.empty())
            cuda_err(cudaMemcpyAsync(current_, states.current.data(), states.current.size() * sizeof(int),
                                     cudaMemcpyHostToDevice, stream_));
        cuda_err(cudaMemcpyAsync(combo_start_, states.combo_start.data(), (combos + 1) * sizeof(int),
                                 cudaMemcpyHostToDevice, stream_));
        static_assert(sizeof(Atom) == sizeof(FieldAtom));
        if (!states.atoms.empty())
            cuda_err(cudaMemcpyAsync(atoms_, states.atoms.data(), states.atoms.size() * sizeof(Atom),
                                     cudaMemcpyHostToDevice, stream_));
        cuda_err(cudaMemcpyAsync(start_, states.start.data(), (n + 1) * sizeof(int), cudaMemcpyHostToDevice, stream_));
        const dim3 grid((rows_ + THREADS - 1) / THREADS, n);
        switch (n_ops_) {
            case 1: contribution_kernel<1><<<grid, THREADS, 0, stream_>>>(rows_, hop_, stol2_, f0_, atoms_, start_, df_); break;
            case 2: contribution_kernel<2><<<grid, THREADS, 0, stream_>>>(rows_, hop_, stol2_, f0_, atoms_, start_, df_); break;
            case 3: contribution_kernel<3><<<grid, THREADS, 0, stream_>>>(rows_, hop_, stol2_, f0_, atoms_, start_, df_); break;
            case 4: contribution_kernel<4><<<grid, THREADS, 0, stream_>>>(rows_, hop_, stol2_, f0_, atoms_, start_, df_); break;
            case 6: contribution_kernel<6><<<grid, THREADS, 0, stream_>>>(rows_, hop_, stol2_, f0_, atoms_, start_, df_); break;
            case 8: contribution_kernel<8><<<grid, THREADS, 0, stream_>>>(rows_, hop_, stol2_, f0_, atoms_, start_, df_); break;
            case 12: contribution_kernel<12><<<grid, THREADS, 0, stream_>>>(rows_, hop_, stol2_, f0_, atoms_, start_, df_); break;
            case 16: contribution_kernel<16><<<grid, THREADS, 0, stream_>>>(rows_, hop_, stol2_, f0_, atoms_, start_, df_); break;
            case 24: contribution_kernel<24><<<grid, THREADS, 0, stream_>>>(rows_, hop_, stol2_, f0_, atoms_, start_, df_); break;
            case 48: contribution_kernel<48><<<grid, THREADS, 0, stream_>>>(rows_, hop_, stol2_, f0_, atoms_, start_, df_); break;
            default: throw JFJochException(JFJochExceptionCategory::GPUCUDAError, "Side-chain field: unexpected number of operators");
        }
        cuda_err(cudaGetLastError());
    }

    int device_, rows_, n_ops_;
    cudaStream_t stream_ = nullptr;
    float4 *hop_ = nullptr;
    double log_var_ = 0;
    float *stol2_ = nullptr, *f0_ = nullptr;
    float4 *data_ = nullptr;
    float2 *fmask_ = nullptr, *total_ = nullptr, *rest_ = nullptr, *df_ = nullptr;
    Atom *atoms_ = nullptr;
    int *start_ = nullptr, *combo_states_ = nullptr, *current_ = nullptr, *combo_start_ = nullptr;
    double *nll_ = nullptr;
    size_t atoms_capacity_ = 0, states_capacity_ = 0, combos_capacity_ = 0, lists_capacity_ = 0;
};

}  // namespace

std::unique_ptr<SideChainFieldEvaluator> MakeSideChainFieldEvaluatorGPU(int device, const FieldReflections &refl,
                                                                        const std::vector<std::array<float, 12>> &ops,
                                                                        const std::vector<FormFactor> &elements) {
    return std::make_unique<EvaluatorGPU>(device, refl, ops, elements);
}
