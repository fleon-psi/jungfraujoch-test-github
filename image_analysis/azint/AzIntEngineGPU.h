// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "AzIntEngine.h"
#include "../indexing/CUDAMemHelpers.h"
#include "../indexing/CudaSharedTables.h"

class AzIntEngineGPU : public AzIntEngine {
    std::shared_ptr<CudaStream> stream;
    int threads;
    int blocks;
    size_t shared_needed;
    size_t shared_size;

    // Geometry-only tables: one copy per GPU, shared with every other engine on it (see
    // CudaSharedTables.h) instead of one copy per worker thread.
    std::shared_ptr<CudaDevicePtr<float>> gpu_azint_correction;
    std::shared_ptr<CudaDevicePtr<uint16_t>> gpu_pixel_to_bin;

    // Fixed point (AZINT_FIXED in the .cu), so the sums do not depend on the order the atomics arrive in.
    CudaDevicePtr<unsigned long long> gpu_sum;
    CudaDevicePtr<unsigned long long> gpu_sum2;
    CudaDevicePtr<uint32_t> gpu_count;
    std::vector<unsigned long long> fixed_sum;
    std::vector<unsigned long long> fixed_sum2;
    CudaRegisteredVector<unsigned long long> cpu_sum_reg;
    CudaRegisteredVector<unsigned long long> cpu_sum2_reg;
    CudaRegisteredVector<uint32_t> cpu_count_reg;
public:
    AzIntEngineGPU(const AzimuthalIntegrationMapping& integration, std::shared_ptr<CudaStream> stream);
    // Waits for the stream: its pooled buffers are freed next (see CudaDevicePtr).
    ~AzIntEngineGPU() override { if (stream) cudaStreamSynchronize(*stream); }
    void Run(const ImagePreprocessorBuffer &image, AzimuthalIntegrationProfile &profile) override;
};
