// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// This include should be only included in sections of the code, where it is certain that CUDA is present
// so with JFJOCH_USE_CUDA preprocessor definition, given this file is included in the source only in this case

#include <vector>
#include <mutex>
#include <optional>
#include "CUDAMemHelpers.h"
#include "../../common/CudaFFT.h"
#include "../../common/Coord.h"
#include "../../common/CrystalLattice.h"
#include "FFTIndexer.h"
#include "../common/IndexingSettings.h"
#include "FFTResult.h"

// Each direction is taken from the spots to its peak in the shared memory of one block (direction_peaks), so the card
// holds only the spots, the directions, the peaks and the plan's tables: under 2 MB at the default settings.
class FFTIndexerGPU : public FFTIndexer {
protected:
    CudaDevicePtr<float> d_dir_x;
    CudaDevicePtr<float> d_dir_y;
    CudaDevicePtr<float> d_dir_z;

    CudaDevicePtr<float4> d_spot;
    CudaHostPtr<float4> spot;
    CudaDevicePtr<FFTResult> d_result_fft;

    CudaRegisteredVector<FFTResult> result_fft_reg;

    CudaStream stream;

    // After the stream: it waits for the stream before the plan goes back, and goes before the stream.
    CudaFFTPlan plan;

    void ExecuteFFT(const std::vector<Coord> &coord, size_t nspots) override;
    void DirectionsChanged() override;
public:
    explicit FFTIndexerGPU(const IndexingSettings& settings);
    FFTIndexerGPU(const FFTIndexerGPU &i) = delete;
    const FFTIndexerGPU &operator=(const FFTIndexerGPU &i) = delete;
    ~FFTIndexerGPU() override = default;
    size_t DeviceBytes() const override;
};



