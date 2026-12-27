// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only


#pragma once

#include <complex>
#include <vector>

#include "FFTIndexer.h"

#include "../../common/Coord.h"

// CPU FFT indexer (drop-in replacement for the CUDA version).
class FFTIndexerCPU : public FFTIndexer {
protected:
    // Host-side buffers for the batched transform
    // Input: [nDirections][histogram_size]
    // Output (R2C): [nDirections][(histogram_size/2)+1]
    std::vector<float> h_input_fft;
    std::vector<std::complex<float>> h_output_fft;

    void ExecuteFFT(const std::vector<Coord> &coord, size_t nspots) override;

public:
    explicit FFTIndexerCPU(const IndexingSettings& settings);
};


