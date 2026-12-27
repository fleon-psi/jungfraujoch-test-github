// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "IndexerFactory.h"
#include "FFBIDXIndexerCPU.h"
#include "../../common/CUDAWrapper.h"

#ifdef JFJOCH_USE_CUDA
#include "FFBIDXIndexer.h"
#include "FFTIndexerGPU.h"
#endif

#include "FFTIndexerCPU.h"

std::unique_ptr<Indexer> CreateIndexer(const DiffractionExperiment& experiment) {
    std::unique_ptr<Indexer> indexer;
    switch (experiment.GetIndexingAlgorithm()) {
        case IndexingAlgorithmEnum::FFBIDX:
#ifdef JFJOCH_USE_CUDA
            if (get_gpu_count() > 0)
                indexer = std::make_unique<FFBIDXIndexer>();
#endif
            if (!indexer)
                indexer = std::make_unique<FFBIDXIndexerCPU>();
            indexer->Setup(experiment);
            break;
        case IndexingAlgorithmEnum::FFTW:
            indexer = std::make_unique<FFTIndexerCPU>(experiment.GetIndexingSettings());
            indexer->Setup(experiment);
            break;
        case IndexingAlgorithmEnum::FFT:
#ifdef JFJOCH_USE_CUDA
            indexer = std::make_unique<FFTIndexerGPU>(experiment.GetIndexingSettings());
            indexer->Setup(experiment);
#endif
            break;
        default:
            break;
    }
    return indexer;
}