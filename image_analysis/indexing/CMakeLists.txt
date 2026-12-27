# SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFJochIndexing STATIC
        Indexer.h
        Indexer.cpp
        IndexerFactory.h
        IndexerFactory.cpp
        IndexerThreadPool.cpp
        IndexerThreadPool.h
        AnalyzeIndexing.cpp
        AnalyzeIndexing.h
        FitProfileRadius.cpp
        FitProfileRadius.h
        PostIndexingRefinement.h
        FFTResult.h
        FFTIndexer.cpp
        FFTIndexer.h
        PostIndexingRefinement.cpp
        MultiLatticeSearch.cpp
        MultiLatticeSearch.h
        SpindleBlindFraction.cpp
        SpindleBlindFraction.h
        HarmonicContamination.cpp
        HarmonicContamination.h
        SpindleCuspLoss.cpp
        SpindleCuspLoss.h
        SweepCoverage.cpp
        SweepCoverage.h
        LeftoverLattices.cpp
        LeftoverLattices.h)
TARGET_LINK_LIBRARIES(JFJochIndexing JFJochCommon JFJochLatticeSearch)

IF (JFJOCH_CUDA_AVAILABLE)
    # The fast-feedback indexer is vendored (fast_indexer_static); it takes Eigen from the project-level
    # Eigen3 (the find_package(Eigen3) at the top of image_analysis/CMakeLists.txt).
    ADD_SUBDIRECTORY(fast-feedback-indexer)
    TARGET_SOURCES(JFJochIndexing PRIVATE
            CUDAMemHelpers.h
            FFTIndexerGPU.cu FFTIndexerGPU.h
            FFBIDXIndexer.cpp FFBIDXIndexer.h)
    TARGET_LINK_LIBRARIES(JFJochIndexing fast_indexer_static)
ELSE()
    MESSAGE(WARNING "CUDA is strongly recommended for image analysis." )

    TARGET_LINK_LIBRARIES(JFJochIndexing Eigen3::Eigen)
ENDIF()

# The CPU fast-feedback indexer is always built. Without errno and FP traps to preserve, GCC and Clang
# vectorise its scoring loops (sqrt, rint, min/max); neither option changes a computed value.
TARGET_SOURCES(JFJochIndexing PRIVATE FFBIDXIndexerCPU.cpp FFBIDXIndexerCPU.h)
IF (NOT MSVC)
    SET_SOURCE_FILES_PROPERTIES(FFBIDXIndexerCPU.cpp PROPERTIES COMPILE_OPTIONS "-fno-math-errno;-fno-trapping-math")
ENDIF()

# The CPU FFT indexer is always built (its transforms are pocketfft's, common/CpuFFT).
TARGET_SOURCES(JFJochIndexing PRIVATE FFTIndexerCPU.cpp FFTIndexerCPU.h)
