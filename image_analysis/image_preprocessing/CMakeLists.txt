# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFJochImagePreprocessing STATIC ImagePreprocessor.cpp ImagePreprocessor.h
        ImagePreprocessorCPU.cpp
        ImagePreprocessorCPU.h
        ImagePreprocessorBuffer.cpp
        ImagePreprocessorBuffer.h
        SaturationCeiling.cpp
        SaturationCeiling.h)

TARGET_LINK_LIBRARIES(JFJochImagePreprocessing JFJochCommon)

IF (JFJOCH_CUDA_AVAILABLE)
    TARGET_SOURCES(JFJochImagePreprocessing PRIVATE
            ../indexing/CUDAMemHelpers.h
            ImagePreprocessorGPU.cu ImagePreprocessorGPU.h
            BSLZ4DecoderGPU.cu BSLZ4DecoderGPU.h BSLZ4DecodeWarp.h
            CBFDecoderGPU.cu CBFDecoderGPU.h
            ImagePreprocessorBufferGPU.cu
            ImagePreprocessorBufferGPU.h)
ENDIF()