# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFJochAzIntEngine STATIC AzIntEngine.cpp AzIntEngine.h AzIntEngineCPU.cpp AzIntEngineCPU.h)
TARGET_LINK_LIBRARIES(JFJochAzIntEngine JFJochCommon)
IF (JFJOCH_CUDA_AVAILABLE)
    TARGET_SOURCES(JFJochAzIntEngine PRIVATE AzIntEngineGPU.cu AzIntEngineGPU.h)
ENDIF()