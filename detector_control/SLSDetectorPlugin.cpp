// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "../common/CUDAWrapper.h"
#include "SLSDetectorWrapper.h"

// The only entry point of libjfjoch_sls<major version>.so - see SLSDetectorLoader.cpp
extern "C" DetectorWrapper *jfjoch_sls_detector() {
    return new SLSDetectorWrapper;
}

// DiffractionExperiment asks for this to choose an indexer, which no detector needs. Defined here, so that the
// library does not bring its own CUDA runtime into the broker.
int32_t get_gpu_count() {
    return 0;
}
