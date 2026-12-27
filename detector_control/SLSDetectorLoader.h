// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <memory>

#include "DetectorWrapper.h"

// slsDetectorPackage only talks to detector servers of its own major version. Each version is therefore a
// shared library of its own (libjfjoch_sls8.so, ...) holding the package and SLSDetectorWrapper compiled
// against it, loaded when a detector needs it. To support another version, add it in CMakeLists.txt, in
// DetectorSetup::SLSDetectorVersion() and in the range of sls_detector_version in jfjoch_api.yaml.
std::unique_ptr<DetectorWrapper> MakeSLSDetector(int64_t major_version);
