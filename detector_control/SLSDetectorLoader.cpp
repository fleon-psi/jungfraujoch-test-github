// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <dlfcn.h>

#include "../common/JFJochException.h"
#include "SLSDetectorLoader.h"

std::unique_ptr<DetectorWrapper> MakeSLSDetector(int64_t major_version) {
    // The dynamic linker finds the library through the RPATH of the program (see CMakeLists.txt). RTLD_LOCAL
    // keeps the versions apart. Never closed: exceptions and objects made by its code may outlive the wrapper.
    const std::string library = "libjfjoch_sls" + std::to_string(major_version) + ".so";
    void *handle = dlopen(library.c_str(), RTLD_NOW | RTLD_LOCAL);
    void *make_detector = handle ? dlsym(handle, "jfjoch_sls_detector") : nullptr;
    if (!make_detector)
        throw JFJochException(JFJochExceptionCategory::Detector,
                              "Cannot load slsDetectorPackage " + std::to_string(major_version) + ": " + dlerror());
    return std::unique_ptr<DetectorWrapper>(reinterpret_cast<DetectorWrapper *(*)()>(make_detector)());
}
