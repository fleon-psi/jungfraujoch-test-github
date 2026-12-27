// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <cstdlib>
#include <sys/mman.h>
#include <catch2/catch_all.hpp>

#include "../common/JFJochException.h"
#include "../detector_control/SLSDetectorLoader.h"

// No detector is needed: all versions load into one process, stay apart, and their exceptions are ours
TEST_CASE("SLSDetectorLoader_AllVersions", "[SLSDetectorLoader]") {
    setenv("SLSDETNAME", "jfjoch_test", 1);   // not the shared memory of a broker running on this machine
    for (const int64_t version : {8, 9, 8}) {
        auto detector = MakeSLSDetector(version);
        CHECK_THROWS_AS(detector->Trigger(), JFJochException);
    }
    CHECK_THROWS_AS(MakeSLSDetector(7), JFJochException);
    shm_unlink("/slsDetectorPackage_detector_0_jfjoch_test");
}
