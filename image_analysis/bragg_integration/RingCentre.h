// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstddef>
#include <vector>

#include "../../common/AzimuthalIntegrationMapping.h"

// Which of two beam centres the background's resolution rings are drawn about.
//
// The radial background correction takes the background's curve against resolution and reads off it how
// much the background under a reflection differs from that in the ring around it. On an ice ring, a few
// pixels wide, a centre two or three pixels out puts the curve's peak beside the ring. So the two centres
// are compared on that difference itself: apertures are laid on a grid over the mean image of the
// pre-scan, and the disk minus the ring of each is compared with the same of the curve about either
// centre. The centre with the smaller error describes the background better.
//
// The errors are absolute, not squared: an aperture on a Bragg spot then changes the comparison by no more
// than the two curves differ by there, so no spot has to be found.
struct RingCentreComparison {
    size_t apertures = 0;
    double error_a = 0.0, error_b = 0.0;   // mean absolute error about either centre, counts a pixel
    double z = 0.0;                        // error_a - error_b in its standard errors
    // Centre b is taken only where it is the better one beyond the noise: a background without structure
    // cannot tell the two apart, and then nothing depends on the choice.
    [[nodiscard]] bool PreferB() const { return z > 3.0; }
};

// The experiment with its resolution rings about another centre, in the bins `run` has: what is summed over
// the run's images is summed bin by bin, and a range left unset follows the detector's corner, which moves.
DiffractionExperiment RingsAbout(const DiffractionExperiment &x, const AzimuthalIntegrationMapping &run,
                                 float beam_x_pxl, float beam_y_pxl);

// The mean image (NAN: not readable) against the mappings built about centre a and centre b. The signal
// disk is r1, the background ring r2..r3 (BraggIntegrationSettings).
RingCentreComparison CompareRingCentres(const std::vector<float> &mean_image, const AzimuthalIntegrationMapping &a,
                                        const AzimuthalIntegrationMapping &b, float r1, float r2, float r3);
