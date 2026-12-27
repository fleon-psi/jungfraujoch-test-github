// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <vector>

#include "../IntegrationOutcome.h"

// The rotation rocking width as a function of resolution, measured on the integrated partials.
//
// A single mosaicity sigma_M describes the angular spread of the mosaic blocks, which is the same at every
// resolution. A block of finite size L also gives each reciprocal-lattice point a radius of its own, ~1/L in
// reciprocal space, and the crystal has to turn by that radius over |d*| to carry the point through the Ewald
// sphere: an angular width rho d that grows with d (Nave (1998) Acta Cryst. D54, 848-853). At low
// resolution it is the larger of the two. Fitted with one width for every resolution, the partiality there
// is too narrow: the frames at the peak of a low-resolution rocking curve are divided by a partiality near
// one while they hold only part of the curve, and the full they combine into reads low.
//
// So the width is modelled as
//
//     sigma^2 = (kappa sigma_M,f)^2 + sigma_bw^2 + (rho d)^2,
//
// with sigma_M,f the frame's (smoothed) mosaicity as measured at indexing, sigma_bw the energy-bandwidth term
// the predictor already adds, and two numbers for the run: rho, the reciprocal-lattice point's Gaussian radius
// (1/A), and kappa, which takes back what the spot-based sigma_M absorbed of the resolution term. They are
// fitted by least squares to how each strong rocking event spreads its intensity over its frames: the event's
// full F is profiled out (I_j ~ F p_j), so the fit reads only the SHAPE of the curve and is blind to the
// per-frame scale and to a window that cut the curve's tails.
//
// Two widths are fitted, rho alone (kappa = 1) and the pair, and neither is adopted here: a least-squares
// Gaussian fitted to real rocking curves, whose tails are heavier, can be narrower or wider than the width
// the merge should divide by, so the shape fit cannot say which width makes the better merge. The scaling
// carries every width as a hypothesis (RotationScaleMerge::UseRockingWidth) and the merged intensities'
// own held-out agreement decides (RockingWidthChoice.h).
struct RockingWidthModel {
    double kappa = 1.0;
    double rlp_sigma_recipA = 0.0;
    double rss = 0.0;   // weighted residual sum of squares of the events at this width

    [[nodiscard]] bool IsSingleWidth() const { return kappa == 1.0 && rlp_sigma_recipA == 0.0; }
};

struct RockingWidthFit {
    int64_t n_events = 0;
    int64_t n_partials = 0;
    RockingWidthModel single;      // kappa = 1, rho = 0
    RockingWidthModel rho;         // kappa = 1, rho fitted
    RockingWidthModel kappa_rho;   // both fitted
};

// mos_deg: per-frame sigma_M (deg), NaN where unknown; wedge_deg the oscillation per frame; increment_deg the
// signed rotation per frame (delta_phi falls by it from one frame to the next); max_frame_gap the frames a
// rocking event may bridge; bandwidth_sigma the relative bandwidth as a Gaussian sigma. Without an event of
// two partials or more the three widths are all the single one.
RockingWidthFit FitRockingWidth(const std::vector<IntegrationOutcome> &frames, const std::vector<float> &mos_deg,
                                double wedge_deg, double increment_deg, float max_frame_gap,
                                double bandwidth_sigma, double wavelength_A, size_t nthreads = 1);

// The rocking width (deg) of one reflection under the model.
double RockingWidth_deg(const RockingWidthModel &m, double mos_deg, double d_A, double bandwidth_sigma,
                        double wavelength_A);
