// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cmath>
#include <vector>

#include "../../common/Reflection.h"

// Ice seen in the merged intensities, whatever the images said.
//
// A powder ring that the image-side gate did not catch - too weak for the radial profile, or diffuse -
// still leaves its mark on the integrated reflections: those on the ring come out too strong, since
// the ring under a spot is not what the background annulus beside it measures. The mark is narrow in
// resolution, so each ring's core (|q - q_ring| < ICE_INTENSITY_CORE_Q) and its flanks (out to
// ICE_INTENSITY_BAND_Q) are compared with a Wilson line fitted to the off-ring reflections within
// ICE_INTENSITY_WINDOW_Q of it only: anisotropy and the curvature of the Wilson plot cancel over so
// short a span, which is what a z-score against a whole-dataset Wilson curve (xtriage's ice test)
// cannot do, and the standard error is the band's own scatter, so a small cell with few reflections per
// band is not read as ice. The rings are then fitted together as one hypothesis - an additive ring
// intensity in proportion to the known ice line strengths - twice: the cores against the line, which
// is the size of the bias, and the cores against their own flanks, which is what decides. A feature of
// the Wilson plot broader than a ring moves core and flank alike and cancels in the second; a ring,
// narrower than the flank offset, does not, whichever way the integration bent it (a ring under the
// spot lifts the core; a ring in the background annulus beside it can as well depress the core and lift
// the flanks), so the decision is on the contrast's size, not its sign.
struct IceRingIntensityRing {
    float ring_d = 0.0f;       // the ice ring (A)
    float rel = 0.0f;          // its relative strength in hexagonal ice
    int n_core = 0;            // merged reflections in the ring's core
    int n_flank = 0;           // and in its two flanks together
    int n_base = 0;            // off-ring reflections the Wilson line was fitted to
    double ratio = 1.0;        // mean I / I_expected over the core
    double z = 0.0;            // (ratio - 1) / its standard error
    double ratio_flank = 1.0;  // the same over the flanks
    double z_flank = 0.0;
    double mean_expected = 0;  // the fitted intensity at the core, in the merge's units
};

struct IceRingIntensity {
    std::vector<IceRingIntensityRing> rings;   // the rings the merge reaches with enough reflections
    // The ice hypothesis across the rings, ratio_k - 1 = amplitude * rel_k / <I>_k: the cores against
    // the line (the bias) and the cores against their flanks (the contrast, which decides).
    double amplitude = 0.0;
    double amplitude_z = 0.0;
    double contrast = 0.0;
    double contrast_z = 0.0;
    int n_rings = 0;                            // rings that entered the fits
    [[nodiscard]] bool Detected() const { return n_rings >= 2 && std::fabs(contrast_z) >= ICE_INTENSITY_Z; }
    static constexpr double ICE_INTENSITY_Z = 5.0;
};

constexpr double ICE_INTENSITY_CORE_Q = 0.015;    // the core, |q - q_ring| in A^-1
constexpr double ICE_INTENSITY_BAND_Q = 0.03;     // reflections this close to any ring are not baseline
constexpr double ICE_INTENSITY_WINDOW_Q = 0.15;   // the baseline is fitted within this of the ring
constexpr int ICE_INTENSITY_MIN_CORE = 20;
constexpr int ICE_INTENSITY_MIN_BASE = 60;

// `merged` needs I and d.
IceRingIntensity MeasureIceRingIntensity(const std::vector<MergedReflection> &merged);

// ln <I> against 1/d^2 through eight equal-count shells of `reflections`, each weighted by its own
// precision, with no I/sigma cut on the shells (a weak dataset has none that would pass one, and its
// rings still need a line to be read against). False where fewer than three shells have a positive
// mean.
bool WilsonLineThrough(const std::vector<MergedReflection> &reflections, double &intercept, double &slope);
