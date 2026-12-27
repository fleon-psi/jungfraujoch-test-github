// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <optional>
#include <vector>

#include "../../common/Reflection.h"

// What to do with the merged reflections that sit on an ice ring, decided ring by ring from the data.
//
// A powder ring adds its own intensity to the reflections on it, and to the background ring of the
// reflections beside it, so a ring band can be biased (up on the ring, down on its flanks) or merely
// noisier than the crystal's own reflections - or untouched, where the ring is weak. Neither CC1/2 nor
// a scatter test sees a bias: the ring is the same in both half-sets. So each band is compared with the
// off-ring reflections around it in resolution, through the Wilson curve: the expected intensity comes
// from a log-linear Wilson fit (WilsonLineThrough, no I/sigma cut on its shells) over the off-ring
// reflections within ICE_VERDICT_WINDOW_S2 of the ring, flat at their mean where that cannot be fitted, and each
// reflection is read as t = (I - I_exp) / sqrt(sigma^2 + I_exp^2) - unit scatter whether the reflection
// is signal- or noise-dominated. Per band (the core of the ring, and an inner and an outer flank on each
// side - a ring's shoulder reaches into the inner flank, and judged with the outer one it was diluted):
//   * the band's mean t differs from its neighbours' by more than ICE_VERDICT_SIGMA standard errors:
//     biased - REJECT, since a larger sigma would not remove a bias;
//   * otherwise its variance of t exceeds the neighbours' by more than ICE_VERDICT_SIGMA standard errors
//     of the log ratio (taken from the samples' own kurtosis): noisier - DOWN-WEIGHT, the excess variance
//     added to each reflection's own;
//   * otherwise MERGE as it is.
// A band with too few reflections, or a ring with too few neighbours, to measure is merged.
enum class IceRingAction { Merge, DownWeight, Reject };

struct IceRingZoneVerdict {
    float ring_d = 0.0f;        // the ice ring (A)
    int zone = 0;               // -2 low-q outer flank, -1 low-q flank, 0 core, +1 high-q flank, +2 high-q outer flank
    int n = 0;                  // merged reflections in the band
    int n_neighbours = 0;       // off-ring reflections they are compared with
    double bias_z = 0.0;        // (mean t band - mean t neighbours) / its standard error
    double var_ratio = 1.0;     // var t band / var t neighbours
    double var_ratio_z = 0.0;   // ln(var_ratio) / its standard error
    IceRingAction action = IceRingAction::Merge;
};

struct IceRingDecision {
    std::vector<IceRingZoneVerdict> zones;
    // Per input reflection: the factor its weight (1/sigma^2) is multiplied by - 1 merged as it is,
    // 0 rejected, between them down-weighted.
    std::vector<double> weight_factor;
};

constexpr double ICE_VERDICT_SIGMA = 3.0;
constexpr double ICE_VERDICT_CORE_Q = 0.01;        // |q - q_ring| below this is the core (A^-1)
constexpr double ICE_VERDICT_FLANK_Q = 0.02;       // ... below this the inner flank, beyond it the outer
constexpr double ICE_VERDICT_WINDOW_S2 = 0.02;     // neighbours within this of the ring in 1/d^2 (A^-2)
constexpr int ICE_VERDICT_MIN_ZONE = 20;
constexpr int ICE_VERDICT_MIN_NEIGHBOURS = 50;

// `merged` needs I, sigma, d and on_ice_ring.
IceRingDecision DecideIceRings(const std::vector<MergedReflection> &merged);

// Hexagonal ice as one sweep's run measured it on its images, as sums over its frames: what a joint merge of
// sweeps, which has no images of its own, decides its ice-ring handling on - pooled over all its sweeps
// (PooledIceScore, PooledIceSpotRatio), as one run pools its frames. `found` is the sweep's own decision.
struct SweepIce {
    bool found = false;
    double score_sum = 0.0;                      // the per-frame ice-ring scores, summed ...
    int64_t score_frames = 0;                    // ... over the frames that have one
    double ring_spots = 0.0, control_spots = 0.0;   // spots on the ice bands and in their flanks, summed
};
// The frames' mean ice-ring score over all the sweeps; empty where none measured one.
std::optional<float> PooledIceScore(const std::vector<SweepIce> &sweeps);
// The spots on the ice bands over those in their flanks, both summed over all the sweeps (an empty flank with
// spots on the bands is the strongest evidence of ice there is: 1000); empty where no sweep found a spot on either.
std::optional<float> PooledIceSpotRatio(const std::vector<SweepIce> &sweeps);

const char *IceRingActionName(IceRingAction a);
const char *IceRingZoneName(int zone);
