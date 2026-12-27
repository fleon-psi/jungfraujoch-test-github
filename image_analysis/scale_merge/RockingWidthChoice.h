// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include <gemmi/symmetry.hpp>

#include "../../common/Reflection.h"

// Which of two merges of the same observations is the better one, here two rocking widths (RockingWidthFit.h),
// decided on the data's own agreement, reflection by reflection on the reflections both merges hold, three
// numbers in the order they are weighed:
//   1. the anomalous difference's agreement between the two CC1/2 half-sets (CCanom), over the acentric pairs
//      split in both hands - where there is an anomalous signal to agree on: one of the two CCanom two
//      standard errors above zero. The halves are measured on different observations, so they differ by
//      everything the merge did not get right;
//   2. R_meas over the lowest-resolution tenth of the reflections, where the rocking width moves the
//      intensities most: how far the scaled fulls of one reflection - measured at different rotation
//      angles, on different parts of their rocking curves - stand from each other;
//   3. R_meas over every reflection.
// Both R_meas are summed with the same weight per reflection in the two merges (see Rmeas in the .cpp), so a
// merge that only puts some reflections higher than the other does is not the better one for it.
// Each difference is weighed against its standard error from a paired bootstrap over the reflections: b is
// the better merge where one of them stands two standard errors clear of zero in its favour and none does
// against it. Otherwise `a` stays. The order is the order the reason names them in.
struct MergeAgreement {
    double value[2] = {0.0, 0.0};   // a, b
    double se[2] = {0.0, 0.0};      // ... their standard errors
    double se_diff = 0.0;            // of value[1] - value[0]
    int n = 0;                       // reflections
};

struct MergeAgreementComparison {
    MergeAgreement anom_cc, r_meas_low, r_meas;
    bool prefer_b = false;
    std::string reason;
};

// merged: the merge's reflections; fulls: its scaled fulls unmerged (RotationScaleMerge::SetExportScaledFulls),
// in `group`.
MergeAgreementComparison CompareMergeAgreement(const std::vector<MergedReflection> &merged_a,
                                               const std::vector<ScaledFull> &fulls_a,
                                               const std::vector<MergedReflection> &merged_b,
                                               const std::vector<ScaledFull> &fulls_b,
                                               const gemmi::SpaceGroup &group, size_t nthreads = 1);

// One merge's share of that comparison, per reflection it holds (in the merge's order): R_meas's numerator and
// denominator over its fulls, its two half-set anomalous differences and its resolution. All the comparison reads
// of a merge, so a merge can be compared after its fulls are gone.
struct MergeAgreementTerms {
    std::vector<uint64_t> key;
    std::vector<double> num, den;
    std::vector<std::array<float, 2>> anom;
    std::vector<float> d;
};
MergeAgreementTerms MergeAgreementTermsOf(const std::vector<MergedReflection> &merged,
                                          const std::vector<ScaledFull> &fulls,
                                          const gemmi::SpaceGroup &group, size_t nthreads = 1);
MergeAgreementComparison CompareMergeAgreement(const MergeAgreementTerms &a, const MergeAgreementTerms &b,
                                               size_t nthreads = 1);

// The same terms for two merges that differ in which observations they hold - one with a stretch of frames, one
// made again without it: the observations outside the stretch (held_out) are each predicted by the inverse-variance
// mean of the OTHER observations of their reflection, the stretch's among them where the merge has them, and
// R_meas's numerator is the sum of their distances from that prediction. So the comparison reads which merge's
// intensities agree better with measurements that did not make them, and a stretch cannot win by agreeing with
// itself. Both merges are read on the same observations outside the stretch: those both hold and neither rejects
// as an outlier - a merge that rejected more of them would otherwise be judged on fewer, and the cleaner, of them.
// A reflection counts where it has two such observations.
struct HeldOutObservation {
    uint64_t key;   // the reflection, Friedel pairs merged (HKLKeyGenerator::pack)
    float I, sigma, d;
    bool held_out;
    bool rejected;                 // an outlier the merge left out
    int32_t frame, h, k, l;        // the observation: its frame and its indices as integrated
};
// Terms of merge a and of merge b, in that order.
std::pair<MergeAgreementTerms, MergeAgreementTerms> HeldOutAgreementTerms(std::vector<HeldOutObservation> a,
                                                                          std::vector<HeldOutObservation> b);

// How the stretch's own observations agree with the rest, in a merge that holds them: per reflection, the observations
// outside the stretch each about the inverse-variance mean of the others outside it (terms a), and the stretch's each
// about the mean of all those outside it (terms b) - what the rest of the data predicts for them. Both as R_meas terms
// over the same reflections, so that CompareMergeAgreement reads whether the stretch disagrees with the rest beyond
// how much the rest disagrees with itself. Rejected observations count on neither side.
std::pair<MergeAgreementTerms, MergeAgreementTerms> StretchAgreementTerms(std::vector<HeldOutObservation> obs);
