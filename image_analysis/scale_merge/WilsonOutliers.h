// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

// An outlier test that judges an observation against the intensity DISTRIBUTION rather than against its
// symmetry mates. The median test in the merge needs three observations of a reflection, so a
// singleton is never tested and a PAIR - one good observation and one artefact, the usual case after
// Friedel merging - is never tested either; and where there are three or more, an artefact that looks
// precise (a hot pixel reads thousands of counts with a small relative sigma) can outweigh mates from
// weak frames and become the weighted median itself. Wilson statistics say how large a genuine
// intensity can plausibly be in its resolution shell, given the symmetry enhancement factor epsilon
// and whether the reflection is centric - independent of the other observations.
//
// The bound is set by the number of false rejections the dataset can afford, alpha, not tuned: with N
// observations tested, each may be falsely called improbable with probability alpha / N. That budget
// is split between the two ways a genuine observation can land high - a true intensity far up the
// Wilson tail, and a measurement error far up its Gaussian tail - so an observation is improbable only
// when even its lower confidence bound I - z*sigma lies beyond the Wilson bound. That is what keeps weak
// shells, where noise alone reaches many times <I>, from misfiring, with no separate I/sigma threshold;
// and a shell whose own <I> is not established at that significance is not judged at all.
//
// Real crystals are not all Wilson crystals - tNCS modulates <I> class by class, anisotropy does
// direction by direction - and every such departure makes the distribution a MIXTURE of exponentials,
// whose tail is heavier than Wilson's (never lighter). The tail's scale is therefore measured on the
// dataset's own well-measured observations and the bound widened by it: a Wilson crystal measures 1
// and is tested at Wilson's bound.
//
// Improbable is not yet rejected. An improbable observation measured once is rejected; one with
// company only when most of its reflection's other observations are probable and it disagrees with
// them beyond the errors. Several large observations of one reflection confirm each other and are
// kept, which is how a genuinely strong reflection survives. An observation whose signal disk lost
// pixels to the mask or to saturation is not counted as a probable witness: its profile estimate of
// what remained may be low, and a strong reflection must not be replaced by its clipped mate.
//
// Confirmation needs a second, independent measurement, and a Friedel mate is not one against the
// commonest cause of a large observation that is not the crystal's: a spot of another lattice (a
// satellite crystal, a crystallite of salt or ice) that lands on a predicted reflection. That lattice
// is centrosymmetric in diffraction too, and half a turn later the rotation brings both -h and the
// spot's own Friedel mate to the same mirrored place on the detector, so the two always come together.
// An improbable observation of the exact opposite indices therefore neither confirms the observation
// nor counts among its company; a probable one still testifies against it.
struct WilsonObservation {
    float I;          // scaled intensity
    float sigma;      // its own standard uncertainty, at its own intensity
    float d;          // resolution (A)
    float epsilon;    // symmetry enhancement factor of the reflection (without centring)
    bool centric;
    bool clipped;     // lost pixels to the mask or to saturation: may be low, so never a witness
    int32_t unit;     // the reflection the observation measures; < 0 = not part of the test
    int64_t hkl = 0;  // HKLFriedelKey of its own (unreduced) indices; 0 = not known
};

// A key of the indices with key(-h) = -key(h), so a Friedel mate is the observation of the negated key.
inline int64_t HKLFriedelKey(int32_t h, int32_t k, int32_t l) {
    constexpr int64_t S = int64_t{1} << 20;
    return (static_cast<int64_t>(h) * S + k) * S + l;
}

struct WilsonOutlierResult {
    std::vector<uint8_t> rejected;   // per observation
    std::vector<float> e2;           // I / (epsilon <I/epsilon>_shell); NaN outside the tested range
    double tail_scale = 1.0;         // the measured tail scale (1 = Wilson)
    double bound = 0.0;              // acentric bound on E^2 of the lower confidence limit; centric 2x
    size_t n_tested = 0;             // observations in shells with an established <I>, beyond 4 A
    size_t n_rejected = 0;
};

// Wilson statistics hold where the scattering of the unit cell is effectively random - beyond about
// 4 A. At lower resolution the solvent and the secondary structure make the distribution a mixture of
// its own.
constexpr float WILSON_OUTLIER_D_MAX = 4.0f;

WilsonOutlierResult WilsonOutliers(const std::vector<WilsonObservation> &obs, double alpha,
                                   size_t nthreads = 1);
