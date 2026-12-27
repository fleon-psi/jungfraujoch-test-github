// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <array>
#include <cmath>
#include <numbers>
#include <cstdint>
#include <string>
#include <vector>

#include "../../common/Reflection.h"
#include "gemmi/symmetry.hpp"
#include "gemmi/unitcell.hpp"

// Translational non-crystallographic symmetry (tNCS): two copies of the contents of the asymmetric
// unit related by a pure translation that is not a lattice vector. It is the pathology that most
// reliably breaks molecular replacement, because the modulation it puts on the intensities is not in
// the search model, and it is invisible in every statistic this program reported until now.
//
// TWO measurements, and a size.
//
//   - PATTERSON PEAK. The largest off-origin peak of the native Patterson computed from the merged
//     intensities (shell-normalised E^2 coefficients over 20-5 A, one inverse FFT), as a percentage
//     of the origin peak, counting only peaks farther than 15 A from ANY origin-equivalent lattice
//     point so the origin's own shoulder and the centring vectors cannot be mistaken for a
//     pseudo-translation. Answers: where to look, and how much of the scattering the translation
//     relates.
//
//   - MODULATION. With that peak vector refined against the intensities, the correlation between E^2
//     and cos(2 pi h.u) over the acentric reflections: a real pseudo-translation makes <E^2> follow
//     a cosine of the phase h.u, an artefact leaves it flat. Scored against the same search on
//     intensities shuffled within their resolution shells. Answers: does that vector actually
//     modulate the intensities - i.e. is it a translation between real copies, or a feature of the
//     map? Also read as the ratio of the strongest to the weakest phase class, for the report.
//
//   - SIZE. A vector that modulates is a fact about the crystal; the PSEUDO-TRANSLATION reported is
//     the one molecular replacement has to be told about, which the programs correct for from a
//     Patterson peak of a fifth of the origin (in the band, or as the modulation's depth over all the data).
//     Below that the data do not tell a weak pseudo-translation from two rotated copies that look
//     alike at 20-5 A, and nothing downstream needs it. A peak of that size the data are too few
//     to establish is carried as POSSIBLE rather than dropped.
//
// NULLS ARE PER DATASET, not a table. The Patterson peak is scored against the same map recomputed
// with the intensities permuted WITHIN resolution shells (same count, same completeness, same
// resolution range, same intensity multiset; the inter-reflection correlation that makes a Patterson
// peak destroyed), which is the only way to compare datasets whose noise floor runs from ~1% to ~18%
// depending on how many reflections they have. The modulation is scored against the same refinement
// on the same shuffle, so the correlation the search itself can manufacture is measured rather than
// assumed.
//
// REPORTING ONLY. Nothing here removes a reflection, changes a merge, or gates a candidate. Its one
// effect on another verdict is to hand the twinning analysis the vector it needs in order not to
// misread its own L-test - see the partner-step note in TwinningAnalysis.cpp. That direction only
// ever REMOVES a spurious twin veto; it never adds one.
//
// Method credit is at the algorithm in the .cpp.

struct TranslationalNCSResult {
    // ---- was the statistic computable at all -------------------------------------------------
    // False is NOT "no tNCS": small-molecule cells have single-digit reflection counts in the 20-5 A
    // band and cannot answer the question either way. `refusal` says which case this is.
    bool measurable = false;
    std::string refusal;

    int n_reflections = 0;                      // reflections entering the Patterson, 20-5 A
    std::array<int, 3> grid{{0, 0, 0}};

    // ---- (a) Patterson peak -------------------------------------------------------------------
    double peak_percent = 0.0;                  // largest off-origin peak, % of the origin peak
    double null_mean = 0.0;                     // permutation-null mean of the same quantity
    double null_sd = 0.0;
    double peak_z = 0.0;                        // (peak - null_mean) / null_sd
    std::array<double, 3> peak_frac{{0.0, 0.0, 0.0}};   // grid-resolution peak position

    // Translations at which the Patterson is as high as at the origin and the class they put out of
    // phase is empty over all the data: every reflection is invariant under them, which is the
    // definition of a LATTICE translation, not of a pseudo-symmetry. The
    // centring vectors of the space group are excluded from the search to begin with; anything found
    // here is a lattice translation the space group in use does NOT declare - a centred lattice
    // merged in P1, or a cell that is a supercell of the true one. They are absorbed into the
    // exclusion and the search continues past them, so a real pseudo-translation sitting underneath
    // one is still found.
    std::vector<std::array<double, 3>> undeclared_lattice_translations;
    // The Patterson at each of them, % of the origin (the same order). At least the 75% that admits a
    // vector here; an undeclared centring reads 83-102%, and a very strong pseudo-translation can
    // reach the lower part of that band too.
    std::vector<double> undeclared_lattice_translation_pct;

    // ---- (b) modulation depth -----------------------------------------------------------------
    // False when the Patterson was measured but the modulation test could not run (too few acentric
    // reflections beyond 4 A). `detected` is then FALSE for want of the second half of the evidence,
    // which is not the same claim as "the modulation was measured and was flat" - the report says
    // INCONCLUSIVE rather than FALSE.
    bool modulation_measured = false;
    int n_modulation_reflections = 0;
    std::array<double, 3> vector_frac{{0.0, 0.0, 0.0}}; // peak vector refined against the intensities
    double vector_length_A = 0.0;               // shortest lattice-equivalent length of that vector
    // The statistic the vector is refined on and judged by: the correlation between E^2 and
    // cos(2 pi h.u), against the same search on intensities shuffled within their resolution shells
    // (median and spread over the draws).
    double correlation = 0.0;
    double correlation_null = 0.0;
    double correlation_null_sd = 0.0;
    // The profile's depth, for the report: max/min of <E^2> over the phase bins at the vector, and
    // what the null searches reach at theirs.
    double modulation = 0.0;
    double modulation_null = 0.0;
    double modulation_depth_percent = 0.0;      // the modulation's depth over the whole modulation
                                                // population as a Patterson height at the vector, % of
                                                // the origin - undiluted by a twin. Over averaged
                                                // classes it also counts the pairs at the other
                                                // images R u, and reads above the Patterson at u.
    std::vector<double> phase_bin_mean_e2;      // the profile itself, for the report

    // The same test with the classes averaged over the rotations of the LATTICE (the merge's own
    // symmetry and every twin law the metric admits). A symmetry operator R carries the copy pair to
    // one related by R u, and a twin law adds the intensity of Th to that of h, so the factor a
    // reflection actually carries is the mean of cos(2 pi h.Ru) over those rotations, not
    // cos(2 pi h.u). Where R u is not +-u, binning by h.u alone averages the classes it is looking
    // for - a synthetic perfect twin of a P6 crystal whose pseudo-translation is off the c axis reads
    // 1.5x its control on its own vector and 3.3x on the averaged classes. Run only where it can
    // change the verdict: the Patterson peak is significant, the vector's own test is not, and the
    // lattice has more than the identity. Its ratio is scored against its own permutation null
    // exactly as the vector's is.
    bool averaged_measured = false;
    int averaged_rotations = 0;                 // lattice rotations averaged over
    double correlation_averaged = 0.0;
    double correlation_averaged_null = 0.0;
    double correlation_averaged_null_sd = 0.0;
    double modulation_averaged = 0.0;           // max/min of <E^2> over the averaged classes
    double modulation_averaged_null = 0.0;
    bool detected_on_averaged_classes = false;  // `modulates` stands on the averaged test alone

    // The pseudo-translation's images R u over the rotations its classes are defined by: u alone
    // when the call stands on the vector, every lattice rotation's image when it stands on the
    // averaged classes. A reflection's class is the mean of cos(2 pi h.v) over these (TncsClass),
    // and a partner step preserves it only if s.v is an integer for every one of them.
    std::vector<std::array<double, 3>> class_vectors;

    // ---- verdict -------------------------------------------------------------------------------
    // The vector modulates the intensities: the contrast along the refined vector is significant
    // against its permutation null. A fact about the crystal, whatever its size.
    bool modulates = false;
    // ... and its size - the band's Patterson peak, or the modulation's depth over all the data - is
    // at least a fifth of the origin, the level at which molecular replacement corrects for a
    // pseudo-translation (kDeclaredPeakPct in the .cpp). This is the reported pathology; a weaker
    // modulation is noted and nothing is done with it.
    bool detected = false;
    // Not `modulates`, but a band peak of the declared size standing clear of the permutation floor:
    // the data are too few to establish it (a small cell has ~150 reflections in the band), and the
    // hypothesis is reported as POSSIBLE rather than dropped.
    bool suspected = false;

    // The refined vector is a rational translation p/q of the reported cell: the crystal is
    // pseudo-centred. This is NOT by itself a statement that the cell is wrong - the suppressed class
    // is present, merely weak, and a smaller cell would contradict it. `near_extinct_class` below is
    // the one that says the cell may be a supercell.
    bool commensurate = false;
    int commensurate_denominator = 0;           // q
    std::array<int, 3> commensurate_numerator{{0, 0, 0}};  // p

    // The weak phase class is not weak but very nearly EXTINCT. A translation that leaves essentially
    // no intensity in the class it suppresses is very nearly a lattice translation, whether or not it
    // lands on a simple fraction of the reported axes - which it need not, if the true sub-cell is
    // triclinic. Same conclusion as `commensurate` and reported the same way: the cell is a supercell
    // candidate.
    bool near_extinct_class = false;
};

// The class vectors to hand to AnalyzeTwinning when `detected`, so the L-test can choose partner steps
// that preserve this pseudo-translation's class. Null when there is nothing to declare.
inline const std::vector<std::array<double, 3>> *TranslationalNCSVectorForLTest(const TranslationalNCSResult &r) {
    return r.detected ? &r.class_vectors : nullptr;
}

// The intensity factor's phase term for reflection h: the mean of cos(2 pi h.v) over `vectors`.
inline double TncsClass(int h, int k, int l, const std::vector<std::array<double, 3>> &vectors) {
    double c = 0.0;
    for (const auto &v : vectors)
        c += std::cos(2.0 * std::numbers::pi * (h * v[0] + k * v[1] + l * v[2]));
    return vectors.empty() ? 1.0 : c / static_cast<double>(vectors.size());
}

TranslationalNCSResult AnalyzeTranslationalNCS(const std::vector<MergedReflection> &merged,
                                              const gemmi::UnitCell &cell,
                                              const gemmi::SpaceGroup *space_group = nullptr,
                                              int null_draws = 30,
                                              uint32_t seed = 0,
                                              size_t nthreads = 1);

std::string TranslationalNCSToText(const TranslationalNCSResult &result);

// Carry a result across a change of basis `cob` (acting on fractional coordinates, x' = cob x, as
// CrystalSetting.h states one): every vector is rotated onto the new axes. The analysis is made on
// the axes the group was determined on, and the files can be written on others - a model's, a
// reference's, the standard setting - chosen after it; a vector left on the old axes names the
// wrong classes there.
void ChangeBasis(TranslationalNCSResult &result, const gemmi::Op &cob);
