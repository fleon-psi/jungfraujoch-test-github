// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <optional>
#include <span>
#include <unordered_map>
#include <vector>

#include "../../common/Logger.h"
#include "../../common/DiffractionExperiment.h"
#include "../../common/Reflection.h"
#include "../IntegrationOutcome.h"

#include "AnisotropyAnalysis.h"
#include "HKLKey.h"

class StillsObservationStore;

struct MergeStatisticsShell {
    float d_min = 0.0f;
    float d_max = 0.0f;
    float mean_one_over_d2 = 0;

    int64_t total_observations = 0;   // 64-bit: a serial run of millions of frames passes 2^31
    int unique_reflections = 0;
    int possible_unique_reflections = 0;

    double mean_i_over_sigma = 0.0;

    // The reported CC1/2: the plain Pearson correlation of the two half-set means (each mean itself
    // 1/sigma^2-weighted over its observations), every reflection counted alike - the CC1/2 of XDS,
    // Aimless and DIALS, and the one the mmCIF item pdbx_CC_half defines.
    double cc_half = 0.0f;
    // Internal, not reported: the CC1/2 the processing DECIDES on. On rotation each reflection's pair
    // enters with its MergedReflection::cc_weight, so a pair measured only on frames the crystal barely
    // diffracted on does not count as much as a well-measured one; equal to cc_half where every weight
    // is 1 (a sweep without a weak stretch), and on stills, which weight nothing. The automatic
    // resolution cut is fitted to this same weighted form (ComputeCCHalfLogisticCutoff).
    double cc_half_internal = 0.0f;
    double cc_ref = NAN;

    // Redundancy-independent merging R-factor (Diederichs & Karplus 1997), computed over the
    // observations that enter the merge: R_meas = sum_hkl sqrt(n/(n-1)) sum_i|I_i-<I>| / sum I_i.
    double r_meas = NAN;
    // The same with each observation weighted as the rotation merge weights it, 1/sigma^2 under the
    // error model (WeightedRmeasTerms); with equal sigmas it is r_meas. A frame kept at a small weight
    // then no longer sets the number with its noise. NaN where it is not computed (stills, per hand).
    double r_meas_weighted = NAN;
    // The other two merging R-factors, over the same observations and means as r_meas and differing
    // from it only in the per-reflection factor on sum_i|I_i-<I>|: 1 for R_merge, sqrt(1/(n-1)) for
    // the precision-indicating R_pim (Weiss (2001) J. Appl. Cryst. 34, 130-135). Reported for
    // deposition, which asks for all three.
    double r_merge = NAN;
    double r_pim = NAN;

    // Anomalous signal-to-noise (XDS "SigAno" / mmCIF pdbx_absDiff_over_sigma_anomalous): the mean of
    // |F(+)-F(-)|/sigma (BijvoetDifferenceOverSigma) over the acentric reflections with at least two
    // observations in each hand, each hand's intensity being the mean of its two half-set means. About
    // 0.8 on well-measured data without anomalous signal, less where the intensities are weak. NaN when
    // there is no anomalous split (e.g. Friedel-merged with no mates).
    double abs_diff_over_sigma_anomalous = NAN;

    // CCanom: the correlation of the anomalous difference measured twice - I(+)-I(-) from one half of
    // the observations against the same difference from the other half, over acentric reflections whose
    // BOTH mates split into two non-empty halves. Unlike SigAno it is not a ratio against the error
    // model, so a mis-estimated sigma cannot move it. On a rotation merge each Friedel-partner group -
    // the observations of raw h and of -h in one sweep, recorded ~180 deg apart on one path through the
    // crystal and sharing an error - goes whole to one half: dealt one observation at a time, as AIMLESS
    // does, that shared error enters the two differences with opposite signs and pulls the correlation
    // negative on strong data. A shell where no pair has two partner groups (a single P1 sweep) falls
    // back to the observation-level halves. On stills the halves are the frame-whole ones of R_split.
    // NaN when no reflection has an anomalous split, which is not the same statement as zero.
    double cc_anom = NAN;
    // The pairs cc_anom correlates, which is what its significance is read from.
    int cc_anom_pairs = 0;
    // CCanom with each frame dealt whole to one half, as a stills merge deals them for cc_anom: a rotation
    // merge's own cc_anom deals Friedel-partner groups, so the two would not be the same measurement. Written on
    // rotation merges; on a stills merge it is cc_anom. Internal for now: what a choice between the stills
    // and the rotation merge of the same frames would be decided on.
    double cc_anom_frame_halves = NAN;
    // Measurability (Zwart (2005) Acta Cryst. D61, 1437-1448; phenix.xtriage): the fraction of the
    // acentric pairs measured in both hands with |I(+)-I(-)|/sigma >= 3 and I/sigma >= 3 in each hand.
    // NaN where no pair was measured in both hands.
    double anomalous_measurability = NAN;

    // The serial-crystallography pair (stills only, NaN on rotation): every frame's observations go
    // whole to one half-set, as CrystFEL's partialator deals out crystals, and the two half-set means
    // give CC1/2 and R_split = (1/sqrt 2) sum|I_1 - I_2| / (1/2 sum (I_1 + I_2)) (White et al. (2012)
    // J. Appl. Cryst. 45, 335-341), over the reflections both halves measured (n_split_pairs). This
    // CC1/2 is not cc_half above, which deals each reflection's observations out evenly and is the
    // one the processing decides on.
    double r_split = NAN;
    double cc_half_split = NAN;
    int n_split_pairs = 0;
};

// Why a stretch of the sweep came out much weaker than the rest of the run. The codes are the field's
// own words - "crystal rotating out of the beam" (HKL-2000 manual), "loss of centring during crystal
// rotation" (autoPROC). What is DONE about a range is its disposition, below; the reason only names
// what was seen. Appended to, never renumbered: the value reaches the per-image array in the HDF5.
enum class SweepQualityReason {
    NoDiffraction,      // the range recorded essentially no diffraction from the indexed lattice
    CrystalOutOfBeam,   // frames were lost: the range gets a per-image scale far less often than the run
    WeakDiffraction,    // the frames all still index, but with much less intensity - cause not determined
    LossOfCentring,     // one cycle of modulation per revolution: the crystal is off the rotation axis
    RadiationDamage,    // the range runs to the end of a sweep whose quality was already decaying
    InconsistentWithMerge  // the frames diffract as the run does, but their intensities do not agree with it
};

const char *SweepQualityReasonCode(SweepQualityReason reason);   // machine-readable, e.g. "out_of_beam"
const char *SweepQualityReasonText(SweepQualityReason reason);   // for a sentence, e.g. "out of beam"

// What became of a frame's observations. The three codes partition the sweep - every processed image is
// exactly one of them - so the percentages add to 100 and "5% of the frames were useless" has a meaning.
enum class FrameDisposition {
    Merged,      // its observations are in the merged data at their own weight
    Downgraded,  // merged, but over a degraded stretch: carried at the reduced weight its own scale and
                 // sigmas give it, which for weak-but-consistent data is the only honest weight there is
    Rejected     // nothing of it reached the merge
};

const char *FrameDispositionCode(FrameDisposition disposition);   // "merged", "downgraded", "rejected"

// One reflection's share of R_meas when its observations carry weights v_i: given sum v|I_i - <I>|,
// sum v I_i, sum v and sum v^2, the numerator sqrt(n_eff/(n_eff-1)) sum v'|I_i - <I>| and the
// denominator sum v' I_i, with the weights rescaled to v' = v n_eff / sum v so they add up to Kish's
// effective count n_eff = (sum v)^2 / sum v^2. Equal weights give the ordinary R_meas terms. False when
// the reflection has no second effective observation (n_eff <= 1), which then counts in neither sum.
bool WeightedRmeasTerms(double sum_v_absdev, double sum_v_I, double sum_v, double sum_v2,
                        double &num, double &den);

struct SweepQualityRange {
    // Inclusive, in processed-image ordinals - the numbering of <prefix>_plot.txt and of every other
    // per-image array rugnux writes. With -s/--stride the source image is start + ordinal * stride.
    int first_image = 0;
    int last_image = 0;
    SweepQualityReason reason = SweepQualityReason::WeakDiffraction;
    // Fraction of the run's typical diffracting power missing over the range: 0 = as good as the run,
    // 1 = nothing at all. The rest are supporting numbers, relative to the run unless stated.
    float severity = 0.0f;
    float rotation_deg = 0.0f;         // width of the range
    // Gauged on the run's precision-weighted typical frame (TypicalFrameScale), not on its median
    // frame, which on a sweep that spent most of its turn out of the beam is itself a dead one.
    float mean_relative_scale = 1.0f;  // <per-image scale> / typical frame scale
    float mean_relative_cc = 1.0f;     // <per-image CC to merge> / run median
    float indexed_fraction = 1.0f;     // frames in the range that got a per-image scale at all
    float relative_b = NAN;            // mean of the radiation-damage monitor's per-batch B over the range
    // What was done with the range, and what the merged data say about keeping it: delta-CC1/2 is the
    // overall CC1/2 with the range minus the CC1/2 without it, over the reflections the range touches
    // (negative = keeping it makes the merged intensities worse), beside the standard error of a CC1/2
    // on that many reflections. NaN where the range carries too few reflections to be measured.
    FrameDisposition disposition = FrameDisposition::Downgraded;
    float delta_cc_half = NAN;
    float delta_cc_half_se = NAN;
};

// Sweep-quality diagnostic (rotation only). `measured` separates "the run is clean" from "this did not
// run": the range list is empty in the first case and in the second alike.
struct SweepQuality {
    bool measured = false;
    float sweep_deg = 0.0f;
    float flux_peak_to_trough = 1.0f;        // the incident-flux proxy, over the whole run
    float modulation_peak_to_trough = 1.0f;  // depth of a DIAGNOSED once-per-revolution modulation (1 = none)
    std::vector<SweepQualityRange> ranges;

    // The disposition of the whole sweep. The three counts add up to the frame count; `rejected_deg` is
    // the same rejection in degrees, because a percentage of FRAMES can be moved by re-slicing the same
    // experiment and a percentage of the rotation cannot.
    int frames_merged = 0;
    int frames_downgraded = 0;
    int frames_rejected = 0;
    float rejected_deg = 0.0f;
    std::vector<uint8_t> frame_disposition;   // FrameDisposition per processed image
    // The stretches the per-image channels flagged that the merge removed whole (inclusive, processed-image
    // ordinals); their reflections are then out of the data (RotationScaleMerge::TakenOut).
    std::vector<std::pair<int, int>> removed_stretches;

    // The per-batch delta-CC1/2 curve the disposition was decided on, measured on the run as it stood
    // before anything was removed (NaN where a batch carries too few reflections to be judged). Same
    // batches as the radiation-damage monitor's relative-B curve, so the two read side by side.
    std::vector<float> delta_cc_half_batch;
    float delta_cc_half_batch_deg = 0.0f;
};

// One Bijvoet pair's term of SigAno as XDS forms it (Kabsch (2010) Acta Cryst. D66, 125-132; in
// CORRECT.LP the "mean anomalous difference in units of its estimated standard deviation
// (|F(+)-F(-)|/Sigma)"): F = sqrt(I), 0 for a negative intensity, with sigma(F) = sqrt(I + sigma(I)) - F.
// The conversion is not written out in XDS's documentation; this one reproduces the SigAno column
// it prints.
inline double BijvoetDifferenceOverSigma(double I_plus, double sigma_plus, double I_minus, double sigma_minus) {
    const double Ip = std::max(I_plus, 0.0), Im = std::max(I_minus, 0.0);
    const double Fp = std::sqrt(Ip), Fm = std::sqrt(Im);
    return std::fabs(Fp - Fm) / std::hypot(std::sqrt(Ip + sigma_plus) - Fp, std::sqrt(Im + sigma_minus) - Fm);
}

// One sweep's share of one Bijvoet pair's observations, [hand][half] (hand 0 = I(+)): the sum of the weights
// 1/sigma^2 and of the weighted intensities.
struct SweepBijvoetSums {
    double sw[2][2] = {};
    double swI[2][2] = {};
};

// A Bijvoet pair's anomalous difference over several sweeps, each sweep's mean intensity free to sit off the
// others' by an offset of variance tau2, the same for both hands (non-isomorphism, a scale error): the
// generalised least-squares estimate of the pair's mean and difference. Merging the hands over all sweeps
// (tau2 = 0) lets the offsets leak into the difference wherever the sweeps weigh the two hands unequally;
// within a sweep that measured both hands they cancel, and a sweep that measured one hand still adds that
// hand, at variance sigma^2 + tau2 (tau2 -> infinity pairs the hands only within each sweep). `d` and `var`
// are over the whole pair, `half` for each half-set (CCanom); NaN where a hand is missing.
struct DifferenceFirst {
    double d = NAN;
    double var = NAN;
    double half[2] = {NAN, NAN};
};
DifferenceFirst CombineSweepDifferences(std::span<const SweepBijvoetSums> sweeps, double tau2);

// The scatter of one pair's mean intensity between the sweeps that measured both hands: the sum over those
// sweeps of (I_s - I_others)^2 - var(I_s) - var(I_others), I_s the midpoint of the sweep's hands and I_others
// that of the other sweeps together, and the number of terms (none with fewer than two such sweeps). Summed
// over the pairs of a shell and divided by the terms' sum of I^2, it is the r^2 of tau2 = (r I)^2 above.
struct MidpointScatter {
    double sum = 0.0;
    int n = 0;
};
MidpointScatter SweepMidpointScatter(std::span<const SweepBijvoetSums> sweeps);

// The same merge counted with Friedel's law OFF: an acentric reflection is two rows, one per Bijvoet
// hand, and a centric is one. XDS's FRIEDEL'S_LAW=FALSE table, and what an anomalous CORRECT.LP is to
// be read against. Formed from the same per-hand accumulators as SigAno and the I(+)/I(-) export, so
// it is a second PRESENTATION of one merge and not a second merge: the intensities, the scaling, the
// error model and every decision behind it are the Friedel-merged ones. `measured` is false when the
// merge carried no anomalous split to count (the stills path, or a pass that writes nothing).
struct AnomalousMergeStatistics {
    std::vector<MergeStatisticsShell> shells;
    MergeStatisticsShell overall;
    bool measured = false;
};

// An observation the Wilson outlier test removed from the merge (see WilsonOutliers.h): its own
// indices, its normalised intensity, and where it was recorded, so a recurring detector position shows.
struct WilsonRejectedObservation {
    int32_t h = 0, k = 0, l = 0;
    float d = NAN;
    float e2 = NAN;
    float image = NAN;       // fractional image number
    float x = NAN, y = NAN;  // predicted detector position (pixels)
};

struct MergeStatistics {
    std::vector<MergeStatisticsShell> shells;
    MergeStatisticsShell overall;
    AnomalousMergeStatistics per_hand;
    // Made by the stills merge (MergeOnTheFly). Its error model is reported as its terms, not as an
    // ISa: on stills 1/b is the ceiling of one still observation under the stills model, which is not
    // the instrument and crystal error CORRECT.LP's ISa measures.
    bool stills = false;

    // Dataset-wide isotropic Wilson B-factor estimate (A^2) from the log-linear fit of the shell-mean
    // merged intensity against 1/d^2 (CalcGlobalWilsonB) - the analogue of XDS's "WILSON LINE ... B=".
    // Diagnostic only; not used in scaling. NaN when not determined.
    double wilson_b = NAN;
    double wilson_b_correlation = NAN;
    double wilson_b_d_low_A = NAN;     // the window the fit was made over
    double wilson_b_d_high_A = NAN;

    // Radiation-damage monitor (rotation only): the relative Debye-Waller B change measured from the first
    // to the last frame of the run (A^2; positive = high-resolution intensity fades with dose = damage) and
    // the per-batch relative-B curve it was derived from. Measured before any decay/relative-B correction is
    // applied, so it reports how much radiation damage was present. Diagnostic; NaN / empty for stills or
    // when not determined. batch_deg is the rotation width per batch of the curve. A batch the data cannot
    // measure is NaN in the curve, and delta_b is NaN when the curve is not a trend a single number
    // summarises - damage is progressive, so a curve that is not is telling the user about something else.
    // Observations the outlier rejection dropped before merging. Rejected observations are excluded
    // from the merge AND from R_meas and the CC(1/2) half-sets, which is the XDS convention and is
    // right - those statistics describe the data as merged. But it means an over-rejecting run looks
    // BETTER by every number it reports, so the count has to be visible or the failure is silent.
    // Zero when rejection is off.
    size_t n_observations_rejected = 0;
    // Rotation: the observations the outlier tests rejected on a first merge, before the correction
    // surfaces were fitted again without them. Out of the data for good, so neither in the count above
    // nor in the observations the merge reports.
    size_t n_observations_rejected_before_refit = 0;
    // Rocking events (rotation) left out of the merge because a pixel of their spot was saturated
    // somewhere along the rocking curve - the measurement lacks its brightest part (XDS's OVERLOAD).
    // Not part of n_observations_rejected, which counts what the outlier tests took.
    size_t n_reflections_rejected_overloaded = 0;
    // The part of those the Wilson test removed (see WilsonOutliers.h), each listed, in the written range.
    std::vector<WilsonRejectedObservation> wilson_rejected;
    double radiation_damage_delta_b = NAN;
    std::vector<float> radiation_damage_b_batch;
    double radiation_damage_batch_deg = 0.0;

    // Stretches of the sweep over which the crystal delivered much less than the rest of the run
    // (MeasureSweepQuality), and what became of every frame of the sweep (MeasureBatchDeltaCCHalf).
    SweepQuality sweep_quality;

    // Per processed image: 1 where its observations reached the merge, 0 where none did - on stills the
    // crystal took part, on rotation the frame is not rejected (FrameDisposition). Empty where no merge ran.
    std::vector<uint8_t> image_merged;

    // Diffraction anisotropy (AnalyzeAnisotropy): the anisotropy tensor, the diffraction limit along
    // each of its principal directions, and whether either is established above this dataset's own
    // systematic error. Report-only - nothing is corrected and no reflection is removed. Empty
    // (n_reflections = 0) when the diagnostic did not run.
    AnisotropyResult anisotropy;
};


// CC* = sqrt(2 CC1/2 / (1 + CC1/2)), the correlation of the merged data with the noise-free signal
// (Karplus & Diederichs (2012) Science 336, 1030-1033). NaN where CC1/2 is not positive.
inline double CCStar(double cc_half) {
    return cc_half > 0.0 ? std::sqrt(2.0 * cc_half / (1.0 + cc_half)) : NAN;
}

std::ostream &operator<<(std::ostream &output, const MergeStatisticsShell &in);
std::ostream &operator<<(std::ostream &output, const MergeStatistics &in);
// The header, the rule and one row of the table operator<< prints, for a table with the same columns
// rendered elsewhere (the report's reference-range table). Without r_factors the R_merge / R_meas / R_pim
// columns are left out, as on a stills merge.
std::string ShellTableHeader(bool r_factors = true);
std::string ShellTableRule(bool r_factors = true);
std::string ShellTableRow(const MergeStatisticsShell &in, bool r_factors = true);
// The serial table of R_split and the frame-split CC1/2, per shell and overall; empty where they were
// not computed (rotation).
std::string SerialShellTable(const MergeStatistics &in);

struct MergeAccum {
    int32_t h = 0;
    int32_t k = 0;
    int32_t l = 0;
    float d = NAN;
    bool on_ice_ring = false;
    bool exists = false;   // an observation reached the existence partiality (MergeOnTheFly), so it is reported
    bool exists_half[2] = {false, false};    // the same within each half-set ...
    bool exists_split[2] = {false, false};   // ... and each frame-whole half-set
    double sum_wI = 0.0;
    double sum_w = 0.0;
    double sum_wI_half[2] = {0.0, 0.0};
    double sum_w_half[2] = {0.0, 0.0};
    size_t n_half[2] = {0, 0};
    // The same sums with each frame's observations kept whole in the frame's half (R_split).
    double sum_wI_split[2] = {0.0, 0.0};
    double sum_w_split[2] = {0.0, 0.0};
    size_t n_split[2] = {0, 0};
};

// XDS's error-model convention (Diederichs (2010) Acta Cryst. D66, 733-740) is sigma^2 = a*(sigma0^2 +
// b*I^2), reported with ISa = 1/sqrt(a*b). Jungfraujoch fits sigma^2 = a*sigma0^2 + (b*<I>)^2 - the
// same `a`, but a `b` that is a FRACTION of the intensity - so b_xds = b^2/a, and the two ISa
// expressions are the same number: 1/sqrt(a * b^2/a) = 1/b. Only `b` needs converting, and only
// where it is reported: doing it here rather than in the fit leaves every merge weight untouched.
//
// NOTE this is NOT the `b` of SearchSpaceGroup's merge_systematic_b, which is a third, unrelated
// quantity (a fraction of I, fitted with no `a` at all) whose gate constants are calibrated in that
// convention. Do not "make them consistent".
struct XdsErrorModel {
    double a = 1.0;
    double b = 0.0;
    double isa = 0.0;
};

inline XdsErrorModel ToXdsErrorModel(double a, double b) {
    if (!(a > 0.0) || !(b > 0.0))
        return {a, 0.0, 0.0};
    return {a, b * b / a, 1.0 / b};
}

// The stills partiality term c (MergeOnTheFly::ErrorModelC) in the same convention:
// sigma^2 = a*(sigma0^2 + b*I^2 + c*((1-p)/p)^2*I^2).
inline double ToXdsPartialityTerm(double a, double c) {
    return a > 0.0 ? c * c / a : 0.0;
}

// Why the stills merge took or left one observation: a bit for every test it fails, 0 = merged
// (MergeOnTheFly::Verdicts; a diagnostic, --export-observations).
enum ObservationFlag : uint32_t {
    OBS_IMAGE_MASKED = 1,       // the image is not merged: cell outside the run's population, or --min-image-cc
    OBS_ABSENT = 2,             // systematic absence of the merge's space group
    OBS_NO_SCALE = 4,           // no usable scale correction (unscaled image, collapsed scale, p * G = 0)
    OBS_RESOLUTION = 8,         // outside the merge's resolution limits, or not finite
    OBS_ICE_EXCLUDED = 16,      // on an ice ring, in a merge that leaves them out
    OBS_LOW_PARTIALITY = 32,    // partiality below --min-partiality
    OBS_BAD_VALUE = 64,         // corrected I or sigma not finite, or sigma <= 0
    OBS_OUTLIER = 128,          // outside the outlier band about the reflection's median
};
struct ObservationVerdict {
    uint32_t flags = 0;
    float sigma = NAN;          // the sigma the merge weights it with (error model applied); NaN if not computable
};
// The verdicts of every observation of a run, frame after frame: frame i's, one per reflection of its stills in
// their order, are v[first[i] .. first[i + 1]) - in files where the run's observations are (ObservationSpill).
struct ObservationVerdicts {
    std::vector<uint64_t> first;
    ObservationArray<ObservationVerdict> v;
};

class MergeOnTheFly {
    mutable std::mutex merged_mutex;

    const gemmi::SpaceGroup space_group;

    ScalingSettings scaling_settings;
    IndexingSettings indexing_settings;

    std::optional<UnitCell> reference_cell;
    std::optional<std::array<Coord, 3>> reference_reciprocal;   // a*, b*, c* of reference_cell
    std::optional<double> high_resolution_limit;
    std::optional<double> image_cc_limit;
    // Apply image_cc_limit in Mask(). One flag for the whole engine, not a per-call argument, so the
    // merge, the error model and MergeStats can never disagree about which images are in.
    bool filter_by_image_cc = false;
    // Which observations are merged. A merge without a fitted error model - the references the scale and
    // the partiality are refined against - takes those at min_partiality and above. A merge with one takes
    // every observation: it carries the partiality model's own error in each variance (ErrorModel.h, the
    // stills model's c term), which weights a low-partiality observation by what it is worth. A reflection
    // (each hand where the Friedel mates are kept apart) is then reported only if at least one of its
    // observations reaches existence_min_partiality, and has a mean in a half-set only if one of its observations
    // in that half does: one seen only in the tails of its rocking curve rests on the partiality model alone,
    // and on a small set such reflections wreck the outer shells. The error
    // model is fitted on the observations at that partiality and above. Measured on serial and
    // rotation-as-serial sets: every observation with the term raises the anomalous map at the sulfur sites
    // over a floor at 0.2, and the existence rule keeps the smallest sets where the floor had them.
    static constexpr double EXISTENCE_MIN_PARTIALITY = 0.2;
    double min_partiality = 0.02;
    double existence_min_partiality = 0.02;
    // A reflection's resolution in the merge: in the reference cell where there is one, not in the cell of the
    // image that measured it. Stills each carry their own cell (and an XFEL pulse its own wavelength), so the
    // same reflection reads a slightly different d on every image; cut and binned by those, a reflection just
    // past the limit is merged from whichever image puts it inside, and the outermost shell counts more of
    // them than the reference cell, which the completeness counts the possible reflections in, allows.
public:
    [[nodiscard]] float Resolution(const StillReflection &r) const;
    // AcceptReflection, with the limits applied to Resolution(r).
    [[nodiscard]] bool Accept(const StillReflection &r, std::optional<double> d_min_limit,
                              std::optional<double> d_max_limit) const;
    [[nodiscard]] std::optional<double> HighResolutionLimit() const { return high_resolution_limit; }
    [[nodiscard]] const HKLKeyGenerator &Generator() const { return generator; }
private:
    [[nodiscard]] bool BelowMergeFloor(float partiality) const {
        return error_model_active ? partiality <= 0.0f : partiality < min_partiality;
    }
    // The share of a partial the model could not see, (1 - p), carried in its variance as
    // (capture_coeff * (1 - p) * <I>)^2 - the rotation combine's capture term, per observation.
    double capture_coeff = 0.0;

    // When set, ice-ring-flagged reflections are left out of this merge. Used for the P1 pass whose
    // merged intensities feed the space-group search and the error model - those model fits must not
    // see the ice-contaminated intensities. The final in-symmetry merge keeps them (for completeness).
    bool exclude_ice_rings = false;
    size_t nthreads = 1;

    HKLKeyGenerator generator;

    std::unordered_map<uint64_t, MergeAccum> accumulator;   // exported in key order

    // Global error model (XDS form plus a partiality term, ErrorModel.h):
    // sigma_corr^2 = a*sigma^2 + (b*<I>)^2 + c^2 ((1 - p) / p)^2 <I>^2. a rescales the (under-estimated)
    // counting variance; the (b*<I>)^2 term adds the intensity-proportional systematic error that counting
    // statistics miss, so strong reflections are no longer over-weighted; the c term is the partiality
    // model's error. ISa = 1/b is the asymptotic I/sigma. Refined from the scatter of symmetry equivalents
    // (RefineErrorModel); identity until then.
    bool   error_model_active = false;
    double error_model_a = 1.0;
    double error_model_b = 0.0;
    double error_model_c2 = 0.0;     // the partiality term, c^2 ((1 - p) / p)^2 <I>^2 (ErrorModel.h)
    double error_model_chi2 = 0.0;   // achieved median reduced chi^2 (~1.0 = honestly calibrated sigmas)
    bool   error_model_b_resolved = true;   // as ErrorModelFit::b_resolved; 1/b is reported as ISa only then
    std::optional<std::array<double, 3>> error_model_start;   // a, b^2, c^2 (ErrorModelStart)
    bool   error_model_fixed = false;                         // FixedErrorModel: the start is not refitted
    std::optional<int32_t> only_group;                        // OnlyGroup
    // The (b*I)^2 term uses the reflection's *mean* intensity (constant over its
    // observations), so it inflates sigma without biasing the inverse-variance weights -
    // using the per-observation I_i instead would over-weight down-fluctuated points. Without an error model
    // (WeighAtMeans) the counting variance alone is rebuilt at it.
    std::unordered_map<uint64_t, float> error_model_mean_I;
    // The same means and medians by the store's reflection number, where RefineErrorModel ran over a store:
    // mean_by_reflection[k] where has_mean[k], median_by_reflection[k] where not NaN.
    std::vector<float> mean_by_reflection, median_by_reflection;
    std::vector<uint8_t> has_mean;
    // An observation's counting variance on the merge's scale, its signal part rebuilt at the reflection
    // mean I_mean (plus the capture term), and the partiality term's factor ((1 - p) / p)^2.
    [[nodiscard]] double CountingVariance(double sigma_corr, float image_scale_corr, float var_bkg, float partiality,
                                          double I_mean) const;
    static double PartialityTerm(float partiality);
    [[nodiscard]] double CorrectedVariance(double I_corr, double sigma_corr, float image_scale_corr,
                                           float var_bkg, float partiality,
                                           uint64_t hkl_key) const;
    // The same with the reflection's mean given (nullptr where the merge knows none yet).
    [[nodiscard]] double CorrectedVariance(double I_corr, double sigma_corr, float image_scale_corr,
                                           float var_bkg, float partiality, const float *I_mean) const;
    // An observation's intensity on the merge's scale and its weight 1/variance, in double: a partial far out on
    // its rocking curve (p down to 1e-36) has a 1/p no float holds. weight = 0 for an observation the merge
    // cannot use - a value not finite, or a variance so large that the weight is zero: it carries no information.
    struct Weighted { double I = 0.0, weight = 0.0; };
    [[nodiscard]] Weighted Weigh(const StillReflection &r, uint64_t hkl_key) const;

    // Optional per-observation outlier rejection: drop observations whose corrected
    // intensity lies more than reject_nsigma error-model sigmas from the reflection's
    // *median* (a robust centre). The error-model sigma already captures the genuine
    // (e.g. partiality) scatter, so this removes only the tail beyond it - zingers,
    // overlaps, mis-indexed frames - not good partials. Populated by RefineErrorModel.
    bool   reject_outliers = false;
    double reject_nsigma = 6.0;
    std::unordered_map<uint64_t, float> reject_median_I;
    // The asymmetric band of OutlierBand.h: exp(+-n s) - 1 about the reflection mean, s the spread of
    // ln(I / median); the stills merge sets both to n b, the linear band.
    double reject_up = 0.0, reject_down = 0.0;
    size_t reject_count = 0;
    std::vector<uint8_t> images_merged;   // per outcome of AddImages: 1 where an observation of it reached the merge

    // One accepted observation, reduced to what the accumulator adds for it.
    struct Contribution {
        uint64_t key;
        int32_t h, k, l;   // the reflection's own index, as the accumulator records it
        double w, wI;
        float d;
        bool on_ice_ring;
        bool exists;       // partiality at the existence floor or above
        bool far_tail;     // partiality below FAR_TAIL_PARTIALITY
    };
    size_t far_tail_count = 0;   // merged observations with a partiality below FAR_TAIL_PARTIALITY
    // The observations of one image that reach the merge; returns how many the outlier test dropped.
    size_t Contributions(const IntegrationOutcome &outcome, std::vector<Contribution> &out) const;
    void Accumulate(const std::vector<Contribution> &contributions, int64_t image_id);
    // The reflection an accumulator exports; none where nothing reached the existence partiality or its d is unknown.
    static std::optional<MergedReflection> MergedFrom(const MergeAccum &accum);
public:
    MergeOnTheFly(const DiffractionExperiment &x);
    // Whether the merge leaves this crystal out: off the reference cell, or below the per-image CC limit.
    bool Mask(const IntegrationOutcome &outcome) const;
    MergeOnTheFly& ReferenceCell(const std::optional<UnitCell> &cell);
    MergeOnTheFly& ExcludeIceRings(bool input) { exclude_ice_rings = input; return *this; }
    MergeOnTheFly& FilterByImageCC(bool input) { filter_by_image_cc = input; return *this; }
    // Workers for the passes over every observation (AddImages, RefineErrorModel, MergeStats); the
    // result does not depend on the number.
    MergeOnTheFly& Threads(size_t input) { nthreads = std::max<size_t>(1, input); return *this; }
    // Start the error-model fit from the model of an earlier merge of most of these observations (a live
    // collection's checkpoint), in the terms ErrorModelA/B/C give, and fit it in one round on a sample of
    // the observations and one on all of them - a fixed cost - rather than until it settles.
    MergeOnTheFly& ErrorModelStart(double a, double b, double c) {
        error_model_start = {a, b * b, c * c};
        return *this;
    }
    // The error model a, b, c is taken as it is, not fitted: RefineErrorModel only makes the means the
    // merge weighs with. The groups of a split run are merged so, all with the model of the whole run.
    MergeOnTheFly& FixedErrorModel(double a, double b, double c) {
        ErrorModelStart(a, b, c);
        error_model_fixed = true;
        return *this;
    }
    // Only the frames of this group (IntegrationOutcome::group) are merged and counted.
    MergeOnTheFly& OnlyGroup(int32_t group) { only_group = group; return *this; }

    // Fit the global error model from the spread of symmetry-equivalent observations.
    // Call once before merging; AddImage then applies it.
    void RefineErrorModel(const std::vector<IntegrationOutcome> &outcomes);
    // The same fit from the store (refreshed to the outcomes): each round's passes over the images are one
    // walk of the view, each reflection's observations in the order the passes saw them - the same means,
    // the same sample, the same model, bit for bit. Leaves the means by reflection number for MergeStore.
    void RefineErrorModel(const StillsObservationStore &store, const std::vector<IntegrationOutcome> &outcomes);
    [[nodiscard]] bool   ErrorModelActive() const { return error_model_active; }
    [[nodiscard]] double ErrorModelA() const { return error_model_a; }
    [[nodiscard]] double ErrorModelB() const { return error_model_b; }
    [[nodiscard]] double ErrorModelC() const { return std::sqrt(error_model_c2); }
    [[nodiscard]] double ErrorModelChi2() const { return error_model_chi2; }
    [[nodiscard]] bool   ErrorModelBResolved() const { return error_model_b_resolved; }

    // Outlier rejection (driven by ScalingSettings::GetOutlierRejectNsigma) reports its count.
    [[nodiscard]] size_t RejectedCount() const { return reject_count; }
    // Merged observations with a partiality below FAR_TAIL_PARTIALITY, counted for the log.
    static constexpr float FAR_TAIL_PARTIALITY = 1e-3f;
    [[nodiscard]] size_t FarTailCount() const { return far_tail_count; }

    // image_id is the image's stable identity (its index in the outcomes vector). It seeds the CC1/2
    // half-set PREFERENCE, which the balancing rule in AddImage then overrides where a reflection's
    // two halves would come out uneven - so the half an observation lands in is a function of the
    // order AddImage is called in. CALL IT SERIALLY, in image order: the mutex makes concurrent calls
    // safe, not reproducible. The rotation path ranks instead (RotationScaleMerge::AssignHalvesByRank)
    // because it holds every observation at once; a streaming accumulator cannot, and there is no
    // second, device-side walk of the stills observations for this to disagree with.
    void AddImage(const IntegrationOutcome& outcome, int64_t image_id);
    // AddImage for every outcome, the image id being its index: the same merge, bit for bit, with the
    // per-observation work spread over the workers and the accumulation kept in image order.
    void AddImages(const std::vector<IntegrationOutcome> &outcomes);
    // Without an error model: the next AddImages weighs each observation by its counting variance rebuilt at
    // the reflection's mean merged so far (CountingVariance) rather than by its own sigma. The sums start over.
    MergeOnTheFly& WeighAtMeans();
    // Per outcome of the last AddImages: 1 where at least one of its observations went into the merge.
    [[nodiscard]] const std::vector<uint8_t> &ImagesMerged() const { return images_merged; }

    // Every test AddImages applies, each evaluated on its own, for every reflection of every outcome (in
    // their order); call after AddImages. A diagnostic: the merge itself does not use it.
    ObservationVerdicts Verdicts(const std::vector<IntegrationOutcome> &outcomes, const ObservationSpill &spill = {}) const;

    // d_min_override, when set, is the effective high-resolution limit for the shell table (used for
    // the automatic resolution cutoff computed by the caller); otherwise the manual
    // ScalingSettings high-resolution limit stands. The number of shells is ScalingSettings::ReportShellCount.
    // declared_range: bin over exactly this range instead - its bounds are the shell grid's and the
    // completeness denominator's whether or not any reflection reaches them, and the limits above
    // are ignored. The reference-range table of --report-resolution.
    // store, where given, is where the observations are counted (one walk of the view) instead of the images.
    MergeStatistics MergeStats(const std::vector<MergedReflection> &merged,
                               const std::vector<IntegrationOutcome> &reflections,
                               const std::vector<MergedReflection> &reference = {},
                               std::optional<double> d_min_override = std::nullopt,
                               std::optional<ReportResolutionRange> declared_range = std::nullopt,
                               const StillsObservationStore *store = nullptr);

    std::vector<MergedReflection> ExportReflections();
    // ExportReflections of intensities merged already (MergeStore): the free-R flags and the amplitudes added.
    std::vector<MergedReflection> ExportReflections(std::vector<MergedReflection> merged) const;
    // The merged intensities alone - no free-R flags, no French-Wilson amplitudes - which is all a
    // scaling reference reads.
    std::vector<MergedReflection> ExportIntensities();

    // The merge of the store's observations - the images they were built from being `outcomes`, which
    // supplies what is per image (Mask) - as ExportIntensities gives it after AddImages: one walk of the
    // view, each reflection's segment in image order, bit for bit the same sums and half-set choices.
    // rounds > 1 is MergeAll's cycle of WeighAtMeans().AddImages(), walked over the segment instead of
    // over the images again: a reflection's new weights depend on its own mean alone.
    std::vector<MergedReflection> MergeStore(const StillsObservationStore &store,
                                             const std::vector<IntegrationOutcome> &outcomes, int rounds);
};

// The merged intensities of the images whose cell is close to reference_cell (all of them without one):
// the reference a per-image scale is fitted against.
std::vector<MergedReflection> MergeAll(const DiffractionExperiment &x,
                                       const std::vector<IntegrationOutcome> &reflections,
                                       size_t nthreads,
                                       const std::optional<UnitCell> &reference_cell);
// The same from the run's store (built with the same reference cell), after Refresh where the images changed.
std::vector<MergedReflection> MergeAll(const DiffractionExperiment &x, const StillsObservationStore &store,
                                       const std::vector<IntegrationOutcome> &reflections,
                                       size_t nthreads,
                                       const std::optional<UnitCell> &reference_cell);

// Pearson CC between one image's corrected intensities (I * image_scale_corr) and a reference set of
// full intensities, over the reflections that would enter the merge (non-ice, within the resolution
// limit, partiality above the floor, finite). {NAN, n} when fewer than 20 reflections qualify.
// This is the per-image image_scale_cc: ScaleOnTheFly sets it, and StillsPartialityRefine recomputes it
// after refining the partiality model, so the reported CC always describes the corrections that will be
// merged - which matters because --min-image-cc drops images by it.
// The reference is keyed by HKLKey::pack() (ReferenceIntensities): one hash lookup per observation, where
// an ordered map walked twenty pointers for each of hundreds of millions.
using ReferenceIntensityMap = std::unordered_map<uint64_t, double>;
ReferenceIntensityMap ReferenceIntensities(const std::vector<MergedReflection> &merged, const HKLKeyGenerator &generator);

// The reference intensities the per-image fits read, given to each fit as one value per reflection of its
// image (NaN where the reference has none): looked up by packed key, or - over the run's store, which has
// numbered every reflection of every image - read off a vector by reflection number, no key made.
class ImageReferences {
    const HKLKeyGenerator &generator;
    ReferenceIntensityMap by_key;
    const StillsObservationStore *store = nullptr;
    std::vector<double> by_reflection;
public:
    ImageReferences(const std::vector<MergedReflection> &merged, const HKLKeyGenerator &generator);
    ImageReferences(const std::vector<MergedReflection> &merged, const HKLKeyGenerator &generator,
                    const StillsObservationStore &store);
    // Image i's references, one per reflection of `reflections` (the image's), in their order.
    void ForImage(size_t i, std::span<const StillReflection> reflections, std::vector<double> &out) const;
};

// reference: the image's reflections' reference intensities, one each in their order (ImageReferences::ForImage).
std::pair<double, size_t> ImageReferenceCC(std::span<const StillReflection> reflections,
                                           std::span<const double> reference,
                                           std::optional<double> d_min_limit,
                                           std::optional<double> d_max_limit,
                                           double min_partiality);
