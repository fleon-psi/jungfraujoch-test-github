// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <optional>
#include <string>
#include <vector>

#include "../common/MtzTable.h"
#include "../common/Reflection.h"
#include "../common/ScalingSettings.h"
#include "../common/UnitCell.h"
#include "../gemmi_gph/gemmi/symmetry.hpp"
#include "../image_analysis/IntegrationOutcome.h"
#include "../image_analysis/geom_refinement/CellEsd.h"
#include "../image_analysis/geom_refinement/GeometryRefiner.h"
#include "../image_analysis/scale_merge/IceRingVerdict.h"   // SweepIce
#include "../image_analysis/scale_merge/ReindexAmbiguity.h"   // MIN_REFERENCE_CC
#include "DiagnosticOutput.h"

// Several sweeps of one crystal merged as one (--sweeps joint), in two levels: each sweep is processed on
// its own - indexed, integrated, its partials combined into fulls and scaled - and the fulls of all of them
// are then scaled and merged together (RotationScaleMerge with SweepSegments), as XSCALE merges the data
// sets XDS made of each sweep. Between the two the sweeps are put on one set of axes: the indexing each
// was given is its own, and an ambiguous lattice or a different choice of axes indexes the same crystal
// differently from one sweep to the next.

// What the joint merge takes from one sweep's own run.
struct JointMemberSweep {
    std::string label;
    int64_t n_frames = 0;
    UnitCell cell{};                                 // as its reflections are written
    gemmi::SpaceGroup space_group;                   // the group its run determined
    std::vector<MergedReflection> merged;
    std::vector<ScaledFull> fulls;                   // all its fulls, unmerged, on the same axes
    std::vector<MtzTable::Batch> batches;            // the batch headers of its own unmerged MTZ
    PerImagePlot plot;                               // its own per-image table, for the joint one
    double cc_half = NAN, completeness = NAN, d_min = NAN, cc_anom = NAN;   // its merge on its own
    double isa = NAN;                                // ... and its ISa, NaN where b was not resolved
    double distance_mm = NAN;                        // the detector distance its run ended at
    double beam_x_px = NAN, beam_y_px = NAN;         // ... and the direct beam (the centre with any tilt taken out)
    double rot1_rad = NAN, rot2_rad = NAN;           // ... and the detector tilt (PONI rot1, rot2)
    std::optional<CellEsd> cell_esd;                 // its cell's e.s.d.s, where its run measured them
    int twin_overlap_index = 0;                      // its run's ProcessResult::twin_overlap_index
    // The geometry its file gives (distance, beam centre, wavelength, detector orientation): sweeps that share it
    // were taken at one detector setting.
    double header_distance_mm = NAN, header_beam_x_px = NAN, header_beam_y_px = NAN, header_wavelength_A = NAN;
    double header_rot1_rad = 0.0, header_rot2_rad = 0.0;
    bool distance_shared = false;                    // processed at the distance its detector setting shares
    double reprocessed_from_mm = NAN;                // where processed again (SharedCellTarget): its first run's
    bool distance_check_deferred = false;            // its run left the distance check to the joint run
    std::optional<UnitCell> given_cell;              // the cell its run was given (-C), where it was given one
    bool triclinic_hypothesis = false;               // its run held the lattice triclinic (ProcessResult)
    bool distance_check_stood = false;               // its run ended at a distance check that left the header standing
    bool axis_flipped = false;                       // its run turned the spindle opposite to its file's axis
    // Its run's frames as stills (ProcessResult::rotation_geometry_frames), and the detector geometry its file
    // gives: what PooledSettingDistance fits one distance for the setting on.
    std::vector<GeomRefineFrame> geometry_frames;
    std::optional<DiffractionGeometry> header_geometry;
    // Where its frames sit in a series of frame files (SweepSeriesPlace): the series' path and name up to the
    // frame number, and the first frame's number. Empty for a sweep that is not a piece of such a series.
    std::string series;
    int64_t series_first = -1;
    // Its fulls under the rocking width its run fitted beside the single one (ProcessResult::rocking_width_fulls),
    // on the axes of `fulls`; empty where it has none.
    std::vector<ScaledFull> rocking_width_fulls;
    SweepIce ice;                                    // the ice its run found on its images
};

// The series a sweep's first frame file belongs to and that frame's number: the file's real path (a link
// followed) with the last group of digits of its name (before the extension) taken out, and those digits. {"", -1} where the name
// holds no number (a master file).
std::pair<std::string, int64_t> SweepSeriesPlace(const std::string &first_frame_file);

// Whether two sweeps measure the same intensities. Their correlation alone cannot say: two crystals of one
// protein correlate at 0.95 and more at low resolution. What can is the correlation against what it would
// be if they measured the same thing, given how noisy each is: CC_AB = CC*_A CC*_B for one set of
// intensities, CC* = sqrt(2 CC1/2 / (1 + CC1/2)) from each sweep's own half-data correlation (Karplus &
// Diederichs (2012) Science 336, 1030-1033). The ratio CC_AB / (CC*_A CC*_B) is 1 for one crystal and below
// it for two whose intensities differ. Measured over the reflections both sweeps have in the coarser half
// of their common resolution range (where non-isomorphism shows and noise does not hide it; finer, errors
// two sweeps share push a true pair above 1), with a bootstrap over those reflections for its error.
// The fulls are put on the reference's axes by `cob_a`/`cob_b` (changes of basis: indices move by HklOperator)
// and merged in `space_group`.
struct SweepIsomorphism {
    double ratio = NAN, se = NAN;
    int64_t n = 0;
};
SweepIsomorphism MeasureSweepIsomorphism(const std::vector<ScaledFull> &a, const gemmi::Op &cob_a,
                                         const std::vector<ScaledFull> &b, const gemmi::Op &cob_b,
                                         const gemmi::SpaceGroup &space_group);

// Whether a doubtful sweep helps or hurts the merge it would join, decided on that merge's own data: the
// observations of `base` (the reference and the sweeps already joined, each on the reference's axes by
// its `base_cob`) are split in two halves within every reflection, and each half is predicted from the
// other half - once alone, once with the doubtful sweep `d` added - over the reflections `d` has. Adding
// an isomorphous sweep lowers the held-out residual (more data, the same intensities); a non-isomorphous
// one raises it once its bias outweighs the noise it averages away. `change` is the median over the
// reflections of the change of the weighted squared residual (per held-out observation) with `d` added,
// relative to the median residual without it; se its bootstrap error over the reflections. Every sweep of
// `base` is brought onto the reference's scale (base[0]), and `d` onto the scale of their merge, by a scale
// per resolution shell fitted over the common reflections first, as the joint merge will.
struct HeldOutGain {
    double change = NAN, se = NAN;
    int64_t n = 0;
    int64_t added = 0;         // unique reflections `d` has that the merge of `base` lacks
    int64_t base_unique = 0;   // ... and the unique reflections that merge has
};
HeldOutGain MeasureHeldOutGain(const std::vector<const std::vector<ScaledFull> *> &base,
                               const std::vector<gemmi::Op> &base_cob,
                               const std::vector<ScaledFull> &d, const gemmi::Op &cob_d,
                               const gemmi::SpaceGroup &space_group);
// What MeasureHeldOutGains holds per full it reads, at most: the full's three values in its reflection's list,
// with the list's spare capacity and its share of the map. Measured, 16 to 22 bytes on merges of 200 million.
constexpr size_t HELD_OUT_BYTES_PER_FULL = 32;
// The same for several sweeps `ds`, each alone against the one merge of `base`.
std::vector<HeldOutGain> MeasureHeldOutGains(const std::vector<const std::vector<ScaledFull> *> &base,
                                             const std::vector<gemmi::Op> &base_cob,
                                             const std::vector<const std::vector<ScaledFull> *> &ds,
                                             const std::vector<gemmi::Op> &cob_ds,
                                             const gemmi::SpaceGroup &space_group);

// How each sweep is put on the axes of the reference and whether it joins it. The reference is the
// best-diffracting sweep whose intensities have a measured accuracy and that the other sweeps agree with:
// of the sweeps whose error model resolved an ISa, those on whose axes the most other such sweeps can be put
// (their merged intensities correlate with its at MIN_REFERENCE_CC, as a sweep's must with the reference's
// to join), and of these the one whose own merge reaches the finest resolution (within 1% of it the sweeps
// tie - sweeps of one crystal stop at the same detector edge - and the higher ISa decides) - the
// least damaged one, as KAMO (Yamashita et al. (2018) Acta Cryst. D74, 441-449) picks the data set of the
// smallest Wilson B - not the largest: a long but poor sweep is a poor yardstick for the others, and one
// that stays at low resolution shares too few reflections with the rest. The resolution alone is not
// enough: a lattice that integrated a few hundred reflections of noise out to the edge of the detector
// reaches the finest resolution of all, with 2% of the data merged and no ISa its error model could
// resolve, and the merge made on its axes held nothing. Nor is an ISa enough: the crystal integrated in a
// wrong setting resolves one, reaches the edge as well, and correlates with no other sweep - as the
// reference, every other sweep had no axes on it and was processed again given its cell. Only the other
// sweeps can show which merge measured the crystal, so the pairs are counted first, as Brehm & Diederichs
// (2014) Acta Cryst. D70, 101-109 and KAMO relate data sets over all pairs. Nor is a sweep's own CC1/2 or its unique count
// a better merit (both were tried): CC1/2 saturates on a small cell and reads precision, which a long
// sweep of a poor crystal has, and a count rewards a sweep merged in too high a symmetry; both moved the
// reference off the sweep the others agree with. Each other sweep is put on the reference's axes (the
// change of basis, an axis permutation or a twin law of the lattice, ChooseReferenceSetting, under which its merged
// intensities correlate best with the reference's) and judged by its isomorphism ratio with it
// (SweepIsomorphism), by effect size, not significance: two sweeps of one crystal differ systematically by
// 0.001-0.003 (absorption, dose), far beyond the ratio's bootstrap error over 10^4 reflections, so a test
// against 1 or against the reference's own halves rejects true pairs. Ratio - 2 se at or above JOIN_RATIO:
// the same intensities, it joins; ratio + 2 se below LEAVE_RATIO: another crystal, it is left out. In
// between, or where too few reflections are common to measure the ratio, the sweep is doubtful and the
// merge decides: it joins unless adding it is shown to raise the held-out residual of the clearly joined
// sweeps (MeasureHeldOutGain) by more than MIN_HELD_OUT_DEGRADATION, two standard errors down. A doubtful
// sweep already correlates with the reference on its axes and the ratio could not tell it from the same
// crystal, so more of its data is worth having unless the merge measures a cost; one whose effect the
// merge cannot measure - a cell of a few dozen unique reflections, where no statistic over reflections
// resolves anything, or too few reflections in common for the residual at all - joins on that
// correlation. A sweep that cannot be put on the reference's axes (too few common reflections, or a best
// correlation below MIN_REFERENCE_CC) is left out.
//
// The band edges come from the pairs measured when this was written: sweeps of one crystal 0.998-1.001
// (three pairs from four sweeps of a cubic crystal, one tetragonal pair), two isomorphous cubic crystals
// 0.997 +- 0.002; two non-isomorphous tetragonal crystals 0.951 +- 0.003, two non-isomorphous trigonal
// crystals 0.962 +- 0.002.
constexpr double JOIN_RATIO = 0.99;
// The rise of the held-out residual a doubtful sweep may cause and still join: one value for every run.
// Measured, sweeps of the same crystal raised it by 0.1-0.2% +- 0.03-0.05% - beyond twice its error or
// not depending on a small change of integration that left their own merges as good or better - and a
// change that size is no reason to lose their data.
constexpr double MIN_HELD_OUT_DEGRADATION = 0.01;
constexpr double LEAVE_RATIO = 0.97;

// Whether a correlation with the reference places a sweep on its axes: at least MIN_REFERENCE_CC, and never a
// correlation that could not be measured (NaN, too few common reflections).
inline bool ReferenceCCPlaces(double cc) { return cc >= MIN_REFERENCE_CC; }

struct JointSweepRelation {
    struct Sweep {
        bool included = false;
        gemmi::Op cob = gemmi::Op::identity();   // onto the reference's axes; indices move by HklOperator(cob)
        double cc = 0.0;              // with the reference, under cob
        double identity_cc = 0.0;     // ... and on its own axes
        // The isomorphism test against the reference (SweepIsomorphism): the ratio, its bootstrap
        // standard error and the reflections it was measured on. NaN where too few were common.
        double iso_ratio = NAN, iso_se = NAN;
        int64_t iso_n = 0;
        // For a doubtful sweep, the merge's verdict (MeasureHeldOutGain).
        double held_out_change = NAN, held_out_se = NAN;
        int64_t held_out_n = 0, held_out_added = 0;
        // reference, isomorphous, not isomorphous, doubtful: kept, doubtful: left out, no axes, no merge
        std::string decision;
        std::string why_left_out;
    };
    int reference = -1;
    std::vector<Sweep> sweeps;
    // The group the sweeps are compared in, on the reference's axes: a joint merge's (RelateJointSweeps'
    // `group`), or empty - the reference sweep's own.
    std::optional<gemmi::SpaceGroup> group;
};

// The group the sweeps of `relation` are compared in: its `group`, else the reference sweep's.
const gemmi::SpaceGroup &RelationGroup(const std::vector<JointMemberSweep> &sweeps, const JointSweepRelation &relation);
// `placed_merge`, where given, is what a sweep still on no axes after that is asked against last: a joint merge
// of the sweeps placed, in the space group it decided and expanded by it onto the whole sphere, on the
// reference's axes (JointMergeOnReferenceAxes).
// `group`, where given, is the space group the sweeps are compared in, on the reference's axes - that of a
// joint merge of the placed sweeps, decided by its own search. A wedge merged on its own is in P1, too short to
// show its symmetry, and compared in P1 its reflections meet few of any other's, while the operators of the
// crystal's point group look like twin laws to choose between (on noise). In the joint merge's group symmetry
// mates meet, and the twin laws left are those of the lattice beyond that point group - none where the two
// coincide.
JointSweepRelation RelateJointSweeps(const std::vector<JointMemberSweep> &sweeps,
                                     const std::vector<MergedReflection> *placed_merge = nullptr,
                                     const gemmi::SpaceGroup *group = nullptr);

// --sweeps all: every sweep left out on its intensities alone (`not isomorphous`, `doubtful: left out`) joins after
// all. A sweep that cannot be put on the reference's axes (no merge, no axes, twin overlap) stays out.
void KeepEverySweep(JointSweepRelation &relation);

// A joint merge (`merged`, on `cell` in `space_group`) expanded by its space group onto the whole sphere and put
// on the axes of the sweep `reference` - the axes RelateJointSweeps puts every sweep on. Empty where the
// reference cannot be put on the merge's axes.
struct JointMergeOnReference {
    std::vector<MergedReflection> merged;      // expanded onto the sphere, on the reference's axes
    const gemmi::SpaceGroup *group = nullptr;  // the merge's group on the reference's axes; nullptr: none in the table
};
JointMergeOnReference JointMergeOnReferenceAxes(const std::vector<MergedReflection> &merged,
                                                const UnitCell &cell, const gemmi::SpaceGroup &space_group,
                                                const JointMemberSweep &reference);

// Where the reference's lattice is more symmetric than its crystal (twin laws, ReindexAmbiguityOperators),
// which law puts each sweep on the reference's indexing is decided over all the pairs of sweeps at once,
// not against the reference alone: the assignment that maximises the summed correlation of every pair
// (the objective of Brehm & Diederichs (2014) Acta Cryst. D70, 101-109, and of dials.cosym, Gildea &
// Winter (2018) Acta Cryst. D74, 405-410), every assignment tried where there are at most 4096, else one
// sweep at a time to its best against the others until none changes. Acts on the sweeps RelateJointSweeps has put on the
// axes; the reference keeps its own indexing.
void ConsensusTwinLaws(const std::vector<JointMemberSweep> &sweeps, JointSweepRelation &relation);

// The cube root of the cell's volume: a length to compare the cells of sweeps on different axes by.
double VolumeLength(const UnitCell &cell);

// MeasureHeldOutGains of the sweeps `ds` against the merge of `base` (on `reference`'s axes by `base_cob`, the
// first of them the scale), each put on `reference`'s axes first (ChooseReferenceSetting).
std::vector<HeldOutGain> HeldOutAgainst(const std::vector<const JointMemberSweep *> &base,
                                        const std::vector<gemmi::Op> &base_cob, const JointMemberSweep &reference,
                                        const std::vector<const JointMemberSweep *> &ds);

// The sweep whose cell the crystal's is taken to be: of the sweeps that join, the one reaching the finest
// resolution on its own (ties: the higher ISa). A cell and the detector distance are one degeneracy at low
// diffraction angles, which high-angle reflections break, so a sweep that reaches far measures the cell
// where one that stays near the beam measures mostly the distance. -1 when none joins.
int SharedCellTarget(const std::vector<JointMemberSweep> &sweeps, const JointSweepRelation &relation);

// The detector settings the sweeps were taken at: the sweeps whose files give one geometry - distance, beam centre,
// wavelength and the detector's orientation, the same as read (equal to rounding, not within a tolerance) - as groups
// of their indices, in order. A detector swung to another 2theta is another setting: its spots are drawn by another
// geometry, and one fit of them all at either orientation describes none of them (four sweeps at 2theta 10, 25, 45
// and 45 deg, one file distance and centre: fitted at the first sweep's orientation, the beam came out 2000 px off).
// A sweep whose file gave no geometry (its input failed) is in none.
std::vector<std::vector<size_t>> DetectorSettings(const std::vector<JointMemberSweep> &sweeps);

// How far the cells of `sweeps[k]`, k in `subset`, spread: the median relative deviation of their VolumeLength from
// its median, over those of one lattice (a volume within the factor 1.5 the shared-cell rule takes to mean another
// lattice). The sweeps of one crystal form share a cell, so the geometry that is right is the one under which this
// is smallest.
double CellSpread(const std::vector<JointMemberSweep> &sweeps, const std::vector<size_t> &subset);
// The standard error CellSpread has from the cells' own e.s.d.s: two cells' VolumeLengths differ by sqrt(2) times the
// relative e.s.d. of one (from its lengths' e.s.d.s, cell_esd), the median over `subset`. 0 where no sweep has e.s.d.s.
double CellSpreadUncertainty(const std::vector<JointMemberSweep> &sweeps, const std::vector<size_t> &subset);
// The signal a sweep's own merge measured: its reflections at I/sigma >= 2 less those at <= -2, as the two-pass
// quality guard reads a pass's (RefinedPassIsWorse), each counted with its symmetry mates on the P1 hemisphere so
// that merges in different groups compare.
int64_t MergedSignal(const JointMemberSweep &sweep);

// One detector distance and beam centre for the sweeps of one setting, fitted on all their frames together
// (RefineGlobalGeometry: one beam centre, distance and cell, an orientation per frame), as serial stills fit theirs. A sweep of a degree
// or two cannot tell its distance from its cell's scale, and keeps whatever its file says; frames of many
// orientations can, because a spot's radius goes as D tan(2 theta) and the cell scales sin(theta). Each sweep's
// frames are put on `cell`'s axes (CellMappingOperators); a sweep whose cell has none is left out. Where `cell` is
// centred (`centring`), a sweep that indexed the primitive cell of the same lattice is put on the primitive cell's axes
// first and from there on the centred cell's: a short wedge often does not show the centring its lattice has.
// The fits start at the detector tilt the sweeps' own runs refined (their median), and the fit at the files' distance
// holds it: held at the files' tilt instead, the distance absorbed the tilt the spots show (the same sweep given twice
// fitted 0.15 mm short of its own run).
// What the fit is better at is decided on spots it was not fitted to, one step at a time: the sweeps are dealt
// alternately into two halves, each half is fitted four ways - the files' geometry held, the beam free at the files'
// distance, the beam and the distance free, and the tilt free as well (the cell and orientations fitted every time) - and each fit is scored on
// the other half's spots with the geometry and cell frozen (each spot's residual capped at 2 px, summed per frame).
// `beam_gain` is the mean over those frames of the files' sum minus the fitted beam's, `gain` that of the fitted
// beam's minus the fitted distance's, `tilt_gain` that of the fitted distance's minus the fitted tilt's, each with its
// standard error. The fitted beam and distance are adopted together where the beam's or the distance's gain is more
// than two of them, the tilt beside them where its own is.
struct SettingDistance {
    double distance_mm = NAN;      // fitted on all the frames
    double beam_x_px = NAN, beam_y_px = NAN;   // ... and the beam centre fitted with it (the PONI at the tilt below)
    double rot1_rad = 0.0, rot2_rad = 0.0;     // the runs' tilt, which the fit at the files' distance held
    double fitted_rot1_rad = NAN, fitted_rot2_rad = NAN;   // ... and the tilt the distance was fitted at
    double beam_gain = NAN, beam_gain_se = NAN;
    double gain = NAN, gain_se = NAN;
    double tilt_gain = NAN, tilt_gain_se = NAN;
    int64_t frames = 0;            // held-out frames the gains are taken over
    bool adopted = false;          // the fitted beam and distance are the setting's: the beam or the distance gained
    bool tilt_adopted = false;     // ... with the tilt fitted too (fitted_rot1_rad, fitted_rot2_rad); else the runs'
};
SettingDistance PooledSettingDistance(const std::vector<JointMemberSweep> &sweeps, const std::vector<size_t> &setting,
                                     const UnitCell &cell, size_t nthreads, char centring = 'P');
// Cells that agree to this (relative, in VolumeLength) are one cell: two sweeps of one crystal come out
// within ~0.1% of each other where both distances are right.
constexpr double SHARED_CELL_AGREEMENT = 0.003;

// The host memory a joint merge of `sweeps` needs, in bytes: its input (a Reflection per full) and its engine
// (RotationScaleMerge::HostBytesPerObservation per full) - and, where the sweeps carry their fulls under a second
// rocking width, every sweep's fulls under both widths beside them, which the two merges that decide the width
// keep for the merge after them. It only grows as sweeps are added.
size_t JointMergeHostBytes(const std::vector<JointMemberSweep> &sweeps);
// The same need predicted, before the other sweeps have run, from one sweep that has (`sweep`, of `sweep_arc_deg`
// of rotation): its need taken over `total_arc_deg`, the rotation of all of them - a sweep's fulls grow with the
// rotation it covers. Zero where `sweep_arc_deg` is not known.
size_t PredictedJointMergeHostBytes(const JointMemberSweep &sweep, double sweep_arc_deg, double total_arc_deg);

// The sweeps' own runs are independent of one another, so several of them are processed side by side
// (RugnuxCli::RunSweeps) - at most this many.
constexpr int MAX_SWEEPS_SIDE_BY_SIDE = 16;
// The image workers each of them puts on a card at most (ProcessConfig::gpu_workers_per_card): four beside three
// other sweeps keep a card as busy as one run alone does with sixteen.
constexpr int SIDE_BY_SIDE_GPU_WORKERS = 4;

// What a sweep's run alone held of one card (RugnuxCli::MeasureCardUse): the card's total memory, the memory
// in use before the run, and the most in use while it ran.
struct CardUse {
    size_t total = 0, before = 0, most = 0;
};

// How many of `sweeps` are processed side by side: one for every eight CPUs - a sweep's run alone keeps about
// nine busy (measured) - and as many as fit 80% of every card in `cards` together, as the merges' budgets count it.
// A sweep's run alone held of each card at its most what it held beyond what the card held before it; side by
// side, the runs' home cards go round the cards (RunSweeps, RoleCard), so a card holds, from each of the
// ceil(n / cards) runs at most that share a home card, what one run held of one of the cards - at most what one
// run held of all of them together. No cards: no GPU. At least one.
int SweepsSideBySide(size_t sweeps, unsigned cpus, const std::vector<CardUse> &cards);

// The joint merge's input: the frames of the included sweeps laid end to end, in the order given, each
// holding its sweep's fulls on the reference's axes as pre-combined observations, and the segments that
// say whose frames are whose.
struct JointMergeInput {
    std::vector<IntegrationOutcome> outcomes;
    std::vector<SweepSegment> segments;
    std::vector<int> segment_sweep;   // the sweep each segment is
};
JointMergeInput BuildJointMergeInput(const std::vector<JointMemberSweep> &sweeps,
                                     const JointSweepRelation &relation);

// The batch numbers of the joint merge: segment s (from 0) is batches (s + 1) * base + frame + 1, base the
// power of ten past the longest sweep - 1001.. and 2001.. for sweeps of up to 999 frames - so a sweep's
// batches read as its own frames and never run into the next sweep's.
int64_t JointBatchBase(const JointMergeInput &input);

// The ice each segment's sweep found on its own images, in the order of the segments: what the joint merge
// decides its ice-ring handling on (Rugnux::RunIntegrated).
std::vector<SweepIce> JointSegmentIce(const std::vector<JointMemberSweep> &sweeps, const JointMergeInput &input);

// The joint merge's unmerged MTZ: its scaled fulls (MergedOutput::scaled_fulls, on the merge's axes and
// frames), each in the batch of its sweep's frame, under the batch headers that sweep's own run wrote -
// its orientation, axis and angles - renumbered (JointBatchBase). Lattice-centring absences are left out,
// as in a single sweep's file.
MtzTable JointUnmergedMtzTable(const std::vector<ScaledFull> &fulls, const UnitCell &cell,
                               const gemmi::SpaceGroup &space_group, const std::vector<JointMemberSweep> &sweeps,
                               const JointMergeInput &input, float wavelength_A,
                               const std::vector<std::string> &history);
