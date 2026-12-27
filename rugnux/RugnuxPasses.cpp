// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <cstdlib>
#include "Rugnux.h"
#include "../image_analysis/structure_refinement/ModelValidation.h"
#include "../image_analysis/indexing/SpindleCuspLoss.h"
#include "../image_analysis/bragg_integration/SpotWidth.h"
#include "../image_analysis/bragg_integration/SpotFootprint.h"
#include "../image_analysis/bragg_integration/BraggStencil.h"   // BRAGG_FOOTPRINT_NSIGMA
#include "../image_analysis/hot_pixels/HotPixels.h"
#include "../image_analysis/SensorAbsorption.h"
#include "DiagnosticOutput.h"
#include "RugnuxFirstPass.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <deque>
#include <cstring>
#include <functional>
#include <future>
#include <mutex>
#include <numeric>
#include <map>
#include <set>
#include <sstream>
#include <thread>

#include "../reader/JFJochHDF5Reader.h"
#include "../common/JFJochMath.h"
#include "../common/ParallelFor.h"
#include "../common/Logger.h"
#include "../common/AzimuthalIntegrationMapping.h"
#include "../common/AzimuthalIntegrationProfile.h"
#include "../common/CUDAWrapper.h"
#include "../common/JFJochException.h"
#include "../common/time_utc.h"
#include "../image_analysis/MXAnalysisWithoutFPGA.h"
#include "../image_analysis/beam_stop/ShadowFinder.h"
#include "../image_analysis/IndexAndRefine.h"
#include "../image_analysis/indexing/AnalyzeIndexing.h"
#include "../image_analysis/indexing/HarmonicContamination.h"
#include "../image_analysis/geom_refinement/BeamCenterFFT.h"
#include "../image_analysis/geom_refinement/BeamCenterFromBackground.h"
#include "../image_analysis/geom_refinement/GeometryRefiner.h"
#include "../image_analysis/indexing/IndexerThreadPool.h"
#include "../image_analysis/spot_finding/ImageSpotFinderCPU.h"
#include "../image_analysis/spot_finding/SpotUtils.h"
#include "gemmi/twin.hpp"
#include "../image_analysis/azint/AzIntEngineCPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorCPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorBuffer.h"
#ifdef JFJOCH_USE_CUDA
#include "../image_analysis/image_preprocessing/ImagePreprocessorGPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorBufferGPU.h"
#include "../image_analysis/spot_finding/AdaptiveSpotFinderGPU.h"
#endif
#include "../image_analysis/scale_merge/Merge.h"
#include "../image_analysis/scale_merge/RfreeFlags.h"
#include "../image_analysis/scale_merge/RotationScaleMerge.h"
#include "../image_analysis/scale_merge/ResolutionCutoff.h"
#include "../image_analysis/scale_merge/ReindexAmbiguity.h"
#include "../image_analysis/scale_merge/ScalingResult.h"
#include "../image_analysis/scale_merge/SearchSpaceGroup.h"
#include "../image_analysis/geom_refinement/PostRefine.h"
#include "../image_analysis/lattice_search/LatticeSearch.h"
#include "../image_analysis/lattice_search/LePageLattice.h"
#include "../image_analysis/scale_merge/AnisotropyAnalysis.h"
#include "../image_analysis/scale_merge/FrenchWilson.h"
#include "../image_analysis/scale_merge/TwinningAnalysis.h"
#include "../image_analysis/scale_merge/TranslationalNCS.h"
#include "../image_analysis/scale_merge/HKLKey.h"
#include "../image_analysis/scale_merge/ScaleOnTheFly.h"
#include "../image_analysis/scale_merge/StillsPartialityRefine.h"
#include "../image_analysis/WriteReflections.h"
#include "../image_analysis/bragg_integration/CalcISigma.h"
#include "../common/Definitions.h"
#include "../common/CorrelationCoefficient.h"
#include <array>
#include <map>
#include "RugnuxPipeline.h"

using namespace rugnux_internal;

namespace {
    // How much better the alternative beam centre's search merge has to be for the run to move off
    // the centre the file gave it (the beam-centre arbitration in RunAllPasses).
    constexpr double MAX_CC_HALF_LOSS = 0.05;
    // How far, in Poisson sigmas, the alternative's strong-reflection count has to be ahead on the same
    // lattice - the near-tie distance of the first passes (FirstPassRun::NEAR_TIE_SIGMA).
    constexpr double STRONG_COUNT_SIGMAS = 2.0;

    // Say so rather than printing a zero that reads as a measurement. ("not compared", not "not
    // measured": completeness IS measured and reported; what did not happen is its use in arbitrating
    // between the two passes.)
    std::string SearchMergeCompletenessText(const ProcessResult &pass1, const ProcessResult &pass2) {
        if (!pass1.search_merge_completeness_measured || !pass2.search_merge_completeness_measured)
            return "completeness not compared";
        return fmt::format("completeness {:.1f}% vs {:.1f}%", pass2.search_merge_completeness,
                           pass1.search_merge_completeness);
    }

    // The volume of the pass's primitive cell, 0 where it has no cell.
    double PrimitiveCellVolume(const ProcessResult &r) {
        if (!r.consensus_cell)
            return 0.0;
        return std::abs(CrystalLattice(*r.consensus_cell).ToPrimitive(r.consensus_centering.value_or('P'))
                                .CalcVolume());
    }

    // The guard's three counts of a pass's search merge - strong, negative, all - and over which reflections:
    // off the ice rings where the two passes decided ice differently (ProcessResult::search_merge_off_ice), so
    // that both count the reflections both merges hold. Measured, a pass whose ice-spot ratio read 2.07 against
    // the other's 1.95 left the rings out, and the guard read the 16% of the merge that was not there as signal
    // the geometry had lost: on two battery sets and a sweep of a user's set.
    bool IceDecidedDifferently(const ProcessResult &pass1, const ProcessResult &pass2) {
        return pass1.ice_rings_detected != pass2.ice_rings_detected;
    }
    std::array<int64_t, 3> GuardCounts(const ProcessResult &r, bool off_ice) {
        return off_ice ? r.search_merge_off_ice
                       : std::array<int64_t, 3>{r.search_merge_strong_reflections,
                                                r.search_merge_negative_reflections, r.search_merge_reflections};
    }

    // The signal the two passes measured, as the quality guard reads it (RefinedPassIsWorse).
    std::string SignalText(const ProcessResult &pass1, const ProcessResult &pass2) {
        const bool off_ice = IceDecidedDifferently(pass1, pass2);
        const auto c1 = GuardCounts(pass1, off_ice), c2 = GuardCounts(pass2, off_ice);
        return fmt::format("{} reflections at I/sigma >= 2 less the {} at <= -2 before corrections, "
                           "against {} less {}{}", c2[0], c2[1], c1[0], c1[1],
                           off_ice ? ", off the ice rings (the passes decided ice differently)" : "");
    }

    // Whether the two passes describe their lattice in the same setting, which is what makes a count
    // of reflections at a given Miller index the same count on both sides. A pass that re-indexes at
    // the refined geometry can settle on a centred setting of the same lattice the other pass held
    // primitive; the cells are then different bases and only the counts taken over all reflections
    // survive the change. Nor is it the same count where one pass left a twin overlap out.
    bool SameSetting(const ProcessResult &pass1, const ProcessResult &pass2) {
        if (pass1.consensus_centering != pass2.consensus_centering
            || pass1.twin_overlap_index != pass2.twin_overlap_index
            || !pass1.consensus_cell || !pass2.consensus_cell)
            return false;
        const UnitCell &c1 = *pass1.consensus_cell, &c2 = *pass2.consensus_cell;
        const auto same_length = [](double a, double b) { return std::abs(a - b) <= 0.05 * (a + b) / 2; };
        return same_length(c1.a, c2.a) && same_length(c1.b, c2.b) && same_length(c1.c, c2.c);
    }
}

// Pass 2 is normally the better answer, which is why it is the canonical output - but it is not
// guaranteed to be. Returns why the refined pass is worse, in the words the run reports it in, or
// an empty string when it is not.
//
// The comparison is made on each pass's SEARCH merge, not on the final one. Each pass determines
// its own space group, so the two final merges can be in different groups, and a completeness or a
// correlation in different groups are not the same measurement. The search merge is P1 on both
// sides (or the group the user fixed), over the full resolution range and before any correction
// surface is fitted - and it is counted over the centring-allowed reflections on both sides, so
// that a pass which finds a centring the other did not is not judged on the extinguished half it
// merged as noise (see the capture in RunPipeline).
//
// What the two passes are compared on there is the SIGNAL each measured - the reflections it
// merged at I/sigma >= 2 - and not, as this guard decided until it was measured, that merge's
// CC1/2. Two measurements settled it:
//   - Against an EXTERNAL arbiter (the site's own XDS merge of the same images, scored over a
//     resolution range common to the arms) the count of unique reflections at I/sigma >= 2 agreed
//     with which geometry is the more accurate one on 23 of 27 arm-dataset pairs. R_meas, CC1/2
//     and ISa - which measure whether a merge agrees with ITSELF - agreed on 13 of 27, a coin flip.
//   - This merge's CC1/2 is pooled over the whole range, uncut and uncorrected, so the shells with
//     no signal in them dominate it and they are exactly the shells a geometry move disturbs: it
//     reads 0.13 on a crystal whose data merge at 0.995, and 0.93 against 0.76 on two runs whose
//     merged data agree to 0.7% of R_meas. Deciding on it sent two crystals back to a geometry
//     that ships 22% fewer reflections than the one they refused.
//
// Three ways the refined pass can be worse, then: it merges more unique reflections than the cell
// it settled on can hold, it measured decisively less signal, or it lost the axial rows.
//
// The completeness arm only bites when the search merge is in a fixed group (-S). De novo that
// merge is in P1 and does not count its possible reflections at all, so there is no completeness
// and it does not arm. Counting them there was measured and not taken: it costs 5.2 ms, but a
// merge that fills its own asymmetric unit reads 27-43% of the P1 hemisphere over 28 rotation
// crystals, so the 100.5% bound is never approached and no decision changes - it would only put a
// figure into the report that reads as the dataset's completeness and is not one.
//
// Asked twice, from the same numbers: in RunAllPasses, where the answer is acted on, and inside a
// refined pass as soon as its own search merge is in - a pass that already knows it will be thrown
// away leaves its report and its files unwritten (see the superseded flag in RunPipeline).
std::string RefinedPassIsWorse(const ProcessResult &pass1, const ProcessResult &pass2) {
    constexpr double MAX_CREDIBLE_COMPLETENESS = 100.5;   // rounding headroom, nothing more
    // How much of the signal the refined pass has to lose before the run moves back off the
    // geometry it measured. This is not a quality bar: it is set above what the two passes differ
    // by for reasons that are not the geometry, and they never integrate quite the same way - the
    // canonical pass integrates at the measured spot width where the pre-pass integrated at the
    // default, and it predicts with the pre-pass's smoothed mosaicity. Measured over ~100 rotation
    // crystals, that alone moves the count by -2% to +35%, and on a crystal where the two passes
    // ran at the SAME geometry it moved it +10% (and the CC1/2 this guard used to decide on by
    // -0.25). Below this, the difference says nothing about the geometry, and a comparison that
    // cannot tell keeps the geometry the run measured.
    constexpr double DECISIVE_SIGNAL_LOSS = 0.10;
    // The signal is the count of reflections at I/sigma >= 2 LESS the count at I/sigma <= -2. An
    // empty reflection - one the lattice predicts and the crystal does not diffract into - is as
    // likely to land in either tail, so the negative tail is the merge's own measurement of how
    // much of its strong count is noise, and what is left is what the crystal put there. It is what
    // makes the two counts comparable when the passes hold different lattices: a pass on an n-fold
    // supercell merges n times the reflections, n - 1 of every n of them empty, and their noise alone
    // reached the strong count - measured, a header pass on a 7x supercell out-counted the refined
    // pass on the crystal's own lattice and the run went back to the supercell, while that merge
    // held more reflections at <= -2 than at >= 2. On a real superstructure the extra classes hold
    // signal, and it is counted.
    // A pass that left a twin overlap of index n out of integration merged (n - 1)/n of the
    // lattice's nodes, and its counts are taken up to the whole lattice.
    const auto whole_lattice = [](const ProcessResult &r) {
        return r.twin_overlap_index > 0 ? r.twin_overlap_index / (r.twin_overlap_index - 1.0) : 1.0;
    };
    const bool off_ice = IceDecidedDifferently(pass1, pass2);
    const auto signal = [&](const ProcessResult &r) {
        const auto c = GuardCounts(r, off_ice);
        return static_cast<double>(c[0] - c[1]) * whole_lattice(r);
    };
    // ... and the loss has to be a loss rather than a dilution. The wider disk pulls weaker
    // reflections into the merge and the error model is then refitted over them, so a pass can hold
    // MORE reflections and fewer of them at I/sigma >= 2 without having measured less of the
    // crystal: measured, one crystal merges 2.1x the reflections in its refined pass, a third of
    // the strong ones, and its refined pass is the better answer by every final statistic. Where
    // the refined pass covers no more of reciprocal space and measured less signal, the loss is a
    // loss. Between two lattices the raw counts are no comparison: a lattice of n times the primitive
    // volume holds n times the reflections to the same resolution, so against a header pass on a
    // supercell the refined pass always held fewer and the clause never protected it. The count of
    // the smaller lattice is scaled by the index n, which is an integer - the same lattice, whose
    // volume two refinements put a percent or two apart, is index 1 and compares as it always did.
    const auto coverage_does_not_grow = [&] {
        double n1 = static_cast<double>(GuardCounts(pass1, off_ice)[2]) * whole_lattice(pass1);
        double n2 = static_cast<double>(GuardCounts(pass2, off_ice)[2]) * whole_lattice(pass2);
        const double v1 = PrimitiveCellVolume(pass1), v2 = PrimitiveCellVolume(pass2);
        if (v1 > 0.0 && v2 > 0.0) {
            if (v1 >= v2)
                n2 *= std::round(v1 / v2);
            else
                n1 *= std::round(v2 / v1);
        }
        return n2 <= n1;
    };

    // The other arm: the axial rows. A bulk statistic is an average over tens of thousands of
    // reflections and the principal axial rows are a few dozen of them, so a pass can measure half
    // the row and move it by nothing - yet those are the reflections the systematic absences are
    // read off, and losing them costs a screw axis and with it the space group. It happens because
    // a reflection on an axial row crosses the Ewald sphere over a narrow range of the sweep, where
    // a general reflection is spread over it: a pass that loses a wedge of the sweep loses whole
    // axial rows while its bulk statistics improve. Measured over a dozen rotation crystals the two
    // passes agree on this count to within 9% and usually exactly; the crystal this arm was written
    // for measured 44%.
    //
    // It is asked only where the two counts are counts of the SAME reflections: the a and b of a
    // C-centred setting are the face diagonals of the primitive cell, so "h00" is a different
    // direction in the two merges and the two rows are not comparable at all. And it needs pass 1
    // to have measured enough of the rows for the difference to mean anything - below eight there
    // is no zone a screw could be claimed on either side. A pass that measured decisively more
    // signal has said something about the bulk of the data that a few dozen reflections cannot
    // answer, and is kept.
    constexpr double MIN_AXIAL_ROWS_KEPT = 0.75;
    constexpr int64_t MIN_AXIAL_ROWS_TO_COMPARE = 8;
    const double signal1 = signal(pass1);
    const double signal2 = signal(pass2);
    const int64_t axial1 = pass1.search_merge_axial_reflections;
    const int64_t axial2 = pass2.search_merge_axial_reflections;
    const bool measured_less = signal1 > 0 && signal2 < (1.0 - DECISIVE_SIGNAL_LOSS) * signal1
                               && coverage_does_not_grow();
    const bool measured_more = signal1 > 0 && signal2 > (1.0 + DECISIVE_SIGNAL_LOSS) * signal1;
    const bool lost_axial_rows = SameSetting(pass1, pass2)
                                 && axial1 >= MIN_AXIAL_ROWS_TO_COMPARE
                                 && axial2 < MIN_AXIAL_ROWS_KEPT * static_cast<double>(axial1)
                                 && !measured_more;
    const bool worse = pass2.lattice_conflicts_with_fixed_sg
            || (pass1.search_merge_completeness_measured
                && pass2.search_merge_completeness_measured
                && pass2.search_merge_completeness > MAX_CREDIBLE_COMPLETENESS)
            || measured_less || lost_axial_rows;
    if (!worse)
        return {};
    return lost_axial_rows && !measured_less
            ? fmt::format("it holds {} of the {} low-order axial reflections the header-geometry "
                          "pass measured, and its {} do not say it is better", axial2, axial1,
                          SignalText(pass1, pass2))
            : fmt::format("{}, {}", SearchMergeCompletenessText(pass1, pass2), SignalText(pass1, pass2));
}

bool ArmsHoldSameLattice(const ProcessResult &a, const ProcessResult &b) {
    if (!a.rotation_lattice_type || !b.rotation_lattice_type || !a.consensus_cell || !b.consensus_cell)
        return false;
    const auto primitive_volume = [](const ProcessResult &r) {
        return std::abs(CrystalLattice(*r.consensus_cell)
                                .ToPrimitive(r.consensus_centering.value_or('P')).CalcVolume());
    };
    const double va = primitive_volume(a), vb = primitive_volume(b);
    return a.rotation_lattice_type->crystal_system == b.rotation_lattice_type->crystal_system
           && a.rotation_lattice_type->centering == b.rotation_lattice_type->centering
           && std::max(va, vb) < 1.02 * std::min(va, vb);
}

std::string MeasuredCentreWins(const ProcessResult &file_arm, const ProcessResult &measured_arm) {
    if (!measured_arm.has_merge_statistics)
        return {};
    if (!file_arm.has_merge_statistics)
        return "the file's centre merged nothing and the measured one merges";
    // Same lattice: which geometry is the more accurate, read off the signal each arm measured - the
    // statistic the two-pass quality guard found to agree with an external arbiter where CC1/2 did not
    // (RefinedPassIsWorse). Without its margin: that margin covers what the header and refined passes
    // differ by for reasons that are not the geometry - a different spot width and mosaicity - and the
    // two arms here integrate with the same settings, so the geometry is the only difference, and the
    // file's centre has no standing the measured one lacks - neither indexed the whole spot list.
    if (ArmsHoldSameLattice(file_arm, measured_arm)) {
        // Ahead by more than the Poisson noise of the two counts; within it the file's centre stays.
        const int64_t strong_m = measured_arm.search_merge_strong_reflections;
        const int64_t strong_f = file_arm.search_merge_strong_reflections;
        if (static_cast<double>(strong_m - strong_f)
            > STRONG_COUNT_SIGMAS * std::sqrt(static_cast<double>(strong_m + strong_f)))
            return fmt::format("the measured centre measures more of the crystal - {} reflections at "
                               "I/sigma >= 2 before corrections against {}",
                               measured_arm.search_merge_strong_reflections,
                               file_arm.search_merge_strong_reflections);
        // ...or its strongest reflections agree with themselves where the file's do not. The pooled
        // CC1/2 is no arbiter here - the shells with no signal in them dominate it - but in the
        // lowest-resolution shell every reflection is strong, and half-sets that disagree there are
        // equivalents given different indices: a centre about one reflection spacing out. Measured,
        // such a file centre merged 2 % MORE reflections at I/sigma >= 2 than the right one, at an
        // inner-shell CC1/2 of 0.610 against 0.997.
        if (measured_arm.search_merge_inner_cc_half > file_arm.search_merge_inner_cc_half + MAX_CC_HALF_LOSS)
            return fmt::format("the measured centre's strongest reflections agree where the file's do not - "
                               "CC1/2 {:.3f} against {:.3f} in the lowest-resolution shell of the search merge",
                               measured_arm.search_merge_inner_cc_half, file_arm.search_merge_inner_cc_half);
        return {};
    }
    if (measured_arm.search_merge_cc_half > file_arm.search_merge_cc_half + MAX_CC_HALF_LOSS)
        return fmt::format("the measured centre merges better - CC1/2 before corrections {:.3f} against "
                           "{:.3f} on the search merge", measured_arm.search_merge_cc_half,
                           file_arm.search_merge_cc_half);
    return {};
}

SearchMergeSignal SearchSignal(const ProcessResult &r) {
    return {r.search_merge_strong_reflections, r.search_merge_reflections, r.search_merge_cc_half,
            r.search_merge_inner_cc_half, r.search_merge_inner_reflections};
}

std::optional<UnitCell> CellConstrainedToGroup(const UnitCell &uc, const gemmi::SpaceGroup &sg) {
    const double violation = MetricViolation(uc, sg);
    if (violation <= CELL_FLOAT_NOISE || violation > MAX_METRIC_VIOLATION)
        return {};
    return SymmetrizeMetric(CrystalLattice(uc), sg).GetUnitCell();
}

bool MeasuredCentreClearlyLoses(const SearchMergeSignal &file_arm, const SearchMergeSignal &measured_arm,
                                bool same_lattice, double sigmas) {
    // A count is Poisson, as the first pass's near ties read counts of reflections; a CC1/2 over n
    // reflections has the standard error of Fisher's transform, (1 - cc^2) / sqrt(n - 3).
    const auto cc_se = [](double cc, int64_t n) {
        return n > 3 ? (1.0 - cc * cc) / std::sqrt(static_cast<double>(n - 3)) : NAN;
    };
    const auto loses = [sigmas](double margin, double noise) {
        return std::isfinite(margin) && std::isfinite(noise) && margin < -sigmas * noise;
    };
    // Both arms integrate the same frames with the same settings, and the strong reflections are
    // counted on the primitive lattice, so the counts compare across lattice classes as well. The
    // subset's CC1/2 does not decide the different-lattice case: a third of the frames in blocks merges
    // to a multiplicity near one in P1, its CC1/2 then reads the relative scale of the blocks, and
    // measured it moved by 0.07 with how far the scaling loop ran - fifty times its Fisher noise.
    const bool behind_on_signal = loses(static_cast<double>(measured_arm.strong - file_arm.strong),
                                        std::sqrt(static_cast<double>(measured_arm.strong + file_arm.strong)));
    if (!same_lattice)
        return behind_on_signal;
    return behind_on_signal
           && loses(measured_arm.inner_cc_half - file_arm.inner_cc_half - MAX_CC_HALF_LOSS,
                    std::hypot(cc_se(measured_arm.inner_cc_half, measured_arm.inner_reflections),
                               cc_se(file_arm.inner_cc_half, file_arm.inner_reflections)));
}

ProcessResult Rugnux::RunAllPasses(RugnuxObserver *observer) {
    // Only the refined passes of the rotation two-pass are judged against a header-geometry pass, and
    // only while this holds one; a second Run() on the same object must not inherit the last one's.
    quality_guard_pass1_.reset();
    harmonic_offers_.clear();
    // Rotation two-pass geometry post-refinement: the first pass integrates at the header geometry and
    // post-refines the detector geometry (distance + beam from the observed spot positions, cell scale + axis
    // from phi_obs); the second pass re-indexes and re-integrates with the refined geometry. Only the second
    // (refined-geometry) pass makes outputs; the first makes none, nor a _process.h5.
    if (config_.mode == ProcessMode::FullAnalysis && config_.rotation_postrefine_geometry
        && experiment_.IsRotationIndexing()) {
        Logger logger("Rugnux");
        // The checks run between the passes are steps of their own on the console; their probe passes
        // post none.
        const auto step = [observer](const std::string &title) { if (observer) observer->OnStep(title); };
        const auto note = [observer](const std::string &text) { if (observer) observer->OnNote(text); };
        const auto gonio_snapshot = experiment_.GetGoniometer();
        // What the first pass starts from, so a second first pass at a different beam centre can start
        // from the same place (the beam-centre arbitration below).
        const DiffractionExperiment experiment_before_first_pass = experiment_;
        const int64_t max_spot_count_snapshot = experiment_.GetDatasetSettings().GetMaxSpotCount();
        header_distance_mm_ = experiment_.GetDetectorDistance_mm();
        distance_check_deferred_ = false;
        distance_check_ran_ = false;
        prepass_detector_geometry_.reset();
        prepass_rotation_scale_.reset();
        prepass_result_.reset();
        force_rotation_result_.reset();
        refinement_prior_.reset();
        bragg_adaptive_.reset();
        beam_center_same_lattice_alternative_.reset();
        lattice_arm_check_.reset();

        logger.Info("Rotation two-pass geometry post-refinement: first pass (header geometry)");
        // Where the first pass carried the measured centre forward as a hypothesis, a file's centre that
        // fails before it merges has not answered the question - it has lost it. The measured arm below
        // then runs as it would have, and the run fails only where that arm fails too.
        ProcessResult pass1;
        std::exception_ptr file_centre_error;
        try {
            pass1 = RunPipeline(observer, /*write_output=*/true, /*geometry_prepass=*/true);
        } catch (const std::exception &e) {
            if (IsFatalResourceError(e) || !beam_center_alternative_)
                throw;
            logger.Warning("Beam centre check: the first pass at the file's centre did not complete ({})", e.what());
            file_centre_error = std::current_exception();
        }
        pass1.pass_number = 1;
        pass1.pass_count = 2;
        if (cancelled_) return pass1;
        if (config_.fast_live)
            established_ = pass1;

        // Beam centre as a LATTICE hypothesis, decided on the merge. The first pass indexed both
        // centres, found the same cell with a different metric symmetry read off it, and measured that
        // the centre disagreement is by itself large enough to have decided that symmetry (see the
        // beam-centre check in RunPipeline). The class is handed to GeometryRefiner, which holds the
        // cell to it for the rest of the run, so the wrong one costs an axis - refined, predicted,
        // integrated and merged with an equality the crystal does not have.
        //
        // The disagreement is two-sided, so there is no centre to prefer: over the corpus runs that
        // reach here the file's centre finds the higher class about as often as the measured one does.
        // Nothing before integration separates them either - both index the same frames, and the frame
        // count is the one statistic the check already refuses to arbitrate on. So run the first pass
        // again at the other centre and keep whichever arm MERGES better, each judged on its own search
        // merge: P1, whole range, before any correction surface, which is the merge the two passes are
        // already compared in at the end of this function. Because the alternative arm is a whole first
        // pass it gets the geometry post-refinement of its own, which the question needs.
        //
        // Adopting a different metric moves the run off the geometry it was given, so it has to be
        // decisively better rather than merely ahead.
        //
        // The same two arms also answer a second question the first pass cannot: where neither centre
        // indexes the whole spot list and both index the same lattice once the pass reads less of each
        // frame, which centre is right (see the beam-centre check). The measured arm then starts from
        // the depth the check found it at.
        //
        // And a third: where both centres index the same lattice in the same class but lie further
        // apart than the geometry absorbs, the centre can be off by about one reflection spacing - the
        // same cell, every reflection one index out over part of the sweep - and only the merge shows
        // it. Running the first pass twice on every such run would cost a pass on half of them, so it
        // is run where the file's centre merged inconsistently: the lowest-resolution shell of the
        // search merge, where every reflection is strong and noise cannot pull the correlation down,
        // reads its half-sets as disagreeing. Measured on a pseudo-tetragonal crystal whose two centres
        // lie 10.5 px apart, one c* spacing being 11.3 px: 0.610 at the file's centre and 0.997 at the
        // measured one, R_meas of the final merge 0.58 against 0.13.
        constexpr double MIN_INNER_CC_HALF = 0.9;
        if (!cancelled_ && !beam_center_alternative_ && beam_center_same_lattice_alternative_
            && pass1.search_merge_inner_cc_half < MIN_INNER_CC_HALF) {
            logger.Warning("Beam centre check: the file's centre merges inconsistently - CC1/2 {:.3f} in "
                           "the lowest-resolution shell of the search merge, where every reflection is "
                           "strong - and the measured centre, which indexes the same lattice, is further "
                           "away than this geometry absorbs, so the run tries it",
                           pass1.search_merge_inner_cc_half);
            beam_center_alternative_ = beam_center_same_lattice_alternative_;
        } else if (beam_center_same_lattice_alternative_)
            logger.Info("Beam centre check: the file's centre merges consistently - CC1/2 {:.3f} in the "
                        "lowest-resolution shell of the search merge - so the measured centre, which "
                        "indexes the same lattice, is not tried", pass1.search_merge_inner_cc_half);
        beam_center_same_lattice_alternative_.reset();
        if (!cancelled_ && beam_center_alternative_) {
            const auto alt_center = *beam_center_alternative_;
            beam_center_alternative_.reset();
            logger.Info("Beam centre check: running the first pass again at the measured centre "
                        "({:.2f},{:.2f}) and judging the two on their merges", alt_center[0],
                        alt_center[1]);
            note(fmt::format("the first pass runs again at the measured beam centre ({:.1f}, {:.1f})",
                             alt_center[0], alt_center[1]));
            const DiffractionExperiment file_experiment = experiment_;
            const auto file_spot_finding = config_.spot_finding;
            const auto file_mosaicity = prepass_mosaicity_;
            const auto file_geometry = prepass_detector_geometry_;
            const auto file_result = prepass_result_;
            // What else a pass leaves on the run that a later pass reads. The arm's own reflection
            // footprint replaced the canonical integration settings and its last rotation result the
            // doubled-cell pass's starting point, so an arm that lost still moved the result.
            const auto file_bragg_adaptive = bragg_adaptive_;
            const auto file_bragg_before_adaptive = bragg_before_adaptive_;
            const auto file_bkg_starved_fraction = bkg_starved_fraction_;
            const auto file_widened_crowding = widened_crowding_;
            const auto file_last_rotation_result = last_rotation_result_;

            const auto file_alternative_state = beam_center_alternative_state_;
            // Everything the arm leaves on the run put back as the file's centre left it.
            const auto keep_file_centre = [&] {
                experiment_ = file_experiment;
                config_.spot_finding = file_spot_finding;
                prepass_mosaicity_ = file_mosaicity;
                prepass_detector_geometry_ = file_geometry;
                prepass_result_ = file_result;
                bragg_adaptive_ = file_bragg_adaptive;
                bragg_before_adaptive_ = file_bragg_before_adaptive;
                bkg_starved_fraction_ = file_bkg_starved_fraction;
                widened_crowding_ = file_widened_crowding;
                last_rotation_result_ = file_last_rotation_result;
            };
            const auto run_arm = [&](bool subset) {
                experiment_ = experiment_before_first_pass;
                // The measured spot width is a property of the crystal and was measured once, before
                // this arm; put it back on the experiment so this pass narrows to the pre-pass radius
                // from the same place the first arm did and leaves the same widened radii behind for
                // pass 2.
                if (bragg_adaptive_)
                    experiment_.ImportBraggIntegrationSettings(*bragg_adaptive_);
                experiment_.BeamX_pxl(alt_center[0]).BeamY_pxl(alt_center[1]);
                prepass_mosaicity_.clear();
                prepass_detector_geometry_.reset();
                prepass_result_.reset();
                beam_center_alternative_state_ = file_alternative_state;
                beam_center_alternative_.reset();
                beam_center_same_lattice_alternative_.reset();
                measured_centre_arm_ = true;
                prepass_subset_only_ = subset;
                ProcessResult r;
                try {
                    r = RunPipeline(observer, /*write_output=*/true, /*geometry_prepass=*/true);
                } catch (const std::exception &e) {
                    // A hypothesis that does not survive its own pass is not a failure of the run:
                    // the file's centre has already produced a complete first pass, and this arm
                    // exists only to be compared against it. A machine that ran out of a resource
                    // is, though: the file's centre would meet it next.
                    measured_centre_arm_ = prepass_subset_only_ = false;
                    if (IsFatalResourceError(e)) throw;
                    logger.Warning("Beam centre check: the pass at the measured centre did not complete ({})",
                                   e.what());
                }
                measured_centre_arm_ = prepass_subset_only_ = false;
                r.pass_number = 1;
                r.pass_count = 2;
                return r;
            };
            // The arm integrates the pre-pass subset first, where the file's centre merged it as well
            // (ProcessResult::prepass_subset_merge), and is judged there against the file's centre. An
            // arm that loses there beyond the noise has lost; anything else is judged again with the
            // arm integrated over all the pre-pass frames, as the file's centre was.
            ProcessResult alt;
            bool lost_on_subset = false;
            if (pass1.prepass_subset_merge) {
                alt = run_arm(true);
                const SearchMergeSignal &f = *pass1.prepass_subset_merge;
                const SearchMergeSignal m = SearchSignal(alt);
                lost_on_subset = !cancelled_ && alt.has_merge_statistics
                                 && MeasuredCentreClearlyLoses(f, m, ArmsHoldSameLattice(pass1, alt),
                                                               FirstPassRun::NEAR_TIE_SIGMA);
                logger.Info("Beam centre check: on a third of the pre-pass frames the measured centre merges {} "
                            "reflections at I/sigma >= 2 against {}, CC1/2 before corrections {:.3f} against "
                            "{:.3f}, {:.3f} against {:.3f} in the lowest-resolution shell - {}", m.strong,
                            f.strong, m.cc_half, f.cc_half, m.inner_cc_half, f.inner_cc_half,
                            lost_on_subset ? "it loses beyond the noise"
                                           : "not a loss beyond the noise, so both are judged on all the frames");
                if (!lost_on_subset && !cancelled_) {
                    keep_file_centre();
                    alt = run_arm(false);
                }
            } else
                alt = run_arm(false);
            // The question is asked again of what the two arms ENDED on. The check opened it on the
            // lattices the first indexing returned, before the rescues and the geometry post-refinement;
            // either can replace that lattice. Where
            // both arms now hold the same lattice in the same class, the centre did not decide the
            // symmetry after all: the two merges are two integrations of ONE hypothesis, their CC1/2
            // difference is the noise between them, and it is not asked. Same lattice means what it
            // means in the check: same class and primitive volumes within 2 %.
            //
            // What is left is which of the two GEOMETRIES is the more accurate, answered on the signal
            // each arm measured (MeasuredCentreWins). The post-refinement cannot be left to settle it:
            // it moves the beam by what the spots ask of a lattice already fitted at that centre, which
            // on the crystal that showed it was 0.15 px of a 12.6 px error.
            const bool arms_agree = ArmsHoldSameLattice(pass1, alt);
            if (arms_agree)
                logger.Info("Beam centre check: after their whole first passes both centres hold the "
                            "same lattice - {}-centred {} - so the centre did not decide the metric "
                            "symmetry; the two are judged on the signal each measured, {} reflections at "
                            "I/sigma >= 2 before corrections at the measured centre against {} at the "
                            "file's", pass1.rotation_lattice_type->centering,
                            gemmi::crystal_system_str(pass1.rotation_lattice_type->crystal_system),
                            alt.search_merge_strong_reflections,
                            lost_on_subset ? pass1.prepass_subset_merge->strong : pass1.search_merge_strong_reflections);
            else if (alt.rotation_lattice_type && pass1.rotation_lattice_type)
                logger.Info("Beam centre check: after their whole first passes the arms still differ - "
                            "{}-centred {} at the file's centre against {}-centred {} at the measured one",
                            pass1.rotation_lattice_type->centering,
                            gemmi::crystal_system_str(pass1.rotation_lattice_type->crystal_system),
                            alt.rotation_lattice_type->centering,
                            gemmi::crystal_system_str(alt.rotation_lattice_type->crystal_system));
            const std::string measured_wins = cancelled_ || lost_on_subset ? std::string()
                                                                           : MeasuredCentreWins(pass1, alt);
            if (!measured_wins.empty()) {
                const auto cell_text = [](const ProcessResult &r) {
                    if (!r.consensus_cell)
                        return std::string("no cell");
                    const auto &c = *r.consensus_cell;
                    return fmt::format("{:.3f} {:.3f} {:.3f} {:.2f} {:.2f} {:.2f}",
                                       c.a, c.b, c.c, c.alpha, c.beta, c.gamma);
                };
                logger.Warning("Beam centre check: {}, on {} against {} - so the run adopts the measured "
                               "centre and the lattice it finds", measured_wins, cell_text(alt),
                               cell_text(pass1));
                note("beam centre: the measured centre adopted, it merges better");
                pass1 = std::move(alt);
            } else {
                if (lost_on_subset)
                    logger.Info("Beam centre check: the measured centre does not win - the run keeps the file's centre");
                else
                    logger.Info("Beam centre check: the measured centre does not win ({} against "
                                "{} reflections at I/sigma >= 2, CC1/2 before corrections {:.3f} against "
                                "{:.3f} on the search merge) - the run keeps the file's centre",
                                alt.search_merge_strong_reflections, pass1.search_merge_strong_reflections,
                                alt.search_merge_cc_half, pass1.search_merge_cc_half);
                if (file_centre_error)
                    std::rethrow_exception(file_centre_error);
                note("beam centre: the file's centre kept, the measured one does not merge better");
                keep_file_centre();
            }
            // The arm's own pass asks the same question again at its own centre; the run has already
            // decided it, so nothing is to consume a second answer.
            beam_center_alternative_.reset();
            beam_center_alternative_state_.reset();
            beam_center_same_lattice_alternative_.reset();
            if (cancelled_) return pass1;
        }

        // The pass has put back the goniometer a sub-range or strided run moves (RunPipeline), with the axis
        // direction it ended on: pass 2 starts from a sign the rescue found, and pass 1's rotation scale is
        // applied to the axis it was fitted on.
        // A measured spot budget is the pass's own, not the run's: give the second pass the same list to
        // measure from, so the two passes cannot ratchet each other down. The canonical pass then reads
        // the budget off the refined geometry, where the spots that do lie on the lattice actually do.
        experiment_.MaxSpotCount(max_spot_count_snapshot);

        // Apply the post-refined detector geometry for the second pass, keeping the header geometry so
        // the run can go back to it if the refined pass turns out worse (see the quality guard below).
        const std::array<float, 5> header_geometry{experiment_.GetBeamX_pxl(), experiment_.GetBeamY_pxl(),
                                                   experiment_.GetDetectorDistance_mm(),
                                                   experiment_.GetPoniRot1_rad(),
                                                   experiment_.GetPoniRot2_rad()};
        int distance_passes = 0;
        if (const auto g = FixedPointDistance(observer, pass1, experiment_before_first_pass, distance_passes)) {
            prepass_detector_geometry_ = g;
            pass1.post_refine->distance_after_mm = (*g)[2];
            pass1.post_refine->beam_x_after_px = (*g)[0];
            pass1.post_refine->beam_y_after_px = (*g)[1];
            pass1.post_refine->distance_held = false;
        } else if (config_.distance_check_only && distance_check_ran_) {
            pass1.distance_check_stood = true;
            return pass1;
        }
        if (cancelled_) return pass1;
        if (prepass_detector_geometry_) {
            const auto &g = *prepass_detector_geometry_;
            experiment_.BeamX_pxl(g[0]).BeamY_pxl(g[1]).DetectorDistance_mm(g[2])
                       .PoniRot1_rad(g[3]).PoniRot2_rad(g[4]);
        }
        RefinedPassStart start{gonio_snapshot, header_geometry, {}, distance_passes};

        // The goniometer rotation scale: the angles in the file are the commanded ones, so a stage that
        // turned at the wrong rate is a geometry error like any other - but one pass 1's fit reads only
        // in part (see WalkRotationScale), so it is walked to the fit's fixed point here and adopted
        // only where the validation frames of the whole sweep prefer it. The walk runs at the detector
        // geometry the second pass will, so every hypothesis, the stored angles included, is scored
        // there, and at that geometry only. Its passes
        // only measure - an indexing probe stops once the lattice is scored, a refit stops once the
        // post-refinement has measured - and each runs on a copy of the run, so they leave nothing
        // behind: the run ends the walk as it began it, and the adopted scale is all it takes from it.
        //
        // The walk runs BESIDE the output pass, not before it. It adopts a scale other than the stored
        // one only rarely, so the refined passes start at once at the stored angles, on a copy of the
        // run as the walk finds it. Where the walk adopts a scale, the copy's passes are thrown away and
        // run again on the run itself, at that scale.
        // The walk starts once the output pass has indexed: its probe at the stored angles is that same
        // first pass, which it then finds done, and its probe at the fit finds no frame's spots again
        // (SpotFindingKey). The output pass waits for the walk only where it would act on the answer -
        // before it writes - and a refit, which integrates and only follows a move off the stored
        // angles, first calls the output pass off and waits for it to end, so two integrations never
        // share the card.
        //
        // Except where pass 1's fit is a step or more off the stored angles (STEP_BOUND in
        // PostRefine.cpp): there the walk moves off them and refits as a rule, which calls the output
        // pass off and throws it away, so the walk runs first, on its own, and the refined passes
        // after it. Either way the run ends where the sequential walk leaves it.
        constexpr double ROTATION_SCALE_STEP = 0.01;
        if (!cancelled_ && !config_.fast_live && gonio_snapshot && pass1.post_refine && !config_.rotation_scale) {
            const auto check = std::make_shared<RotationScaleCheck>();
            RotationScaleWalk walk;
            if (std::fabs(pass1.post_refine->rotation_scale - 1.0) >= ROTATION_SCALE_STEP) {
                check->Set(check->output_indexed);
                check->Set(check->output_ended);
                walk = WalkRotationScaleBeside(pass1, *check, CancelFlag());
            } else {
                const auto output = std::make_shared<Rugnux>(*this);
                output->rotation_scale_check_ = check;
                output->cancelled_ = cancelled_.Own();
                CancelFlag output_cancel = output->cancelled_;
                std::future<RotationScaleWalk> walk_done = std::async(std::launch::async, [&, route = Logger::ThreadRoute()] {
                    const ScopedLogRoute log_route(route);
                    return WalkRotationScaleBeside(pass1, *check, output_cancel);
                });

                std::optional<ProcessResult> result;
                std::exception_ptr output_error;
                try {
                    result = output->RefinedPasses(observer, pass1, start);
                } catch (...) {
                    output_error = std::current_exception();
                }
                check->Set(check->output_indexed);
                check->Set(check->output_ended);
                walk = walk_done.get();
                if (!check->overturns) {
                    if (output_error)
                        std::rethrow_exception(output_error);
                    return output->DoubledCellHypothesis(observer, std::move(*result));
                }
            }

            // Overturned, or the walk ran first: the refined passes run on the run itself.
            start.scale_walk = {check->passes, check->text};
            if (walk.scale != 1.0f) {
                step("Rotation-scale check");
                note(fmt::format("rotation scale {:.5f} adopted", walk.scale));
                prepass_rotation_scale_ = walk.scale;
                pass1.post_refine->rotation_scale = walk.scale;
                pass1.post_refine->rotation_scale_suspect = true;
                if (config_.oscillation_given)
                    logger.Warning("Goniometer rotation scale {:.5f} ({:+.2f} %): the frames turn {:.5f} deg per "
                                   "image, the step given with --oscillation is {:.5f}. The second pass integrates "
                                   "at the frames' step", walk.scale, 100.0 * (walk.scale - 1.0),
                                   gonio_snapshot->GetIncrement_deg() * walk.scale, gonio_snapshot->GetIncrement_deg());
                else
                    logger.Warning("Goniometer rotation scale {:.5f} ({:+.2f} %): the stage turned {} than the "
                                   "angles stored in the file, which are the COMMANDED values. The second pass "
                                   "integrates at the corrected angles; the fault is in the hardware and should "
                                   "be fixed there", walk.scale, 100.0 * (walk.scale - 1.0),
                                   walk.scale > 1.0f ? "further" : "less far");
            }
        }
        return DoubledCellHypothesis(observer, *RefinedPasses(observer, std::move(pass1), start));
    }
    return RunPipeline(observer, /*write_output=*/true, /*geometry_prepass=*/false);
}

// The detector distance as the fixed point of the integration. Pass 1 integrated at the header, and its
// post-refinement left the distance there - the rocking angles did not ask for the move the free fit
// wanted, or the held-out residual did not pay for it - but a fit is measured on reflections integrated at the geometry it starts from, and those
// carry that geometry with them: which reflections are predicted, and on which frames their rocking
// centroids are taken. Measured on a detector swung out on a 2theta arm with a header 4 % short, the fit
// asked for 104.4 mm from data integrated at 103 and for 108.6 mm from data integrated at 109, each a
// third of the way to where the other started, so a walk that moves to what each round asks for crawls
// and stalls short; spot-finder centroids in place of the integrated ones moved neither number.
//
// So the distance is asked for as what it is, the point where the data integrated there ask for no
// move: a few pre-passes at distances along the free fit's direction (the direct beam held where the free
// fit put it), the move each one asks for against the distance it was integrated at, and the zero of the
// straight line through them. That distance is integrated once more and adopted only for what it
// REALISES against the header pass: a lower held-out residual beyond its noise, or validation spots the
// lattice takes better - the two tests a round of the geometry walk has to pass. A header that is right
// asks for less than a step and never gets here.
std::optional<std::array<float, 5>> Rugnux::FixedPointDistance(RugnuxObserver *observer, const ProcessResult &pass1,
                                                               const DiffractionExperiment &first_pass_start,
                                                               int &passes) {
    if (cancelled_ || config_.fast_live || !pass1.post_refine)
        return std::nullopt;
    const PostRefineResult &held = *pass1.post_refine;
    const double d0 = experiment_.GetDetectorDistance_mm();
    if (prepass_detector_geometry_ && std::fabs((*prepass_detector_geometry_)[2] - d0) > 1e-3 * d0)
        return std::nullopt;   // pass 1 moved the distance itself; the walk takes it from there
    const double move = held.distance_free_mm - d0;
    if (!std::isfinite(move) || std::fabs(move) < POSTREFINE_STEP_BOUND * d0)
        return std::nullopt;
    Logger logger("Rugnux");
    if (!config_.distance_check) {
        logger.Info("Distance check: the free fit asks for {:.2f} mm against the header's {:.2f} mm; the check is "
                    "left to the joint run", held.distance_free_mm, d0);
        distance_check_deferred_ = true;
        return std::nullopt;
    }
    distance_check_ran_ = true;
    if (observer)
        observer->OnStep("Distance check");

    // The direct beam the free fit put the beam at, held there at every distance tried: on a swung
    // detector the PONI moves with the distance at a fixed direct beam (zero per mm on an untilted one).
    double per_mm[2] = {0.0, 0.0};
    const auto [dbx, dby] = experiment_.GetDiffractionGeometry().GetDirectBeam_pxl();
    if (std::isfinite(dbx) && std::isfinite(dby)) {
        per_mm[0] = (dbx - experiment_.GetBeamX_pxl()) / d0;
        per_mm[1] = (dby - experiment_.GetBeamY_pxl()) / d0;
    }
    const double direct_beam[2] = {held.beam_x_free_px + per_mm[0] * held.distance_free_mm,
                                   held.beam_y_free_px + per_mm[1] * held.distance_free_mm};
    const auto geometry_at = [&](double d) {
        return std::array<float, 5>{static_cast<float>(direct_beam[0] - per_mm[0] * d),
                                    static_cast<float>(direct_beam[1] - per_mm[1] * d), static_cast<float>(d),
                                    experiment_.GetPoniRot1_rad(), experiment_.GetPoniRot2_rad()};
    };
    // A pre-pass at a distance, on a copy of the run as pass 1 started it: it leaves nothing on the run
    // but its first-pass memo.
    const auto prepass_at = [&](double d) {
        Rugnux probe(*this);
        probe.experiment_ = first_pass_start;
        if (bragg_adaptive_)
            probe.experiment_.ImportBraggIntegrationSettings(*bragg_adaptive_);
        const auto g = geometry_at(d);
        probe.experiment_.BeamX_pxl(g[0]).BeamY_pxl(g[1]).DetectorDistance_mm(g[2]);
        probe.prepass_mosaicity_.clear();
        probe.prepass_detector_geometry_.reset();
        probe.prepass_result_.reset();
        ProcessResult r;
        try {
            r = probe.RunPipeline(observer, /*write_output=*/false, /*geometry_prepass=*/true);
        } catch (const std::exception &e) {
            if (IsFatalResourceError(e)) throw;
            logger.Info("Distance check: the pre-pass at {:.3f} mm did not complete ({})", d, e.what());
        }
        for (const auto &m : probe.first_pass_memo_)
            AddFirstPassMemo(m);
        ++passes;
        return r;
    };
    const auto asked = [](const ProcessResult &r) {
        if (!r.post_refine) return std::numeric_limits<double>::quiet_NaN();
        return std::isfinite(r.post_refine->distance_free_mm) ? r.post_refine->distance_free_mm
                                                              : r.post_refine->distance_after_mm;
    };

    // Distances along the free fit's move, one move apart, until the move asked for changes sign.
    std::vector<std::pair<double, double>> points{{d0, held.distance_free_mm}};
    std::string text = fmt::format("{:.2f} -> {:.2f}", d0, held.distance_free_mm);
    for (int k = 1; k <= 4 && !cancelled_; ++k) {
        const double d = d0 + k * move;
        const double a = asked(prepass_at(d));
        text += fmt::format(", {:.2f} -> {:.2f}", d, a);
        if (!std::isfinite(a))
            break;
        points.emplace_back(d, a);
        if ((a - d) * move <= 0.0)
            break;
    }
    if (cancelled_)
        return std::nullopt;
    // The straight line through (distance, asked - distance), least squares, and its zero.
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (const auto &[d, a] : points) {
        sx += d; sy += a - d; sxx += d * d; sxy += d * (a - d);
    }
    const double n = static_cast<double>(points.size());
    const double slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    const double intercept = (sy - slope * sx) / n;
    // A fixed point is taken only where the distances tried bracket it - the move asked for changed
    // sign - so it is interpolated, never extrapolated. Where every distance asks for more of the same
    // move the data do not pin the distance at all (measured: a crystal at 3 A on a detector 10 deg out
    // asked for 5.5 mm more from every distance between 183 and 205 mm), and the header stands.
    const double last_move = points.back().second - points.back().first;
    if (points.size() < 2 || !(slope < 0.0) || last_move * move > 0.0) {
        logger.Info("Distance check: the moves asked for at each distance integrated ({}) do not bracket a "
                    "fixed point - the header stands", text);
        if (observer)
            observer->OnNote("the header distance stands");
        return std::nullopt;
    }
    const double d_star = std::clamp(-intercept / slope, std::min(d0, points.back().first),
                                     std::max(d0, points.back().first));
    const ProcessResult at_star = prepass_at(d_star);
    const bool residual_fell = at_star.post_refine && HeldOutResidualFell(held, *at_star.post_refine);
    const bool evidence_prefers = ValidationEvidencePrefers(pass1.validation_evidence, at_star.validation_evidence);
    const bool adopt = residual_fell || evidence_prefers;
    logger.Info("Distance check: integrated at -> asked for (mm): {}; fixed point {:.3f} mm (asked minus integrated "
                "falls {:.2f} mm per mm); there the held-out residual is {:.3e} against the header's {:.3e} and "
                "the validation spots on the lattice {} against {} - {}", text, d_star, -slope,
                at_star.post_refine ? at_star.post_refine->held_out_before : NAN, held.held_out_before,
                at_star.validation_evidence.on_lattice, pass1.validation_evidence.on_lattice,
                adopt ? "adopted" : "the header stands");
    if (observer)
        observer->OnNote(adopt ? fmt::format("detector distance {:.2f} mm, where the data ask for no move", d_star)
                               : std::string("the header distance stands"));
    if (!adopt)
        return std::nullopt;
    return geometry_at(d_star);
}

// The rotation-scale walk of RunAllPasses, run beside the refined passes on a copy of the run (`check`
// is what the two share): it starts once their first pass has indexed, calls them off (output_cancel)
// before a refit, and says at its end whether it overturns them.
RotationScaleWalk Rugnux::WalkRotationScaleBeside(const ProcessResult &pass1, RotationScaleCheck &check,
                                                  CancelFlag output_cancel) {
    Logger logger("Rugnux");
    const auto call_output_off = [&] {
        output_cancel = true;
        check.Set(check.called_off);
    };
    try {
        check.Wait(check.output_indexed);
        int probe_passes = 0;
        // Every probe runs on a copy of the run as the walk found it, so a probe leaves nothing on the
        // run - not the spot-finding settings a first-pass ladder rung adopts, not the reflection
        // footprint or rotation result an integrating refit leaves - and the run ends the walk exactly
        // as it began it, whatever scale is adopted. Only its first-pass memos are kept: they are a
        // record of what the first pass finds on given inputs, which a later probe on the same inputs
        // then reads instead of indexing again.
        const auto probe_on = [this, &logger](std::shared_ptr<Rugnux> r, float k, bool index_only) {
            r->experiment_.Goniometer(ScaleRotation(*experiment_.GetGoniometer(), k));
            r->prepass_rotation_scale_ = k;
            r->prepass_mosaicity_.clear();
            r->indexing_probe_only_ = index_only;
            r->postrefine_probe_ = r->postrefine_probe_only_ = !index_only;
            // A refit reads only the scale its post-refinement fits on top of k - a step for the walk
            // to take, which the validation frames of the whole sweep then judge - so it is fitted on
            // the frames pass 1 fitted the first one on.
            r->prepass_frames_only_ = !index_only && !decide_all_late_;
            // An indexing probe runs beside the refined passes, on the same card, and gives its memory
            // back in seconds: what of theirs does not fit beside it waits for it to end. A refit
            // runs only once they have ended, so it is nobody's work beside.
            std::optional<GPUWorkBeside> beside;
            if (index_only)
                beside.emplace();
            r->gpu_work_beside_ = index_only;
            ProcessResult res;
            try {
                res = r->RunPipeline(nullptr, /*write_output=*/false, /*geometry_prepass=*/false);
            } catch (const std::exception &e) {
                if (IsFatalResourceError(e)) throw;
                // Angles under which nothing indexes have scored nothing, which is what an
                // empty result reads as.
                logger.Info("Rotation scale {:.5f}: the probe pass did not complete ({})", k, e.what());
            }
#ifdef JFJOCH_USE_CUDA
            // As the speculative probe (StartSpeculativeGeometryProbe): what it held goes back to the card.
            if (index_only)
                cuda_trim_allocation_pools();
#endif
            return res;
        };
        const auto probe = [&](float k, bool index_only) {
            ++probe_passes;
            const auto r = std::make_shared<Rugnux>(*this);
            const ProcessResult res = probe_on(r, k, index_only);
            for (const auto &m : r->first_pass_memo_)
                AddFirstPassMemo(m);
            return res;
        };
        // The walk always indexes at the stored angles first and at the pass-1 fit next (see
        // WalkRotationScale). Both are known now, so the one at the fit runs at the same time.
        const float first_fit = static_cast<float>(pass1.post_refine->rotation_scale);
        std::shared_ptr<Rugnux> fit_copy;
        std::future<ProcessResult> at_fit;
        if (first_fit != 1.0f && !cancelled_) {
            fit_copy = std::make_shared<Rugnux>(*this);
            at_fit = std::async(std::launch::async, [&probe_on, fit_copy, first_fit, route = Logger::ThreadRoute()] {
                const ScopedLogRoute log_route(route);
                return probe_on(fit_copy, first_fit, true);
            });
        }
        const auto index_at = [&](float k) {
            if (at_fit.valid() && k == first_fit) {
                ++probe_passes;
                const ProcessResult res = at_fit.get();
                for (const auto &m : fit_copy->first_pass_memo_)
                    AddFirstPassMemo(m);
                return res.validation_evidence;
            }
            return probe(k, true).validation_evidence;
        };
        // A refit integrates, and comes only once the walk has left the stored angles, so the
        // refined passes beside it are thrown away anyway: call them off and let them end first.
        const auto refit_at = [&](float k) -> std::optional<double> {
            call_output_off();
            check.Wait(check.output_ended);
            const ProcessResult r = probe(k, false);
            if (!r.post_refine)
                return std::nullopt;
            logger.Info("Rotation scale {:.5f}: the post-refinement there fits {:.5f} on top of it, "
                        "held-out residual {:.3e}", k, r.post_refine->rotation_scale,
                        r.post_refine->held_out_before);
            return r.post_refine->rotation_scale;
        };
        constexpr int MAX_ROTATION_SCALE_ROUNDS = 8;
        const RotationScaleWalk walk = WalkRotationScale(pass1.post_refine->rotation_scale, index_at,
                                                         refit_at, MAX_ROTATION_SCALE_ROUNDS,
                                                         experiment_.GetImageNum());
        std::string text;
        if (!walk.trail.empty()) {
            text = fmt::format(
                    "goniometer rotation scale walked from the pass-1 fit {:.5f}, validation spots on "
                    "the lattice beyond chance by scale: {} - {}", pass1.post_refine->rotation_scale,
                    walk.trail, walk.scale == 1.0f ? "the stored angles stand"
                                                   : fmt::format("{:.5f} adopted", walk.scale));
            logger.Info("Two-pass: {}", text);
        }
        {
            std::lock_guard lock(check.m);
            check.overturns = check.called_off || walk.scale != 1.0f;
            check.passes = probe_passes;
            check.text = text;
            check.done = true;
        }
        check.cv.notify_all();
        return walk;
    } catch (...) {
        // The run fails as it would have without the output pass beside it; that pass must
        // not wait for an answer that is not coming.
        call_output_off();
        check.Set(check.done);
        throw;
    }
}

// The geometry walk's first question (see RefinedPasses), asked by the canonical pass before its
// space-group search and again before its analyses: every round the walk takes ends in a pass that
// writes the files again, so a canonical pass the walk is going to replace only spends its merge,
// model validation and files on an answer nobody reads. The question needs the pass's own
// post-refinement and, for a move of less than a step, the walk's two indexing probes, which the
// speculative probe runs beside the merge (or the pass's own first pass has run) - taken from the
// first-pass memos the walk's probes read them from, so the answer is the walk's own. Nothing waits
// for it: an answer not yet in leaves the pass to finish as it always did.
bool Rugnux::GeometryWalkTakesRound(const ProcessResult &result, const std::future<void> &fit) const {
    const auto ready = [](const std::future<void> &f) {
        return !f.valid() || f.wait_for(std::chrono::seconds(0)) == std::future_status::ready;
    };
    if (!speculate_geometry_probe_ || cancelled_ || !ready(fit) || !prepass_detector_geometry_
        || !result.post_refine || !result.post_refine->detector_refined)
        return false;
    if (result.post_refine->large_move)
        return true;
    if (config_.verify_first_pass_memo || !speculative_probe_ || !ready(speculative_probe_->done))
        return false;
    const auto evidence_at = [&](const std::array<float, 5> &g) -> std::optional<ValidationSpotEvidence> {
        DiffractionExperiment e = experiment_;
        e.SetSpaceGroup(user_fixed_sg_);   // as RunPipeline starts every pass
        e.BeamX_pxl(g[0]).BeamY_pxl(g[1]).DetectorDistance_mm(g[2]).PoniRot1_rad(g[3]).PoniRot2_rad(g[4]);
        const std::vector<double> key = FirstPassInputKey(e);
        const std::vector<FirstPassMemo> *memos[] = {&first_pass_memo_, &speculative_probe_->run->first_pass_memo_,
                                                     &speculative_probe_->hand->first_pass_memo_};
        for (const auto *list : memos)
            for (const auto &m : *list)
                if (m.key == key)
                    return m.evidence;
        return std::nullopt;
    };
    const auto at_hand = evidence_at({experiment_.GetBeamX_pxl(), experiment_.GetBeamY_pxl(),
                                      experiment_.GetDetectorDistance_mm(), experiment_.GetPoniRot1_rad(),
                                      experiment_.GetPoniRot2_rad()});
    const auto at_fit = evidence_at(*prepass_detector_geometry_);
    return at_hand && at_fit && ValidationEvidencePrefers(*at_hand, *at_fit);
}

// For a canonical pass with a model to validate: the model stage - validation, molecular replacement and
// refinement, the largest host and card footprint of a run - is spent on this pass's merge only where the
// walk is not going to replace it, so the pass asks GeometryWalkTakesRound once its answer is in. That needs
// the pass's own post-refinement, waited for here, and, for a move of less than a step, the speculative
// probe: true where the answer still waits on that probe (AwaitGeometryWalkProbe). A pass whose fit does not
// move the detector started no probe and waits for nothing past its fit.
bool Rugnux::GeometryWalkProbePending(const ProcessResult &result, const std::future<void> &fit) const {
    if (!speculate_geometry_probe_ || cancelled_ || !prepass_detector_geometry_)
        return false;
    if (fit.valid())
        fit.wait();
    return result.post_refine && result.post_refine->detector_refined && !result.post_refine->large_move
           && !config_.verify_first_pass_memo && speculative_probe_
           && speculative_probe_->done.wait_for(std::chrono::seconds(0)) != std::future_status::ready;
}

// The probe waits for the merge where the two do not fit the card together (GPUMerge), so the merge first
// says what it still holds, and the probe is waited for only where it can then start.
void Rugnux::AwaitGeometryWalkProbe(GPUMerge *gpu_merge, size_t merge_on_card) const {
    if (gpu_merge)
        gpu_merge->Holds(merge_on_card);
    Logger logger("Rugnux");
    if (!gpu_work_fits_beside_merges(speculative_probe_->gpu_bytes)) {
        logger.Debug("Geometry walk: the probe does not fit the card beside the merge's {:.2f} GB - the model "
                     "stage does not wait for it", static_cast<double>(merge_on_card) / 1e9);
        return;
    }
    TimingMark mark(logger, "geometry walk probe wait (model)");
    speculative_probe_->done.wait();
}

// The refined passes of the rotation two-pass, from the second pass on: everything after the
// rotation-scale walk (see RunAllPasses). Empty where they ran beside the walk and it overturned them.
std::optional<ProcessResult> Rugnux::RefinedPasses(RugnuxObserver *observer, ProcessResult pass1,
                                                   const RefinedPassStart &start) {
    Logger logger("Rugnux");
    const auto step = [observer](const std::string &title) { if (observer) observer->OnStep(title); };
    const auto note = [observer](const std::string &text) { if (observer) observer->OnNote(text); };
    const auto &gonio_snapshot = start.gonio_snapshot;
    const auto &header_geometry = start.header_geometry;
    RotationScaleOutcome scale_walk = start.scale_walk;
    // The probe passes below and the lattice arms after them exist ONLY to measure - see there - so
    // the count of passes the run made has to include them even though they write nothing.
    int arm_passes = start.distance_passes;

    // ... and apply the adopted scale, on the same measure-then-re-integrate footing as the geometry.
    if (prepass_rotation_scale_ && gonio_snapshot) {
        experiment_.Goniometer(ScaleRotation(*experiment_.GetGoniometer(), *prepass_rotation_scale_));
        // The pre-pass mosaicity is a width in degrees fitted against the angles the second pass has
        // just stopped using, and the override can only ever raise the second pass's own estimate (it
        // takes the larger of the two). Carrying it over would hold the second pass at the rocking
        // width the uncorrected angles produced - the correction half-applied. Drop it and let the
        // second pass fit its own.
        prepass_mosaicity_.clear();
        logger.Info("Two-pass: goniometer rotation scale {:.5f} will drive the second integration pass "
                    "(oscillation {:.4f} -> {:.4f} deg per image)", *prepass_rotation_scale_,
                    gonio_snapshot->GetIncrement_deg(),
                    gonio_snapshot->GetIncrement_deg() * *prepass_rotation_scale_);
    }
    // The integration radius the pre-scan measured from the crystal's own spot width, applied now
    // that the geometry is fitted. The pre-pass ran at the radius the run started with (see
    // bragg_adaptive_), so everything pass 2 consumes from it - the post-refined distance and beam,
    // the space group, the smoothed mosaicity - is what the fixed radius produces, and the widened
    // disk changes only the intensities of the canonical pass.
    //
    // Unless the pre-pass already counted that its neighbours would crowd too many of the widened
    // background rings (widened_crowding_, the count the starvation guard below measures): the
    // canonical pass then integrates at the radius the run started with from the outset, rather than
    // integrating at the widened one only to learn that and run again. A count within NEAR_TIE_SIGMA of
    // the bound is a near tie: the canonical pass counts the widened radii again, over the whole sweep,
    // and where that puts them under the bound the run is made again deciding late (radius_recheck_).
    if (bragg_adaptive_ && widened_crowding_ && widened_crowding_->fraction > spot_width::BKG_STARVED_MAX_FRACTION) {
        const RingCrowding c = *widened_crowding_;
        const bool near_tie = c.fraction - spot_width::BKG_STARVED_MAX_FRACTION
                              <= FirstPassRun::NEAR_TIE_SIGMA * c.se;
        logger.Info("Two-pass: at the widened integration radius r1={:.1f} the neighbouring reflections would leave "
                    "{:.2f}% +- {:.2f}% of the predicted reflections on {} pre-pass images without a background "
                    "ring (bound {:.2f}%), so the canonical pass integrates at r1={:.1f} r2={:.1f} r3={:.2f}{}",
                    bragg_adaptive_->GetR1(), 100.0 * c.fraction, 100.0 * c.se, c.images,
                    100.0 * spot_width::BKG_STARVED_MAX_FRACTION, experiment_.GetBraggIntegrationSettings().GetR1(),
                    experiment_.GetBraggIntegrationSettings().GetR2(), experiment_.GetBraggIntegrationSettings().GetR3(),
                    near_tie ? " - a near tie, re-checked on the whole sweep" : "");
        note(fmt::format("{:.1f}% of the background rings would starve at r1 {:.1f} px: the canonical pass "
                         "integrates at r1 {:.1f} px", 100.0 * c.fraction, bragg_adaptive_->GetR1(),
                         experiment_.GetBraggIntegrationSettings().GetR1()));
        if (near_tie)
            radius_recheck_ = bragg_adaptive_;
        bragg_adaptive_.reset();
    } else if (bragg_adaptive_) {
        experiment_.ImportBraggIntegrationSettings(*bragg_adaptive_);
        logger.Info("Two-pass: the canonical pass integrates at the measured spot width, "
                    "r1={:.1f} r2={:.1f} r3={:.2f}", bragg_adaptive_->GetR1(),
                    bragg_adaptive_->GetR2(), bragg_adaptive_->GetR3());
    }

    // Let every refined pass from here on ask the quality guard's question of itself, so one that
    // is going to be thrown away can skip the report and the files it would have superseded.
    if (!config_.fast_live)
        quality_guard_pass1_ = pass1;
    // The canonical pass measures the post-refinement again where the pre-pass moved the geometry
    // (it applies nothing), so that the walk below has something to decide on.
    postrefine_probe_ = prepass_detector_geometry_.has_value();

    const auto current_geometry = [&] {
        return std::array<float, 5>{experiment_.GetBeamX_pxl(), experiment_.GetBeamY_pxl(),
                                    experiment_.GetDetectorDistance_mm(),
                                    experiment_.GetPoniRot1_rad(), experiment_.GetPoniRot2_rad()};
    };
    const auto set_geometry = [&](const std::array<float, 5> &g) {
        experiment_.BeamX_pxl(g[0]).BeamY_pxl(g[1]).DetectorDistance_mm(g[2])
                   .PoniRot1_rad(g[3]).PoniRot2_rad(g[4]);
    };

    // The metric symmetry, asked of the spots rather than of the tolerance that admitted it. The
    // Bravais class is chosen by a walk that reads two axes as EQUAL when they agree to a fixed
    // relative tolerance, and the class carrying that equality is then imposed everywhere below:
    // the cell is refined with a = b, reflections are predicted from it and integrated at the
    // predicted positions. On a small cell the tolerance is far wider than the positions resolve -
    // a 5.8 A axis pair 2.4 % apart is read as tetragonal, and the mean the constraint substitutes
    // mispredicts the outermost reflections by a good ten pixels against an integration disc of
    // four - so a genuinely orthorhombic crystal is integrated as tetragonal and every decision
    // downstream, up to the space group, is read off the wreckage.
    //
    // So the equality is measured rather than assumed. The indexer already refines the same
    // candidate a second time with nothing held, and pass 1 reports how far that free refinement
    // leaves the two axes apart (lattice_length_split). A relative split of eps displaces a
    // reflection at radius r by eps/2 * r pixels, so the question "do these data resolve it" has
    // an answer in the units the integration works in: where that displacement at the far corner
    // of the detector stays inside the integration disc, imposing the equality moves nothing out
    // of its own box and the higher symmetry is kept with no pass run. Where it does not, both
    // hypotheses are run - the promoted class, and the class the same walk carries when it is
    // granted no length equality at all - and whichever REALISES the lower held-out residual on a
    // re-integrated, re-indexed pass is kept, the
    // promoted class on a tie, because it is the one that asserts more. The residual is all the
    // comparison reads and it is in hand before the scaling engine is built, so the demoted arm is a
    // probe-only pass (postrefine_probe_only_), and the promoted arm is the canonical pass itself: it
    // fits its post-refinement before it merges, compares there (lattice_arm_check_), and stops only
    // if it loses - and only then is the demoted class run as the canonical pass. So no arm pays for
    // a merge, a space-group search or a set of correction surfaces, and the class that stands is
    // integrated once.
    std::string lattice_arm;      // the arm decision, for the pass decision text
    //
    // An ANGLE promotion is the same question: the walk holds a monoclinic or orthorhombic angle at
    // 90 when the unrefined cell puts it within LATTICE_SEARCH_ANGLE_TOLERANCE_DEG of it, and an
    // angle error of delta displaces a reflection at radius r by up to delta/2 * r pixels. Its
    // demoted arm is the indexer's free refinement itself; the space group, and with it any
    // lower class the data do carry, is then found from the intensities as for any triclinic
    // indexing. Measured: a monoclinic crystal whose beta sits 1.4 deg from 90 indexed every
    // validation frame as primitive orthorhombic, so the per-frame guard never fired.
    const bool length_arm = pass1.lattice_length_split.has_value();
    const bool angle_arm = !length_arm && pass1.lattice_angle_departure_deg.has_value();
    double split = 0.0;
    std::optional<ProcessResult> demoted_arm;   // run where the data resolve the equality
    std::shared_ptr<Rugnux> demoted_recheck;    // the demoted arm again on all the frames, for a near tie
    if (!cancelled_ && !config_.fast_live && (length_arm || angle_arm) && pass1.rotation_lattice_type) {
        split = length_arm ? *pass1.lattice_length_split : *pass1.lattice_angle_departure_deg * PI / 180.0;
        // The far corner of the plane the panels span (without panels, the image).
        const PlaneBox box = experiment_.GetModules().PlaneBounds(experiment_.GetXPixelsNum(),
                                                                  experiment_.GetYPixelsNum());
        const double dx = std::max(experiment_.GetBeamX_pxl() - static_cast<float>(box.x0),
                                   static_cast<float>(box.x1) - experiment_.GetBeamX_pxl());
        const double dy = std::max(experiment_.GetBeamY_pxl() - static_cast<float>(box.y0),
                                   static_cast<float>(box.y1) - experiment_.GetBeamY_pxl());
        const double r_corner_px = std::hypot(dx, dy);
        const double miss_px = 0.5 * split * r_corner_px;
        const double disc_px = experiment_.GetBraggIntegrationSettings().GetR1();
        if (miss_px > disc_px) {
            if (length_arm)
                logger.Info("Metric symmetry: {} was promoted on a = b, but the free refinement leaves "
                            "the two axes {:.2f} % apart - {:.1f} px of misprediction at the far corner "
                            "against an integration disc of {:.1f} px. Both classes are re-integrated "
                            "and judged on the held-out residual each realises",
                            gemmi::crystal_system_str(pass1.rotation_lattice_type->crystal_system),
                            100.0 * split, miss_px, disc_px);
            else
                logger.Info("Metric symmetry: {} holds its angles at 90 deg, but the free refinement "
                            "leaves one {:.2f} deg from it - {:.1f} px of misprediction at the far "
                            "corner against an integration disc of {:.1f} px. Both classes are "
                            "re-integrated and judged on the held-out residual each realises",
                            gemmi::crystal_system_str(pass1.rotation_lattice_type->crystal_system),
                            *pass1.lattice_angle_departure_deg, miss_px, disc_px);
            step("Metric-symmetry check");
            note(fmt::format("{} re-integrated with and without its {} equality",
                             gemmi::crystal_system_str(pass1.rotation_lattice_type->crystal_system),
                             length_arm ? "a = b" : "90 deg angle"));
            // The demoted arm runs first, as a probe: it is compared on the post-refinement's held-out
            // residual, so it has to measure one, and a canonical pass only does where the pre-pass
            // moved the geometry. The canonical pass below is the promoted arm (lattice_arm_check_).
            // The probe runs on a copy of the run, so it leaves nothing on the run - not the spot
            // budget its first pass measures, which the canonical pass would otherwise start from -
            // except the geometry its post-refinement asks for, which stands where the canonical pass
            // measures no fit of its own (see ScaleMergeAndSymmetry), and its first-pass memo.
            //
            // Before it, the promoted class's own first pass, as an indexing probe: the demoted arm
            // stops after its first pass where that ends exactly where this one does. Released from the
            // equality, the indexing can still find the same lattice - on the same spots, by the same
            // path, to the last bit - and then it integrates the same reflections the canonical pass
            // will and realises the same residual, which cannot beat it. Measured: an I-centred
            // orthorhombic arm integrated a whole sweep to report "I-ortho does not beat I-ortho".
            Rugnux promoted_probe(*this);
            promoted_probe.indexing_probe_only_ = true;
            promoted_probe.postrefine_probe_ = false;
            promoted_probe.first_pass_memo_.clear();   // a memo answers without the outcome
            try {
                promoted_probe.RunPipeline(observer, /*write_output=*/false, /*geometry_prepass=*/false);
            } catch (const std::exception &e) {
                if (IsFatalResourceError(e)) throw;
                promoted_probe.first_pass_outcome_.clear();
            }
            ++arm_passes;
            for (const auto &m : promoted_probe.first_pass_memo_)
                AddFirstPassMemo(m);
            Rugnux demoted_run(*this);
            demoted_run.postrefine_probe_ = true;
            demoted_run.postrefine_probe_only_ = true;
            IndexingSettings demoted_settings = experiment_.GetIndexingSettings();
            demoted_settings.LatticeClassDemoted(length_arm);
            demoted_run.experiment_.ImportIndexingSettings(demoted_settings);
            demoted_run.lattice_angles_demoted_ = angle_arm;
            demoted_run.stop_at_first_pass_outcome_ = promoted_probe.first_pass_outcome_;
            // The arm is asked on the frames the pre-pass read, as the pre-pass asked its own fit, and
            // the canonical pass compares its fit on the same frames. The run made again asks it on
            // all of them; a near tie keeps this copy to do that once the run is over.
            demoted_recheck = std::make_shared<Rugnux>(demoted_run);
            demoted_recheck->decide_late_ = true;
            demoted_recheck->near_tie_recheck_ = true;
            demoted_recheck->first_pass_memo_.clear();
            demoted_recheck->speculative_probe_.reset();
            demoted_recheck->rotation_scale_check_.reset();
            demoted_run.prepass_frames_only_ = !decide_all_late_;
            demoted_arm = demoted_run.RunPipeline(observer, /*write_output=*/false, /*geometry_prepass=*/false);
            ++arm_passes;
            for (const auto &m : demoted_run.first_pass_memo_)
                AddFirstPassMemo(m);
            const bool same_first_pass = !promoted_probe.first_pass_outcome_.empty()
                                      && demoted_run.first_pass_outcome_ == promoted_probe.first_pass_outcome_;
            if (same_first_pass) {
                logger.Info("Metric symmetry: released from the equality the first pass ends exactly where "
                            "the promoted class's does, so the two arms are one and the higher symmetry "
                            "stands with nothing to compare");
                lattice_arm = fmt::format(
                        "the metric symmetry stands: released from the {} the first pass indexes the same "
                        "lattice, so there was nothing to compare", length_arm ? "a = b equality" : "90 deg angle");
                note("the metric symmetry stands: the demoted arm indexes the same lattice");
            } else {
                prepass_detector_geometry_ = demoted_run.prepass_detector_geometry_;
                lattice_arm_check_ = LatticeArmCheck{.demoted = demoted_arm->post_refine,
                                                     .prepass_frames = demoted_run.prepass_frames_only_};
            }
        } else {
            logger.Info("Metric symmetry: {} - the free refinement departs from it by {:.2f} {}, "
                        "{:.1f} px at the far corner, inside the integration disc of {:.1f} px, so "
                        "these data do not resolve the difference",
                        gemmi::crystal_system_str(pass1.rotation_lattice_type->crystal_system),
                        length_arm ? 100.0 * split : split * 180.0 / PI, length_arm ? "%" : "deg",
                        miss_px, disc_px);
        }
    }

    logger.Info("Rotation two-pass geometry post-refinement: second pass (refined geometry, canonical)");
    speculate_geometry_probe_ = !config_.fast_live;   // a walk that follows starts with an indexing probe
    rerun_if_starved_ = !config_.fast_live;
    const DiffractionExperiment before_pass2 = experiment_;
    auto pass2 = RunPipeline(observer, /*write_output=*/true, /*geometry_prepass=*/false);
    if (radius_recheck_) {
        // The radius decided on the pre-pass frames within its noise, re-checked on the whole sweep.
        const bool elsewhere = widened_crowding_
                               && widened_crowding_->fraction <= spot_width::BKG_STARVED_MAX_FRACTION;
        logger.Info("Near-tie re-check: on {} images over the whole sweep the widened radius r1={:.1f} would leave "
                    "{:.2f}% of the predicted reflections without a background ring (bound {:.2f}%) - the "
                    "integration radius {}", widened_crowding_ ? widened_crowding_->images : 0,
                    radius_recheck_->GetR1(), widened_crowding_ ? 100.0 * widened_crowding_->fraction : NAN,
                    100.0 * spot_width::BKG_STARVED_MAX_FRACTION, elsewhere ? "ends elsewhere" : "ends where it did");
        near_tie_rechecks_->radius_elsewhere = elsewhere;
        radius_recheck_.reset();
    }
    if (lattice_arm_check_) {
        // The metric-symmetry check above, decided inside the pass just run (the promoted arm).
        const LatticeArmCheck arm = *lattice_arm_check_;
        lattice_arm_check_.reset();
        if (arm.near_tie && arm.promoted_all) {
            std::lock_guard lock(near_tie_rechecks_->m);
            near_tie_rechecks_->arms.push_back({demoted_recheck, *arm.promoted_all, arm.lost});
        }
        const double realised_promoted = arm.promoted ? arm.promoted->held_out_before : NAN;
        const double realised_demoted = arm.demoted ? arm.demoted->held_out_before : NAN;
        const auto class_text = [](const ProcessResult &r) {
            return r.rotation_lattice_type
                   ? fmt::format("{}-centred {}", r.rotation_lattice_type->centering,
                                 gemmi::crystal_system_str(r.rotation_lattice_type->crystal_system))
                   : std::string("no lattice");
        };
        const std::string promoted_class = class_text(pass2);
        const std::string demoted_class = class_text(*demoted_arm);
        if (arm.lost) {
            logger.Warning("Metric symmetry: re-integrated as {} the held-out residual is {:.3e} "
                           "against {:.3e} as {} - the equality is not this crystal's, and the "
                           "run goes on without it", demoted_class, realised_demoted,
                           realised_promoted, promoted_class);
            note(fmt::format("the equality dropped: {} fits better", demoted_class));
            lattice_arm = fmt::format(
                    "the metric symmetry was promoted to {} on {} the free refinement leaves "
                    "{:.2f} {}; re-integrated as {} the held-out residual is {:.3e} against "
                    "{:.3e}, so the equality was dropped", promoted_class,
                    length_arm ? "axes" : "an angle", length_arm ? 100.0 * split : split * 180.0 / PI,
                    length_arm ? "% apart" : "deg from 90",
                    demoted_class, realised_demoted, realised_promoted);
            // The promoted arm stopped before its merge; the demoted class is the canonical pass, and
            // it starts where the promoted one did, not from the spot budget that one measured.
            ++arm_passes;
            experiment_ = before_pass2;
            IndexingSettings demoted_settings = experiment_.GetIndexingSettings();
            demoted_settings.LatticeClassDemoted(length_arm);
            experiment_.ImportIndexingSettings(demoted_settings);
            lattice_angles_demoted_ = angle_arm;
            pass2.outputs.reset();   // replaced: not held through the pass run again
            pass2 = RunPipeline(observer, /*write_output=*/true, /*geometry_prepass=*/false);
        } else if (!cancelled_) {
            note(fmt::format("the metric symmetry stands: {}", promoted_class));
            // An arm that indexed nothing, or post-refined nothing, measures no residual. The
            // metric symmetry stands either way - that is the arm whose absence of evidence is
            // not evidence against it - but the run must not report a comparison it could not
            // make: written as a number, a missing residual came out as "realised a held-out
            // residual of nan against 1.234e-03, so the metric symmetry stands".
            const bool compared = std::isfinite(realised_promoted) && std::isfinite(realised_demoted);
            if (compared) {
                logger.Info("Metric symmetry: re-integrated as {} the held-out residual is {:.3e}, "
                            "which {} does not beat ({:.3e}) - the higher symmetry stands",
                            promoted_class, realised_promoted, demoted_class, realised_demoted);
                lattice_arm = fmt::format(
                        "{} was run as well and realised a held-out residual of {:.3e} against {:.3e} "
                        "as {}, so the metric symmetry stands", demoted_class,
                        realised_demoted, realised_promoted, promoted_class);
            } else {
                const char *which = !std::isfinite(realised_demoted) && !std::isfinite(realised_promoted)
                                    ? "neither arm measured a held-out residual"
                                    : !std::isfinite(realised_demoted)
                                      ? "the demoted arm measured no held-out residual"
                                      : "the promoted arm measured no held-out residual";
                logger.Info("Metric symmetry: {}, so the two could not be compared - the higher "
                            "symmetry stands", which);
                lattice_arm = fmt::format(
                        "{} was run as well, but {}, so the two could not be compared and the "
                        "metric symmetry stands untested", demoted_class, which);
            }
        }
    }
    rerun_if_starved_ = false;
    speculate_geometry_probe_ = false;
    // Run beside the rotation-scale walk, the passes stand only where the walk leaves them standing.
    if (rotation_scale_check_) {
        if (rotation_scale_check_->Overturns())
            return std::nullopt;
        scale_walk = {rotation_scale_check_->passes, rotation_scale_check_->text};
    }

    // Walk the geometry to the fit's fixed point. The post-refinement is fitted to reflections
    // integrated at the very geometry it is correcting, so one fit reaches only as far as those
    // reflections see: on a header whose distance is several percent long, the pre-pass absorbs the
    // error into an inflated cell, and from that self-consistent pair the fit finds a fraction of it
    // and stops. The canonical pass has just re-integrated and re-indexed at what it committed, so
    // asking the same fit there is the next step of the same walk - and that re-indexing is also the
    // RATIFICATION the old size bound stood in for: a second lattice does not index better at a
    // geometry it did not come from, a wrong header does, and a pass that lost the crystal is thrown
    // out by the quality guard below, which returns the run to the header geometry.
    //
    // What starts the walk outright is a move of more than one step: that is the fit saying the
    // geometry is somewhere else entirely rather than a fraction of a percent away. A smaller move
    // has to be preferred by the validation frames first (below), so a run whose fit settles beside
    // the geometry in hand costs two indexing probes and no pass. Once the run IS walking
    // it keeps walking because the steps do not get smaller in proportion to what is left: measured
    // on a header 3.9 % long, the first round took a third of the error and each of the next took a
    // third of the rest.
    //
    // But a round is kept only for what it REALISES, not for what the fit predicts: the held-out
    // residual of the pass re-integrated and re-indexed at the new geometry has to fall below the
    // best round's by more than the cross-validation noise of the two (HeldOutResidualFell). With
    // the walk allowed twelve rounds, every round's fit predicted a gain the re-integration did not
    // show - the realised residual stayed flat, or passed a minimum and rose again, while the
    // distance crept on along the distance/cell-scale degeneracy - so "the fit still commits" never
    // ended a walk, and the cap decided where on the drift the run stopped. A round that does not
    // pay ends the walk and the run goes back to the best round it reached. So does a fit whose
    // committed cell the re-indexing pushes back the same way twice running (ReindexPushesCellBack):
    // the fit keeps asking for a cell the indexer at the fit's own geometry does not return, and
    // nothing ratifies it. A walk still paying when the rounds run out keeps its best round - the
    // last - and says it did not converge; the quality guard below judges it against the header
    // pass as it judges every refined pass.
    //
    // The residual is not the only thing a round realises. It is the mean over every reflection,
    // measured by centroids taken inside a disc centred on the prediction - so they follow the
    // prediction part of the way - and dominated by the low-resolution reflections, where a distance
    // and the cell scale that compensates it move every spot alike. What does see such an error is
    // the re-indexing: the share of the validation spots that land on the lattice, which the
    // high-resolution spots lose first. Measured on a crystal whose canonical pass ran 0.6 % long,
    // the round at the fit's distance put 70.4 % of the validation spots on the lattice against
    // 58.1 %, while reading the residual only 0.74 of its noise lower - and the run the residual
    // stopped kept the long distance and lost 0.05 A of resolution. So a round is kept when EITHER
    // realises a gain beyond its noise: the residual (HeldOutResidualFell), or the validation
    // frames (ValidationEvidencePrefers).
    //
    // And a move of less than one step no longer settles the geometry by being small: it is asked
    // of the validation frames too, but cheaply first - an indexing probe at the fit's geometry
    // against one at the geometry in hand, each scoring the lattice and stopping there - and only a
    // move the probes prefer pays for a re-integrated round. A move of a step or more is run as a
    // round directly, as it always was, and so is every round of the walk it starts.
    const auto on_lattice_pct = [](const ValidationSpotEvidence &e) {
        return 100.0 * static_cast<double>(e.on_lattice - e.by_chance)
               / static_cast<double>(std::max<int64_t>(1, e.spots));
    };
    // An indexing probe at a geometry: the validation evidence of the lattice indexed there, and
    // nothing else - the pass stops once the lattice is scored. It runs on a copy of the run, as the
    // rotation-scale walk's probes do, so it leaves nothing on the run but its first-pass memo: a
    // probe the speculative one has already answered and one run here leave the run the same.
    const auto index_at_geometry = [&](const std::array<float, 5> &g) {
        CollectSpeculativeProbe();
        Rugnux probe(*this);
        probe.experiment_.BeamX_pxl(g[0]).BeamY_pxl(g[1]).DetectorDistance_mm(g[2])
                         .PoniRot1_rad(g[3]).PoniRot2_rad(g[4]);
        probe.indexing_probe_only_ = true;
        probe.postrefine_probe_ = false;
        ProcessResult r;
        try {
            r = probe.RunPipeline(observer, /*write_output=*/false, /*geometry_prepass=*/false);
        } catch (const std::exception &e) {
            if (IsFatalResourceError(e)) throw;
            logger.Info("Two-pass: the indexing probe at distance {:.3f} mm did not complete ({})",
                        g[2], e.what());
        }
        for (const auto &m : probe.first_pass_memo_)
            AddFirstPassMemo(m);
        ++arm_passes;
        return r.validation_evidence;
    };
    constexpr int MAX_GEOMETRY_ROUNDS = 8;
    int geometry_rounds = 0;      // passes run at a geometry the walk moved to
    int walk_passes = 0;          // every pass the walk ran, the return to its best round included
    int best_round = 0;
    std::array<float, 5> best_geometry = current_geometry();
    PostRefineResult best_fit;    // the fit measured in the best round's pass: its realised residual
    int last_pushback = 0;
    bool geometry_not_converged = false;
    std::string walk_stop;        // why the walk ended, where anything but the fit settling ended it
    std::string walk_rounds;      // distance / realised residual per round, for the pass decision
    if (pass2.post_refine) {
        best_fit = *pass2.post_refine;
        walk_rounds = fmt::format("{:.3f} mm / {:.3e} / {:.1f}%", best_geometry[2], best_fit.held_out_before,
                                  on_lattice_pct(pass2.validation_evidence));
    }
    ValidationSpotEvidence best_evidence = pass2.validation_evidence;
    std::optional<ValidationSpotEvidence> probe_at_best;   // the indexing probe at best_geometry, once run
    bool large_walk = false;      // a round of this walk was started by a move of a step or more
    // What the last round started from: a pass can leave the run changed behind it (a spot budget
    // it shortened, an axis sign it flipped), so a round is written
    // from here, not from where its own probe left the run.
    DiffractionExperiment last_round_start = experiment_;
    bool walk_shown = false;
    while (!cancelled_ && !config_.fast_live && prepass_detector_geometry_
           && pass2.post_refine && pass2.post_refine->detector_refined) {
        if (!walk_shown) {
            step("Geometry check");
            walk_shown = true;
        }
        if (geometry_rounds == MAX_GEOMETRY_ROUNDS) {
            geometry_not_converged = true;
            walk_stop = fmt::format("the fit still moved the geometry after {} rounds, every one of "
                                    "which lowered the realised residual", MAX_GEOMETRY_ROUNDS);
            logger.Warning("Two-pass: {} - the walk did not converge; the run keeps its last round "
                           "and the quality guard judges it against the header pass", walk_stop);
            break;
        }
        const PostRefineResult fit = *pass2.post_refine;
        const std::array<float, 5> g = *prepass_detector_geometry_;
        large_walk = large_walk || fit.large_move;
        if (!large_walk) {
            if (!probe_at_best)
                probe_at_best = index_at_geometry(best_geometry);
            const ValidationSpotEvidence probe_at_fit = index_at_geometry(g);
            const bool prefers = ValidationEvidencePrefers(*probe_at_best, probe_at_fit);
            logger.Info("Two-pass: the post-refinement moves the geometry by less than a step (distance "
                        "{:.3f} -> {:.3f} mm, beam {:.2f},{:.2f} -> {:.2f},{:.2f} px); indexing probes put "
                        "{:.1f}% of the validation spots on the lattice beyond chance there against {:.1f}% "
                        "at the geometry in hand - {}", fit.distance_before_mm, fit.distance_after_mm,
                        fit.beam_x_before_px, fit.beam_y_before_px, fit.beam_x_after_px, fit.beam_y_after_px,
                        on_lattice_pct(probe_at_fit), on_lattice_pct(*probe_at_best),
                        prefers ? "worth a round" : "the geometry in hand stands");
            if (!prefers)
                break;
            probe_at_best = probe_at_fit;
        }
        logger.Info("Two-pass: the post-refinement at the adopted geometry still moves it "
                    "(distance {:.3f} -> {:.3f} mm) - re-integrating and re-indexing at what it "
                    "asks for (round {} of at most {})", fit.distance_before_mm,
                    fit.distance_after_mm, geometry_rounds + 1, MAX_GEOMETRY_ROUNDS);
        set_geometry(g);
        last_round_start = experiment_;
        // A round is a probe pass: the walk reads only its fit and its validation evidence, both in
        // hand before the merge, so the files are written once, below, at the round the walk keeps.
        speculate_geometry_probe_ = !large_walk;
        postrefine_probe_only_ = true;
        pass2.outputs.reset();   // replaced: not held through the round
        pass2 = RunPipeline(observer, /*write_output=*/false, /*geometry_prepass=*/false);
        postrefine_probe_only_ = false;
        speculate_geometry_probe_ = false;
        ++geometry_rounds;
        ++walk_passes;
        const double realised = pass2.post_refine ? pass2.post_refine->held_out_before : NAN;
        walk_rounds += fmt::format(", {:.3f} mm / {:.3e} / {:.1f}%", g[2], realised,
                                   on_lattice_pct(pass2.validation_evidence));
        const bool residual_fell = pass2.post_refine && HeldOutResidualFell(best_fit, *pass2.post_refine);
        const bool evidence_prefers = ValidationEvidencePrefers(best_evidence, pass2.validation_evidence);
        if (!pass2.post_refine || !(residual_fell || evidence_prefers)) {
            walk_stop = fmt::format(
                    "round {} lowered neither the realised held-out residual by more than its noise "
                    "({:.3e} against {:.3e}, standard errors {:.1e} and {:.1e}) nor the share of "
                    "validation spots off the lattice ({:.1f}% on it beyond chance against {:.1f}%)",
                    geometry_rounds, realised, best_fit.held_out_before,
                    pass2.post_refine ? pass2.post_refine->held_out_before_se : NAN,
                    best_fit.held_out_before_se, on_lattice_pct(pass2.validation_evidence),
                    on_lattice_pct(best_evidence));
            logger.Info("Two-pass: {}", walk_stop);
            break;
        }
        best_round = geometry_rounds;
        best_geometry = g;
        best_fit = *pass2.post_refine;
        best_evidence = pass2.validation_evidence;
        const int pushback = ReindexPushesCellBack(fit, *pass2.post_refine);
        if (pushback != 0 && pushback == last_pushback) {
            walk_stop = fmt::format(
                    "re-indexing pushed the cell length {} back against the fit for the second "
                    "round running, so nothing ratifies the cell the fit asks for",
                    "abc"[std::abs(pushback) - 1]);
            logger.Info("Two-pass: {} - the walk stops at round {}", walk_stop, geometry_rounds);
            break;
        }
        last_pushback = pushback;
    }
    postrefine_probe_ = false;
    if (walk_shown)
        note(geometry_rounds == 0 ? std::string("the geometry in hand stands")
             : fmt::format("geometry walked {} round{}, round {} kept: distance {:.2f} mm{}", geometry_rounds,
                           geometry_rounds == 1 ? "" : "s", best_round, best_geometry[2],
                           best_round > 0 ? " - the files are written again there" : ""));
    // The rounds wrote nothing, so the round the walk kept is run again to write the canonical files.
    if (!cancelled_ && geometry_rounds > 0) {
        if (best_round == geometry_rounds) {
            logger.Info("Two-pass: writing round {} of the geometry walk (distance {:.3f} mm)",
                        best_round, best_geometry[2]);
            experiment_ = last_round_start;
        } else {
            logger.Info("Two-pass: going back to round {} of the geometry walk (distance {:.3f} mm), "
                        "the last one that lowered the realised residual", best_round, best_geometry[2]);
            set_geometry(best_geometry);
        }
        rerun_if_starved_ = true;
        pass2 = RunPipeline(observer, /*write_output=*/true, /*geometry_prepass=*/false);
        rerun_if_starved_ = false;
        ++walk_passes;
    }

    // The post-refinement is measured by pass 1 and consumed by pass 2, so carry it onto whichever
    // result is returned - it is a result of the run, not of the pass that happened to fit it. Where
    // the walk took rounds they are ONE geometry decision, so what the report names is where the
    // geometry started and where the run left it, not the first step of the way there.
    if (best_round > 0 && pass1.post_refine) {
        pass1.post_refine->beam_x_after_px = best_geometry[0];
        pass1.post_refine->beam_y_after_px = best_geometry[1];
        pass1.post_refine->distance_after_mm = best_geometry[2];
        // A first pass that held the header distance and a walk that then left it: the run's
        // decision is the walk's.
        pass1.post_refine->distance_held = false;
    }
    pass2.post_refine = pass1.post_refine;
    pass2.pass_number = 2 + scale_walk.passes + arm_passes + walk_passes;
    pass2.pass_count = 2 + scale_walk.passes + arm_passes + walk_passes;
    if (geometry_rounds > 0)
        pass2.pass_decision = fmt::format(
                "post-refined geometry walked {} round{} and kept round {}, detector distance {:.3f} mm "
                "against the header's {:.3f}: {}; distance / realised held-out residual / validation spots on the lattice beyond chance by round: {}",
                geometry_rounds, geometry_rounds == 1 ? "" : "s", best_round, best_geometry[2],
                pass1.post_refine ? pass1.post_refine->distance_before_mm : 0.0,
                walk_stop.empty() ? "the fit at the kept geometry commits no further move" : walk_stop,
                walk_rounds);

    // r2 = r1 + 2 is also the inner edge of the background ring, so widening the signal disk pushes
    // that ring out into the neighbours; a reflection whose ring is left with five or fewer clean
    // pixels has no background and is dropped whole. On a pattern dense enough in three dimensions
    // at once that costs a quarter of the observations - and NOTHING available before integrating
    // predicts it: the crystal it happens to has a mid-table predicted spot spacing, wider than
    // crystals that survive r1 = 12. What does measure it is the integrator counting its own drops.
    // The pass that integrates at the widened radius is now the canonical one, so the measurement
    // and the remedy are both here: re-run it at the radius that keeps the data, the same remedy the
    // two guards below use and, like them, a pass only on a crystal that was going to be wrong.
    // Asked of every pass that can end the run - the two guards below re-run at whatever radius is
    // in hand, and a starved refined pass has written nothing (see the superseded flag in
    // RunPipeline) - so each is followed by it. After the first re-run the radius is the fixed one
    // and this never fires again.
    const auto rerun_if_starved = [&](ProcessResult &pass, const std::string decision) {
        if (cancelled_ || config_.fast_live || !bragg_adaptive_ || !bkg_starved_fraction_
            || *bkg_starved_fraction_ <= spot_width::BKG_STARVED_MAX_FRACTION)
            return;
        logger.Info("Two-pass: at the widened integration radius r1={:.1f} the neighbouring "
                    "reflections left {:.2f}% of the predicted reflections without a background "
                    "ring (bound {:.2f}%), so this pass is re-run at r1={:.1f} r2={:.1f} r3={:.2f}",
                    bragg_adaptive_->GetR1(), 100.0 * *bkg_starved_fraction_,
                    100.0 * spot_width::BKG_STARVED_MAX_FRACTION,
                    bragg_before_adaptive_->GetR1(), bragg_before_adaptive_->GetR2(),
                    bragg_before_adaptive_->GetR3());
        const double starved = *bkg_starved_fraction_;
        const float wide_r1 = bragg_adaptive_->GetR1();
        const int passes = pass.pass_count + 1;
        experiment_.ImportBraggIntegrationSettings(*bragg_before_adaptive_);
        bragg_adaptive_.reset();
        note(fmt::format("{:.1f}% of the background rings starved: the pass runs again at r1 {:.1f} px",
                         100.0 * starved, bragg_before_adaptive_->GetR1()));
        pass.outputs.reset();   // replaced: not held through the pass run again
        pass = RunPipeline(observer, /*write_output=*/true, /*geometry_prepass=*/false);
        pass.post_refine = pass1.post_refine;
        pass.pass_number = passes;
        pass.pass_count = passes;
        pass.pass_decision = fmt::format(
                "{}, re-run at the fixed integration radius: at r1={:.1f} neighbouring reflections "
                "left {:.2f}% of the predicted reflections without a background ring", decision, wide_r1,
                100.0 * starved);
    };
    rerun_if_starved(pass2, "post-refined geometry adopted");

    // Supercell-collapse guard for the second pass. The de-novo lattice search can be BISTABLE on a
    // periodically-modulated dataset: the tiny post-refine geometry move tips it out of the true-cell
    // basin onto a spurious SUPERCELL (a large multiple of pass-1's cell volume), and the space group
    // reused from pass-1 is then stamped onto that wrong-shaped cell - catastrophic. Pass 1 (header
    // geometry, un-perturbed) found the correct lattice, so re-run the second pass with pass-1's FULL
    // indexing result forced (its refined lattice + orientation + rotation axis + geometry - not just the
    // cell, which loses the per-frame orientation and integrates worse): the re-run then matches de-novo
    // quality but at the refined geometry. Only fires when pass 2 is markedly LARGER than pass 1 - a
    // genuine de-novo demotion to a smaller primitive (the pseudo-symmetry case the second pass re-indexes
    // de novo to catch) has pass2 <= pass1 and is left untouched.
    if (!cancelled_ && prepass_result_ && pass1.consensus_cell && pass2.consensus_cell) {
        // PRIMITIVE volumes, like the two guards in RunPipeline: a centred conventional cell is an
        // exact integer multiple of its primitive one (C/I 2x, R 3x, F 4x), so two settings of the
        // SAME lattice differ by that factor and comparing the conventional cells reads a mere
        // change of setting as a supercell - which then forces pass 1's setting and, with it, its
        // lower symmetry. Measured: every dataset this guard fired on was at an exact centring
        // multiplicity, one of them an F-centred lattice held down to P1 at 3.99x.
        const auto primitive_volume = [](const UnitCell &cell, std::optional<char> centering) {
            return std::abs(CrystalLattice(cell).ToPrimitive(centering.value_or('P')).CalcVolume());
        };
        const double v1 = primitive_volume(*pass1.consensus_cell, pass1.consensus_centering);
        const double v2 = primitive_volume(*pass2.consensus_cell, pass2.consensus_centering);
        if (v1 > 0.0 && v2 > 1.5 * v1 && !config_.fast_live) {
            logger.Info("Two-pass: second-pass primitive cell volume {:.0f} A^3 is {:.2f}x pass-1's "
                        "({:.0f} A^3) - a spurious supercell; re-running the second pass with "
                        "pass-1's result forced",
                        v2, v2 / v1, v1);
            note("a spurious supercell: the pass runs again on the pre-pass lattice");
            force_rotation_result_ = *prepass_result_;
            // Pass 1's result carries pass 1's goniometer, and the per-image path takes its angles
            // from there - forcing it whole would put the uncorrected angles back and silently undo
            // the rotation scale for the re-run.
            if (prepass_rotation_scale_ && force_rotation_result_->axis)
                force_rotation_result_->axis =
                        ScaleRotation(*force_rotation_result_->axis, *prepass_rotation_scale_);
            rerun_if_starved_ = true;
            pass2.outputs.reset();   // replaced: not held through the pass run again
            pass2 = RunPipeline(observer, /*write_output=*/true, /*geometry_prepass=*/false);
            rerun_if_starved_ = false;
            pass2.post_refine = pass1.post_refine;
            pass2.pass_number = 3;
            pass2.pass_count = 3;
            pass2.pass_decision = fmt::format(
                    "post-refined geometry adopted, re-run with pass-1's lattice forced: the de-novo "
                    "primitive cell volume {:.0f} A^3 was {:.2f}x pass-1's ({:.0f} A^3), a spurious "
                    "supercell", v2, v2 / v1, v1);
            // Still forced: the re-run at the fixed radius is the same pass.
            rerun_if_starved(pass2, pass2.pass_decision);
            force_rotation_result_.reset();
        }
    }
    // The refined pass is normally the better answer, which is why it is the canonical output -
    // but it is not guaranteed to be, and the guard that decides is RefinedPassIsWorse above. It
    // has already been asked once, inside the pass itself, which is how a pass that is about to be
    // thrown away knows not to write a report; this is where the answer is acted on.
    if (!cancelled_ && !config_.fast_live && pass1.has_merge_statistics && pass2.has_merge_statistics) {
        logger.Info("Two-pass quality guard: the refined pass holds {} reflections at I/sigma >= 2 and "
                    "{} at <= -2 of {} in a {:.0f} A^3 primitive cell, the header-geometry pass {} and {} "
                    "of {} in {:.0f} A^3; low-order axial {} against {}",
                    pass2.search_merge_strong_reflections, pass2.search_merge_negative_reflections,
                    pass2.search_merge_reflections, PrimitiveCellVolume(pass2),
                    pass1.search_merge_strong_reflections, pass1.search_merge_negative_reflections,
                    pass1.search_merge_reflections, PrimitiveCellVolume(pass1),
                    pass2.search_merge_axial_reflections, pass1.search_merge_axial_reflections);
        const std::string worse = RefinedPassIsWorse(pass1, pass2);
        if (!worse.empty()) {
            logger.Warning("Two-pass: the refined pass is worse than the header-geometry pass ({}) "
                           "- going back to the header geometry. The refined geometry did not help "
                           "this crystal.", worse);
            // The refined pass has already written the canonical files, so re-run at the header
            // geometry to replace them - the same remedy the supercell collapse above uses, and it
            // only costs a pass on a crystal that was going to be wrong otherwise.
            experiment_.BeamX_pxl(header_geometry[0]).BeamY_pxl(header_geometry[1])
                       .DetectorDistance_mm(header_geometry[2])
                       .PoniRot1_rad(header_geometry[3]).PoniRot2_rad(header_geometry[4]);
            if (prepass_rotation_scale_ && gonio_snapshot) {
                // The header rotation angles with it - but not the axis DIRECTION, which is not
                // part of the geometry being reverted and may have been corrected by the sign
                // rescue (see the restore before pass 2).
                GoniometerAxis restored = *gonio_snapshot;
                if (const auto current = experiment_.GetGoniometer())
                    restored.Axis(current->GetAxis());
                experiment_.Goniometer(restored);
                prepass_rotation_scale_.reset();
                pass1.post_refine->rotation_scale_suspect = false;
            }
            // This pass is the answer whatever it measures - the guard has had its one chance -
            // so it must not conclude from its own search merge that it is going to be re-run.
            quality_guard_pass1_.reset();
            // What the guard preferred is pass 1 - its lattice, orientation and axis at this very
            // geometry - so that is what is re-integrated, not a fresh de-novo index. A de-novo
            // re-index here is a new hypothesis nobody judged: measured, at the same centre where
            // pass 1 indexed 56/60 validation frames it found 5/60, took the opposite axis sign and
            // shipped a merge with R_meas in the hundreds of percent.
            if (prepass_result_)
                force_rotation_result_ = *prepass_result_;
            rerun_if_starved_ = true;
            note("the refined geometry is worse: the pass runs again at the header geometry");
            pass2.outputs.reset();   // redo is the answer: pass 2's outputs are not held through it
            auto redo = RunPipeline(observer, /*write_output=*/true, /*geometry_prepass=*/false);
            rerun_if_starved_ = false;
            redo.post_refine = pass1.post_refine;
            redo.pass_number = pass2.pass_count + 1;
            redo.pass_count = pass2.pass_count + 1;
            redo.pass_decision = fmt::format(
                    "header geometry re-adopted: the post-refined pass was worse ({})", worse);
            // Still forced: the re-run at the fixed radius is the same pass.
            rerun_if_starved(redo, redo.pass_decision);
            force_rotation_result_.reset();
            return redo;
        }
        if (pass2.pass_decision.empty())
            pass2.pass_decision = fmt::format(
                    "post-refined geometry adopted ({}, {})", SearchMergeCompletenessText(pass1, pass2),
                    SignalText(pass1, pass2));
    }
    if (pass2.pass_decision.empty())
        pass2.pass_decision = (prepass_detector_geometry_ || prepass_rotation_scale_)
                ? "post-refined geometry adopted"
                : "the post-refinement committed no geometry change, so this pass reproduces the first";
    if (!lattice_arm.empty())
        pass2.pass_decision = lattice_arm + "; " + pass2.pass_decision;
    if (!scale_walk.text.empty())
        pass2.pass_decision = scale_walk.text + "; " + pass2.pass_decision;
    pass2.geometry_not_converged = geometry_not_converged;
    return pass2;
}

// The supercell probe reads one half-integer class out to the limit (SupercellClass::trend), each
// shell less the median of the six other classes - which a single doubling leaves empty, so they are the
// null measured on the same frames, through the same integration and the same neighbour filter.
//
// Which cell is right: the doubled one wherever the class is Bragg intensity of the crystal that a
// pseudo-translation explains. A half cell then describes an average of the two halves and leaves the
// class out; whether a depositor kept that average is a convention, not a property of the data (on the
// battery and on simulated crystals the same rising class of a few percent to a third of the lattice
// came both ways). Three things make the class the crystal's:
//  - it stands clear of its null in three shells (DoubledCellWorthMerging);
//  - it ROCKS like a Bragg reflection (DoubledCellRocks). What sits at a half-integer node without being
//    one - the tails of the neighbouring nodes, diffuse scatter - does not. Measured: simulated crystals
//    without a superstructure read 3-7 % of the lattice at the half-integer nodes of their longest axis,
//    rising with resolution and standing clear of the null at z 5-57, none with a rocking part above 1.5
//    standard errors (over 20-3 A); every simulated superstructure rocks at about its mean.
//  - it GROWS with resolution, read where its rocking part accounts for it (DoubledCellRises): the two
//    halves of the cell alike at low resolution and different at high. A class that is the same fraction
//    at every resolution is a second domain whose nodes coincide with the half-integer ones, not a
//    superstructure; one whose mean grows while its rocking part stays near zero is the nodes' tails.
// None of the three is a bound on the class's size: a class of one percent that passes them is as much
// the crystal's as one of forty.
namespace {
    // A shell that reads the lattice: its own reflections rock at three standard errors, and most of the
    // class is resolved from it. Where the added reflections mostly fall within the background radius of
    // a lattice reflection, what the few clear ones read is not the class (measured: a 701 A axis left 26-43
    // of ~36000 clear per shell, read them at the lattice's own strength). The lattice is read by its fit
    // over the shell's reflections, not by a single one's I/sigma: a sweep exposed to a single-frame
    // I/sigma near 1 at its edge measures the lattice there all the same.
    bool DoubledCellLatticeMeasured(const ProcessResult::SupercellClass::Shell &sh) {
        return sh.lattice_rock_z >= 3.0 && sh.resolved >= 0.5;
    }
    bool DoubledCellShellMeasured(const ProcessResult::SupercellClass::Shell &sh) {
        return sh.z >= 3.0 && DoubledCellLatticeMeasured(sh);
    }
    // A quarter of the lattice's intensity in every shell: the class is part of the lattice (DoubledCellIsLattice).
    constexpr double DOUBLED_CELL_LATTICE_SHARE = 0.25;
    // A twentieth of the lattice's intensity: the least a superstructure's class, independent of its lattice
    // neighbours, reaches at the finest shell that measures the lattice (ReadDoubledClassNeighbours).
    constexpr double DOUBLED_CELL_OWN_SHARE = 0.05;
}

bool DoubledCellWorthMerging(const ProcessResult::SupercellClass &sc) {
    // Clear of the null: in at least three shells the class is measured and stands at more than twice
    // the strongest of the six empty classes, in standard errors.
    int clear = 0;
    for (const auto &sh : sc.trend)
        clear += DoubledCellShellMeasured(sh) && sh.z > 2.0 * sh.sibling_z;
    return clear >= 3;
}

namespace {
    // A shell where the class is Bragg intensity: at least half its mean rocks (within three standard
    // errors of the rocking part). The rocking part reads 0.7-1.4 of the mean on simulated superstructures
    // and on crystals deposited in the doubled cell alike, and 0-0.4 of it where the tails of the
    // neighbouring nodes make the class.
    bool DoubledCellShellBragg(const ProcessResult::SupercellClass::Shell &sh) {
        return sh.rock_excess + 3.0 * sh.rock_se >= 0.5 * sh.excess;
    }
}

bool DoubledCellRocks(const ProcessResult::SupercellClass &sc) {
    // Over 20-3 A the class's rocking part stands three standard errors above zero, and in at least half
    // the shells that can tell - the class above its noise, the lattice rocking, the rocking part measured
    // to a third of the mean - at least half the mean rocks. A class whose mean the rocking part explains
    // in a shell or two only is the nodes' tails with a little that rocks among them (measured: a 266 A
    // axis read 0.000-0.022 of the lattice, a fifth to a tenth of it rocking, in seven of nine shells).
    int tested = 0, bragg = 0;
    for (const auto &sh : sc.trend)
        if (sh.z >= 3.0 && sh.lattice_rock_z >= 3.0 && 3.0 * sh.rock_se <= std::fabs(sh.excess)) {
            tested++;
            bragg += sh.rock_excess >= 0.5 * sh.excess;
        }
    return sc.rock_pct > 3.0 * sc.rock_se_pct && bragg > 0 && 2 * bragg >= tested;
}

std::string DoubledCellRises(const ProcessResult::SupercellClass &sc) {
    // Read on the shells where the class is Bragg intensity - its mean accounted for by its rocking part,
    // within three standard errors of that part - and the lattice rocks: from the coarsest such shell to
    // the finest where the class is also above its noise and mostly resolved from the lattice, the class
    // grows by three standard errors of the difference. The mean is what grows: it is the better-measured
    // of the two, and the rocking part has already said it is the class's own. The coarsest shell is read
    // whatever share of the class it resolves: along a long axis the added reflections lie within the
    // background radius of the lattice's at low resolution on most frames, and the few clear of it are a
    // sample of the class, read with their own standard error (measured on a simulated P21 crystal with
    // a 132 A doubled axis: a twentieth of the class resolved at 20-8 A, reading 0.03 of the lattice where
    // a superstructure of 0.10-0.15 at high resolution was rendered, and 0.16 where a second domain of
    // that size was).
    const ProcessResult::SupercellClass::Shell *low = nullptr, *outer = nullptr;
    for (const auto &sh : sc.trend) {
        if (sh.lattice_rock_z < 3.0 || !DoubledCellShellBragg(sh))
            continue;
        if (!low)
            low = &sh;
        if (sh.z >= 3.0 && DoubledCellLatticeMeasured(sh))
            outer = &sh;
    }
    if (!low || !outer || outer == low)
        return {};
    const double se = std::hypot(low->excess / low->z, outer->excess / outer->z);
    if (outer->excess - low->excess < 3.0 * se)
        return {};
    return fmt::format("the added class rocks like a Bragg reflection and grows from {:.3f} of the lattice's intensity "
                       "at {:.0f}-{:.0f} A to {:.3f} at {:.1f}-{:.1f} A ({:.0f} standard errors): a pseudo-translation, "
                       "the two halves of the cell alike at low resolution and not at high",
                       low->excess, low->d_low_A, low->d_high_A, outer->excess, outer->d_low_A, outer->d_high_A,
                       (outer->excess - low->excess) / se);
}

std::string DoubledCellIsLattice(const ProcessResult::SupercellClass &sc) {
    // The other way a class is the crystal's: it is not a superstructure of the half cell at all but
    // part of its lattice - a quarter of the lattice's intensity or more in every shell it is measured
    // in, the coarsest included, so the half cell misses it at every resolution. Integer-related cells
    // reach the run this way: the first pass keeps the smaller of the two (ScoreSchemes), and this is
    // where the larger is read. Measured on the cells the corpus adopts, no class reaches it (0.34 at
    // most, in one shell).
    double lowest = INFINITY;
    int measured = 0;
    for (const auto &sh : sc.trend)
        if (DoubledCellShellMeasured(sh)) {
            lowest = std::min(lowest, sh.excess);
            measured++;
        }
    if (measured < 3 || lowest < DOUBLED_CELL_LATTICE_SHARE)
        return {};
    return fmt::format("the added class holds {:.2f} of the lattice's intensity or more in all {} shells it is "
                       "measured in, the coarsest included: the half cell misses part of the lattice at every "
                       "resolution", lowest, measured);
}

bool DoubledCellWorthMergingWeak(const ProcessResult::SupercellClass &sc) {
    // On a weak sweep the probe's frames do not measure the lattice's own reflections in any shell (a single
    // observation reads <I/sigma> below 1), so DoubledCellWorthMerging cannot speak whatever the class does.
    // The class is still read against the six empty ones, pooled over the same frames: where it stands
    // clear of them, the doubled merge is made and the class is read there instead (MergedDoubledClassTrend).
    // The evidence is pooled from the coarsest shell down (Stouffer's combined z over the resolved shells,
    // two at least), where a weak sweep has what signal it has, and so are the strongest sibling's z: the
    // class clears where some such pool gives it a combined z of 5 and twice the siblings'. Pooled, a shell
    // that reads 2.9 instead of 3.0 moves the decision by as little as it moves the evidence.
    for (const auto &sh : sc.trend)
        if (sh.lattice_i_over_sigma >= 1.0)
            return false;
    double sum_z = 0.0, sum_sibling_z = 0.0;
    int pooled = 0;
    for (const auto &sh : sc.trend) {
        if (sh.resolved < 0.5)
            continue;
        sum_z += sh.z;
        sum_sibling_z += sh.sibling_z;
        pooled++;
        const double z = sum_z / std::sqrt(pooled), sibling_z = sum_sibling_z / std::sqrt(pooled);
        if (pooled >= 2 && z >= 5.0 && z > 2.0 * sibling_z)
            return true;
    }
    return false;
}

std::string DoubledCellMeanRises(const ProcessResult::SupercellClass &merged) {
    // The rise read on the class's mean, from the coarsest to the finest shell where a single lattice
    // reflection reads I/sigma 1, ending at a quarter of the lattice's intensity. The mean cannot tell the
    // class from what the nodes' tails put on the half-integer nodes, which rises with resolution as well
    // (measured: a simulated crystal without a superstructure read 0.002 at low resolution and 0.16 at
    // 1.8 A), hence the quarter - and one pseudo-translation has to account for the class besides
    // (FitDoubledClassTranslation). It is the probe arm's second reading, and the weak-sweep arm's on the
    // doubled merge, which has no rocking part.
    const auto measured = [](const ProcessResult::SupercellClass::Shell &sh) {
        return sh.z >= 3.0 && sh.lattice_i_over_sigma >= 1.0 && sh.resolved >= 0.5;
    };
    if (merged.trend.empty() || !measured(merged.trend.front()))
        return {};
    const auto &low = merged.trend.front();
    const ProcessResult::SupercellClass::Shell *outer = nullptr;
    for (const auto &sh : merged.trend)
        if (measured(sh))
            outer = &sh;
    const double se = std::hypot(low.excess / low.z, outer->excess / outer->z);
    if (outer == &low || outer->excess - low.excess < 3.0 * se || outer->excess < 0.25)
        return {};
    return fmt::format("the added class grows from {:.3f} of the lattice's intensity at {:.0f}-{:.0f} A to {:.3f} at "
                       "{:.1f}-{:.1f} A ({:.0f} standard errors) on the doubled merge",
                       low.excess, low.d_low_A, low.d_high_A, outer->excess, outer->d_low_A, outer->d_high_A,
                       (outer->excess - low.excess) / se);
}

std::optional<std::array<int, 3>> DoubledClassParity(const UnitCell &doubled_cell, char doubled_centering,
                                                     const UnitCell &half_cell, char half_centering) {
    // The added class in the written cell: the parity whose sub-lattice is the half cell. Its real lattice
    // is the doubled one plus t, half of (p0 a + p1 b + p2 c). Where the doubled cell is centred, its written
    // vectors are not a basis of its lattice: t is added to the primitive lattice instead. In that basis t
    // reads half-integers; reduced to halves of 0 or 1, it replaces one vector it is half of. A t that reads
    // integers is the doubled cell's own centring and adds nothing.
    const CrystalLattice prim = CrystalLattice(doubled_cell).ToPrimitive(doubled_centering);
    const CrystalLattice conv(doubled_cell);
    const Coord v[3] = {conv.Vec0(), conv.Vec1(), conv.Vec2()};
    const Coord q[3] = {prim.Vec0(), prim.Vec1(), prim.Vec2()};
    const Coord q_star[3] = {prim.Astar(), prim.Bstar(), prim.Cstar()};
    const UnitCell want = CrystalLattice(half_cell).ToPrimitive(half_centering).NiggliReduce().GetUnitCell();
    // Angles are compared as their acute equivalents: where a reduced cell has an angle of exactly 90 deg,
    // the reduction can return it in either sign convention (64, 68, 90 or 116, 112, 90 deg), which
    // describe one lattice. Compared as written, the primitive cell of a C-centred orthorhombic half cell in
    // some settings matched no class, and the doubled merge was never read (measured on a simulated
    // superstructure with a centred average cell).
    const auto acute = [](double angle) { return std::min(angle, 180.0 - angle); };
    double best_mismatch = INFINITY;
    std::array<int, 3> parity{};
    for (int c = 1; c < 8; c++) {
        const std::array<int, 3> p = {(c >> 2) & 1, (c >> 1) & 1, c & 1};
        const Coord t = (v[0] * static_cast<float>(p[0]) + v[1] * static_cast<float>(p[1])
                         + v[2] * static_cast<float>(p[2])) * 0.5f;
        std::array<int, 3> odd{};
        for (int j = 0; j < 3; j++)
            odd[j] = std::abs(static_cast<int>(std::lround(2.0f * (t * q_star[j])))) % 2;
        const int i = odd[0] ? 0 : odd[1] ? 1 : odd[2] ? 2 : -1;
        if (i < 0)
            continue;
        Coord b[3] = {q[0], q[1], q[2]};
        b[i] = (q[0] * static_cast<float>(odd[0]) + q[1] * static_cast<float>(odd[1])
                + q[2] * static_cast<float>(odd[2])) * 0.5f;
        const UnitCell got = CrystalLattice(b[0], b[1], b[2]).NiggliReduce().GetUnitCell();
        const double mismatch = std::max({std::fabs(got.a / want.a - 1.0), std::fabs(got.b / want.b - 1.0),
                                          std::fabs(got.c / want.c - 1.0),
                                          std::fabs(acute(got.alpha) - acute(want.alpha)) / 90.0,
                                          std::fabs(acute(got.beta) - acute(want.beta)) / 90.0,
                                          std::fabs(acute(got.gamma) - acute(want.gamma)) / 90.0});
        if (mismatch < best_mismatch) {
            best_mismatch = mismatch;
            parity = p;
        }
    }
    // A sub-lattice that is the half cell to within a percent; nothing else is the class.
    if (best_mismatch > 0.01)
        return std::nullopt;
    return parity;
}

std::vector<ProcessResult::SupercellClass::Shell> MergedDoubledClassTrend(const std::vector<MergedReflection> &merged,
                                                                          const std::array<int, 3> &parity) {
    // The probe's trend (SupercellClass::trend) read on the doubled merge: per shell, the added class's
    // mean intensity against the lattice's own (excess) and in its own standard errors (z), and the
    // lattice's merged <I/sigma>. Every added reflection of the merge is integrated in its own right, so
    // all of the class is resolved; a doubled cell has no sibling classes to set beside it.
    std::vector<ProcessResult::SupercellClass::Shell> out;
    std::array<double, SUPERCELL_TREND_SHELLS> s_odd{}, s2_odd{}, s_even{}, s_ios{};
    std::array<int64_t, SUPERCELL_TREND_SHELLS> n_odd{}, n_even{};
    for (const auto &r : merged) {
        if (!(r.d <= SUPERCELL_TREND_D_A[0]) || !std::isfinite(r.I) || !(r.sigma > 0.0f))
            continue;
        int sh = 0;
        while (sh + 1 < SUPERCELL_TREND_SHELLS && r.d <= SUPERCELL_TREND_D_A[sh + 1])
            sh++;
        if ((std::abs(parity[0] * r.h + parity[1] * r.k + parity[2] * r.l) & 1) != 0) {
            s_odd[sh] += r.I; s2_odd[sh] += static_cast<double>(r.I) * r.I; n_odd[sh]++;
        } else {
            s_even[sh] += r.I; s_ios[sh] += r.I / r.sigma; n_even[sh]++;
        }
    }
    for (int sh = 0; sh < SUPERCELL_TREND_SHELLS; sh++) {
        if (n_odd[sh] < 2 || n_even[sh] < 2 || !(s_even[sh] > 0.0))
            continue;
        const double no = static_cast<double>(n_odd[sh]), ne = static_cast<double>(n_even[sh]);
        const double mean_even = s_even[sh] / ne, mean_odd = s_odd[sh] / no;
        const double se = std::sqrt(std::max(0.0, s2_odd[sh] / no - mean_odd * mean_odd) / no) / mean_even;
        ProcessResult::SupercellClass::Shell row;
        row.d_low_A = SUPERCELL_TREND_D_A[sh];
        row.d_high_A = SUPERCELL_TREND_D_A[sh + 1];
        row.n = n_odd[sh];
        row.excess = mean_odd / mean_even;
        row.z = se > 0.0 ? row.excess / se : 0.0;
        row.lattice_i_over_sigma = s_ios[sh] / ne;
        row.resolved = 1.0;
        out.push_back(row);
    }
    return out;
}

DoubledClassNeighbours FitDoubledClassNeighbours(const std::vector<MergedReflection> &merged, const gemmi::SpaceGroup &sg,
                                                 const std::array<int, 3> &parity) {
    // Measured on the battery's merges: a crystal deposited in the doubled cell reads 0.9-1.0 of its class
    // independent of the neighbours with a slope near zero; one with a long axis and fine slicing half of it
    // (the rest follows the neighbours, slope 0.1-0.3); and the half-integer class of a crystal with no
    // superstructure reads an intercept of zero or below with a slope that grows with resolution.
    DoubledClassNeighbours out;
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::ReciprocalAsu asu(&sg);
    const auto odd = [&](const MergedReflection &r) {
        return (std::abs(parity[0] * r.h + parity[1] * r.k + parity[2] * r.l) & 1) != 0;
    };
    std::map<gemmi::Miller, float> lattice;
    for (const auto &r : merged)
        if (!odd(r) && std::isfinite(r.I))
            lattice[{r.h, r.k, r.l}] = r.I;
    // The nearest lattice reflections: the shortest index steps that change the class and that the doubled
    // cell's centring allows. On a primitive cell these are one along each axis the class is odd on; on a
    // centred one a single step can land on an index the centring extinguishes (a C-centred cell doubled
    // along a: h odd with k odd, its neighbours h +- 1, k +- 1).
    std::vector<gemmi::Miller> steps;
    int fewest = 4;
    for (int h = -1; h <= 1; h++)
        for (int k = -1; k <= 1; k++)
            for (int l = -1; l <= 1; l++) {
                if ((std::abs(parity[0] * h + parity[1] * k + parity[2] * l) & 1) == 0)
                    continue;
                if (std::ranges::any_of(gops.cen_ops, [&](const gemmi::Op::Tran &c) {
                        return (h * c[0] + k * c[1] + l * c[2]) % gemmi::Op::DEN != 0;
                    }))
                    continue;
                const int nonzero = (h != 0) + (k != 0) + (l != 0);
                if (nonzero < fewest) {
                    fewest = nonzero;
                    steps.clear();
                }
                if (nonzero == fewest)
                    steps.push_back({h, k, l});
            }
    struct Sums { std::vector<std::pair<double, double>> xy; double lat_n = 0, lat_i = 0, lat_ios = 0; };
    std::array<Sums, SUPERCELL_TREND_SHELLS> s{};
    for (const auto &r : merged) {
        if (!(r.d <= SUPERCELL_TREND_D_A[0]) || !std::isfinite(r.I) || !(r.sigma > 0.0f))
            continue;
        int sh = 0;
        while (sh + 1 < SUPERCELL_TREND_SHELLS && r.d <= SUPERCELL_TREND_D_A[sh + 1])
            sh++;
        if (!odd(r)) {
            s[sh].lat_n++; s[sh].lat_i += r.I; s[sh].lat_ios += r.I / r.sigma;
            continue;
        }
        double x = 0.0;
        int found = 0;
        for (const auto &e : steps) {
            const gemmi::Miller m = {r.h + e[0], r.k + e[1], r.l + e[2]};
            const auto it = lattice.find(asu.is_in(m) ? m : asu.to_asu(m, gops).first);
            if (it != lattice.end()) {
                x += it->second;
                found++;
            }
        }
        if (found == 0)
            continue;
        s[sh].xy.emplace_back(x / found, r.I);
    }
    for (int sh = 0; sh < SUPERCELL_TREND_SHELLS; sh++) {
        const Sums &t = s[sh];
        const double n = static_cast<double>(t.xy.size());
        if (n < 10 || t.lat_n < 10 || !(t.lat_i > 0.0))
            continue;
        double sx = 0, sy = 0;
        for (const auto &[x, y] : t.xy) { sx += x; sy += y; }
        const double mx = sx / n, my = sy / n;
        double vxx = 0, vxy = 0;
        for (const auto &[x, y] : t.xy) { vxx += (x - mx) * (x - mx); vxy += (x - mx) * (y - my); }
        if (vxx <= 0.0)
            continue;
        const double slope = vxy / vxx, intercept = my - slope * mx;
        // The intercept's standard error from the residuals themselves (White's heteroscedasticity-consistent
        // estimate): a class that follows its neighbours scatters more where they are strong, and the
        // residual-variance formula understates the error there by a third (measured on simulated classes).
        double var = 0.0;
        for (const auto &[x, y] : t.xy) {
            const double w = 1.0 / n - mx * (x - mx) / vxx, resid = y - intercept - slope * x;
            var += w * w * resid * resid;
        }
        const double lattice_mean = t.lat_i / t.lat_n;
        DoubledClassNeighbours::Shell row;
        row.d_low_A = SUPERCELL_TREND_D_A[sh];
        row.d_high_A = SUPERCELL_TREND_D_A[sh + 1];
        row.n = static_cast<int64_t>(n);
        row.lattice_i_over_sigma = t.lat_ios / t.lat_n;
        row.excess = my / lattice_mean;
        row.independent = intercept / lattice_mean;
        row.independent_se = std::sqrt(var) / lattice_mean;
        row.slope = slope;
        out.shells.push_back(row);
    }
    return out;
}

DoubledClassReading ReadDoubledClassNeighbours(const DoubledClassNeighbours &nb) {
    // Read where the lattice is measured - its merged <I/sigma> at 2, where the neighbours' noise is a
    // quarter of their spread and the fit on them attenuates by a fifth - so that the neighbours the class is
    // set against are intensities, not noise (measured: a class of 0.4 of the lattice at a shell whose
    // lattice read <I/sigma> 0.9 came out all independent, like every class does there). In at least half
    // of those shells, two at least, the independent part stands three standard errors above zero. A weak
    // sweep measures its lattice in two shells and a class as strong as the lattice in both (measured on a
    // crystal deposited in the doubled cell, its second shell at <I/sigma> 3.0); diffuse intensity around
    // the lattice's nodes at low resolution reads independent in one shell of ten (measured: 0.010 +- 0.003
    // of the lattice at 20-8 A on a crystal with no superstructure, zero or below from 8 A in).
    int measured = 0, independent = 0;
    const DoubledClassNeighbours::Shell *strongest = nullptr, *finest = nullptr;
    for (const auto &sh : nb.shells) {
        if (sh.lattice_i_over_sigma < 2.0)
            continue;
        measured++;
        finest = &sh;
        if (sh.independent >= 3.0 * sh.independent_se) {
            independent++;
            if (!strongest || sh.independent / sh.independent_se > strongest->independent / strongest->independent_se)
                strongest = &sh;
        }
    }
    DoubledClassReading out;
    if (measured == 0) {
        out.text = "the added class cannot be set against its lattice neighbours: no shell of the doubled merge "
                   "measures the lattice";
        return out;
    }
    // And the independent part has to amount to something where the lattice is still measured: the two
    // halves of a superstructure's cell differ there by a twentieth of the lattice's intensity at least
    // (measured: 0.06-0.6 on crystals deposited in the doubled cell, 0.10 on the half-cell deposition
    // answered in the doubled cell). What the tails of the lattice's nodes leave as an intercept is below a
    // hundredth (measured: 0.003-0.009 of the lattice on a standard crystal with a 1-3 % class, 3-4 standard
    // errors from zero in four shells of six - significant by count on strong data, and nothing of the
    // crystal's).
    out.independent = independent >= 2 && 2 * independent >= measured && finest->independent >= DOUBLED_CELL_OWN_SHARE;
    if (independent >= 2 && 2 * independent >= measured && !out.independent)
        out.text = fmt::format("the added class is not the crystal's own: where its lattice neighbours are weak it reaches "
                               "only {:.3f} +- {:.3f} of the lattice's intensity at {:.1f}-{:.1f} A, the finest shell that "
                               "measures the lattice - the two halves of the cell alike there to within a twentieth of the "
                               "lattice, which a superstructure's are not", finest->independent, finest->independent_se,
                               finest->d_low_A, finest->d_high_A);
    else if (out.independent)
        out.text = fmt::format("the added class is the crystal's own where its lattice neighbours are weak: {:.3f} +- {:.3f} "
                               "of the lattice's intensity at {:.1f}-{:.1f} A, independent of them in {} of {} shells "
                               "that measure the lattice", strongest->independent, strongest->independent_se,
                               strongest->d_low_A, strongest->d_high_A, independent, measured);
    else
        out.text = fmt::format("the added class is not the crystal's own: where its lattice neighbours are weak it "
                               "stands clear of zero in {} of {} shells that measure the lattice (at {:.1f}-{:.1f} A, "
                               "the finest of them, it is {:.3f} of the lattice's intensity, {:.3f} +- {:.3f} where "
                               "they are weak and {:.3f} per unit of theirs) - the tails of the lattice's nodes",
                               independent, measured, finest->d_low_A, finest->d_high_A, finest->excess,
                               finest->independent, finest->independent_se, finest->slope);
    return out;
}

std::string DoubledClassRisesOnMerge(const std::vector<ProcessResult::SupercellClass::Shell> &trend) {
    // The second reading of the doubled merge: between the coarsest and the finest shell that measure the
    // lattice (merged <I/sigma> of 2) the added class at least doubles its share of the lattice, by three
    // standard errors of the difference. A superstructure's class does - the two halves of the cell are
    // alike at low resolution and not at high, so the class there is a fraction of what it becomes
    // (measured: 3 to 30 times on crystals deposited in the doubled cell, 2.8 on a weak sweep whose
    // lattice is measured in two shells) - and a class that holds its share at every resolution is a
    // lattice beside the crystal's whose nodes fall on the half-integer positions, or a pseudo-centring
    // (measured: a second domain of a tenth of the lattice, flat at 0.10-0.12 over 20-1.9 A, and classes of
    // 0.12-0.14 of the lattice that grow by a quarter - on a sweep of 20000 added reflections, at ten
    // standard errors - all three independent of their neighbours in part, as any other lattice's
    // reflections are). The factor is the shape; the standard errors say it is read. Read on the merge,
    // not the probe: the merge measures every added reflection, and the probe's finest shell on a
    // fine-sliced sweep carried an error that read a tenth of the lattice rising at 2.3 standard errors.
    const ProcessResult::SupercellClass::Shell *low = nullptr, *high = nullptr;
    for (const auto &sh : trend)
        if (sh.lattice_i_over_sigma >= 2.0 && sh.z > 0.0) {
            if (!low)
                low = &sh;
            high = &sh;
        }
    if (!low || high == low)
        return {};
    const double se = std::hypot(low->excess / low->z, high->excess / high->z);
    if (high->excess - low->excess < 3.0 * se || high->excess < 2.0 * low->excess)
        return {};
    return fmt::format("it grows from {:.3f} of the lattice's intensity at {:.0f}-{:.0f} A to {:.3f} at {:.1f}-{:.1f} A on "
                       "the doubled merge ({:.1f} times, {:.0f} standard errors): the two halves of the cell alike at low "
                       "resolution and not at high", low->excess, low->d_low_A, low->d_high_A, high->excess, high->d_low_A,
                       high->d_high_A, high->excess / low->excess, (high->excess - low->excess) / se);
}

DoubledClassTranslation FitDoubledClassTranslation(const std::vector<MergedReflection> &merged,
                                                   const UnitCell &doubled_cell, const UnitCell &half_cell,
                                                   char half_centering, size_t min_rows, char doubled_centering) {
    DoubledClassTranslation out;
    const auto parity = DoubledClassParity(doubled_cell, doubled_centering, half_cell, half_centering);
    if (!parity)
        return out;
    out.parity = *parity;

    // Each added reflection in units of the mean of the lattice's own reflections in its shell
    // (SUPERCELL_TREND_D_A, the shells the probe reads), in the shells where that mean is measured -
    // three standard errors from zero - and that hold at least MIN_SHELL added reflections (where the
    // fit has a floor at all: without one, each shell's share carries its own standard error instead).
    const int64_t MIN_SHELL = min_rows > 0 ? 200 : 3;
    const auto odd = [&](const MergedReflection &r) {
        return (std::abs(out.parity[0] * r.h + out.parity[1] * r.k + out.parity[2] * r.l) & 1) != 0;
    };
    const auto shell_of = [](float d) {
        if (!(d <= SUPERCELL_TREND_D_A[0]))
            return -1;
        int sh = 0;
        while (d <= SUPERCELL_TREND_D_A[sh + 1])
            sh++;
        return sh;
    };
    std::array<double, SUPERCELL_TREND_SHELLS> sum{}, sum2{};
    std::array<int64_t, SUPERCELL_TREND_SHELLS> cnt{}, cnt_odd{};
    for (const auto &r : merged) {
        const int sh = shell_of(r.d);
        if (sh < 0 || !std::isfinite(r.I))
            continue;
        if (odd(r))
            cnt_odd[sh]++;
        else {
            sum[sh] += r.I; sum2[sh] += static_cast<double>(r.I) * r.I; cnt[sh]++;
        }
    }
    std::array<bool, SUPERCELL_TREND_SHELLS> use{};
    for (int sh = 0; sh < SUPERCELL_TREND_SHELLS; sh++) {
        if (cnt[sh] < 2 || cnt_odd[sh] < MIN_SHELL)
            continue;
        const double n = static_cast<double>(cnt[sh]), m = sum[sh] / n;
        use[sh] = m > 3.0 * std::sqrt(std::max(0.0, sum2[sh] / n - m * m) / n);
    }
    // Each row is weighted by its variance in these units: the spread of a class's intensities about their
    // shell's mean, of the order of the lattice's own (1 here), and its merged sigma. A reflection the merge
    // did not measure then cannot carry the fit (measured: one added reflection merged at 1100 +- 420 of its
    // shell's mean set the whole fit of a weak sweep, the next largest read 12).
    struct Row { double h, k, l, y, w; int shell; };
    std::vector<Row> rows;
    for (const auto &r : merged) {
        const int sh = shell_of(r.d);
        if (sh >= 0 && use[sh] && std::isfinite(r.I) && r.sigma > 0.0f && odd(r)) {
            const double m = sum[sh] / static_cast<double>(cnt[sh]), sy = r.sigma / m;
            rows.push_back({static_cast<double>(r.h), static_cast<double>(r.k), static_cast<double>(r.l), r.I / m,
                            1.0 / (1.0 + sy * sy), sh});
        }
    }
    if (rows.size() < std::max<size_t>(min_rows, 3))
        return out;
    const auto x_of = [](const Row &r, const std::array<double, 3> &e) {
        return std::pow(std::sin(PI * (r.h * e[0] + r.k * e[1] + r.l * e[2])), 2);
    };

    // Least squares of y on sin^2(pi h.eps) and a constant B, for one eps, over the reflections of one
    // shell. Returns the correlation and gives the shell's mean y, B and B's standard error.
    const auto fit = [&](const std::array<double, 3> &e, int shell, double *mean, double *b, double *n_out,
                         double *b_se) {
        double sx = 0, sy = 0, sxx = 0, sxy = 0, syy = 0, n = 0;
        for (const auto &r : rows) {
            if (r.shell != shell)
                continue;
            n += 1;
            const double x = x_of(r, e);
            sx += x; sy += r.y; sxx += x * x; sxy += x * r.y; syy += r.y * r.y;
        }
        const double vxx = sxx - sx * sx / n, vxy = sxy - sx * sy / n, vyy = syy - sy * sy / n;
        if (n < 3 || vxx <= 0.0 || vyy <= 0.0)
            return -1.0;
        *mean = sy / n;
        *b = (sy - vxy / vxx * sx) / n;
        *n_out = n;
        // The intercept's standard error in a straight-line fit: residual variance times
        // (1/n + mean(x)^2 / Sxx).
        const double resid = std::max(0.0, vyy - vxy * vxy / vxx) / std::max(1.0, n - 2.0);
        *b_se = std::sqrt(resid * (1.0 / n + (sx / n) * (sx / n) / vxx));
        return vxy / std::sqrt(vxx * vyy);
    };
    // The same over all shells at once, read within each: x and y about their shell's own mean, one slope A
    // for all of them (in the lattice's units a translation modulates every shell alike), and the share the
    // slope accounts for, A mean(x) / mean(y). Read across the shells instead, the class's rise with
    // resolution passes for modulation, sin^2 growing with |h| too (measured: a class shuffled within its
    // shells read a share of 1.0 on strong data and 0.8-1.5 on a weak sweep, read within them 0.2-0.3).
    // `stride` reads every stride-th reflection only - the coarse grid needs the correlation's shape, not
    // its last digit. Returns the correlation, which the eps search maximises.
    const auto fit_within = [&](const std::array<double, 3> &e, size_t stride, double *share, double *share_se) {
        std::array<double, SUPERCELL_TREND_SHELLS> w{}, wx{}, wy{}, wxx{}, wxy{}, wyy{};
        double n = 0;
        for (size_t j = 0; j < rows.size(); j += stride) {
            const auto &r = rows[j];
            const double x = x_of(r, e);
            w[r.shell] += r.w; wx[r.shell] += r.w * x; wy[r.shell] += r.w * r.y;
            wxx[r.shell] += r.w * x * x; wxy[r.shell] += r.w * x * r.y; wyy[r.shell] += r.w * r.y * r.y;
            n += 1;
        }
        double vxx = 0, vxy = 0, vyy = 0, x_sum = 0, y_sum = 0, shells = 0;
        for (int sh = 0; sh < SUPERCELL_TREND_SHELLS; sh++) {
            if (!(w[sh] > 0.0))
                continue;
            vxx += wxx[sh] - wx[sh] * wx[sh] / w[sh];
            vxy += wxy[sh] - wx[sh] * wy[sh] / w[sh];
            vyy += wyy[sh] - wy[sh] * wy[sh] / w[sh];
            x_sum += wx[sh]; y_sum += wy[sh];
            shells += 1;
        }
        if (n < shells + 2 || vxx <= 0.0 || vyy <= 0.0)
            return -1.0;
        if (share) {
            const double a = vxy / vxx;
            const double resid = std::max(0.0, vyy - vxy * a) / (n - shells - 1);
            *share = a * x_sum / y_sum;
            *share_se = std::sqrt(resid / vxx) * x_sum / y_sum;
        }
        return vxy / std::sqrt(vxx * vyy);
    };
    // eps from a coarse grid over the translations within an eighth of a cell of the half point, then
    // two finer grids about the best.
    std::array<double, 3> best{};
    double best_cc = -INFINITY;
    const size_t coarse_stride = std::max<size_t>(1, rows.size() / 4000);
    for (const auto &[step, reach] : {std::pair{0.01, 0.12}, std::pair{0.002, 0.012}, std::pair{0.0005, 0.003}}) {
        const size_t stride = step == 0.01 ? coarse_stride : 1;
        const std::array<double, 3> centre = best;
        const int nstep = static_cast<int>(std::lround(reach / step));
        for (int x = -nstep; x <= nstep; x++)
            for (int y = -nstep; y <= nstep; y++)
                for (int z = -nstep; z <= nstep; z++) {
                    const std::array<double, 3> e = {centre[0] + x * step, centre[1] + y * step, centre[2] + z * step};
                    const double cc = fit_within(e, stride, nullptr, nullptr);
                    if (cc > best_cc) {
                        best_cc = cc;
                        best = e;
                    }
                }
    }
    // The share of each shell's added class that the translation modulates: 1 - B over the class's mean.
    for (int sh = 0; sh < SUPERCELL_TREND_SHELLS; sh++) {
        if (!use[sh])
            continue;
        double mean = 0, b = 0, n = 0, b_se = 0;
        if (fit(best, sh, &mean, &b, &n, &b_se) < -0.5 || !(mean > 0.0))
            continue;
        out.shells.push_back({SUPERCELL_TREND_D_A[sh], SUPERCELL_TREND_D_A[sh + 1], static_cast<int64_t>(n),
                              mean, 1.0 - b / mean, b_se / mean});
    }
    fit_within(best, 1, &out.share, &out.share_se);
    out.eps = best;
    out.tested = !out.shells.empty();
    return out;
}

namespace {
    std::string CellText(const UnitCell &c) {
        return fmt::format("{:.2f} {:.2f} {:.2f} {:.2f} {:.2f} {:.2f}", c.a, c.b, c.c, c.alpha, c.beta, c.gamma);
    }
    double PrimitiveVolume(const ProcessResult &r) {
        return std::fabs(CrystalLattice(*r.consensus_cell).CalcVolume())
               / static_cast<double>(r.space_group->operations().cen_ops.size());
    }
}

std::optional<Rugnux::DoubledCellProbe> Rugnux::ReadDoubledCellProbe(const ProcessResult &half) {
    if (cancelled_ || config_.fast_live || user_cell_ || user_fixed_sg_ || !half.supercell || !last_rotation_result_
        || !half.consensus_cell)
        return std::nullopt;
    // Two ways in. The probe measures the class against a lattice it measures too, and the rise is read
    // there (DoubledCellWorthMerging); or the sweep is too weak for the probe's frames to measure the
    // lattice at all, and the class only stands clear of the six empty ones - then the rise is read on the
    // doubled merge (DoubledCellWorthMergingWeak, MergedDoubledClassTrend).
    DoubledCellProbe probe;
    probe.on_probe = DoubledCellWorthMerging(*half.supercell);
    probe.on_merge = !probe.on_probe && DoubledCellWorthMergingWeak(*half.supercell);
    if (!probe.on_probe && !probe.on_merge)
        return std::nullopt;
    Logger logger("Rugnux");
    const auto &sc = *half.supercell;
    // Only a class that could be adopted is worth the pass: one that does not rise with resolution keeps
    // the half cell whatever the doubled merge shows, and a doubled merge of a large crystal is not free
    // (measured: an R-centred 531 A cell ran the card out of memory). Two readings of the rise: on the
    // shells where the class is Bragg intensity (DoubledCellRocks, DoubledCellRises), which decides on the
    // probe; and on its mean to a quarter of the lattice (DoubledCellMeanRises), which one pseudo-
    // translation must then explain on the doubled merge. Measured on crystals deposited in the doubled
    // cell, the rocking part can stay well below the mean (a quarter of it on one), so the second reading
    // is the one those depend on; the first is what reads a class of a few percent. Only the second
    // adopts the doubled cell: on the first alone the half cell stays the answer and the doubled cell is
    // reported, not merged - the cell is the lattice of the crystal's Bragg intensity (measured: a half-cell
    // deposition whose weak class the first reading alone took placed its model in the half cell only).
    probe.bragg = probe.on_probe && DoubledCellRocks(sc);
    probe.rises = probe.bragg ? DoubledCellRises(sc) : std::string();
    // The mean's reading takes the class as clear of its null where it is, read the same way: in three
    // shells where a single lattice reflection reads I/sigma 1.
    const bool clear_on_mean = std::ranges::count_if(sc.trend, [](const auto &sh) {
        return sh.z >= 3.0 && sh.lattice_i_over_sigma >= 1.0 && sh.resolved >= 0.5 && sh.z > 2.0 * sh.sibling_z;
    }) >= 3;
    probe.mean_rises = probe.on_probe && clear_on_mean ? DoubledCellMeanRises(sc) : std::string();
    probe.lattice_class = probe.on_probe ? DoubledCellIsLattice(sc) : std::string();
    if (sc.occupied.size() >= 2)
        logger.Info("Doubled-cell hypothesis: {} classes stand clear of their null and the first two {} - the "
                    "hypothesis is the strongest class, {} {} {}{}", sc.occupied.size(),
                    sc.closed ? "close into a group with their sum" : "do not close (their sum is empty)",
                    sc.h, sc.k, sc.l,
                    sc.closed ? "; the index-4 cell the three describe is not merged" : "");
    // A class that is Bragg intensity is read whether or not it grows with resolution: a superstructure of
    // two different molecules alternating has a class that need not grow. The rise is kept as the reading's
    // description.
    if (probe.on_probe && !probe.bragg && probe.mean_rises.empty() && probe.lattice_class.empty()) {
        logger.Info("Doubled-cell hypothesis: the half-integer class {} {} {} stands clear of the other classes but is "
                    "not Bragg intensity (rocking part {:.1f} +- {:.1f} % of the lattice's over 20-3 A, or its mean not "
                    "that part in most shells), and its mean does not grow to a quarter of the lattice's - not merged",
                    sc.h, sc.k, sc.l, sc.rock_pct, sc.rock_se_pct);
        return std::nullopt;
    }
    if (probe.bragg && probe.rises.empty())
        probe.rises = fmt::format("the added class rocks like a Bragg reflection ({:.1f} +- {:.1f} % of the lattice's "
                                  "rocking part over 20-3 A) and holds its share of the lattice with resolution",
                                  sc.rock_pct, sc.rock_se_pct);

    // The lattice the probed cell was integrated on, doubled along the class, with everything else of
    // that indexing - orientation, geometry, axis - kept, so the two merges differ by the cell alone.
    probe.doubled = *last_rotation_result_;
    const CrystalLattice prim = probe.doubled.lattice.ToPrimitive(probe.doubled.search_result.centering);
    // Classed only on what the refined metric already holds exactly: a looser search promotes a doubled
    // cell whose angle merely lies near 90 deg (measured: 88.2 deg, held to 90, and no frame indexed).
    const CrystalLattice doubled_prim = DoubledLattice(prim, {sc.h, sc.k, sc.l});
    probe.doubled.search_result = LatticeSearch(doubled_prim, 0.001, 0.05);
    probe.doubled.lattice = probe.doubled.search_result.conventional;
    // Whether an indexing scheme of this run found the doubled cell as a lattice of its own (the larger cell
    // of an axis-harmonic pair the first pass kept the smaller of): the same Niggli edges to 2 %.
    const UnitCell doubled_niggli = doubled_prim.NiggliReduce().GetUnitCell();
    probe.offered = std::ranges::any_of(harmonic_offers_, [&](const UnitCell &o) {
        std::array<double, 3> x = {o.a, o.b, o.c}, y = {doubled_niggli.a, doubled_niggli.b, doubled_niggli.c};
        std::ranges::sort(x);
        std::ranges::sort(y);
        for (int i = 0; i < 3; i++)
            if (std::abs(x[i] - y[i]) > 0.02 * y[i])
                return false;
        return true;
    });
    probe.doubled.extra_lattices.clear();
    probe.doubled.unconstrained.reset();
    probe.probed_volume_A3 = std::fabs(prim.CalcVolume());

    logger.Info("Doubled-cell hypothesis: the half-integer class {} {} {} stands clear of the other classes out "
                "to the limit, so the run integrates and merges the doubled cell as well - lattice {} ({}-centred "
                "{}) doubled to {} ({}-centred {}){}", sc.h, sc.k, sc.l,
                CellText(last_rotation_result_->lattice.GetUnitCell()), last_rotation_result_->search_result.centering,
                gemmi::crystal_system_str(last_rotation_result_->search_result.system),
                CellText(probe.doubled.lattice.GetUnitCell()), probe.doubled.search_result.centering,
                gemmi::crystal_system_str(probe.doubled.search_result.system),
                probe.offered ? "; the first pass found this doubled cell as the larger of an axis-harmonic pair" : "");
    return probe;
}

bool Rugnux::DoubledCellHeldByCentring(const DoubledCellProbe &probe, const ProcessResult &half) {
    // The probed lattice is the integration's primitive one, and the integration predicts every node of
    // the conventional cell (IndexAndRefine), so where that cell is centred the added class can be the
    // centring's absent class: the half cell's merge then holds it already, and its space-group search
    // has read it. Where that search took the class as present, the answer is in the doubled cell
    // already, and a doubled pass would merge the same reflections a second time.
    if (!half.space_group || PrimitiveVolume(half) <= 1.5 * probe.probed_volume_A3)
        return false;
    const auto &sc = *half.supercell;
    Logger("Rugnux").Info("Doubled-cell hypothesis: the half-integer class {} {} {} stands clear of the other classes, "
                          "and the half cell's own merge holds it already - its space-group search read it as present, "
                          "{} in {} - not merged again", sc.h, sc.k, sc.l, half.space_group->xhm(),
                          CellText(*half.consensus_cell));
    return true;
}

void Rugnux::DoubledCellSearchBounds(const DoubledCellProbe &probe, const std::optional<gemmi::SpaceGroup> &half_group) {
    // Where the probe has read the class before the pass - Bragg intensity that rises, or a quarter of the
    // lattice in every shell - the doubled merge's space-group search is not offered what would read the
    // class as absences. A centring whose primitive cell is the half cell's describes the cell the
    // hypothesis was made against, and its test (the absent class at most half the present one;
    // SearchSpaceGroupOptions::max_absent_present_ratio) takes any class of a few percent to nearly half
    // the lattice for absent (measured on simulated superstructures: C2 merged as F2, P21 as B21, then
    // reduced to the half cell). And a superstructure is not more symmetric than its average, the half
    // cell's merge: where that is chiral, a glide is not offered either - the class's own zones (h0l with
    // l odd for a doubled c) read as a glide's at a class of one percent (measured: C2 merged as C2/c).
    // On the mean's reading the class is not known to be Bragg intensity, and the search's reading of it
    // stays one of the refutations (class_extinguished in DecideDoubledCell).
    min_primitive_volume_A3_ = probe.ReadOnProbe() ? 1.5 * probe.probed_volume_A3 : 0.0;
    search_non_sohncke_ = !probe.ReadOnProbe() || !half_group || !half_group->is_sohncke();
}

bool DoubledPassFitsBeside(size_t n_reflections, size_t card_bytes) {
    // What the run held of the card at the peak of the two merges, measured at 135 bytes per reflection of the
    // two cells together on two sweeps (15 M and 30 M in the probed cell).
    constexpr size_t BYTES_PER_REFLECTION = 135;
    return card_bytes == 0 || 3 * n_reflections * BYTES_PER_REFLECTION <= card_bytes / 5 * 4;
}

void Rugnux::StartDoubledCellBeside(const ProcessResult &half, const std::vector<IntegrationOutcome> &outcomes) {
    auto probe = ReadDoubledCellProbe(half);
    if (!probe)
        return;
    auto beside = std::make_shared<DoubledCellBeside>();
    beside->probe = std::move(*probe);
    doubled_beside_ = beside;
    // Beside only where the two passes can run together: a card too small for a pass beside another's work
    // takes turns (GPUWorkBeside), and the image sink writes one pass's per-image file at a time
    // (ProcessFileSink::Start). Otherwise the pass runs after this one (DoubledCellHypothesis), and where the
    // probe has decided alone it does not run at all.
    if (gpu_takes_turns() || config_.image_sink || beside->probe.DecidedOnProbe())
        return;
    size_t n_reflections = 0;
    for (const auto &o : outcomes)
        n_reflections += o.Size();
    if (!DoubledPassFitsBeside(n_reflections, get_gpu_smallest_total_memory())) {
        Logger("Rugnux").Info("Doubled-cell hypothesis: the merges in the two cells do not fit the card side by side "
                              "({} reflections in the probed cell) - the doubled cell is integrated and merged after "
                              "this pass", n_reflections);
        return;
    }
    auto run = std::make_shared<Rugnux>(*this);
    run->doubled_cell_pass_ = true;
    run->doubled_beside_ = beside;
    run->force_rotation_result_ = beside->probe.doubled;
    run->output_label_ = "_doubled";
    run->keep_merged_reflections_ = true;
    // The quality guard compares a refined pass against the header pass in the same cell; this pass is
    // in another cell and is judged where the two meet instead.
    run->quality_guard_pass1_.reset();
    run->gpu_work_beside_ = true;
    run->cancelled_ = cancelled_.Own();
    // Nothing of what runs beside this pass is the copy's: the rotation-scale walk, the geometry probes.
    run->rotation_scale_check_.reset();
    run->speculative_probe_.reset();
    run->speculate_geometry_probe_ = false;
    run->lattice_arm_check_.reset();
    // As the pass run after this one (DoubledCellHypothesis), which runs once the refined passes have let go of
    // the re-run of a starved pass: it merges at the radius it integrated at.
    run->rerun_if_starved_ = false;
    beside->run = run;
    // The struct owns the copy and the thread, so the two are pointers here.
    beside->done = std::async(std::launch::async, [r = run.get(), b = beside.get()] {
        // However the copy's pass ends - thrown, or returned before its merge (a pass that stops short of
        // merging, e.g. one re-run at the fixed radius) - the half cell's pass is not to wait for a merge that
        // is not coming. SetMerged keeps the first merge it is given, so after a merge this changes nothing.
        try {
            ProcessResult res = r->RunPipeline(nullptr, /*write_output=*/true, /*geometry_prepass=*/false);
            b->SetMerged(nullptr);
            return res;
        } catch (const std::exception &e) {
            b->out_of_resources = IsResourceError(e);
            b->SetMerged(nullptr);
            throw;
        } catch (...) {
            b->SetMerged(nullptr);
            throw;
        }
    });
}

void Rugnux::JoinDoubledCellBeside() {
    if (!doubled_beside_ || doubled_cell_pass_)
        return;
    if (doubled_beside_->run) {
        doubled_beside_->run->cancelled_ = true;
        doubled_beside_->Abandon();
        doubled_beside_->done.wait();
        // The copy lets go of what the two shared: the struct's own thread must not be the one to destroy it.
        doubled_beside_->run->doubled_beside_.reset();
    }
    // Dropped, not kept: its merge was the copy's and is gone with the copy's pass, and its probe was read
    // on the superseded pass's integration.
    doubled_beside_.reset();
}

ProcessResult::DoubledCell Rugnux::DecideDoubledCell(const DoubledCellProbe &probe, const ProcessResult &half,
                                                     ProcessResult &d) {
    Logger logger("Rugnux");
    const bool on_probe = probe.on_probe, on_merge = probe.on_merge, bragg = probe.bragg, offered = probe.offered;
    const std::string &lattice_class = probe.lattice_class;
    std::string rises = probe.rises, mean_rises = probe.mean_rises;
    const auto &sc = *half.supercell;

    // What decides, with the doubled merge in hand: the added class against the lattice reflections beside
    // it (FitDoubledClassNeighbours). Along a long axis on a fine-sliced sweep the tails and rocking curves
    // of the two lattice nodes either side of a half-integer node reach it, and what they put there rocks
    // with the node's own partiality - so it passes the probe's Bragg test and rises with resolution as the
    // overlap does (measured on simulated crystals without a superstructure, 0.1 deg frames, 132 A axis).
    // It is proportional to those neighbours; a superstructure's class is not (ReadDoubledClassNeighbours).
    DoubledClassNeighbours neighbours;
    if (d.space_group)
        if (const auto parity = DoubledClassParity(*d.consensus_cell, d.consensus_centering.value_or('P'), *half.consensus_cell,
                                                   half.consensus_centering.value_or('P')))
            neighbours = FitDoubledClassNeighbours(d.merged_reflections, *d.space_group, *parity);
    std::string neighbour_table;
    for (const auto &sh : neighbours.shells)
        neighbour_table += fmt::format("\n  {:.1f}-{:.1f} A: n {}, lattice <I/sigma> {:.1f}; class {:.3f} of the lattice, "
                                       "independent of its neighbours {:.3f} +- {:.3f}, following them at {:.3f}",
                                       sh.d_low_A, sh.d_high_A, sh.n, sh.lattice_i_over_sigma, sh.excess, sh.independent,
                                       sh.independent_se, sh.slope);
    logger.Info("Doubled-cell hypothesis: the added class of the doubled merge against the mean of its nearest lattice "
                "neighbours along the doubled direction, by shell (intercept = the class where they are weak, in units "
                "of the lattice's mean; slope = the part that follows them):{}", neighbour_table);
    const DoubledClassReading reading = ReadDoubledClassNeighbours(neighbours);
    const std::string independent = reading.independent ? reading.text : std::string();
    // And the class, read on the same merge, has to grow with resolution (DoubledClassRisesOnMerge): a class
    // independent of its neighbours that holds its share at every resolution is another lattice's.
    std::vector<ProcessResult::SupercellClass::Shell> merged_trend;
    if (const auto parity = DoubledClassParity(*d.consensus_cell, d.consensus_centering.value_or('P'), *half.consensus_cell,
                                               half.consensus_centering.value_or('P')))
        merged_trend = MergedDoubledClassTrend(d.merged_reflections, *parity);
    const std::string merge_rise = DoubledClassRisesOnMerge(merged_trend);
    const ProcessResult::SupercellClass::Shell *flat_low = nullptr, *flat_high = nullptr;
    for (const auto &sh : merged_trend)
        if (sh.lattice_i_over_sigma >= 2.0) {
            if (!flat_low)
                flat_low = &sh;
            flat_high = &sh;
        }

    // Decided with both merges in hand. On the probe's arm the class's evidence was read before the pass
    // (Bragg, rising, or part of the lattice); the doubled merge is what can still refute it. On the weak-
    // sweep arm the rise is read on the doubled merge, which does not separate the class from the tails of
    // the lattice's nodes, so one pseudo-translation has to account for most of it as well
    // (FitDoubledClassTranslation): the two halves of the cell are then one content displaced.
    DoubledClassTranslation tr;
    if (!mean_rises.empty())
        tr = FitDoubledClassTranslation(d.merged_reflections, *d.consensus_cell, *half.consensus_cell,
                                        half.consensus_centering.value_or('P'), 1000, d.consensus_centering.value_or('P'));
    if (on_merge) {
        tr = FitDoubledClassTranslation(d.merged_reflections, *d.consensus_cell, *half.consensus_cell,
                                        half.consensus_centering.value_or('P'), 0, d.consensus_centering.value_or('P'));
        // The rise, read on the doubled merge as the probe would have read it.
        ProcessResult::SupercellClass merged_class = sc;
        merged_class.trend.clear();
        if (const auto parity = DoubledClassParity(*d.consensus_cell, d.consensus_centering.value_or('P'), *half.consensus_cell,
                                                   half.consensus_centering.value_or('P')))
            merged_class.trend = MergedDoubledClassTrend(d.merged_reflections, *parity);
        std::string trend;
        for (const auto &sh : merged_class.trend)
            trend += fmt::format(" {:.1f}-{:.1f} A {:.3f} ({:.1f} SE, lattice <I/sigma> {:.1f});", sh.d_low_A,
                                 sh.d_high_A, sh.excess, sh.z, sh.lattice_i_over_sigma);
        logger.Info("Doubled-cell hypothesis: the added class read on the doubled merge, against the lattice's own "
                    "mean intensity, by shell:{}", trend);
        mean_rises = DoubledCellMeanRises(merged_class);
        if (tr.tested)
            logger.Info("Doubled-cell hypothesis: over all shells one pseudo-translation, half a cell plus ({:.4f}, "
                        "{:.4f}, {:.4f}), modulates {:.2f} +- {:.2f} of the added class", tr.eps[0], tr.eps[1],
                        tr.eps[2], tr.share, tr.share_se);
    }
    const DoubledClassTranslation::Shell *weakest = nullptr;
    std::string table;
    for (const auto &sh : tr.shells) {
        table += fmt::format(" {:.1f}-{:.1f} A {:.2f} +- {:.2f};", sh.d_low_A, sh.d_high_A, sh.modulated_share,
                             sh.share_se);
        if (!weakest || sh.modulated_share < weakest->modulated_share)
            weakest = &sh;
    }
    if (tr.tested && !on_merge)
        logger.Info("Doubled-cell hypothesis: the added class {} {} {} of the doubled merge against one pseudo-"
                    "translation, half a cell plus ({:.4f}, {:.4f}, {:.4f}) - the share of it the translation "
                    "modulates, by shell:{}", tr.parity[0], tr.parity[1], tr.parity[2], tr.eps[0], tr.eps[1],
                    tr.eps[2], table);
    // On the weak-sweep arm the fit has as few reflections as such a sweep gives, too few to read every
    // shell on its own: the share over all of them is read instead, at its lower bound - two standard
    // errors down - rather than refused below a fixed count of reflections. On the probe arm it has to
    // hold in every shell. A doubled cell the indexer found in its own right needs no translation: it is
    // the larger of a pair the frame count tied on, and the class it adds decides it.
    const bool one_translation = tr.tested && (on_merge ? tr.share - 2.0 * tr.share_se >= 0.5
                                                        : weakest->modulated_share >= 0.5);
    // A superstructure cannot be more symmetric than its own average: the half cell's merge is that
    // average, so a doubled merge that reads a point group of higher order than the half cell's describes
    // something other than the crystal's superstructure (measured: a C2221 half cell whose doubled merge
    // came out centrosymmetric, Cccm, with the added class otherwise passing every test).
    const auto point_group_order = [](const ProcessResult &r) {
        return r.space_group ? r.space_group->operations().sym_ops.size() : size_t{0};
    };
    const bool symmetry_raised = point_group_order(d) > point_group_order(half);
    // The doubled merge's own space-group search can read the added class as a systematic absence and
    // give the doubled cell a centring that extinguishes it: its primitive cell is then the half cell
    // again. The merge has refused the class - on the mean's reading, the only one where its search is
    // offered such a centring.
    const bool class_extinguished = PrimitiveVolume(d) < 1.5 * PrimitiveVolume(half);
    const bool superstructure = !mean_rises.empty() && (one_translation || (!on_merge && offered));
    if (rises.empty())
        rises = mean_rises;
    const std::string rises_own = fmt::format("{}; {}; {}", rises, independent, merge_rise);
    const bool merge_read = reading.independent && !merge_rise.empty();
    const bool adopt = (superstructure || !lattice_class.empty()) && merge_read && !symmetry_raised && !class_extinguished;
    ProcessResult::DoubledCell h;
    h.adopted = adopt;
    h.rise_on_merge = on_merge;
    h.decision = adopt && !superstructure
            ? fmt::format("{}; {}", lattice_class, independent)
            : (superstructure || !lattice_class.empty()) && !reading.independent && !symmetry_raised && !class_extinguished
            ? fmt::format("the probed cell stands: {}", reading.text)
            : (superstructure || !lattice_class.empty()) && !merge_read && !symmetry_raised && !class_extinguished
            ? (flat_low && flat_high != flat_low
               ? fmt::format("the probed cell stands: the added class is independent of its lattice neighbours but holds "
                             "its share of the lattice with resolution on the doubled merge ({:.3f} at {:.0f}-{:.0f} A, "
                             "{:.3f} at {:.1f}-{:.1f} A; a superstructure's at least doubles) - a lattice beside the "
                             "crystal's whose nodes fall on the half-integer positions, or a pseudo-centring, not a "
                             "superstructure, whose two halves are alike at low resolution and not at high",
                             flat_low->excess, flat_low->d_low_A, flat_low->d_high_A, flat_high->excess,
                             flat_high->d_low_A, flat_high->d_high_A)
               : std::string("the probed cell stands: the added class's growth with resolution cannot be read on the "
                             "doubled merge - fewer than two shells measure the lattice"))
            : symmetry_raised
            ? fmt::format("the probed cell stands: the doubled merge reads {}, more symmetric than the half cell's {}, "
                          "which a superstructure of it cannot be", d.space_group->xhm(), half.space_group->xhm())
            : class_extinguished
            ? fmt::format("the probed cell stands: the doubled merge reads {}, a centring that extinguishes the added "
                          "class - its space-group search read the class as absent", d.space_group->xhm())
            : bragg && !superstructure && lattice_class.empty()
            ? fmt::format("the probed cell stands: {} - but only the added class's rocking part argues for the doubled "
                          "cell, which is written beside the answer", rises)
            : rises.empty()
            ? std::string("the probed cell stands: the added class, read on the doubled merge, does not grow with "
                          "resolution")
            : adopt && !mean_rises.empty() && on_merge
            ? fmt::format("{}; and one pseudo-translation accounts for most of it over all shells ({:.2f} +- {:.2f}, "
                          "at least half two standard errors down)", rises_own, tr.share, tr.share_se)
            : adopt && !mean_rises.empty() && one_translation
            ? fmt::format("{}; and one pseudo-translation accounts for most of it in every shell (at least {:.2f}, "
                          "at {:.1f}-{:.1f} A)", rises_own, weakest->modulated_share, weakest->d_low_A, weakest->d_high_A)
            : adopt && !mean_rises.empty()
            ? fmt::format("{}; the doubled cell is the larger of an axis-harmonic pair the first pass found, so the "
                          "added class decides it", rises_own)
            : adopt
            ? rises_own
            : !tr.tested
            ? std::string("the probed cell stands: the added class could not be read in the doubled merge")
            : on_merge
            ? fmt::format("the probed cell stands: over all shells one pseudo-translation accounts for {:.2f} +- {:.2f} "
                          "of the added class, not half of it two standard errors down", tr.share, tr.share_se)
            : fmt::format("the probed cell stands: one pseudo-translation accounts for only {:.2f} of the added class "
                          "at {:.1f}-{:.1f} A - the rest is there whatever the direction, which copies related by a "
                          "translation do not put there", weakest->modulated_share, weakest->d_low_A,
                          weakest->d_high_A);
    logger.Info("Doubled-cell hypothesis: {}", h.decision);
    return h;
}

ProcessResult Rugnux::DoubledCellHypothesis(RugnuxObserver *observer, ProcessResult half) {
    const std::shared_ptr<DoubledCellBeside> beside = std::move(doubled_beside_);
    doubled_beside_.reset();
    if (!beside)
        return half;
    Logger logger("Rugnux");
    const DoubledCellProbe &probe = beside->probe;
    ProcessResult d;
    std::optional<ProcessResult::DoubledCell> h;
    if (beside->run) {
        // Run beside this pass, and decided where the two met (ScaleMergeAndSymmetry).
        bool again = false;
        try {
            d = beside->done.get();
        } catch (const std::exception &e) {
            again = IsResourceError(e);
            if (IsFatalResourceError(e) && !again) throw;
            logger.Warning("Doubled-cell hypothesis: the pass in the doubled cell did not complete {}({})",
                           again ? "beside the probed cell's and is made again on its own " : "", e.what());
        }
        beside->run->doubled_beside_.reset();
        if (again)
            beside->run.reset();   // and what it holds of the card: the pass is made below
        else if (beside->outcome == DoubledCellBeside::Abandoned)
            return half;
        else if (!d.consensus_cell || !d.has_merge_statistics) {
            logger.Warning("Doubled-cell hypothesis: the doubled cell merged nothing - the probed cell stays the answer");
            return half;
        } else
            h = beside->verdict;
    }
    if (!beside->run) {
        // Run now, after this pass (StartDoubledCellBeside).
        if (!half.has_merge_statistics || DoubledCellHeldByCentring(probe, half))
            return half;
        const auto not_merged = [&half](const std::string &decision) {
            half.doubled_cell = ProcessResult::DoubledCell{.decision = decision};
            half.pass_decision = fmt::format("doubled-cell hypothesis not merged ({}); {}", decision, half.pass_decision);
            return std::move(half);
        };
        // A class that only rocks cannot adopt the doubled cell whatever the doubled merge reads
        // (DoubledCellProbe::DecidedOnProbe), so the pass is not run: the half cell is the answer.
        if (probe.DecidedOnProbe()) {
            const std::string decision = fmt::format("the probed cell stands: {} - but only the added class's rocking part "
                                                     "argues for the doubled cell, which is not merged", probe.rises);
            logger.Info("Doubled-cell hypothesis: {}", decision);
            return not_merged(decision);
        }
        DoubledCellSearchBounds(probe, half.space_group);
        if (observer)
            observer->OnStep("Doubled-cell hypothesis");
        output_label_ = "_doubled";
        force_rotation_result_ = probe.doubled;
        keep_merged_reflections_ = true;
        doubled_cell_pass_ = true;
        // The quality guard compares a refined pass against the header pass in the same cell; this pass is
        // in another cell and is judged here instead.
        quality_guard_pass1_.reset();
        std::string not_tested;
        try {
            d = RunPipeline(observer, /*write_output=*/true, /*geometry_prepass=*/false);
        } catch (const std::exception &e) {
            // The probed cell's result is finished and stays the answer, said to be untested - unless the pass
            // made beside it was already adopted, and only this one could finish it.
            if (IsFatalResourceError(e)
                && (!IsResourceError(e) || beside->outcome == DoubledCellBeside::DoubledCellAdopted)) throw;
            logger.Warning("Doubled-cell hypothesis: the pass in the doubled cell did not complete ({})", e.what());
            if (IsResourceError(e))
                not_tested = fmt::format("not tested, the probed cell is the answer without it: the pass in the doubled "
                                         "cell ran out of resources ({})", e.what());
        }
        force_rotation_result_.reset();
        keep_merged_reflections_ = false;
        doubled_cell_pass_ = false;
        min_primitive_volume_A3_ = 0.0;
        search_non_sohncke_ = true;
        output_label_.clear();
        if (!not_tested.empty())
            return not_merged(not_tested);
        if (!d.has_merge_statistics || !d.consensus_cell) {
            logger.Warning("Doubled-cell hypothesis: the doubled cell merged nothing - the probed cell stays the answer");
            return half;
        }
        h = DecideDoubledCell(probe, half, d);
    }
    d.merged_reflections.clear();
    d.pass_number = d.pass_count = half.pass_count + 1;
    half.pass_count = d.pass_count;

    // The answer's outputs are the ones under the plain prefix and the other cell's beside them, at
    // <prefix>_halfcell where the doubled cell is adopted and at <prefix>_doubled where it is not.
    ProcessResult &answer = h->adopted ? d : half;
    const ProcessResult &other = h->adopted ? half : d;
    h->other_suffix = h->adopted ? "_halfcell" : "_doubled";
    h->other_outputs = other.outputs;
    h->other_cell = *other.consensus_cell;
    h->other_space_group = other.space_group ? other.space_group->xhm() : std::string();
    h->other_d_min_A = other.merge_statistics.overall.d_min;
    h->other_cc_half = other.merge_statistics.overall.cc_half;
    if (other.model_validation)
        h->other_r_free = other.model_validation->r_free;
    answer.doubled_cell = h;
    // The answer's report describes the probe of the probed cell, which is what the decision read.
    answer.supercell = half.supercell;
    answer.pass_decision = fmt::format("doubled-cell hypothesis merged ({}); {}", h->decision, half.pass_decision);
    return answer;
}
