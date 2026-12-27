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
#include "../image_analysis/geom_refinement/XtalOptimizer.h"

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
#include "RugnuxFirstPass.h"

// The steps of the first pass that may replace the standing lattice: the rescues, asked where it
// indexes too little, and the hypotheses, asked of every run. FirstPassRotationIndexing gives their
// order.

using namespace rugnux_internal;

// Rotation-axis SIGN rescue. The sign is a convention the input cannot settle: a PILATUS
// miniCBF header carries only "Oscillation_axis omega" and no direction at all, and facilities
// disagree about the sign of the NXmx vector (measured across ten of them: most want the
// stored [-1,0,0], APS 19-ID and SPring-8 BL41XU want the opposite). Nothing downstream can
// repair it either - the default spindle fit refines the axis DIRECTION by fractions of a
// degree and cannot flip it, that being a discrete change.
//
// It is, however, decidable from the data: the wrong sign does not index at all. Measured on
// one dataset by changing nothing but the sign: 100% of frames indexed one way, 0 of 60 the
// other. So try the other sign and keep whichever indexes more frames - the same
// validation-frame count the scheme choice above already uses, so no new metric and no new
// threshold. Runs before the long-axis hypothesis: with the sign wrong every candidate lattice is
// wrong, and the coarse pass below would spend itself on a mis-signed cloud.
//
// Only after a poor pass, so a correctly-signed file costs nothing; and spot finding is not
auto Rugnux::FirstPassRun::AxisSignRescue(FirstPass best) -> FirstPass {
    NearTieGate("axis-sign rescue gate", "standing pass", best.score, 0.5 * static_cast<double>(validation.size()));
    if (!rx.cancelled_ && best.score < 0.5 * static_cast<double>(validation.size())) {
        if (const auto gon = rx.experiment_.GetGoniometer(); gon.has_value() && gon->IsScanning()) {
            GoniometerAxis flipped = *gon;
            flipped.Axis(-gon->GetAxis());
            rx.experiment_.Goniometer(flipped);
            FirstPass alt = PickBest(*indexer_pool, *indexer);
            if (alt.result.has_value())
                NearTieFrames("axis sign", "opposite sign", alt.score, "file's sign", best.score);
            // More frames is not enough on its own while both counts sit at the floor: 1/60 against
            // 0/60 is noise, and adopting it puts every rescue below on the wrong sign (measured: a
            // run whose file sign, kept, went on to index found nothing once flipped on 1/60). So
            // the flipped lattice must also beat chance on the pooled spots - the test the run puts
            // its final lattice to - which a sparse pattern at the right sign passes on few frames
            // (2/60 frames, 89% of the validation spots against 0% by chance).
            // A file's sign that found no lattice counts as 0 frames: no answer is not a count the
            // opposite sign can beat with another 0.
            const bool more_frames = alt.result.has_value() && alt.score > std::max(best.score, 0);
            const bool alt_real = more_frames && ValidationEvidenceBeatsChance(MeasurePooled(*indexer, *alt.result));
            // An axis given on the command line is the user's: reported, never turned round.
            if (alt_real && rx.config_.rotation_axis_given) {
                const Coord a = gon->GetAxis();
                logger.Warning("Rotation axis sign: validation frames indexed at the axis given with --rotation-axis "
                               "{:.4f},{:.4f},{:.4f} {}, at the opposite sign {} - the frames say the sample turned "
                               "the other way; the given axis is kept", a.x + 0.0f, a.y + 0.0f, a.z + 0.0f,
                               Frames(best.score), Frames(alt.score));
                rx.experiment_.Goniometer(*gon);
            } else if (alt_real) {
                logger.Info("Rotation axis sign: validation frames indexed at the file's axis {}, at the "
                            "opposite sign {} - adopting the opposite sign for this run",
                            Frames(best.score), Frames(alt.score));
                best = alt;
            } else {
                if (more_frames)
                    logger.Info("Rotation axis sign: validation frames indexed at the opposite sign {}, at "
                                "the file's axis {}, but its lattice does not beat chance on the pooled "
                                "spots - the file's sign is kept",
                                Frames(alt.score), Frames(best.score));
                rx.experiment_.Goniometer(*gon);   // the file was right; put it back
            }
        }
    }
    return best;
}

// An axis given with --rotation-axis is the user's and closes the question; --oscillation alone leaves it open.
bool Rugnux::FirstPassRun::AxisOpen() const {
    return !rx.config_.rotation_axis_given && !rx.rotation_axis_decided_
           && (dataset->rotation_axis_unstated || !dataset->other_turning_axes.empty());
}

// The rotation axis as a hypothesis the frames decide, where the file leaves it open: the sign rescue above,
// widened from the two senses of one axis to every axis the file may have meant, and scored as it is - on the
// validation frames, then on the pooled spots above what a wrong spindle angle puts on the lattice. Asked once
// a run (rotation_axis_decided_); its later passes take the sign rescue.
//
// Several axes turning (JFJochReaderDataset::other_turning_axes): beamline software has filled parked axes with
// ramps of their own, finer and coarser than the scan, and parked axes record read-back jitter and drift, so
// no rule on the header picks the scan. The run starts about the first, and where that indexes poorly (the
// sign rescue's gate, so a file whose first axis is the scan costs nothing) every other axis in both senses
// and the first in the opposite sense are indexed. The one indexing the most frames is adopted where it
// beats the standing pass as the sign rescue's opposite sign has to. Another axis turns by other angles than
// the run was started on - the first part of the sweep, a sub-range's shift, the restore between passes all
// read them - so the run starts again about it (Rugnux::Run).
//
// A turn the file states no axis for (rotation_axis_unstated: an electron microscope stage's tilt): every
// direction in the detector plane AXIS_GRID_STEP_DEG apart, both senses being on the circle, always. The
// indexer refines the direction within a basin measured at +-20 deg or wider about each, so the grid lands in
// the right one. The grid point's error stays in the cell of the lattice found at it, so the lattice is
// indexed once more about the refined axis, and that is kept unless it indexes fewer frames beyond noise.
auto Rugnux::FirstPassRun::AxisHypotheses(FirstPass best) -> FirstPass {
    struct Hypothesis {
        std::string name;
        GoniometerAxis axis;   // as the run reads it
        GoniometerAxis file_axis;   // as the file gives it, in the sense tried
        FirstPass pass;
        PooledEvidence evidence;
    };
    rx.rotation_axis_decided_ = true;
    const GoniometerAxis standing = *rx.experiment_.GetGoniometer();
    const auto describe = [&](const Hypothesis &h) {
        const Coord a = h.axis.GetAxis();
        return fmt::format("{} ({:.4f} {:.4f} {:.4f}, {:.4f} deg per image): validation frames {}, pooled spots "
                           "{}/{} ({} by chance)", h.name, a.x, a.y, a.z, h.axis.GetIncrement_deg(),
                           Frames(h.pass.score), h.evidence.on_lattice, h.evidence.spots, h.evidence.by_chance);
    };
    const auto score = [&](Hypothesis h) {
        rx.experiment_.Goniometer(h.axis);
        h.pass = PickBest(*indexer_pool, *indexer);
        if (h.pass.result.has_value())
            h.evidence = MeasurePooled(*indexer, *h.pass.result);
        logger.Info("Rotation axis hypothesis {}", describe(h));
        return h;
    };
    const auto ahead = [](const Hypothesis &a, const Hypothesis &b) {
        return std::make_pair(a.pass.score, a.evidence.on_lattice - a.evidence.by_chance)
               > std::make_pair(b.pass.score, b.evidence.on_lattice - b.evidence.by_chance);
    };

    if (!dataset->rotation_axis_unstated) {
        const double gate = 0.5 * static_cast<double>(validation.size());
        NearTieGate("axis hypotheses gate", "standing pass", best.score, gate);
        if (rx.cancelled_ || best.score >= gate)
            return best;
        // A file axis as the run reads it: the rotation scale asked for, and the shift of a sub-range or stride
        // (Rugnux constructor and RunPipeline)
        const auto as_run = [&](GoniometerAxis g) {
            if (rx.config_.rotation_scale)
                g = ScaleRotation(g, *rx.config_.rotation_scale);
            if (start_image != 0 || rx.config_.stride != 1) {
                const float incr = g.GetIncrement_deg();
                GoniometerAxis shifted(g.GetName(), g.GetStart_deg() + incr * static_cast<float>(start_image),
                                       incr * static_cast<float>(rx.config_.stride), g.GetAxis(), g.GetHelicalStep());
                shifted.ScreeningWedge(g.GetScreeningWedge().value_or(incr));
                g = shifted;
            }
            return g;
        };
        std::vector<Hypothesis> candidates;
        const GoniometerAxis file_first = *rx.FileGoniometer();
        candidates.push_back({standing.GetName() + " in the opposite sense",
                              GoniometerAxis(standing).Axis(-standing.GetAxis()),
                              GoniometerAxis(file_first).Axis(-standing.GetAxis()), {}, {}});
        for (const auto &file_axis: dataset->other_turning_axes)
            for (const float sense: {1.0f, -1.0f}) {
                const GoniometerAxis f = GoniometerAxis(file_axis).Axis(sense * file_axis.GetAxis());
                candidates.push_back({file_axis.GetName() + (sense > 0 ? "" : " in the opposite sense"), as_run(f),
                                      f, {}, {}});
            }
        std::optional<Hypothesis> win;
        for (auto &c: candidates) {
            if (rx.cancelled_)
                break;
            Hypothesis h = score(std::move(c));
            if (!win || ahead(h, *win))
                win = std::move(h);
        }
        // As the sign rescue: more frames than the standing pass, and a lattice that beats chance
        if (win && win->pass.result.has_value() && win->pass.score > std::max(best.score, 0)
            && ValidationEvidenceBeatsChance(win->evidence)) {
            logger.Warning("The rotation axis is taken from the frames: {} indexes {} validation frames, {} (the "
                           "file's first turning axis) {}", win->name, Frames(win->pass.score), standing.GetName(),
                           Frames(best.score));
            if (win->axis.GetIncrement_deg() != standing.GetIncrement_deg()
                || win->axis.GetStart_deg() != standing.GetStart_deg())
                throw RotationAxisAdopted{win->file_axis};
            rx.experiment_.Goniometer(win->axis);
            return win->pass;
        }
        rx.experiment_.Goniometer(standing);
        return best;
    }

    Hypothesis win{"in the detector plane at 0 deg", standing, standing, best,
                   best.result.has_value() ? MeasurePooled(*indexer, *best.result) : PooledEvidence{}};
    logger.Info("Rotation axis hypothesis {}", describe(win));
    const Coord a0 = standing.GetAxis();
    for (int d = AXIS_GRID_STEP_DEG; d < 360 && !rx.cancelled_; d += AXIS_GRID_STEP_DEG) {
        const double t = d * PI / 180.0;
        const Coord a(static_cast<float>(a0.x * std::cos(t) - a0.y * std::sin(t)),
                      static_cast<float>(a0.x * std::sin(t) + a0.y * std::cos(t)), a0.z);
        Hypothesis h = score({fmt::format("in the detector plane at {} deg", d), GoniometerAxis(standing).Axis(a),
                              standing, {}, {}});
        if (ahead(h, win))
            win = std::move(h);
    }
    rx.experiment_.Goniometer(win.axis);
    best = win.pass;
    if (win.pass.result.has_value() && win.pass.result->axis.has_value() && !rx.cancelled_) {
        Hypothesis refined = score({"refined from the best " + win.name,
                                    GoniometerAxis(standing).Axis(win.pass.result->axis->GetAxis()), standing, {}, {}});
        const bool near_tie = NearTieFrames("rotation axis re-index", "refined axis", refined.pass.score,
                                            "grid axis", win.pass.score);
        if (refined.pass.result.has_value() && (refined.pass.score >= win.pass.score || near_tie)) {
            win = std::move(refined);
            best = win.pass;
        } else
            rx.experiment_.Goniometer(win.axis);
    }
    const Coord a = win.axis.GetAxis();
    logger.Warning("The file states no rotation axis: the frames index best about ({:.4f}, {:.4f}, {:.4f}), "
                   "{} validation frames", a.x, a.y, a.z, Frames(win.pass.score));
    return best;
}

// The step given with --oscillation, where the file states another: the file's is indexed as the opposite sign is
// above, where the given step leaves validation frames unindexed, and the run warns where the frames prefer it. The
// given step stays: it is the user's (ProcessConfig::file_oscillation_deg).
void Rugnux::FirstPassRun::StepCheck(const FirstPass &best) {
    const auto gon = rx.experiment_.GetGoniometer();
    if (rx.cancelled_ || !rx.config_.file_oscillation_deg || !gon || !gon->IsScanning()
        || best.score >= static_cast<int>(validation.size()))
        return;
    const float given = std::fabs(gon->GetIncrement_deg());
    rx.experiment_.Goniometer(ScaleRotation(*gon, *rx.config_.file_oscillation_deg / given));
    const FirstPass alt = PickBest(*indexer_pool, *indexer);
    rx.experiment_.Goniometer(*gon);
    if (alt.result.has_value() && alt.score > std::max(best.score, 0)
        && ValidationEvidenceBeatsChance(MeasurePooled(*indexer, *alt.result)))
        logger.Warning("Rotation step: validation frames indexed at the {:.4f} deg per image given with --oscillation "
                       "{}, at the file's {:.4f} deg {} - the frames say the file's step is right; the given step is "
                       "kept", given, Frames(best.score), *rx.config_.file_oscillation_deg, Frames(alt.score));
}

// The parts of the long-axis hypothesis below, shared with the searches started ahead of it (long_axis_spec).
auto Rugnux::FirstPassRun::LongAxisBound() const -> LongAxisReach {
    LongAxisReach r;
    r.width_px = rx.spot_width_r80_px_.value_or(rx.experiment_.GetBraggIntegrationSettings().GetR1());
    r.resolvable_A = ResolvableAxisLength_A(rx.experiment_.GetDetectorDistance_mm(), rx.experiment_.GetWavelength_A(),
                                            rx.experiment_.GetPixelSize_mm(), r.width_px);
    r.bound_A = std::min(r.resolvable_A, IndexingSettings::fft_max_unit_cell_limit_A);
    return r;
}

IndexingSettings Rugnux::FirstPassRun::LongAxisCoarseSettings(float bound_A) const {
    auto settings = rx.experiment_.GetIndexingSettings();
    settings.FFT_HighResolution_A(3.5f);
    settings.FFT_MaxUnitCell_A(bound_A);
    settings.IndexingThreads(rx.FirstPassIndexerThreads());
    settings.RefineThreads(std::clamp(rx.config_.nthreads / 2, 1, MAX_REFINE_THREADS));
    return settings;
}

IndexingSettings Rugnux::FirstPassRun::LongAxisReindexSettings(const DiffractionExperiment &x) const {
    auto settings = x.GetIndexingSettings();
    settings.IndexingThreads(rx.FirstPassIndexerThreads());
    settings.RefineThreads(std::clamp(rx.config_.nthreads / 2, 1, MAX_REFINE_THREADS));
    RaiseFFTBoundForKnownCell(settings, x);
    return settings;
}

std::vector<UnitCell> Rugnux::FirstPassRun::LongAxisOffers(const SchemeIndexers &ris, const FirstPass &standing) {
    std::vector<RotationIndexerResult> offered;
    for (auto &ri : ris) {
        auto r = ri->GetLattice();
        if (!r.has_value() || (standing.result && SameLattice(*r, *standing.result))
            || std::ranges::any_of(offered, [&](const auto &o) { return SameLattice(*r, o); }))
            continue;
        offered.push_back(std::move(*r));
    }
    std::vector<UnitCell> cells;
    for (const auto &o : offered)
        cells.push_back(o.lattice.GetUnitCell());
    return cells;
}

// One search of long_axis_spec, on its own copy of the experiment, in a pool of its own or in the run's.
void Rugnux::FirstPassRun::StartLongAxisSearch(std::unique_ptr<DiffractionExperiment> x,
                                               const IndexingSettings &settings, bool own_pool) {
    auto &s = long_axis_spec.emplace_back();
    s.experiment = std::move(x);
    if (own_pool)
        s.own_pool = std::make_unique<IndexerThreadPool>(settings, IndexerConstruction::OnFirstUse,
                                                         rx.gpu_work_beside_);
    s.ris = FeedSchemes(own_pool ? *s.own_pool : *indexer_pool, s.experiment.get());
    std::vector<RotationIndexer *> ris;
    for (const auto &ri : s.ris)
        ris.push_back(ri.get());
    // One after the other, as the hypothesis asks them, each handing its card memory back when done: no more
    // wide indexers on a card at once than the hypothesis itself would build.
    const std::shared_future<void> before =
            long_axis_spec.size() > 1 ? long_axis_spec[long_axis_spec.size() - 2].done : std::shared_future<void>();
    IndexerThreadPool *pool = s.own_pool.get();
    s.done = std::async(std::launch::async, [ris, before, pool, route = Logger::ThreadRoute()] {
        const ScopedLogRoute log_route(route);
        if (before.valid())
            before.wait();
        RunIndexing(ris);
        if (pool != nullptr)
            pool->ReleaseIndexers();
    }).share();
}

void Rugnux::FirstPassRun::StartLongAxisCoarse() {
    if (rx.cancelled_ || rx.experiment_.GetUnitCell().has_value())
        return;
    const LongAxisReach reach = LongAxisBound();
    if (!(reach.bound_A > indexing_bound_A))
        return;
    long_axis_spec_key = rx.ExperimentKey();
    StartLongAxisSearch(std::make_unique<DiffractionExperiment>(rx.experiment_),
                        LongAxisCoarseSettings(reach.bound_A), true);
}

void Rugnux::FirstPassRun::StartLongAxisReindex(const FirstPass &standing) {
    if (long_axis_spec.empty())
        return;
    // A search that failed leaves no memo; the hypothesis then meets the failure itself.
    long_axis_spec.front().done.wait();
    const bool same_run = long_axis_spec_key == rx.ExperimentKey();
    const std::vector<UnitCell> offered = same_run ? LongAxisOffers(long_axis_spec.front().ris, standing)
                                                   : std::vector<UnitCell>{};
    long_axis_spec.clear();
    for (const auto &cell : offered) {
        if (rx.cancelled_)
            break;
        auto x = std::make_unique<DiffractionExperiment>(rx.experiment_);
        x->SetUnitCell(cell);
        const IndexingSettings settings = LongAxisReindexSettings(*x);
        StartLongAxisSearch(std::move(x), settings, settings.GetFFT_MaxUnitCell_A() > indexing_bound_A);
    }
}

void Rugnux::FirstPassRun::JoinLongAxisSpeculation() {
    for (auto &s : long_axis_spec)
        s.done.wait();
    long_axis_spec.clear();
}

// Long-axis hypothesis. The standard search reaches fft_max_unit_cell_A (500 A), and DeAlias unfolds
// rows up to twice that, so a longer axis is not a candidate at all: it comes back as a sub-multiple,
// or as a folded row that unfolds to the wrong length, and the cell built on it puts only a minority
// of the spots on itself (seen on a hexagonal crystal with a ~1000 A c axis). Nor does the frame count
// betray it: a wrong cell along a fine axis still indexes most frames. So this is asked of every run whose detector can separate the rows of an
// axis longer than the standard bound - a question about the geometry, decided before any lattice is
// seen - and not after a poor pass only.
//
// A second, coarse search with the bound widened to that length (up to the indexer's own limit) offers
// its lattices; each is RE-INDEXED at full resolution constrained by its cell, as a reference (the -C
// path), which drops collapsed and supercell candidates and refines an accurate global lattice, and is
// then counted on the pooled validation spots beyond chance - the arbiter the run uses everywhere else
// (LongAxisChoice). Not on the frame count and not on the axis length: on a large-cell orthorhombic
// crystal the coarse lattice with the longest axis was a ~4x-volume triclinic cell that indexed nearly
// every frame, and the true cell beside it put about twice the share of the spots on itself.
//
// The coarse 3.5 A histogram pays for the wider bound: the transform's length is
// 4*pi*max_length/high_resolution, so 3.5 A at 1200 A costs 1.4x the standard 2 A at 500 A. The
// resolution only sizes the histogram - it does not filter which spots go into it. Measured, coarsening
// does not make the long axis easier to pick out (the true axis fell from rank 1996 to 16361 of 16384
// directions on one crystal), which is why the coarse cell is only the reference for the re-index and
// is not itself scored.
//
// Not when a cell was given: the standard pass was already sized for it (RaiseFFTBoundForKnownCell).
auto Rugnux::FirstPassRun::LongAxisHypothesis(FirstPass standing) -> FirstPass {
    JoinLongAxisSpeculation();
    if (rx.cancelled_ || rx.experiment_.GetUnitCell().has_value())
        return standing;
    const auto start = std::chrono::steady_clock::now();
    const LongAxisReach reach = LongAxisBound();
    const float width_px = reach.width_px, resolvable_A = reach.resolvable_A, bound_A = reach.bound_A;
    if (!(bound_A > indexing_bound_A)) {
        logger.Info("Long-axis hypothesis: not asked - at {:.0f} mm, {:.4f} A and {:.0f} um pixels the rows of an "
                    "axis are separated up to {:.0f} A for {:.2f} px spots, within the {:.0f} A the standard "
                    "search covers", rx.experiment_.GetDetectorDistance_mm(), rx.experiment_.GetWavelength_A(),
                    1000.0f * rx.experiment_.GetPixelSize_mm(), resolvable_A, width_px, indexing_bound_A);
        return standing;
    }
    std::vector<UnitCell> offered;
    {
        IndexerThreadPool coarse_pool(LongAxisCoarseSettings(bound_A), IndexerConstruction::OnFirstUse,
                                      rx.gpu_work_beside_);
        const SchemeIndexers cris = FeedSchemes(coarse_pool);
        RunIndexing(cris);
        offered = LongAxisOffers(cris, standing);
    }

    const auto uc_text = [](const UnitCell &uc) {
        return fmt::format("{:.1f} {:.1f} {:.1f} {:.1f} {:.1f} {:.1f}", uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma);
    };
    const auto cell_text = [&](const RotationIndexerResult &r) { return uc_text(r.lattice.GetUnitCell()); };
    const auto share = [](const PooledEvidence &e) {
        return fmt::format("{}/{} pooled spots ({} by chance)", e.on_lattice, e.spots, e.by_chance);
    };
    PooledEvidence at_standing;
    if (standing.result)
        at_standing = MeasurePooled(*indexer, *standing.result);
    std::vector<FirstPass> constrained;
    std::vector<LongAxisCandidate> candidates;
    std::string counts;
    for (const auto &coarse : offered) {
        if (rx.cancelled_)
            break;
        // The re-index must be able to REPRESENT the cell the coarse pass offered; the standard pool was
        // sized at the default bound. CountIndexed forces the lattice and never touches the pool, so the
        // run's IndexAndRefine is reused and only the FFT needs the wider one.
        rx.experiment_.SetUnitCell(coarse);
        const auto wide_settings = LongAxisReindexSettings(rx.experiment_);
        FirstPass c;
        if (wide_settings.GetFFT_MaxUnitCell_A() > indexing_bound_A) {
            IndexerThreadPool wide_pool(wide_settings, IndexerConstruction::OnFirstUse, rx.gpu_work_beside_);
            c = PickBest(wide_pool, *indexer);
        } else {
            c = PickBest(*indexer_pool, *indexer);
        }
        rx.experiment_.SetUnitCell(std::nullopt);   // leave the space-group / cell determination de-novo
        counts += fmt::format("; coarse {}", uc_text(coarse));
        if (!c.result.has_value()) {
            counts += " re-indexes to nothing";
            continue;
        }
        if ((standing.result && SameLattice(*c.result, *standing.result))
            || std::ranges::any_of(constrained, [&](const FirstPass &o) { return SameLattice(*c.result, *o.result); })) {
            counts += " re-indexes to a lattice already counted";
            continue;
        }
        LongAxisCandidate cand;
        cand.evidence = MeasurePooled(*indexer, *c.result);
        const auto prim = [](const RotationIndexerResult &r) { return r.lattice.ToPrimitive(r.search_result.centering); };
        cand.superlattice_of_standing = standing.result && IsSuperLattice(prim(*c.result), prim(*standing.result));
        counts += fmt::format(" re-indexes to {} ({}), {}{}", cell_text(*c.result), Frames(c.score),
                              share(cand.evidence),
                              cand.superlattice_of_standing ? ", a superlattice of the standing cell" : "");
        c.name += " (long-axis)";
        constrained.push_back(std::move(c));
        candidates.push_back(cand);
    }

    std::optional<size_t> choice = LongAxisChoice(at_standing, candidates);
    // The near tie is decided again on all the frames, as the sub-lattice hypothesis does.
    if (choice && standing.result
        && NearTiePooled("long-axis hypothesis", "standing cell", at_standing, "long-axis cell",
                         candidates[*choice].evidence)
        && DecideLate()) {
        const bool early = true;
        const std::vector<int> all = AllValidationFrames();
        const PooledEvidence standing_all = MeasurePooled(*indexer, *standing.result, all);
        LongAxisCandidate cand_all = candidates[*choice];
        cand_all.evidence = MeasurePooled(*indexer, *constrained[*choice].result, all);
        const bool late = LongAxisChoice(standing_all, {cand_all}).has_value();
        LogDecidedLate("long-axis hypothesis", "the pooled spots counted again on all the frames", early, late);
        if (!late)
            choice.reset();
    }
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    logger.Info("Long-axis hypothesis: rows separated up to {:.0f} A ({:.2f} px spots), so the coarse search reached "
                "{:.0f} A and offered {} lattice(s) other than the standing one{}; the standing cell puts {} on "
                "itself - {}; {:.2f} s",
                resolvable_A, width_px, bound_A, offered.size(), counts,
                standing.result ? share(at_standing) : std::string("no lattice"),
                choice ? "adopting " + cell_text(*constrained[*choice].result) : std::string("keeping the standing cell"),
                seconds);
    if (choice)
        return std::move(constrained[*choice]);
    return standing;
}

// The background centre, tried as a SECOND FIRST PASS.
//
// The estimate itself is free - it is read off the projection --detect-beam-stop has already
// built - and a first pass re-uses the spots it has already found, so indexing the run a
// second time at the measured centre costs about one more first pass.
// That buys the comparison an on-failure search structurally cannot make: a centre wrong
// ALONG the spindle does not fail. It keeps 96-100 % of frames indexed and quietly returns a
// 2x, 3x or sqrt(3) axis harmonic, so no failure trigger ever fires on it. Indexing both
// centres and comparing the two ANSWERS is what can see it.
//
// What must NOT arbitrate the two is the frame count. Acceptance is a fractional-Miller test,
// so a cell twice as long has to place every spot twice as accurately to score the same:
// measured on real data, two centres 0.12 px apart gave the deposited cell at 99.23 % and a
// halved axis at 100.00 %, and the WRONG answer indexed better. A rule of the form "take the
// centre that indexes more" would therefore pick wrong in exactly the case this comparison
// exists for. So only what needs no arbiter is decided here:
//
//   * the file's centre does not index a majority -> nothing defends it, so try the measured
//     one (and the axis sign with it, see below). A run that indexes nothing has nothing to
//     lose; where the measured one is no better, the file's centre is put back;
//   * the file's centre indexes and the two agree on the lattice -> keep the file's centre and
//     say they agree. This is the overwhelming majority, and saying it is worth the pass: it
//     is a free statement that the header is good enough for this crystal;
//   * they index and disagree -> say so, with both cells and their primitive-volume ratio.
//     Which of an integer-related pair is real is not decided on the frame counts, for the
//     reason above; it is decided, in ONE direction only, on the pooled spots - see the
//     branch itself. Naming the disagreement is useful even where nothing is decided.
//
// Where the file's centre indexes nothing and the measured one does not either, the axis-sign
// question is asked AGAIN at the measured centre before giving up. The two unknowns are
// discrete and coupled, and the rescue above asked its question at a centre that may be 73 px
// wrong: on the two depositions here whose header is the geometric centre of the detector,
// each error hides the other, both runs sit at 0/60 until both are moved, and moving both
// takes them to 60/60 on the deposited lattice. Asking the pair costs one more first pass on
// a run that has already failed twice.
auto Rugnux::FirstPassRun::BeamCentreCheck(FirstPass best, bool &long_axis_asked) -> FirstPass {
    rx.JoinBeamCenterCapture();
    if (rx.cancelled_ || !rx.config_.beam_center_check || !rx.background_center_)
        return best;
    // Consumed, not re-read: a two-pass rotation run comes back through here with the geometry
    // the first pass post-refined, and a pre-scan estimate of the FILE's centre says nothing
    // about that one. The pre-scan does not re-measure it either - by then the beam-stop shadow
    // is already in the mask, so the projection is not rebuilt.
    const BeamCenterEstimate measured = *rx.background_center_;
    rx.background_center_.reset();
    const float header_x = rx.experiment_.GetBeamX_pxl(), header_y = rx.experiment_.GetBeamY_pxl();
    const float measured_x = measured.beam_x_pxl;
    const float measured_y = measured.beam_y_pxl;
    const float moved = std::hypot(measured_x - header_x, measured_y - header_y);
    const Centres c{measured, header_x, header_y, measured_x, measured_y, moved};
    // No gate on how significant the move is. It is tempting to skip the second pass when the
    // two centres are within the fit's own noise - it would save it on a quarter of the runs
    // here - but that is deciding at a threshold before the evidence is in, and the evidence
    // is cheap. It would also gate away exactly the case worth asking about: measured on real
    // data, a 0.12 px change of centre is the whole difference between the deposited cell and
    // a halved axis, and 0.12 px is well inside the sigma of any fit that could gate it.
    const int majority = static_cast<int>(validation.size()) / 2;
    TryBeamCenter(measured_x, measured_y);
    FirstPass alt = IndexAtMeasuredCentre();
    const bool header_indexes = best.result.has_value() && best.score > majority;
    const bool measured_indexes = alt.result.has_value() && alt.score > majority;
    NearTieGate("beam-centre majority gate", "file centre", best.score, majority);
    NearTieGate("beam-centre majority gate", "measured centre", alt.score, majority);
    if (!header_indexes)
        return CentreWhenFileFails(std::move(best), std::move(alt), c, long_axis_asked);
    RestoreBeamCenter(header_x, header_y);
    if (measured_indexes)
        return CentreWhenBothIndex(std::move(best), alt, c);
    logger.Info("Beam centre check: the measured centre ({:.2f},{:.2f}) indexes "
                "{} validation frames against the file's {} - the file's "
                "centre stands", measured_x, measured_y, Frames(alt.score), Frames(best.score));
    return best;
}

// The first pass at the measured centre: the speculative one started beside the file centre's
// (StartCentreSpeculation) where it read what the run has here, otherwise run here.
auto Rugnux::FirstPassRun::IndexAtMeasuredCentre() -> FirstPass {
    FirstPass alt;
    if (centre_spec)
        centre_spec->done.get();
    if (centre_spec && centre_spec->experiment_key == rx.ExperimentKey()
        && centre_spec->key == rx.SpotFindingKey(*spot_mapping)
        && centre_spec->spots_per_image == first_pass_spots_per_image) {
        // What PickBest would have found and fed here: hand the spots to the run's cache and
        // its memo as PrefetchSpots does, and score the schemes on the run's own indexer.
        spot_cache = centre_spec->spots;
        {
            std::lock_guard lock(rx.first_pass_spots_->m);
            auto &entries = rx.first_pass_spots_->entries;
            if (std::none_of(entries.begin(), entries.end(),
                             [&](const auto &e) { return e.first == centre_spec->key; })) {
                if (entries.size() == MAX_SPOT_KEYS)
                    entries.erase(entries.begin());
                entries.emplace_back(centre_spec->key, centre_spec->spots);
            }
        }
        alt = ScoreSchemes(centre_spec->ris, *indexer);
    } else
        alt = PickBest(*indexer_pool, *indexer);
    centre_spec.reset();
    return alt;
}

// The file's centre does not index a majority.
auto Rugnux::FirstPassRun::CentreWhenFileFails(FirstPass best, FirstPass alt, const Centres &c,
                                               bool &long_axis_asked) -> FirstPass {
    const float header_x = c.header_x, header_y = c.header_y;
    const float measured_x = c.measured_x, measured_y = c.measured_y;
    const float moved = c.moved;
    const int majority = static_cast<int>(validation.size()) / 2;
    bool measured_indexes = alt.result.has_value() && alt.score > majority;
    // Nothing defends the file's centre: the data do not index at it, and the
    // background says it is `moved` px away. So try the measured one, and if that
    // does not index either, ask the AXIS-SIGN question again there. The two unknowns
    // are discrete and coupled, and the sign rescue above asked its question at a
    // centre that may itself be wrong - each error hides the other, and only moving
    // both reveals anything.
    bool joint = false;
    const auto gonio = rx.experiment_.GetGoniometer();
    if (!measured_indexes && gonio.has_value() && gonio->IsScanning() && !rx.config_.rotation_axis_given) {
        GoniometerAxis flipped = *gonio;
        flipped.Axis(-gonio->GetAxis());
        rx.experiment_.Goniometer(flipped);
        const FirstPass both = PickBest(*indexer_pool, *indexer);
        if (both.result.has_value() && both.score > majority) {
            logger.Warning("Beam centre from the background: the file's centre "
                           "({:.2f},{:.2f}) indexes {} validation frames and the "
                           "measured ({:.2f},{:.2f}) {}, but the measured centre "
                           "WITH the opposite rotation-axis sign indexes {}. The "
                           "file has both wrong, and neither shows while the other "
                           "stands; the run takes the measured centre and the opposite "
                           "sign", header_x, header_y, Frames(best.score), measured_x, measured_y,
                           Frames(alt.score), Frames(both.score));
            alt = both;
            measured_indexes = true;
            joint = true;
        } else {
            rx.experiment_.Goniometer(*gonio);
        }
    }
    // Third coupled unknown: how DEEP the pass reads. A centre 170 px out and a spot
    // list too deep to index at ANY centre hide each other exactly as the centre and
    // the axis sign do - the measured centre is right, and it is thrown away because
    // the full list indexes nothing there either. Measured on one such crystal: the
    // file's centre indexed 1/60 and the measured one 0/60, so the file's was kept and
    // the run died; with the ladder's lean seed the measured centre indexes 60/60, and
    // the run then indexes every frame of the sweep and merges to the deposited
    // resolution. So ask the ladder here too, before giving the centre up.
    //
    // The depth is asked at BOTH centres, and the centre moves only if it is the
    // centre that paid. A lean rung at the measured centre scored against the whole
    // spot list at the file's changes two things at once, and the count cannot say
    // which of them the gain came from - the same reason a trial centre is scored on
    // its own spots at all. Measured on one crystal: the measured centre's ladder
    // reached 40/60 on a FIVE-fold axis harmonic while the file's own centre reached
    // 49/60 on the deposited cell, and the run moved the centre, shipped the
    // supercell, and skipped the beam-centre walk that would have found the crystal's
    // own. An exact tie keeps the file's centre: nothing then says the centre is wrong.
    bool lean = false;
    bool deeper_at_home = false;
    if (!measured_indexes) {
        const FirstPassState before = committed;
        RestoreBeamCenter(header_x, header_y);
        const auto home = FirstPassLadder(best.score, 1, majority + 1);
        const FirstPassState home_state = committed;
        committed = before;
        ApplyState(committed);
        TryBeamCenter(measured_x, measured_y);
        const auto away = FirstPassLadder(alt.score, 1, majority + 1);
        const FirstPassState away_state = committed;
        // Both centres index a majority, and on the same lattice. Then the two counts
        // are two readings of one hypothesis at two geometries, and which is higher is
        // the count's noise: measured on one crystal, the same two ladders gave the
        // measured centre 56/60 against the file's 50/60, and 48/60 against 50/60 once
        // a few thousand defective pixels were masked - and the run that then kept the
        // file's centre, 12.6 px out, merged with twice the frames rejected. So the
        // count decides nothing here: the file's centre stays for this pass, and the
        // measured one is carried forward to be judged on the merges (RunAllPasses).
        const bool same_lattice =
                home && away
                && home->result->search_result.system == away->result->search_result.system
                && home->result->search_result.centering
                   == away->result->search_result.centering
                && std::max(home->vol, away->vol) < 1.02 * std::min(home->vol, away->vol);
        if (home && away && !same_lattice)
            NearTieFrames("beam centre (lean ladder)", "file centre", home->score, "measured centre", away->score);
        if (home && (!away || same_lattice || home->score >= away->score)) {
            committed = home_state;
            RestoreBeamCenter(header_x, header_y);
            ApplyState(committed);
            best = *home;
            deeper_at_home = true;
            if (same_lattice && geometry_prepass) {
                rx.beam_center_alternative_ = std::array<float, 2>{measured_x, measured_y};
                rx.beam_center_alternative_state_ = away_state;
                logger.Warning("Beam centre check: reading less of each frame, the "
                               "file's centre indexes {} validation frames and the "
                               "measured centre {:.2f} px away {}, on the same "
                               "lattice - the counts cannot say which centre is right, "
                               "so the run carries BOTH centres forward and adopts "
                               "whichever measures more of the crystal",
                               Frames(home->score), moved,
                               Frames(away->score));
            } else
                logger.Warning("Beam centre check: reading less of each frame takes the "
                               "file's centre to {} validation frames against {} at "
                               "the measured centre {:.2f} px away - it is how deep this "
                               "run was reading and not the centre, so the centre stays",
                               Frames(home->score),
                               Frames(away ? away->score : 0), moved);
        } else if (away) {
            alt = *away;
            measured_indexes = true;
            lean = true;
        }
    }
    if (measured_indexes) {
        if (lean)
            logger.Warning("Beam centre from the background: neither centre indexes the "
                           "whole spot list, but at the measured ({:.2f},{:.2f}) the "
                           "lean first pass above indexes {} against the file's "
                           "{} - the beam centre in this file is wrong, and only a "
                           "pass that reads less of each frame could see it",
                           measured_x, measured_y, Frames(alt.score), Frames(best.score));
        else if (!joint)
            logger.Warning("Beam centre from the background: the file's ({:.2f},{:.2f}) "
                           "indexes {} validation frames and the measured "
                           "({:.2f},{:.2f}) indexes {} - the beam centre in this "
                           "file is wrong, and the run adopts the measured one",
                           header_x, header_y, Frames(best.score), measured_x, measured_y,
                           Frames(alt.score));
        best = alt;
    } else if (!deeper_at_home) {
        best = CentreByPooledSpots(std::move(best), std::move(alt), c, long_axis_asked);
    }
    return best;
}

// Nothing worked. Put the file's centre back, so a run that fails for some
// other reason fails at the geometry it was given rather than at a fit that has
// just been tested and found no better.
//
// Unless the frame counts are both at the floor and the POOLED spots do decide:
// a crystal whose spots are a minority of every frame indexes 0/60 at any centre,
// and then only the pooled excess over chance - each lattice measured against its
// own wrong-spindle null, so a larger cell is not credited for fitting more by
// chance - says which centre sees it.
//
// Each centre is judged on the best lattice it gives, so the long-axis hypothesis
// is asked at BOTH before they are compared. The lattices standing here index
// no majority anywhere, and
// the two counts of spots on two lattices that are not the crystal's are close
// to a coin toss: measured on a 545 A axis, the measured centre (3.6 px out
// across the spindle) won it on 16.7% against 15.5%, the rescue then ran
// there alone and could not see the long axis, and the run shipped a P1
// sub-cell - while at the file's centre the same rescue indexes 60/60.
auto Rugnux::FirstPassRun::CentreByPooledSpots(FirstPass best, FirstPass alt, const Centres &c,
                                               bool &long_axis_asked) -> FirstPass {
    const float header_x = c.header_x, header_y = c.header_y;
    const float measured_x = c.measured_x, measured_y = c.measured_y;
    const float moved = c.moved;
    alt = LongAxisHypothesis(std::move(alt));
    PooledEvidence at_measured, at_header;
    if (alt.result.has_value())
        at_measured = MeasurePooled(*indexer, *alt.result);
    RestoreBeamCenter(header_x, header_y);
    best = LongAxisHypothesis(std::move(best));
    if (best.result.has_value())
        at_header = MeasurePooled(*indexer, *best.result);
    long_axis_asked = true;
    if (alt.result.has_value() && best.result.has_value()
        && NearTiePooled("beam centre (pooled spots)", "file centre", at_header, "measured centre", at_measured)
        && DecideLate()) {
        // Each centre on its own spots, as above.
        const bool early = ValidationEvidenceBeatsChance(at_measured)
                           && ValidationEvidencePrefers(at_header, at_measured);
        const std::vector<int> all = AllValidationFrames();
        at_header = MeasurePooled(*indexer, *best.result, all);
        TryBeamCenter(measured_x, measured_y);
        at_measured = MeasurePooled(*indexer, *alt.result, all);
        RestoreBeamCenter(header_x, header_y);
        LogDecidedLate("beam centre (pooled spots)", "the pooled spots counted again on all the frames at both centres",
                       early, ValidationEvidenceBeatsChance(at_measured)
                              && ValidationEvidencePrefers(at_header, at_measured));
    }
    if (alt.result.has_value() && ValidationEvidenceBeatsChance(at_measured)
        && ValidationEvidencePrefers(at_header, at_measured)) {
        TryBeamCenter(measured_x, measured_y);
        logger.Warning("Beam centre from the background: neither centre indexes a "
                       "majority of the validation frames ({} at the measured, "
                       "{} at the file's), but the pooled spots put "
                       "{:.1f}% on the lattice at the measured ({:.2f},{:.2f}) against "
                       "{:.1f}% at the file's (chance {:.1f}% and {:.1f}%) - the run "
                       "adopts the measured centre",
                       Frames(alt.score),
                       Frames(best.score),
                       100.0 * at_measured.on_lattice / std::max<int64_t>(1, at_measured.spots),
                       measured_x, measured_y,
                       100.0 * at_header.on_lattice / std::max<int64_t>(1, at_header.spots),
                       100.0 * at_measured.by_chance / std::max<int64_t>(1, at_measured.spots),
                       100.0 * at_header.by_chance / std::max<int64_t>(1, at_header.spots));
        best = alt;
    } else {
        logger.Info("Beam centre check: the file's centre ({} frames) and the "
                    "measured one {:.2f} px away ({}) - the measured centre puts no "
                    "more of the pooled spots on its lattice, so the file's centre is "
                    "kept",
                    Frames(best.score), moved, Frames(alt.score));
    }
    return best;
}

// The file's centre indexes a majority, and so does the measured one.
auto Rugnux::FirstPassRun::CentreWhenBothIndex(FirstPass best, const FirstPass &alt, const Centres &c) -> FirstPass {
    const BeamCenterEstimate &measured = c.measured;
    const float measured_x = c.measured_x, measured_y = c.measured_y;
    const float moved = c.moved;
    // Primitive volumes, as everywhere else here: two passes can find the same
    // lattice in different settings, and a centred setting's cell is an exact
    // integer multiple of its primitive one.
    const double ratio = alt.vol < best.vol ? best.vol / alt.vol : alt.vol / best.vol;
    const bool same_class =
            best.result->search_result.system == alt.result->search_result.system
            && best.result->search_result.centering == alt.result->search_result.centering;
    // The primitive volume is what the beam centre decides. A centre error along
    // the spindle makes the FFT take an axis harmonic, which changes the volume by
    // an integer factor or by sqrt(3); the Bravais class can differ for a reason
    // that has nothing to do with the centre, so the two are reported separately.
    if (ratio < 1.02 && same_class) {
        rx.Note(fmt::format("beam centre kept: measured {:.1f} px off, same lattice", moved));
        logger.Info("Beam centre check: indexing at the measured centre "
                    "({:.2f},{:.2f}) returns the same lattice as the file's - "
                    "{}-centred {}, cells agreeing to {:.2f} % in volume. The {:.2f} px "
                    "difference does not decide this crystal's cell",
                    measured_x, measured_y, alt.result->search_result.centering,
                    gemmi::crystal_system_str(alt.result->search_result.system),
                    100.0 * (ratio - 1.0), moved);
        // Unless the two are further apart than this geometry absorbs. A centre
        // wrong by about one reflection spacing indexes the same cell just as
        // well, with every reflection one index out over part of the sweep, and
        // only the merge shows it - so the measured centre is kept as a hypothesis
        // for RunAllPasses, which tries it if the file's centre merges
        // inconsistently.
        if (geometry_prepass && moved > 3.0f * measured.sigma_pxl
            && moved > BeamCenterNeed_pxl(rx.experiment_))
            rx.beam_center_same_lattice_alternative_ =
                    std::array<float, 2>{measured_x, measured_y};
    } else if (ratio < 1.02) {
        // Same cell, different metric symmetry read off it. The cell is not in
        // question, but the CLASS is not cosmetic either: GeometryRefiner holds
        // the cell to it for the rest of the run, so a class that is one axis
        // equality away from the truth is refined, predicted, integrated and
        // merged with that equality imposed.
        //
        // Whether the centre decided it is arithmetic. The equality is held to
        // LATTICE_SEARCH_DIST_TOLERANCE, relative, on a pair of reduced-cell
        // axes; a centre wrong by `moved` px moves an axis of length a by
        // moved*p*a/(D*lambda) relative, the FFT reading that axis off spot
        // positions the centre displaces. Both axes of the pair carry their own
        // error, so the centre can open or close a gap of their sum - and where
        // that reaches the tolerance the higher class is not a fact about the
        // crystal but a consequence of where the beam was assumed to be.
        //
        // Nothing available here can settle it: both centres index, and the frame
        // count is the one statistic this check already refuses to arbitrate on.
        // So carry the other centre out of the pass and let the two arms be judged
        // on their merges (RunAllPasses).
        const auto reduced = best.result->search_result.primitive_reduced.GetUnitCell();
        const double axis_pair = std::max(reduced.a + reduced.b,
                                          reduced.b + reduced.c);
        const double induced = moved * rx.experiment_.GetPixelSize_mm() * axis_pair
                               / (rx.experiment_.GetDetectorDistance_mm()
                                  * rx.experiment_.GetWavelength_A());
        const bool centre_can_decide = induced >= LATTICE_SEARCH_DIST_TOLERANCE;
        logger.Info("Beam centre check: indexing at the measured centre "
                    "({:.2f},{:.2f}) returns the same CELL as the file's - the "
                    "primitive volumes agree to {:.2f} % - but a different metric "
                    "symmetry: {}-centred {} from the file's centre against "
                    "{}-centred {} from the measured one", measured_x, measured_y,
                    100.0 * (ratio - 1.0), best.result->search_result.centering,
                    gemmi::crystal_system_str(best.result->search_result.system),
                    alt.result->search_result.centering,
                    gemmi::crystal_system_str(alt.result->search_result.system));
        if (centre_can_decide && geometry_prepass) {
            rx.beam_center_alternative_ = std::array<float, 2>{measured_x, measured_y};
            logger.Warning("Beam centre check: {:.2f} px is worth {:.2f} % on the "
                           "axis pair the promotion compares, against the {:.2f} % "
                           "the metric symmetry is decided to - the difference is "
                           "large enough to have decided it either way, so the run "
                           "carries BOTH centres forward and adopts whichever "
                           "merges better", moved, 100.0 * induced,
                           100.0 * LATTICE_SEARCH_DIST_TOLERANCE);
        } else {
            logger.Info("Beam centre check: {:.2f} px is worth {:.2f} % on the axis "
                        "pair the promotion compares, against the {:.2f} % the "
                        "metric symmetry is decided to - the run keeps the file's "
                        "centre and the symmetry it found", moved, 100.0 * induced,
                        100.0 * LATTICE_SEARCH_DIST_TOLERANCE);
        }
    } else {
        best = CentresDisagree(std::move(best), alt, c, ratio);
    }
    return best;
}

// The two centres index different lattices.
auto Rugnux::FirstPassRun::CentresDisagree(FirstPass best, const FirstPass &alt, const Centres &c,
                                           double ratio) -> FirstPass {
    const float header_x = c.header_x, header_y = c.header_y;
    const float measured_x = c.measured_x, measured_y = c.measured_y;
    const auto &hc = best.result->search_result.conventional.GetUnitCell();
    const auto &mc = alt.result->search_result.conventional.GetUnitCell();
    const double nearest = std::round(ratio);
    const bool harmonic = (nearest >= 2.0 && std::abs(ratio - nearest) < 0.15)
                          || std::abs(ratio - std::sqrt(3.0)) < 0.15;
    logger.Warning("Beam centre check: the two centres DISAGREE about the "
                   "lattice. The file's ({:.2f},{:.2f}) gives {}-centred {}, "
                   "{:.2f} {:.2f} {:.2f} {:.2f} {:.2f} {:.2f} (primitive volume "
                   "{:.0f} A^3, {} frames); the measured ({:.2f},{:.2f}) gives "
                   "{}-centred {}, {:.2f} {:.2f} {:.2f} {:.2f} {:.2f} {:.2f} "
                   "(primitive volume {:.0f} A^3, {} frames){}",
                   header_x, header_y, best.result->search_result.centering,
                   gemmi::crystal_system_str(best.result->search_result.system),
                   hc.a, hc.b, hc.c, hc.alpha, hc.beta, hc.gamma, best.vol,
                   Frames(best.score),
                   measured_x, measured_y, alt.result->search_result.centering,
                   gemmi::crystal_system_str(alt.result->search_result.system),
                   mc.a, mc.b, mc.c, mc.alpha, mc.beta, mc.gamma, alt.vol,
                   Frames(alt.score),
                   harmonic ? fmt::format(" - the volumes differ by {:.2f}x, so one "
                                          "is an axis harmonic of the other and the "
                                          "beam centre is what settles which",
                                          ratio)
                            : "");
    // Deliberately no decision on the frame counts. They are the one statistic
    // that must not choose: on the measured case the harmonic indexed MORE.
    //
    // Decided in either direction on the pooled excess over chance, the same
    // measurement the failed-pass branch above adopts a centre on. Each lattice is
    // scored against its own wrong-spindle null, so the larger cell is not credited
    // for the spots a denser lattice catches by accident, and the smaller one is
    // not credited for the spots it misses.
    //
    // Both directions need it. Where the measured centre holds the LARGER cell,
    // nothing else in the run repairs it - the second pass refuses a lattice larger
    // than pass 1's (the supercell guard below). Where it holds the SMALLER one,
    // the second pass can drop to it only if its own beam refinement happens to
    // walk the whole centre error, and that rescue is chaotic: measured on one
    // crystal, a 0.1 % change in the pass-1 distance switched off a 6.5 px walk and
    // the run kept the doubled axis.
    const double nearest_n = std::round(ratio);
    const bool integer_harmonic = nearest_n >= 2.0 && nearest_n <= 4.0
                                  && std::abs(ratio - nearest_n) < 0.15;
    // First asked of the THIRD reading of the centre, the pre-scan's point-symmetry capture: the
    // image's centrosymmetry about the point the beam lands on, read off the same background by a
    // different estimator than the isotropy walk that gave the measured centre, and touching neither
    // lattice. Both statistics below compare two working indexings, and on a harmonic pair both
    // can point at the wrong centre - which is why the capture is asked first. The two centres are
    // judged by which one the capture lies nearer. Measured on the rotation runs of the battery
    // against each run's own final refined beam: median error 0.26 px for the capture, 1.17 for the
    // walk, 2.89 for the file; "the one nearer the capture" picked the better of file and walk in
    // 167 of 180 runs where they differed, and on the harmonic pairs every case where the centre
    // decided the result (four adoptions of the measured centre, and the small-molecule crystal of
    // the merge-arm comment below, where the pooled spots chose wrong). The capture's margin is its
    // own confidence: a margin under ~1 % is a flat surface and its peak can be anywhere (median
    // 6.9 px off there, against 0.2-0.3 px from 1.5 % up), and then the pooled spots decide as before.
    constexpr float MIN_CAPTURE_MARGIN = 0.015f;
    bool adopted_measured = false;
    bool decided_by_capture = false;
    if (integer_harmonic && rx.point_symmetry_center_ && rx.point_symmetry_margin_ >= MIN_CAPTURE_MARGIN) {
        // The capture is a direct beam, the two centres are PONIs: put it in their frame.
        const auto [direct_x, direct_y] = rx.experiment_.GetDiffractionGeometry().GetDirectBeam_pxl();
        const float capture_x = rx.point_symmetry_center_->first - (direct_x - header_x);
        const float capture_y = rx.point_symmetry_center_->second - (direct_y - header_y);
        const float to_file = std::hypot(capture_x - header_x, capture_y - header_y);
        const float to_measured = std::hypot(capture_x - measured_x, capture_y - measured_y);
        decided_by_capture = true;
        adopted_measured = to_measured < to_file;
        logger.Warning("Beam centre check: the point-symmetry capture puts the beam at ({:.2f},{:.2f}), "
                       "margin {:.1f}%, {:.2f} px from the measured centre and {:.2f} px from the file's - "
                       "the run takes the {} centre and its {} cell",
                       capture_x, capture_y, 100.0f * rx.point_symmetry_margin_, to_measured, to_file,
                       adopted_measured ? "measured" : "file's",
                       (adopted_measured ? alt.vol > best.vol : best.vol > alt.vol) ? "larger" : "smaller");
        if (adopted_measured) {
            TryBeamCenter(measured_x, measured_y);
            best = alt;
        }
    } else if (integer_harmonic) {
        const PooledEvidence at_header = MeasurePooled(*indexer, *best.result);
        TryBeamCenter(measured_x, measured_y);
        const PooledEvidence at_measured = MeasurePooled(*indexer, *alt.result);
        adopted_measured = ValidationEvidenceBeatsChance(at_measured)
                           && ValidationEvidencePrefers(at_header, at_measured);
        NearTiePooled("beam centre (harmonic pair)", "file centre", at_header, "measured centre", at_measured);
        logger.Info("Beam centre check: pooled validation spots on the lattice "
                    "{:.1f}% at the file's centre and {:.1f}% at the measured "
                    "(chance {:.1f}% and {:.1f}%)",
                    100.0 * at_header.on_lattice / std::max<int64_t>(1, at_header.spots),
                    100.0 * at_measured.on_lattice
                            / std::max<int64_t>(1, at_measured.spots),
                    100.0 * at_header.by_chance / std::max<int64_t>(1, at_header.spots),
                    100.0 * at_measured.by_chance
                            / std::max<int64_t>(1, at_measured.spots));
        if (adopted_measured) {
            logger.Warning("Beam centre check: the spots are on the {} cell of the "
                           "measured centre, not on the file's - so the {:.2f}x is "
                           "the file's centre error and not the crystal, and the "
                           "run adopts the measured centre",
                           alt.vol > best.vol ? "larger" : "smaller", ratio);
            best = alt;
        } else {
            RestoreBeamCenter(header_x, header_y);
        }
    }
    // The pooled excess is a near tie on a harmonic pair more often than not: the larger cell's extra
    // nodes catch the spots a wrong centre displaces, and its own null grows with them. Measured on a
    // small-molecule crystal whose file centre sat 4 px out across the spindle: 12.8x over chance at
    // the file's centre on the doubled cell against 13.9x at the measured one on the true cell, so the
    // file's centre was kept and the run ended on a cell 1.6 % long. Rather than decide on that, carry
    // the measured centre forward and judge the two arms on their merges (RunAllPasses), as the
    // same-cell case above does.
    //
    // Two cells that are NOT related by a harmonic are carried the same way. A centre wrong by tens of
    // pixels does not double an axis - it smears the cloud so the FFT builds an unrelated cell: measured
    // on 100 short wedges of one crystal whose header centre was 34 px out, the measured centre indexed
    // the true cell and the file's one 0.92-9.9x its volume, almost never an integer multiple, and the
    // file's was kept on 45 of them. Neither the frame count nor the pooled spots arbitrate two
    // unrelated cells any better than a harmonic pair; the merge does.
    if (!adopted_measured && !decided_by_capture && geometry_prepass) {
        rx.beam_center_alternative_ = std::array<float, 2>{measured_x, measured_y};
        logger.Warning("Beam centre check: {}, so the run keeps the file's centre for now "
                       "and carries the measured one forward, adopting whichever merges better",
                       integer_harmonic ? "the pooled spots do not settle which of the two cells is the centre error"
                                        : "the two cells are not harmonics of each other, which nothing before the "
                                          "merge arbitrates");
    } else if (!adopted_measured && !decided_by_capture)
        logger.Warning("Beam centre check: the run keeps the file's centre. The "
                       "frame counts cannot arbitrate this - a cell twice as long "
                       "must place every spot twice as accurately to score the "
                       "same, so the harmonic is often the one that indexes more. "
                       "Where the beam centre is known, give it with "
                       "--beam-x/--beam-y");
    return best;
}

// Where the first pass indexes no majority of the validation frames, the end wedge is asked too
// and judged against the standing pass as any later scheme is. Only then: on a run the schemes
// index it would be one more lattice for the axis-harmonic arbiter, which is not decided on
// frame counts. Asked once, after the axis-sign and beam-centre rescues and the long-axis hypothesis (below), not
// inside every pass they run: a consecutive wedge indexes part of the validation frames at the
// WRONG axis sign too (measured: 33/60 where the spread at the right sign indexes 60/60), and
// counted in the pass a rescue is gated on, it lifts that pass past the gate and the rescue
// that would have indexed every frame is never asked.
auto Rugnux::FirstPassRun::AddEndWedge(FirstPass bp, IndexerThreadPool &pool, IndexAndRefine &idx) -> FirstPass {
    NearTieGate("end-wedge gate", "standing pass", bp.score, static_cast<int>(validation.size()) / 2);
    if (rx.cancelled_ || bp.score > static_cast<int>(validation.size()) / 2)
        return bp;
    SchemeIndexers ris;
    ris.push_back(FeedScheme(pool, end_wedge[0].second));
    RunIndexing({ris[0].get()});
    return ScoreSchemes(ris, idx, &end_wedge, std::move(bp));
}

// Sub-lattice hypothesis: the standing cell's sub-lattices of index 2, 3, 5 and 7 (7, 13, 31 and 57 of
// them), in its own orientation and geometry, each scored on the validation frames.
//
// The FFT can only offer the cells its peaks build, and two lattices seen together - a twin
// domain or a second crystal whose reciprocal lattice shares an index-2 sub-lattice with
// this one's - build the lattice that contains them both: a cell twice the size of either,
// which indexes both crystals' spots and so wins every comparison of candidates the FFT
// returns. Where the true cell is then never offered, nothing downstream can choose it.
// Offering it costs seven frame counts.
//
// The frame count only nominates: a coarser lattice asks less accuracy of every spot, so a
// sub-lattice of the true cell can index as many frames as the cell itself, or a few more
// where the cell's own score is depressed, and on a sparse pattern a supercell can index more
// frames than the true cell because its extra nodes catch the stray spots. What decides is
// whether the standing cell's extra nodes - the half of them off the sub-lattice - hold spots
// of their own: of the pooled validation spots as the standing cell's own fit indexes them, those
// on the dropped nodes, against what a wrong spindle angle puts there (SubLatticeSuffices). One
// fit, so the comparison is nested: given a fit of its own per frame, a sub-lattice can settle on
// another orientation and hold spots the standing cell does not, which made a correct protein
// cell lose to its own half (measured: 4550 spots on a sub-lattice alone). A real
// superstructure keeps its cell, because the class it adds holds reflections; a cell whose
// extra nodes hold nothing beyond that is explained as well by half the nodes, and the smaller
// cell is the one the spots support. Asked again of an adopted sub-lattice, so a cell doubled
// along every axis comes down to the true one a halving at a time. The nominee must also index
// a majority of the frames, the bar the false-promotion test above asks of a cell that
// "works", or as many as the standing cell does: a standing cell whose sub-lattices index almost
// nothing is not this crystal's lattice, and the rescues below are what such a run needs.
namespace {
    constexpr std::array<int, 4> SUB_LATTICE_PRIMES = {2, 3, 5, 7};
}

auto Rugnux::FirstPassRun::SubLatticeHypothesis(FirstPass best) -> FirstPass {
    // A cell the user fixed with -C fixes the lattice, its volume included. A space group alone does
    // not: the cell is still found and reduced, and the group is applied to it.
    if ((rx.user_cell_ && rx.user_fixed_sg_) || rx.experiment_.GetIndexingSettings().GetFixedLatticeSystem())
        return best;
    // Asked again of each sub-lattice it adopts: a cell doubled along two or three axes is a sub-lattice
    // of index 4 or 8, reached one halving at a time. Each cell on the way is first asked whether it is
    // the coincidence lattice of two twin domains: two domains of a cell take fewer nodes than any
    // halving of their composite, and a halving can split the composite and lose one domain. A domain's
    // cell can itself be a multiple of the true one, and is halved on as any other; the overlap it
    // carries is a vector of every finer lattice in its orientation, so it holds through the halving.
    bool changed = false;
    for (int level = 0;; level++) {
        if (best.result.has_value() && !best.result->twin_overlap.has_value()) {
            best = TwinCompositeHypothesis(std::move(best));
            changed |= best.result.has_value() && best.result->twin_overlap.has_value();
        }
        if (level == 3 || rx.cancelled_ || !best.result.has_value() || best.score <= 0)
            break;
        const CrystalLattice prim = best.result->lattice
                .ToPrimitive(best.result->search_result.centering);
        const Coord A = prim.Vec0(), B = prim.Vec1(), C = prim.Vec2();
        std::optional<FirstPass> sub_best;
        Coord sub_t;   // the best sub-lattice's fractional translation
        int sub_p = 2; // and its index
        std::optional<int64_t> sub_dropped;   // its dropped-node spots, where a tie asked for them
        std::string counts;
        // Every sub-lattice of a small prime index p: the standing cell's lattice with one translation
        // t = (u A + v B + w C) / p added, (u,v,w) taken once per line through the origin (its last
        // non-zero component 1), and that component's basis vector replaced by t. A cell built from rows
        // the FFT reports past its floor is an integer multiple of the true one, and the multiple need
        // not be a power of two - an in-plane pair of rows like (2,1) and (-1,2) spans five cells.
        for (const int p : SUB_LATTICE_PRIMES)
            for (int u = 0; u < p; u++)
                for (int v = 0; v < p; v++)
                    for (int w = 0; w < p; w++) {
                        const int last = w ? w : v ? v : u;
                        if (last != 1 || rx.cancelled_)
                            continue;
                        const Coord t = (A * static_cast<float>(u) + B * static_cast<float>(v)
                                         + C * static_cast<float>(w)) / static_cast<float>(p);
                        const CrystalLattice sub = (w ? CrystalLattice(A, B, t)
                                                      : v ? CrystalLattice(A, t, C)
                                                          : CrystalLattice(t, B, C)).NiggliReduce();
                        RotationIndexerResult cand = *best.result;
                        cand.lattice = sub;
                        cand.search_result = LatticeSearchResult{};
                        cand.search_result.primitive_reduced = sub;
                        cand.search_result.conventional = sub;
                        cand.unconstrained.reset();
                        cand.extra_lattices.clear();
                        const int score = CountIndexed(*indexer, cand);
                        if (p == 2)
                            counts += fmt::format(" ({},{},{}) {}", u, v, w, score);
                        // A tie in frames is common on a strong pattern, where a wrong sub-lattice still
                        // leaves every frame enough spots: it is broken by the standing cell's spots on the
                        // nodes each one drops, which are none for the right one.
                        bool better = !sub_best || score > sub_best->score;
                        if (!better && score == sub_best->score) {
                            if (!sub_dropped)
                                sub_dropped = DroppedNodeSpots(*indexer, *best.result, sub_t, sub_p, validation).second;
                            const int64_t dropped = DroppedNodeSpots(*indexer, *best.result, t, p, validation).second;
                            better = dropped < *sub_dropped;
                            if (better)
                                sub_dropped = dropped;
                        } else if (better)
                            sub_dropped.reset();
                        if (better) {
                            sub_best = FirstPass{std::move(cand), score,
                                                 fmt::format("{} (sub-lattice {}{}{}/{})", best.name, u, v, w, p),
                                                 std::abs(sub.CalcVolume())};
                            sub_t = t;
                            sub_p = p;
                        }
                    }
        if (sub_best)
            counts += fmt::format("; best of index up to {}: {} at {}", SUB_LATTICE_PRIMES.back(),
                                  sub_best->name.substr(best.name.size() + 1), sub_best->score);
        bool adopt = false;
        std::string verdict = " - none indexes a majority of the frames or as many as the standing cell";
        const int majority = static_cast<int>(validation.size()) / 2;
        const bool as_many = sub_best && sub_best->score >= best.score;
        bool nominated = sub_best && (as_many || sub_best->score > majority);
        if (sub_best && !as_many
            && NearTieGate("sub-lattice majority gate", "best sub-lattice", sub_best->score, majority)
            && DecideLate()) {
            const int late = CountIndexed(*indexer, *sub_best->result, late_validation);
            const bool early = nominated;
            nominated = LateOverGate(sub_best->score, late, majority);
            LogDecidedLate("sub-lattice majority gate",
                           fmt::format("best sub-lattice {}/{} of the later frames", late, late_validation.size()),
                           early, nominated);
        }
        if (nominated) {
            const RotationIndexerResult &standing = *best.result, &sub = *sub_best->result;
            // The share of the standing cell's spots the dropped nodes can take is what the null puts there:
            // the spots of a wrong spindle angle land anywhere the sweep reaches, so they fall on the dropped
            // nodes as often as those nodes are within reach - (p-1)/p of them in a sweep that samples the
            // lattice, none where the sub-lattice only splits an axis shorter than the resolution or one the
            // wedge never crosses, and where the nodes cannot be seen their emptiness proves nothing.
            const auto dropped_share = [&](const std::vector<int> &frames) {
                int64_t on = 0, off = 0;
                for (int k = 1; k <= VALIDATION_NULL_DISPLACEMENTS; k++) {
                    const auto [o, d] = DroppedNodeSpots(*indexer, standing, sub_t, sub_p, frames,
                                                         static_cast<float>(k) * 360.0f / 7.0f);
                    on += o;
                    off += d;
                }
                return on > 0 ? static_cast<double>(off) / static_cast<double>(on)
                              : static_cast<double>(sub_p - 1) / sub_p;
            };
            PooledEvidence at_standing = MeasurePooled(*indexer, standing);
            PooledEvidence at_sub = MeasurePooled(*indexer, sub);
            int64_t dropped = DroppedNodeSpots(*indexer, standing, sub_t, sub_p, validation).second;
            double share = dropped_share(validation);
            const auto chance = [&] { return static_cast<double>(at_standing.by_chance) * share; };
            const auto expected = [&] { return static_cast<double>(at_standing.on_lattice) * share; };
            if (NearTie("sub-lattice hypothesis", fmt::format("spots on the dropped nodes {}", dropped),
                        fmt::format("chance {:.1f}", chance()), static_cast<double>(dropped) - chance(),
                        std::sqrt(std::max(1.0, chance())), "Poisson on pooled validation spots")
                && DecideLate()) {
                const bool early = SubLatticeSuffices(dropped, chance(), expected(), at_sub);
                const std::vector<int> all = AllValidationFrames();
                at_standing = MeasurePooled(*indexer, standing, all);
                at_sub = MeasurePooled(*indexer, sub, all);
                dropped = DroppedNodeSpots(*indexer, standing, sub_t, sub_p, all).second;
                share = dropped_share(all);
                LogDecidedLate("sub-lattice hypothesis", "the pooled spots counted again on all the frames", early,
                               SubLatticeSuffices(dropped, chance(), expected(), at_sub));
            }
            adopt = SubLatticeSuffices(dropped, chance(), expected(), at_sub);
            verdict = fmt::format(" - the best puts {}/{} pooled spots on itself ({} by chance); of the standing "
                                  "cell's {}/{} ({}), {} sit on the nodes it drops against {:.1f} by chance and "
                                  "{:.1f} were they its own (a wrong angle puts {:.0f}% there), {}",
                                  at_sub.on_lattice, at_sub.spots, at_sub.by_chance, at_standing.on_lattice,
                                  at_standing.spots, at_standing.by_chance, dropped, chance(), expected(),
                                  100.0 * share, adopt ? "adopting it" : "keeping the standing cell");
        }
        logger.Info("Sub-lattice hypothesis: the standing cell ({:.0f} A^3) indexes {} validation "
                    "frames; its index-2 sub-lattices (half-translation u,v,w):{}{}",
                    best.vol, Frames(best.score), counts, verdict);
        if (!adopt)
            break;
        best = std::move(*sub_best);
        changed = true;
    }
    // A space group the user fixed is applied to the cell found here as the indexer applies it to the
    // cell it finds: the lattice is put in the group's own Bravais class (LatticeSearchForGroup).
    if (changed && rx.user_fixed_sg_ && best.result.has_value()) {
        RotationIndexerResult &r = *best.result;
        if (const auto fixed = LatticeSearchForGroup(r.lattice.ToPrimitive(r.search_result.centering),
                                                     *rx.user_fixed_sg_)) {
            r.search_result = *fixed;
            r.lattice = fixed->conventional;
        }
    }
    return best;
}
// orientation, at pass 1's detector geometry and with the detector and the axis held, on the spots of
// the validation frames of the whole sweep.
auto Rugnux::FirstPassRun::RefitAtScale(RotationIndexerResult pass1_lattice) -> RotationIndexerResult {
    const UnitCell before = pass1_lattice.lattice.GetUnitCell();
    const std::vector<int> frames = AllValidationFrames();
    PrefetchSpots(frames);
    // XtalOptimizer reads a frame's angle off its place in the list, so the list is indexed by image.
    std::vector<std::vector<SpotToSave>> spots;
    for (const int f : frames) {
        if (f >= static_cast<int>(spots.size()))
            spots.resize(f + 1);
        spots[f] = spot_cache.at(f);
    }
    XtalOptimizerData d{
        .geom = pass1_lattice.geom,
        .latt = pass1_lattice.lattice,
        .crystal_system = pass1_lattice.search_result.system == gemmi::CrystalSystem::Trigonal
                          ? gemmi::CrystalSystem::Hexagonal : pass1_lattice.search_result.system,
        .min_spots = rx.experiment_.GetIndexingSettings().GetViableCellMinSpots(),
        .max_length_A = 1.2f * static_cast<float>(std::max({before.a, before.b, before.c})),
        // The indexers' bounds, as RotationIndexer::RefineConstrained sets them.
        .min_angle_deg = 30.0f,
        .max_angle_deg = 150.0f,
        .refine_beam_center = false,
        .refine_detector_angles = false,
        .refine_rotation_axis = false,
        .index_ice_rings = false,
        .max_iterations = 50,
        .axis = pass1_lattice.axis
    };
    if (!XtalOptimizer(d, spots, 4)) {
        logger.Info("Two-pass: pass-1's lattice refit at rotation scale {:.5f} on {} validation frames did not "
                    "converge - pass-1's lattice is kept as it is", *rx.prepass_rotation_scale_, frames.size());
        return pass1_lattice;
    }
    RotationIndexerResult refit = pass1_lattice;
    refit.lattice = d.latt;
    const int n_before = CountIndexed(*indexer, pass1_lattice, frames);
    const int n_after = CountIndexed(*indexer, refit, frames);
    const UnitCell uc = d.latt.GetUnitCell();
    logger.Info("Two-pass: pass-1's lattice refit at rotation scale {:.5f} on {} validation frames: {:.3f} {:.3f} "
                "{:.3f} {:.2f} {:.2f} {:.2f} from {:.3f} {:.3f} {:.3f} {:.2f} {:.2f} {:.2f}, indexing {} of them "
                "against {} - {}", *rx.prepass_rotation_scale_, frames.size(), uc.a, uc.b, uc.c, uc.alpha, uc.beta,
                uc.gamma, before.a, before.b, before.c, before.alpha, before.beta, before.gamma, n_after, n_before,
                n_after >= n_before ? "taken" : "refused");
    return n_after >= n_before ? refit : pass1_lattice;
}

// Pass 1's whole result as it stands at THIS pass's geometry, ready to be scored or adopted beside the
// re-index (Pass1Fallback, Pass1SupercellGuard).
RotationIndexerResult Rugnux::FirstPassRun::Pass1LatticeHere() {
    RotationIndexerResult pass1_lattice = *rx.prepass_result_;
    // Pass 1's result carries pass 1's goniometer; forcing it whole would put the
    // uncorrected angles back (the same repair as the supercell re-run in RunAllPasses).
    if (rx.prepass_rotation_scale_ && pass1_lattice.axis)
        pass1_lattice.axis = ScaleRotation(*pass1_lattice.axis, *rx.prepass_rotation_scale_);
    // Pass 1's cell and orientation were fitted at the angles pass 1 ran at, and where the run now
    // tries another rotation scale, a stage that turned at the wrong rate has put part of that error
    // into the cell: carried as it is, the cell undoes the scale it is integrated at. So refit them at
    // the angles this pass uses, on the validation frames of the whole sweep - the lattice pass 1
    // chose, not a new one - and keep the refit where it indexes no fewer of those frames.
    if (rx.prepass_rotation_scale_ && pass1_lattice.axis)
        pass1_lattice = RefitAtScale(std::move(pass1_lattice));
    // Pass 1's lattice was FITTED at pass 1's detector distance, and this pass
    // integrates at the post-refined one. Re-scoring it here is not the same as
    // re-fitting it: a real-space cell is measured against the distance the spots were
    // seen at, so carrying it across a distance change scales the whole cell by the
    // ratio of the two. Measured on a 545 A axis over 225 -> 226 mm: 0.4 %, exactly
    // 225/226, shipped as the run's answer. Scale it to the distance it will be used
    // at; the orientation is unaffected.
    const float d_fit = rx.prepass_result_->geom.GetDetectorDistance_mm();
    const float d_use = rx.experiment_.GetDetectorDistance_mm();
    const bool rescaled = d_fit > 0 && d_use > 0 && d_fit != d_use;
    if (rescaled) {
        const float f = d_use / d_fit;
        const auto &l = pass1_lattice.lattice;
        pass1_lattice.lattice = CrystalLattice(l.Vec0() * f, l.Vec1() * f, l.Vec2() * f);
    }
    // The result is adopted whole (ForceResult), its detector geometry included. Where pass 1's
    // post-refinement committed a detector move, that move is what this pass integrates at, so it is
    // carried with the cell scaled to it; where it committed none, pass 1's own geometry - the beam its
    // indexing refined - is the one the lattice belongs to, not the header the run restarts from.
    if (const auto &g = rx.prepass_detector_geometry_)
        pass1_lattice.geom.BeamX_pxl((*g)[0]).BeamY_pxl((*g)[1]).DetectorDistance_mm((*g)[2]);
    return pass1_lattice;
}

// A lattice that indexes almost none of the validation frames is not this crystal's lattice.
// Forcing it anyway integrates every image against it; the few partials that survive yield no
// fulls in the 3D combine, and the run then dies inside the merge complaining about resolution -
// far from the cause. Stop here instead, while the reason is still visible. The floor is one
// frame in six, several times below the weakest crystal that still merges. It is checked AFTER
// the long-axis hypothesis, so a metric it recovers is never rejected on the standing cell's
// score.
// The second (refined-geometry) pass re-indexes DE NOVO, and the post-refined geometry - fitted
// to the lattice pass 1 already found - can tip the blind FFT, or the long-axis hypothesis above,
// onto another lattice: an axis harmonic of a long cell (measured: a tripled ~100 A c-axis at
// 7/60), or a related centred cell that indexes fewer frames than pass 1's lattice does at
// this very geometry (measured: a C-centred 303 A cell at 41/60 against pass 1's triclinic
// cell at 60/60). Pass 1's lattice is therefore carried here as a hypothesis of its own and
// the two are judged on the same validation frames: where the re-index found a different
// lattice and indexes fewer frames than pass 1's, or too few to be this crystal's lattice at
// all, pass 1's whole result is integrated instead. The same lattice found again is kept as
// the re-index refined it at this geometry. This is the floor-side companion of the
// supercell-collapse guard in RunAllPasses, which only sees a pass-2 lattice that is LARGER.
auto Rugnux::FirstPassRun::Pass1Fallback(FirstPass best) -> FirstPass {
    RotationIndexerResult pass1_lattice = Pass1LatticeHere();
    const float d_fit = rx.prepass_result_->geom.GetDetectorDistance_mm();
    const float d_use = rx.experiment_.GetDetectorDistance_mm();
    const bool rescaled = d_fit > 0 && d_use > 0 && d_fit != d_use;
    const CrystalLattice pass1_primitive = pass1_lattice.lattice
            .ToPrimitive(pass1_lattice.search_result.centering).NiggliReduce();
    const double pass1_vol = std::abs(pass1_primitive.CalcVolume());
    // The same lattice whatever setting or class it is held in - a centred cell and the
    // triclinic primitive of the same points are one lattice, and the re-index's symmetric
    // setting must not lose to its own unconstrained primitive on a frame count: the Niggli-
    // reduced primitive edges agree within 2 % (the battery's lattice-identity test).
    const auto reduced_edges = [](const CrystalLattice &l) {
        const auto uc = l.GetUnitCell();
        std::array<double, 3> e = {uc.a, uc.b, uc.c};
        std::sort(e.begin(), e.end());
        return e;
    };
    const auto e1 = reduced_edges(pass1_primitive);
    const auto e2 = reduced_edges(best.result->lattice
            .ToPrimitive(best.result->search_result.centering).NiggliReduce());
    bool same_lattice = true;
    for (int i = 0; i < 3; i++)
        same_lattice = same_lattice && std::abs(e2[i] - e1[i]) <= 0.02 * e1[i];
    const int floor = static_cast<int>(validation.size()) / 6;
    const int pass1_score = (best.score < floor || !same_lattice)
                            ? CountIndexed(*indexer, pass1_lattice) : -1;
    NearTieGate("pass-1 fallback floor", "re-index", best.score, floor);
    bool pass1_more = pass1_score > best.score;
    if (pass1_score >= 0 && !same_lattice
        && NearTieFrames("pass-1 fallback", "re-index", best.score, "pass-1 lattice", pass1_score)
        && DecideLate()) {
        const int late = CountIndexed(*indexer, *best.result, late_validation);
        const int pass1_late = CountIndexed(*indexer, pass1_lattice, late_validation);
        const bool early = pass1_more;
        pass1_more = pass1_score + pass1_late > best.score + late;
        LogDecidedLate("pass-1 fallback", fmt::format("re-index {}/{} of the later frames, pass-1 lattice {}/{}", late,
                                                      late_validation.size(), pass1_late, late_validation.size()),
                       early, pass1_more);
    }
    if (best.score < floor || pass1_more) {
        const auto &pc = pass1_lattice.search_result.conventional.GetUnitCell();
        const auto &bc = best.result->search_result.conventional.GetUnitCell();
        logger.Warning("Two-pass: the refined-geometry re-index indexes {}/{} validation frames "
                       "({}-centred {}, {:.2f} {:.2f} {:.2f} {:.2f} {:.2f} {:.2f}), pass-1's lattice "
                       "{}/{} at this geometry ({}-centred {}, {:.2f} {:.2f} {:.2f} {:.2f} {:.2f} "
                       "{:.2f}) - integrating with pass-1's lattice",
                       best.score, static_cast<int>(validation.size()),
                       best.result->search_result.centering,
                       gemmi::crystal_system_str(best.result->search_result.system),
                       bc.a, bc.b, bc.c, bc.alpha, bc.beta, bc.gamma,
                       pass1_score, static_cast<int>(validation.size()),
                       pass1_lattice.search_result.centering,
                       gemmi::crystal_system_str(pass1_lattice.search_result.system),
                       pc.a, pc.b, pc.c, pc.alpha, pc.beta, pc.gamma);
        if (rescaled)
            logger.Info("Two-pass: pass-1's cell was fitted at {:.3f} mm and is used at "
                        "{:.3f} mm - scaled by {:.6f} to the distance it is integrated at",
                        d_fit, d_use, d_use / d_fit);
        best.result = std::move(pass1_lattice);
        best.score  = pass1_score;
        best.vol    = pass1_vol;
        best.name   = "pass-1 lattice (refined-geometry re-index found less)";
    }
    return best;
}
