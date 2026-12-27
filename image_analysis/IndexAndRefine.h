// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <array>
#include <atomic>
#include <exception>
#include <map>
#include <span>
#include <vector>
#include <mutex>
#include <functional>

#include "../common/DiffractionSpot.h"
#include "../common/DiffractionExperiment.h"
#include "../common/AzimuthalIntegrationMapping.h"
#include "../common/AzimuthalIntegrationProfile.h"
#include "../common/Reflection.h"
#include "bragg_prediction/BraggPrediction.h"
#include "indexing/IndexerThreadPool.h"
#include "lattice_search/LatticeSearch.h"
#include "rotation_indexer/RotationIndexer.h"
#include "scale_merge/ReindexAmbiguity.h"
#include "scale_merge/ScaleOnTheFly.h"
#include "scale_merge/ScalingResult.h"
#include "scale_merge/SublatticeRelabel.h"
#include "IntegrationOutcome.h"
#include "geom_refinement/XtalOptimizer.h"   // RefinementPrior

// Integrates the predicted reflections off whatever image the caller holds: the preprocessed GPU/CPU
// buffer on the WithoutFPGA path (GPU when available), or the assembled detector image read straight,
// on the CPU, on the forced-CPU FPGA path. Keeps IndexAndRefine independent of the image representation.
using BraggIntegrateFn = std::function<std::vector<Reflection>(
    const std::vector<Reflection> &predicted, size_t npredicted, int64_t image_number)>;

// What the supercell probe (IndexAndRefine::ProbeSupercell) reads for one of the eight parity classes
// of the 2a x 2b x 2c primitive supercell in one resolution shell: class 4*(h&1) + 2*(k&1) + (l&1) in
// supercell indices, so class 0 is the adopted lattice and each of the other seven is one index-2
// superstructure. The partiality sums are for the fit I = a + b p over the class: b is the part of
// it that rocks like a Bragg reflection, a what sits at its position whatever the rocking.
struct SupercellProbeClass {
    int64_t n = 0;
    double sum_i = 0.0, sum_i_over_sigma = 0.0;
    double sum_p = 0.0, sum_pp = 0.0, sum_pi = 0.0, sum_ii = 0.0;
    SupercellProbeClass &operator+=(const SupercellProbeClass &o) {
        n += o.n;
        sum_i += o.sum_i; sum_i_over_sigma += o.sum_i_over_sigma;
        sum_p += o.sum_p; sum_pp += o.sum_pp; sum_pi += o.sum_pi; sum_ii += o.sum_ii;
        return *this;
    }
};
// [class][shell], the shells 20-5 A and 5-3 A.
using SupercellProbe = std::array<std::array<SupercellProbeClass, 2>, 8>;

// The supercell probe's reach to the run's resolution limit: the eight parity classes again, in fixed
// resolution shells from 20 A down to the prediction limit (SUPERCELL_TREND_D_A gives the shell edges),
// with a half-integer reflection counted only where no lattice reflection predicted on the same frame
// lies within the background radius r3 of it - so what is summed is its own intensity, not the tail of
// a neighbour's. A superstructure from a pseudo-translation is weakest at low resolution, where the two
// halves of the cell look alike, and grows towards the limit, which the 20-3 A band cannot show. The
// partiality sums are kept per shell too, so each shell has its rocking part (FitSupercellProbe).
inline constexpr float SUPERCELL_TREND_D_A[] = {20.0f, 8.0f, 5.0f, 4.0f, 3.3f, 2.8f, 2.4f, 2.1f, 1.9f, 1.7f,
                                                1.5f, 1.3f, 1.1f, 0.0f};
inline constexpr int SUPERCELL_TREND_SHELLS = std::size(SUPERCELL_TREND_D_A) - 1;
using SupercellTrend = std::array<std::array<SupercellProbeClass, SUPERCELL_TREND_SHELLS>, 8>;

// The index-2 supercell of a primitive lattice whose added reflections are the half-integer class of
// parity (h,k,l): the vectors t with (h,k,l).t even - twice one axis the class is odd on, and each
// other axis plus that one where the class is odd on it too. Not reduced.
CrystalLattice DoubledLattice(const CrystalLattice &primitive, const std::array<int, 3> &parity);

// One parity class of the supercell probe, fitted I = a + b p over partiality p: b (with its standard
// error) is what rocks like a Bragg reflection, a what does not.
struct SupercellProbeFit {
    double mean_i = 0.0, mean_i_over_sigma = 0.0, mean_p = 0.0;
    double a = 0.0, b = 0.0, b_se = 0.0;
};
SupercellProbeFit FitSupercellProbe(const SupercellProbeClass &c);

// The indexer calls one frame has made so far, kept by the caller across that frame's own calls. The stills
// min-pix choice indexes one frame up to four times (three min-pix, then the winner again), and the seed of
// strongest spots the indexer is handed is often the same list each time - the strongest spots are the
// large ones every min-pix keeps. The indexer answers the same list the same way, so it is asked once.
// Only within one frame: the geometry and settings the answer depends on do not change inside it.
struct FrameIndexerCalls {
    std::vector<std::pair<std::vector<Coord>, IndexerResult>> calls;
    // The answer of the last search on this frame, and the one the frame first indexed on. The spot lists
    // of one frame are one crystal seen at different min-pix, so once one list indexes, the others are
    // refined and scored from its lattice instead of searched again: the search is what costs, and on
    // the frames where several lists index it returns the same lattice for each.
    std::optional<IndexerResult> searched;
    std::optional<IndexerResult> lattice_found;
};

// The half-width of a still's prediction window against resolution, sqrt(c0^2 + (ang d*)^2 + (bw |q_z|)^2)
// (1/A, rad, relative), see IndexAndRefine::SetStillsWindow.
struct StillsWindow {
    float c0 = 0.0f;
    float ang = 0.0f;
    float bw = 0.0f;
    float q_scale = 1.0f;   // centred on the excitation error of the reciprocal lattice scaled by this
    float radial = 0.0f;    // where an off-sphere reflection is placed (BraggPredictionSettings::window_radial)
};

class IndexAndRefine {
    // When false, the current image's result is still returned via the outgoing message, but the
    // whole-run integration_outcome vector is not retained (viewer live/interactive use, which never
    // scales the accumulated run). rugnux/receiver keep it true so ScaleAllImages/merge have the data.
    const bool retain_outcomes_;
    const bool real_time;   // see the constructor
    const DiffractionExperiment& experiment;

    std::optional<CrystalLattice> indexed_lattice;

    std::optional<GoniometerAxis> axis_;

    IndexerThreadPool *indexer_;
    std::unique_ptr<RotationIndexer> rotation_indexer;

    struct IndexingOutcome {
        std::optional<CrystalLattice> lattice_candidate;
        std::vector<CrystalLattice> extra_lattice_candidates;
        std::vector<Coord> extra_lattice_rotations;
        DiffractionExperiment experiment;
        LatticeMessage symmetry{
            .centering = 'P',
            .niggli_class = 0,
            .crystal_system = gemmi::CrystalSystem::Triclinic
        };
        bool beam_center_updated = false;
        // The rotation result's twin overlap (RotationIndexerResult::TwinOverlap) in the candidate's
        // basis, in sixths: reflections with h*w[0] + k*w[1] + l*w[2] divisible by n (6 times the
        // overlap's index) are left out of integration.
        std::array<int, 3> twin_overlap_w{};
        int twin_overlap_n = 0;
        // Where the twin rotation is known: the twin partner of reflection h, in the candidate's basis,
        // is the nearest integer to twin_partner * h (row-major 3x3); twin_axis_kept[i] where axis i is
        // perpendicular to the other two, so that a reflection along it whose partner is itself or its
        // Friedel mate coincides with that partner exactly.
        std::optional<std::array<float, 9>> twin_partner;
        std::array<bool, 3> twin_axis_kept{};
        float twin_domain_share = 1.0f;   // this domain's share of the crystal (1 - the twin fraction)

        explicit IndexingOutcome(const DiffractionExperiment& experiment_ref)
            : experiment(experiment_ref) {}
    };

    mutable std::mutex reflections_mutex;
    // Holds the retained outcomes' reflections; declared before them, so it outlives them.
    ReflectionArena reflection_arena;
    std::vector<IntegrationOutcome> integration_outcome;
    std::vector<uint8_t> outcome_taken;   // moved out by TakeIntegrationOutcome: its cell still counts
    // Optional per-frame mosaicity used for Bragg prediction, indexed by image number. When set (the
    // second pass of the rotation two-pass), it overrides the per-image spot-shape estimate so prediction
    // uses the frame-order-SMOOTHED mosaicity that RotationScaleMerge already fitted in the first pass,
    // rather than re-deriving it from scratch.
    std::vector<float> prediction_mosaicity_override_;
    // Predict every node of the lattice, ignoring the centring absences of a fixed space group. Set
    // for the rotation two-pass GEOMETRY pre-pass, whose job is to measure the detector geometry from
    // spot positions and whose intensities are thrown away: rejecting the absences there costs it half
    // its events and buys nothing. Measured with an I-centred group fixed - the pre-pass fitted a
    // different error model (ISa 7.8 -> 3.6), post-refined the distance 119 um away, and the second
    // pass re-indexed 49 of 60 frames instead of 60.
    bool predict_all_centring_nodes_ = false;
    // Stills: the excitation-error window every frame predicts through, as a curve in d* (see
    // SetStillsWindow); empty, each frame predicts through twice its own profile radius.
    std::optional<StillsWindow> stills_window_;
    // The lattice centring the last prediction actually ran in: 'P' unless a user-fixed space group
    // made it reject that group's centring absences. What a caller needs to know whether the
    // integration covers every node of the lattice - a P1 merge does.
    std::atomic<char> prediction_centring_ = 'P';
    // Whether the outgoing message carries its own copy of the integrated reflections. The per-image
    // file writer and the online stream are the only readers of it - the whole-run scaling/merge reads
    // the retained outcome instead - and it is a copy of every reflection of every image, so a caller
    // that writes no per-image file switches it off.
    bool keep_reflections_in_message_ = true;
    // Stills: keep a retained frame's full reflections (IntegrationOutcome::reflections) beside the compact
    // store the merge reads. Off, a stills pass keeps the store alone.
    bool retain_full_reflections_ = false;
    // Integrate every rotation frame from the sweep's lattice, whatever fraction of its spots lie on it.
    bool integrate_every_frame_ = false;
    // Each indexed frame's cell and, on stills, its spots on its own lattice (for the consensus cell and its
    // sub-lattice test), by image number. Kept for the frames that indexed only: a probe of a sample - tens of
    // them side by side in the stills geometry trial - keeps that sample's, not an entry for every frame of the run.
    struct FrameIndexed {
        UnitCell cell;
        FrameSpotIndices spots;
    };
    std::map<int64_t, FrameIndexed> frame_indexed;

    // Supercell probe: the image numbers it reads, and what it has read (see ProbeSupercell) - per frame,
    // so the sums are formed in frame order and not in the order the workers finish the frames.
    std::vector<int64_t> supercell_probe_frames_;
    struct ProbedFrame {
        SupercellProbe probe;
        SupercellTrend trend;
        CrystalLattice primitive;
    };
    std::map<int64_t, ProbedFrame> supercell_probe_by_frame_;
    std::mutex supercell_probe_mutex_;
    void ProbeSupercellFrame(const DataMessage &msg, BraggPrediction &prediction,
                             const BraggIntegrateFn &integrate, const IndexingOutcome &outcome,
                             const BraggPredictionSettings &settings);

    IndexingOutcome DetermineLatticeAndSymmetryRotation(DataMessage &msg, float spindle_offset_deg = 0.0f);
    IndexingOutcome DetermineLatticeAndSymmetry(DataMessage &msg, FrameIndexerCalls *frame_calls);
    // indexer_->Run, answered from frame_calls where this list was already asked about on the frame.
    IndexerResult RunIndexer(const std::vector<Coord> &recip, FrameIndexerCalls *frame_calls);
    // Shared indexing path: determine the lattice/symmetry, refine geometry, and run AnalyzeIndexing.
    // Returns the outcome (ready for integration) when the frame indexes, nullopt otherwise. Both the
    // real per-image ProcessImage and the first-pass scheme validation go through this, so they cannot
    // diverge.
    // `integrating`: the frame is integrated with the outcome (ProcessImage), rather than only asked
    // whether it indexes - see RefineGeometryIfNeeded.
    std::optional<IndexingOutcome> DetermineRefineAnalyze(DataMessage &msg,
                                                          const SpotFindingSettings &spot_finding_settings,
                                                          bool integrating,
                                                          int64_t *spots_on_lattice = nullptr,
                                                          FrameIndexerCalls *frame_calls = nullptr,
                                                          float spindle_offset_deg = 0.0f);
    void RefineGeometryIfNeeded(DataMessage &msg, IndexingOutcome &outcome, bool integrating);

    // Rotation: what the per-frame refinement did to each integrated frame - the rotation taking the
    // sweep's lattice to the refined one (angle-axis, radians) and the beam centre's shift - by image
    // number.
    struct FrameRefinement {
        Coord rotation;
        float beam_dx = 0.0f, beam_dy = 0.0f;
    };
    bool collect_frame_refinement_ = false;
    std::map<int64_t, FrameRefinement> frame_refinement_;
    std::optional<RefinementPrior> refinement_prior_;
    std::mutex frame_refinement_mutex_;
    void QuickPredictAndIntegrate(DataMessage &msg,
                                 const SpotFindingSettings &spot_finding_settings,
                                 BraggPrediction &prediction,
                                 const BraggIntegrateFn &integrate,
                                 const IndexingOutcome &outcome,
                                 const BraggIntegrateFn &probe_integrate);

    // Where the indexer failed rather than found nothing: how often, and the first failure as thrown.
    // The frame is left unindexed, as one the indexer never got to; the caller decides the rest.
    mutable std::mutex indexer_error_mutex_;
    int64_t indexer_errors_ = 0;
    std::exception_ptr first_indexer_error_;
    void RecordIndexerError(std::exception_ptr e);

    // Stills: the lattice a frame starts from in place of the indexer's search (SetLatticeSeed), by image number.
    std::mutex lattice_seed_mutex_;
    std::map<int64_t, CrystalLattice> lattice_seed_;

    std::unique_ptr<ReindexAmbiguityResolver> reindex_resolver;
    void ScaleImage(DataMessage &msg, std::span<Reflection> reflections, CrystalLattice &latt);
public:
    // real_time: bound the per-image geometry refinement by WALL CLOCK, as online acquisition must, it
    // having a real budget. Offline (rugnux, the viewer) passes false and it is bounded by iteration
    // count instead, so the same file reprocesses to the same answer regardless of what else the
    // machine was doing.
    IndexAndRefine(const DiffractionExperiment &x, IndexerThreadPool *indexer, bool retain_outcomes = true,
                   bool real_time = false);

    // An indexer that fails says nothing about the frame and everything about the machine, so it is
    // not a frame that did not index. Online, a collection goes on and reports how often it happened
    // (GetIndexerErrorCount); offline, the run stops on it (RethrowIndexerError).
    int64_t GetIndexerErrorCount() const;
    void RethrowIndexerError() const;   // the first failure, if there was one
    void ForceRotationIndexerLattice(const CrystalLattice& lattice);
    void ForceRotationIndexerResult(const RotationIndexerResult& result);
    // Supply a per-frame (by image number) mosaicity for prediction, overriding the per-image estimate.
    void SetPredictionMosaicityOverride(std::vector<float> mosaicity_per_frame) {
        prediction_mosaicity_override_ = std::move(mosaicity_per_frame);
    }
    // Stills: predict every frame through |dist_ewald| <= sqrt(c0^2 + (ang d*)^2 + (bw |q_z|)^2), a window
    // that follows the run's rocking width, in place of twice the frame's own profile radius. Empty
    // returns to the per-frame window.
    void SetStillsWindow(std::optional<StillsWindow> w) { stills_window_ = w; }
    // Stills: the frame `image` (DataMessage::number) starts from this lattice instead of the indexer's search -
    // a neighbouring frame's of the same wedge, turned by the spindle - and is refined and accepted from there
    // exactly as a lattice the indexer found. Empty clears it.
    void SetLatticeSeed(int64_t image, std::optional<CrystalLattice> lattice);
    // Predict the centring-absent reflections too, even with a fixed space group - see the member.
    void PredictAllCentringNodes(bool on) { predict_all_centring_nodes_ = on; }
    // The centring prediction ran in - see the member.
    char GetPredictionCentring() const { return prediction_centring_; }
    // Whether the outgoing message keeps its own copy of the reflections - see the member.
    void KeepReflectionsInMessage(bool on) { keep_reflections_in_message_ = on; }
    // See the member.
    void RetainFullReflections(bool on) { retain_full_reflections_ = on; }
    // See the member.
    void IntegrateEveryFrame(bool on) { integrate_every_frame_ = on; }

    // Returns whether the frame indexed (a lattice was found and refined). Integration, when it runs,
    // is a further step gated on quick_integration.
    // probe_integrate integrates the supercell probe's reflections (ProbeSupercell); a caller that
    // gives none takes no part in the probe.
    // frame_calls, where given, carries the indexer calls this frame already made (FrameIndexerCalls).
    void ProcessImage(DataMessage &msg, const SpotFindingSettings &settings,
                      BraggPrediction &prediction, const BraggIntegrateFn &integrate,
                      const BraggIntegrateFn &probe_integrate = {},
                      FrameIndexerCalls *frame_calls = nullptr);

    // Does the lattice each frame is refined on have an index-2 superstructure? On the given frames,
    // after the frame's own integration, predict the 2a x 2b x 2c supercell of its PRIMITIVE lattice
    // (the per-frame refinement and geometry unchanged), integrate it out to 3 A, and sum the eight
    // parity classes in two shells over 20-3 A (SupercellProbe). Class 0 is the lattice itself; the
    // other seven are the seven index-2 superlattices, at most one of which a single doubling fills.
    // The probe's integrations are the caller's to keep out of anything else it counts.
    void ProbeSupercell(std::vector<int64_t> image_numbers);
    [[nodiscard]] SupercellProbe GetSupercellProbe();
    [[nodiscard]] SupercellTrend GetSupercellTrend();

    // Rotation: the integrated frames (ProcessImage) are refined under this prior; the frames only asked
    // whether they index keep the free refinement.
    void SetRefinementPrior(std::optional<RefinementPrior> prior) { refinement_prior_ = prior; }
    // Rotation: remember what the refinement did to each integrated frame, for EstimateRefinementPrior.
    void CollectFrameRefinement() { collect_frame_refinement_ = true; }
    // The prior's widths from the collected frames (see the .cpp); empty for a run with too few
    // refined frames to say.
    std::optional<RefinementPrior> EstimateRefinementPrior();
    static constexpr int REFINEMENT_NEIGHBOURS = 3;
    // Floors on the widths, far below what a crystal is ever measured to drift: they only keep the
    // prior's weight finite on a perfectly still track.
    static constexpr double MIN_PRIOR_ORIENTATION_RAD = 1e-5;
    static constexpr double MIN_PRIOR_BEAM_PX = 1e-3;
    // The primitive lattice the parity classes are indexed in (the highest probed frame's; only its metric
    // is meant to be read), so a class can be turned into the cell it would double to.
    [[nodiscard]] std::optional<CrystalLattice> GetSupercellProbePrimitive();
    // Index a single frame (no integration) with the current forced rotation lattice; used to score
    // first-pass sampling schemes on the real per-image path. Returns whether the frame indexed.
    bool IndexFrameOnly(DataMessage &msg, const SpotFindingSettings &settings,
                        FrameIndexerCalls *frame_calls = nullptr);
    // How many of this frame's spots lie on the forced rotation lattice, whatever the per-frame gate
    // then makes of them. The first pass's acceptance test counts spots over the validation set rather
    // than frames, so it needs the count from the sparse frames IndexFrameOnly refuses too.
    // `spindle_offset_deg` turns the rotation lattice by that much more than the frame's own angle: the
    // first pass's null, the same spots claimed at a wrong spindle angle.
    int64_t CountSpotsOnLattice(DataMessage &msg, const SpotFindingSettings &settings,
                                float spindle_offset_deg = 0.0f);
    IndexAndRefine& ReferenceIntensities(std::vector<MergedReflection> &reference);

    ScalingResult ScaleAllImages(const std::vector<MergedReflection> &reference, size_t nthreads = 0);

    std::optional<RotationIndexerResult> FinalizeRotationIndexing();

    // Re-refine a lattice with its metric constrained to one crystal system, against the rotation
    // indexing's own accumulated spots - for a caller that has adopted a symmetry the indexing never
    // refined under. Empty for a run with no rotation indexer. See RotationIndexer::RefineConstrained.
    [[nodiscard]] std::optional<RotationIndexer::ConstrainedRefit>
    RefineRotationLatticeConstrained(const CrystalLattice &latt, gemmi::CrystalSystem system) const;

    // The cell most frames indexed on; de novo stills, the sub-lattice of it the frames' spots call for
    // (TestSubLattices), whose outcome is written to `sub_lattice` when given.
    std::optional<UnitCell> GetConsensusUnitCell(SubLatticeTest *sub_lattice = nullptr) const;

    std::vector<IntegrationOutcome> &GetIntegrationOutcome();
    // The retained outcome of one image, moved out: what is left in its place is empty. Safe beside the
    // analysis of other images.
    IntegrationOutcome TakeIntegrationOutcome(int64_t image);
    const std::vector<IntegrationOutcome> &GetIntegrationOutcome() const;
    // Where the retained outcomes' reflections are kept (see there), and with them each still's indexed spots.
    ReflectionArena &GetReflectionArena() { return reflection_arena; }
    // A still's indexed spots, kept for the consensus cell's sub-lattice test: how many there are of image i.
    [[nodiscard]] size_t FrameSpotCount(int64_t image) const;
    // What was integrated of image i - its retained outcome and its spots - dropped, for a frame that is to be
    // integrated again: its reflection arena's blocks are then given back once nothing else is in them.
    void ForgetFrame(int64_t image);
};
