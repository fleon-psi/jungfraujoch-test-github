// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// Private to the Rugnux implementation files, like RugnuxPipeline.h: the first pass of a rotation
// run (Rugnux::FirstPassRotationIndexing) as the state its steps share - the spot cache, the
// validation frames, the sampling schemes, the spot-list settings the run stands on - and one
// member function per step. FirstPassRotationIndexing itself is the ordered list of the steps; the
// standing lattice (FirstPass) goes in and comes out of each of them.
//
// RugnuxFirstPass.cpp: the shared machinery (spots, scoring, schemes, the ladder) and the order.
// RugnuxFirstPassRescues.cpp: the rescues and hypotheses that may replace the standing lattice.
// RugnuxFirstPassAccept.cpp: the no-crystal test and what the run takes from the accepted lattice.

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "RugnuxPipeline.h"
#include "../common/AzimuthalIntegrationProfile.h"
#include "../image_analysis/MXAnalysisWithoutFPGA.h"

// Whether `larger` is a sub-lattice of `smaller`: every vector of the larger cell an integer combination
// of the smaller cell's. What makes two integer-related lattices an axis-harmonic pair (ScoreSchemes).
bool SubLatticeOf(const CrystalLattice &smaller, const CrystalLattice &larger);

namespace rugnux_internal {
    // A candidate lattice of the first pass and what it scored on the validation frames; no result
    // (score -1) where nothing indexed. An indexer that failed is not that: it throws (RunIndexing).
    struct FirstPass { std::optional<RotationIndexerResult> result; int score = -1; std::string name; double vol = 0.0; };

    // Two results are one lattice when their Niggli-reduced primitive edges agree within 2 % (the
    // battery's lattice-identity test), whatever setting or class each is held in.
    inline bool SameLattice(const RotationIndexerResult &a, const RotationIndexerResult &b) {
        const auto edges = [](const RotationIndexerResult &r) {
            const auto uc = r.lattice.ToPrimitive(r.search_result.centering).NiggliReduce().GetUnitCell();
            std::array<double, 3> e = {uc.a, uc.b, uc.c};
            std::sort(e.begin(), e.end());
            return e;
        };
        const auto ea = edges(a), eb = edges(b);
        for (int i = 0; i < 3; i++)
            if (std::abs(eb[i] - ea[i]) > 0.02 * ea[i])
                return false;
        return true;
    }
}

struct Rugnux::FirstPassRun {
    FirstPassRun(Rugnux &rx, PipelineLocals &p);

    using FirstPass = rugnux_internal::FirstPass;
    using SchemeIndexers = std::vector<std::unique_ptr<RotationIndexer>>;
    using Schemes = std::vector<std::pair<std::string, std::vector<int>>>;
    // The pooled evidence for one candidate lattice: the validation frames' non-ice spots, how many
    // of them lie on the candidate, and how many a wrong spindle angle still puts there.
    using PooledEvidence = ValidationSpotEvidence;

    // --- The steps, in the order FirstPassRotationIndexing takes them ---

    // The spots of every frame the pass is certain to want, in one batch.
    void PrefetchCertainFrames();
    // The schemes, indexed and scored, with the speculative passes started beside them.
    FirstPass IndexSchemes();
    FirstPass AxisSignRescue(FirstPass best);
    // Whether the file leaves the rotation axis open (see AxisHypotheses), not yet decided by this run.
    bool AxisOpen() const;
    // The sign rescue widened to every axis the file may have meant, where it leaves the axis open.
    FirstPass AxisHypotheses(FirstPass best);
    // In-plane directions of the axis grid for a turn the file states no axis for, degrees apart.
    static constexpr int AXIS_GRID_STEP_DEG = 10;
    // The step given with --oscillation against the file's own: reports, never replaces.
    void StepCheck(const FirstPass &best);
    // The beam-centre check; sets long_axis_asked where it has asked the long-axis hypothesis itself.
    FirstPass BeamCentreCheck(FirstPass best, bool &long_axis_asked);
    FirstPass LongAxisHypothesis(FirstPass standing);
    // Its searches, started ahead of it (see long_axis_spec): the coarse one beside the file centre's
    // schemes, the re-index of what that offers beside the beam-centre check.
    void StartLongAxisCoarse();
    void StartLongAxisReindex(const FirstPass &standing);
    FirstPass AddEndWedge(FirstPass bp, IndexerThreadPool &pool, IndexAndRefine &idx);
    void ReleaseSpotEngines();
    // Throws where the pass ends with no lattice at all.
    void RequireLattice(const FirstPass &best) const;
    FirstPass SubLatticeHypothesis(FirstPass best);
    FirstPass TwinCompositeHypothesis(FirstPass best);
    FirstPass Pass1Fallback(FirstPass best);
    // Pass 1's lattice refit at the rotation scale the pass runs at (see Pass1Fallback).
    RotationIndexerResult RefitAtScale(RotationIndexerResult pass1_lattice);
    RotationIndexerResult Pass1LatticeHere();
    std::optional<FirstPass> FirstPassLadder(int score_before, int min_gain, int min_score);

    // The pooled spots of the validation frames on the lattice the pass ended on, and their share.
    struct Verdict {
        PooledEvidence evidence;
        double pooled = 0.0;
        double pooled_chance = 0.0;
    };
    Verdict MeasureVerdict(const FirstPass &best, const std::vector<double> &first_pass_key,
                           const std::optional<ValidationSpotEvidence> &memo_hit);
    // Throws where the lattice does not beat chance.
    void RejectChanceLattice(const FirstPass &best, const Verdict &v) const;
    void AdoptLattice(const FirstPass &best, const Verdict &v);
    void StartLeftoverCensus(const FirstPass &best);
    void ReportTiltWalk(const FirstPass &best);
    void MeasureSpotBudget(const FirstPass &best);
    void Pass1SupercellGuard(const FirstPass &best);

    // --- The beam-centre check, by case ---

    // The two centres the check compares.
    struct Centres {
        BeamCenterEstimate measured;
        float header_x = 0.0f, header_y = 0.0f;
        float measured_x = 0.0f, measured_y = 0.0f;
        float moved = 0.0f;
    };
    FirstPass IndexAtMeasuredCentre();
    FirstPass CentreWhenFileFails(FirstPass best, FirstPass alt, const Centres &c, bool &long_axis_asked);
    FirstPass CentreByPooledSpots(FirstPass best, FirstPass alt, const Centres &c, bool &long_axis_asked);
    FirstPass CentreWhenBothIndex(FirstPass best, const FirstPass &alt, const Centres &c);
    FirstPass CentresDisagree(FirstPass best, const FirstPass &alt, const Centres &c, double ratio);

    // --- The machinery the steps share ---

    std::optional<float> RotAngle(int ordinal) const;
    std::vector<SpotToSave> FindSpots(MXAnalysisWithoutFPGA &analysis, AzimuthalIntegrationProfile &profile,
                                      JFJochReaderRawImage &img, int ordinal);
    static void UseGpuOfWorker(size_t t);
    void PrefetchSpots(const std::vector<int> &ordinals);
    void TryBeamCenter(float x, float y);
    void RestoreBeamCenter(float x, float y);
    // Each on the validation frames, or on the frames given.
    std::vector<Coord> ValidationCloud(const RotationIndexerResult &r);
    std::vector<Coord> ValidationCloud(const RotationIndexerResult &r, const std::vector<int> &frames);
    int CountIndexed(IndexAndRefine &idx, const RotationIndexerResult &r);
    int CountIndexed(IndexAndRefine &idx, const RotationIndexerResult &r, const std::vector<int> &frames);
    std::pair<int64_t, int64_t> PooledOnLattice(IndexAndRefine &idx, const RotationIndexerResult &r, float offset_deg,
                                                const std::vector<int> &frames);
    PooledEvidence MeasurePooled(IndexAndRefine &idx, const RotationIndexerResult &r);
    PooledEvidence MeasurePooled(IndexAndRefine &idx, const RotationIndexerResult &r, const std::vector<int> &frames);
    std::pair<int64_t, int64_t> DroppedNodeSpots(IndexAndRefine &idx, const RotationIndexerResult &r, const Coord &t,
                                                 int p, const std::vector<int> &frames, float offset_deg = 0.0f);
    int64_t MeasureBudget(IndexAndRefine &idx, const RotationIndexerResult &r);
    std::unique_ptr<RotationIndexer> FeedScheme(IndexerThreadPool &pool, const std::vector<int> &ordinals,
                                                const DiffractionExperiment *x = nullptr);
    SchemeIndexers FeedSchemes(IndexerThreadPool &pool, const DiffractionExperiment *x = nullptr);
    static void RunIndexing(const std::vector<RotationIndexer *> &ris);
    static void RunIndexing(const SchemeIndexers &ris);
    FirstPass ScoreSchemes(const SchemeIndexers &ris, IndexAndRefine &idx, const Schemes *named = nullptr,
                           FirstPass bp = {});
    FirstPass PickBest(IndexerThreadPool &pool, IndexAndRefine &idx,
                       const std::function<void()> &alongside = {});
    void ApplyState(const FirstPassState &st);
    void StartCentreSpeculation();
    // How long an axis the detector separates the rows of, for the spots the run has.
    struct LongAxisReach {
        float width_px = 0.0f, resolvable_A = 0.0f, bound_A = 0.0f;
    };
    LongAxisReach LongAxisBound() const;
    // The settings of the coarse search, and of the re-index of the cell `x` holds.
    IndexingSettings LongAxisCoarseSettings(float bound_A) const;
    IndexingSettings LongAxisReindexSettings(const DiffractionExperiment &x) const;
    // The coarse cells other than the standing lattice, each once.
    static std::vector<UnitCell> LongAxisOffers(const SchemeIndexers &ris, const FirstPass &standing);

    // --- Near ties ---
    //
    // A decision whose margin lies within NEAR_TIE_SIGMA standard deviations of its own noise was
    // taken on noise: the line names the alternative that has to be carried forward beside it. The
    // noise is the comparison's own - binomial for a count of validation frames (on
    // n = validation.size(), p = (k + 1/2) / (n + 1)), Poisson for counts of spots or reflections,
    // and for two pooled spot shares the binomial standard error ValidationEvidencePrefers uses.
    // Each returns whether the decision is a near tie.
    static constexpr double NEAR_TIE_SIGMA = 2.0;
    // The largest index of a twin's coincidence lattice the twin-composite hypothesis asks about.
    static constexpr int TWIN_COMPOSITE_MAX_INDEX = 10;
    std::string PassTag() const;
    // A frame count as the log gives it: "k/N", or "no lattice" for a pass that found none.
    std::string Frames(int score) const;
    bool NearTie(const std::string &decision, const std::string &a, const std::string &b,
                 double margin, double noise, const char *model) const;
    // Two frame counts, a against b; never a tie where neither reaches the run's floor of a sixth.
    bool NearTieFrames(const std::string &decision, const std::string &a, int ka,
                       const std::string &b, int kb) const;
    // A frame count against the gate it is compared with.
    bool NearTieGate(const std::string &decision, const std::string &what, int score, double gate) const;
    // Two counts of spots or reflections.
    bool NearTieCounts(const std::string &decision, const std::string &a, int64_t na,
                       const std::string &b, int64_t nb) const;
    // Two lattices' pooled validation evidence, a the standing one.
    bool NearTiePooled(const std::string &decision, const std::string &a, const PooledEvidence &ea,
                       const std::string &b, const PooledEvidence &eb) const;

    // A near tie is decided on the validation frames and late_validation together - the comparison made
    // again, unchanged, a gate set at a share of the validation frames at the same share of all of
    // them. Offline that is the decision; live the pass acts on the validation frames at once, and this
    // is the re-check, which Run() makes once the rest of the sweep is in (Rugnux::decide_late_). A
    // decision that is not a near tie never reads later frames; nor does one on a sweep the first
    // part already covers, where there is nothing later to read (late_validation, below).
    //
    // Whether this near tie is decided on all the frames now: offline, on the re-check, and on the run
    // Run() makes again where a re-check ended elsewhere. Otherwise it notes that the pass carried one.
    bool DecideLate() const;
    // The validation frames followed by late_validation.
    std::vector<int> AllValidationFrames() const;
    // A frame count on the validation frames, plus `late` on late_validation, over the gate set at
    // `gate` of the validation frames: the same share of all of them.
    bool LateOverGate(int score, int late, double gate) const;
    // `early` and `late` are the decision on the validation frames alone and on all of them.
    void LogDecidedLate(const std::string &decision, const std::string &what, bool early, bool late) const;

    // --- State ---

    Rugnux &rx;
    Logger &logger;
    ProcessResult &result;
    const bool geometry_prepass;
    const int start_image;
    // Every frame the first pass reads is in the first part of the sweep (Rugnux::PrepassEnd).
    const int early_images;
    const std::shared_ptr<const JFJochReaderDataset> &dataset;
    AzimuthalIntegrationMapping &mapping;
    std::unique_ptr<IndexerThreadPool> &indexer_pool;
    std::unique_ptr<IndexAndRefine> &indexer;
    const float indexing_bound_A;
    std::future<LeftoverLatticeCensus> &census_future;

    // Spots for a first-pass image ordinal, cached (a frame is reused across schemes and the
    // validation set; re-finding is expensive on the --redo-rotation-spots path). The workers below
    // hand their spots back and this thread puts them in, so the map itself is still only ever
    // touched from here and needs no locking.
    std::map<int, std::vector<SpotToSave>> spot_cache;
    // The azimuthal mapping the first pass finds its spots against. It is `mapping` until a
    // beam-centre hypothesis moves the centre, and the hypothesis's own mapping while it stands -
    // the mapping is where the resolution of every pixel and the finder's radial background bins
    // come from, and both move with the centre.
    const AzimuthalIntegrationMapping *spot_mapping = &mapping;

    // The workers PrefetchSpots finds spots on, each with an analysis engine it keeps (see there).
    const int spot_workers;
    struct SpotEngine {
        // Before the analysis engine, which page-locks these bytes for its uploads and
        // unregisters them when it is destroyed: it must not outlive the buffer it was given.
        JFJochReaderRawImage raw_image;
        std::unique_ptr<MXAnalysisWithoutFPGA> analysis;
        std::unique_ptr<AzimuthalIntegrationProfile> profile;
        // Give the engine back with the buffer last. Not by assigning a fresh SpotEngine over it: a
        // move-assignment goes in declaration order, so it freed raw_image's bytes while the engine
        // still had them page-locked, and unregistered them only afterwards - by then the address
        // could belong to another thread's buffer, whose copies the driver then took through the
        // stale registration (and whose cudaMallocHost it refused).
        void Release() {
            profile.reset();
            analysis.reset();
            raw_image = {};
        }
    };
    std::vector<SpotEngine> engines;
    int prefetch_batches = 0;
    double prefetch_time_s = 0.0;

    // Evaluating a beam-centre hypothesis means re-finding the spots at that centre. The spot
    // POSITIONS do not move with the centre - which is why the cache is keyed by image alone - but
    // the spot LIST does: every spot's d, the ice-ring flag, the resolution mask the finder
    // applies, the high-resolution gap cut and the strongest-N budget are all radial, and the
    // adaptive finder's ring background is binned about the centre. Scoring a trial centre against
    // spots found at the file's puts the trial in a world the run never enters: measured, a centre
    // scored 42/60 as a trial and 5/60 when that same value was given on the command line.
    //
    // A trial therefore gets its own azimuthal mapping, its own engines and its own cache, and the
    // starting centre's spots are PARKED rather than thrown away - a hypothesis that is not adopted
    // has to leave the rest of the run exactly as it found it.
    std::unique_ptr<AzimuthalIntegrationMapping> trial_mapping;
    std::map<int, std::vector<SpotToSave>> home_spot_cache;

    // How many validation frames a candidate global lattice actually indexes per image, scored on
    // the *real* per-image path (force the candidate, then run the same indexing+refinement the
    // main loop uses). A cell that merely fits the accumulated first-pass cloud (a spurious
    // sub-lattice from an under-sampled scheme) indexes few frames, while the true cell indexes
    // many - this is the discriminator that lets the best scheme win.
    const std::vector<int> validation = rugnux_internal::select_equally_spaced_image_ordinals(
        early_images, std::min(early_images, 60));
    // As many frames of the rest of the sweep, [early_images, images_to_process), equally spaced over
    // it: read only to decide a near tie (see there).
    const std::vector<int> late_validation;

    const float index_tol = rx.experiment_.GetIndexingSettings().GetTolerance();

    // The run's spot-finding settings, with indexing on: what a validation frame is indexed under.
    SpotFindingSettings validation_settings;

    // How many spot-finding keys first_pass_spots_ holds; a handful covers a run, the oldest go first.
    static constexpr size_t MAX_SPOT_KEYS = 8;
    // How far ahead of itself FeedScheme keeps the spot cache.
    static constexpr int SPOT_PREFETCH_CHUNK = 64;
    size_t first_pass_spots_per_image = 0;   // 0 = the indexer's own default

    // Sampling schemes, tried in order of preference. We index each and keep the one that indexes
    // the most frames; the schemes cover complementary failure modes and no single one is best for
    // every crystal:
    //  - "spread": images spread over the first part of the rotation (PrepassEnd) - wide angular range,
    //    coarse stride; the long-standing default, best for typical crystals.
    //  - "wedge": consecutive frames from the clean start - native stride keeps each reflection's
    //    rocking curve continuous across frames, so the FFT can trace a long axis whose fine
    //    reciprocal spacing the coarse spread cannot resolve (e.g. an F-cubic cell viewed down
    //    [111]); bounded by the accumulation cap to the least radiation-damaged early wedge.
    std::vector<int> all_consecutive;
    std::vector<int> spread_ordinals;
    Schemes schemes;
    // A third sample of the same frames, asked only when nothing else indexes a majority (see
    // AddEndWedge): the wedge read back from the END of the first part. Which orientations a sweep
    // passes through first is chance, and the first part can open on frames that see the long axis
    // badly - measured on a sparse crystal with a ~390 A axis, the spread and the wedge over its
    // first 120 deg returned wrong cells (5/60 and 0/60 validation frames) at every spread density
    // tried, while consecutive frames from 60 deg on indexed 60/60. Still inside [start,
    // PrepassEnd), so nothing before pass 2 waits for the rest of the sweep.
    Schemes end_wedge;

    // What the run is CURRENTLY reading each frame at. It starts at what the file asked for, and
    // only an ADOPTED rung moves it. Every rung the ladder tries is put back to this, so a rung
    // tried and rejected leaves nothing behind - and a later pass that finds no rung restores what
    // an earlier pass adopted rather than resetting the run to the defaults.
    const std::optional<float> first_pass_file_d_min;
    FirstPassState committed;

    // The beam-centre check below runs a second first pass at the centre measured from the
    // background, and it reads the first one's answer only after that pass is over. So the spots at
    // the measured centre are found, and both schemes fed and indexed, here beside the file centre's
    // pass - on a copy of the experiment at that centre, with workers, a mapping and a spot list of
    // their own - and taken at the check's place only if what they read is still what the run has
    // there (the experiment with its rotation angles, SpotFindingKey at the measured centre, the spot
    // budget); otherwise that pass is run there as before. The schemes are scored there in either
    // case, on the run's own indexer.
    //
    // Only with a second GPU: on one card the two passes share the card and the reader, and measured,
    // running them side by side saved nothing. There the check runs its pass after the first, as it
    // always did. With two or more its spot finding spreads over all the cards, as the first pass's
    // does: the file centre's spot finding is over long before this pass's, so this one is what the
    // first pass waits on.
    struct CentreSpeculation {
        std::vector<double> experiment_key;
        std::vector<double> key;
        size_t spots_per_image = 0;
        std::unique_ptr<DiffractionExperiment> experiment;
        std::unique_ptr<PixelMask> mask;
        std::unique_ptr<AzimuthalIntegrationMapping> mapping;
        std::map<int, std::vector<SpotToSave>> spots;
        SchemeIndexers ris;
        std::future<void> done;   // last, so it is waited for before the rest goes
    };
    std::optional<CentreSpeculation> centre_spec;

    // The long-axis hypothesis's FFT searches need only the fed spots and the experiment, and leave
    // most of the machine idle (the card does a few percent of the work). So they are started ahead of
    // it, on a copy of the experiment and a pool of their own: the coarse search beside the file
    // centre's schemes, and the re-index of each cell it offers beside the beam-centre check. The
    // hypothesis then asks the same questions and RotationIndexer's memo, keyed on everything an
    // indexer reads, answers them; where the run has moved in between (another centre or axis sign)
    // the keys differ and it indexes as before. Nothing here is read but the memo.
    struct LongAxisSpeculation {
        std::unique_ptr<DiffractionExperiment> experiment;
        std::unique_ptr<IndexerThreadPool> own_pool;   // none where the run's pool is wide enough
        SchemeIndexers ris;
        std::shared_future<void> done;   // last, so it is waited for before the rest goes
    };
    std::vector<LongAxisSpeculation> long_axis_spec;
    // The experiment the coarse search was started on.
    std::vector<double> long_axis_spec_key;
    void StartLongAxisSearch(std::unique_ptr<DiffractionExperiment> x, const IndexingSettings &settings, bool own_pool);
    void JoinLongAxisSpeculation();
};
