// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <array>
#include <atomic>
#include <condition_variable>
#include <future>
#include <memory>
#include <mutex>
#include <map>
#include <cmath>
#include <limits>
#include <functional>
#include <optional>
#include <ostream>
#include <string>
#include <vector>

#include "../common/DiffractionExperiment.h"
#include "../common/PixelMask.h"
#include "../common/DetectorModules.h"
#include "../common/HostMemory.h"
#include "../common/AzimuthalIntegrationMapping.h"
#include "../common/CrystalLattice.h"
#include "../common/JFJochException.h"
#include "../common/Reflection.h"            // MergedReflection
#include "../common/JFJochMessages.h"        // DataMessage
#include "../common/JFJochReceiverPlots.h"   // MeanProcessingTime
#include "../image_analysis/spot_finding/SpotFindingSettings.h"
#include "../image_analysis/spot_finding/SpotUtils.h"   // PowderRings
#include "../image_analysis/ReflectionArena.h"   // ObservationSpill
#include "../image_analysis/scale_merge/Merge.h"   // MergeStatistics
#include "../image_analysis/scale_merge/ReferenceFreeReindex.h"   // CellMetric
#include "../image_analysis/scale_merge/TwinningAnalysis.h"   // TwinningAnalysisResult
#include "../image_analysis/scale_merge/CentreOfSymmetry.h"   // CentreOfSymmetryResult
#include "../image_analysis/scale_merge/StillsPartialityRefine.h"   // StillsPartialityRefine::RunWidth
#include "../image_analysis/IndexAndRefine.h"   // StillsWindow
#include "../image_analysis/structure_refinement/MonomerLibrary.h"   // RestraintDictionary
#include "../image_analysis/scale_merge/TranslationalNCS.h"   // TranslationalNCSResult
#include "../image_analysis/scale_merge/IceRingVerdict.h"   // IceRingZoneVerdict
#include "../image_analysis/scale_merge/IceRingIntensity.h"
#include "../image_analysis/indexing/HarmonicContamination.h"  // HarmonicContaminationResult
#include "../image_analysis/geom_refinement/CellEsd.h"   // CellEsd
#include "../image_analysis/structure_refinement/ModelValidation.h"                  // ModelValidationResult
#include "../image_analysis/structure_refinement/MolecularReplacement.h"            // MolecularReplacementResult
#include "../image_analysis/structure_refinement/Refinement.h"                      // RefinementResult
#include "../image_analysis/indexing/LeftoverLattices.h"                 // LeftoverLatticeCensus
#include "ReportDocument.h"                   // ReportWarning, PathologyCode
#include "../image_analysis/scale_merge/SearchSpaceGroup.h"   // SearchSpaceGroupResult
#include "../image_analysis/scale_merge/CrystalSetting.h"     // MetricViolation, MAX_METRIC_VIOLATION
#include "../image_analysis/geom_refinement/PostRefine.h"     // PostRefineResult
#include "../image_analysis/geom_refinement/XtalOptimizer.h"  // RefinementPrior
#include "../image_analysis/geom_refinement/BeamCenterFromBackground.h"   // BeamCenterEstimate
#include "../image_analysis/geom_refinement/GeometryRefiner.h"   // GeomRefineFrame
#include "../image_analysis/rotation_indexer/RotationIndexer.h"   // RotationIndexerResult
#include "../image_analysis/geom_refinement/PowderCalibration.h"   // CalibrationMethod, CalibrationResult
#include "../image_analysis/WriteReflections.h"   // OutputProvenance
#include "../image_analysis/bragg_integration/SpotWidth.h"       // FluxCurve
#include "../image_analysis/image_preprocessing/SaturationCeiling.h"   // saturation_ceiling::Histogram
#include "../image_analysis/bragg_integration/SpotFootprint.h"   // FootprintSpot
#include "../image_analysis/bragg_integration/BackgroundAperture.h"   // background_aperture::Tally
#include "DiagnosticOutput.h"                                     // PerImagePlot

class JFJochReader;
class JFJochHDF5Reader;
struct JFJochReaderRawImage;
struct PipelineLocals;   // RugnuxPipeline.h, private to the implementation
class GPUMerge;         // CUDAWrapper.h
class IndexerThreadPool;

// Offline reprocessing of a stored Jungfraujoch HDF5 dataset, shared by rugnux (all of its --mode
// values that read images), the viewer and the broker. The full workflow lives here, not in the CLIs:
// setup, an optional two-pass rotation-indexing pre-pass, a parallel per-image loop (std::thread),
// an optional scaling/merging post-pass. It reads and writes no file: what it makes is returned in
// ProcessResult (RugnuxOutputs) and handed to RugnuxImageSink, and the caller writes it
// (RugnuxOutputFiles.h). The detector geometry and all algorithm settings are configured on the
// DiffractionExperiment by the caller; ProcessConfig only carries run control. Cancellable from any
// thread (e.g. SIGINT or a GUI button) via Cancel().
enum class ProcessMode {
    AzimuthalIntegration,   // preprocess + azimuthal integration only (rugnux --mode=azint)
    FullAnalysis,           // spot finding + indexing + refinement + integration (rugnux --mode=mx)
    Calibration             // detector geometry from powder rings (rugnux --mode=calibration)
};

// Where the per-image analysis of an output pass goes as it is made: rugnux and the viewer put it in
// <prefix>_process.h5 (ProcessFileSink, RugnuxOutputFiles.h). Called from one thread at a time.
// The image workers a card takes: as many as keep half of its memory (about 24 bytes a detector pixel each), at most
// `most` (Rugnux::GPUWorkersPerCard); and those of a per-image loop: 16 a card, at most nthreads, nthreads without a
// GPU (Rugnux::ImageWorkers). Also the live stills analysis's.
int GPUWorkersPerCard(int64_t pixels, int most);
// The card a run's role goes on (Rugnux::Card): role 0 is its main merge, 1 its quality guard and probes, 2 the
// all-observations arm, 3 a merge ahead - counted on from the run's home card (ProcessConfig::gpu_home_card), so
// that runs side by side on different home cards keep their merges apart. Card 0 without a card.
int32_t RoleCard(int32_t home, int32_t role, int32_t cards);
// A card a copy of the merge engine may go on (RockingWidthCopyCards): its total memory and how many engines of the
// run it holds already.
struct CardRoom {
    int32_t card = 0;
    size_t total_bytes = 0;
    int engines = 0;
};
// The cards of at most `copies` copies of an engine of `engine_bytes`, one card each: every copy on the card of
// `rooms` holding the fewest engines - the first in their order on a tie - where one more engine and
// `reserved_bytes` fit its total memory. Fewer where the cards hold no more. Decided on totals and counts only, so
// that where the copies go never depends on the moment.
std::vector<int32_t> RockingWidthCopyCards(std::vector<CardRoom> rooms, size_t copies, size_t engine_bytes,
                                           size_t reserved_bytes);
int ImageWorkers(int64_t pixels, int nthreads);

class RugnuxImageSink {
public:
    virtual ~RugnuxImageSink() = default;
    // A pass starts. `label` tells its files apart from the answer's: empty for every pass but the
    // doubled cell's, which is "_doubled" (ProcessResult::DoubledCell).
    virtual void Start(const StartMessage &start, const std::string &label) = 0;
    virtual void Write(const DataMessage &msg) = 0;
    virtual void End(const EndMessage &end) = 0;
    // A write failed: drop the pass's file, leaving nothing behind; the pass's End is then a no-op.
    virtual void Abandon() = 0;
};

struct ProcessConfig {
    ProcessMode mode = ProcessMode::FullAnalysis;

    int start_image = 0;
    int end_image = -1;     // -1 => to the end of the dataset
    int stride = 1;
    int nthreads = 1;
    // True when -N was left at its default and nthreads above is just the machine's thread count.
    // The per-image loop is capped in that case (see RunPipeline); an explicit -N never is.
    bool nthreads_auto = false;

    // The host memory the run plans against, in bytes; 0 (the default) takes the machine's
    // (DefaultHostMemoryBudget). It decides only what runs side by side - never a number - so a caller
    // setting it (the tests do) changes the run's time and its memory, and nothing it writes.
    size_t host_memory_budget_bytes = 0;

    // The image workers the run puts on a card at most - in its image passes, pre-scan and first passes
    // (Rugnux::GPUWorkersPerCard); 0: as many as keep half of the card. Set for a sweep of a joint run
    // processed beside others, so that they fit the card together. Like nthreads, it decides how fast the
    // run goes, never what it computes.
    int gpu_workers_per_card = 0;

    // The card the run's main merge goes on, its other roles on the cards after it (RoleCard): set for a sweep of
    // a joint run processed beside others, so that their merges do not all fill the first card. Decides where the
    // run's work goes, never what it computes.
    int32_t gpu_home_card = 0;

    // What the reflection files record about where they came from (the MTZ HISTORY, WriteReflections).
    OutputProvenance provenance;

    // Where the per-image analysis of each output pass goes (the _process.h5); none: it is not kept.
    // rugnux gives one when not merging, or with --write-process-h5.
    RugnuxImageSink *image_sink = nullptr;

    // Make the merged reflections' outputs (RugnuxOutputs::merged and the twin hypothesis' and finalist
    // ledger's merges). Defaults true (the CLI always writes them when merging); the viewer can turn them
    // off (e.g. a quick run that only wants the ISa/R-meas numbers). Only relevant to FullAnalysis with
    // scaling.
    bool write_merged = true;

    // One sweep of several merged as one (--sweeps joint): the run is made as on its own, but its written
    // merge hands back all of its fulls, past the resolution cut too (MergedOutput::scaled_fulls), for the
    // joint merge to scale and cut again (Rugnux::RunIntegrated).
    bool sweep_member = false;

    // A split run (RugnuxSplit.h): each image's group (-1: none), by image number, and the groups' names. Stills
    // only: the images are scaled together, and each group is also merged on its own (RugnuxOutputs::groups).
    std::vector<int32_t> image_group;
    std::vector<std::string> group_names;
    int32_t reference_group = 0;   // the group the others' difference maps are made against

    SpotFindingSettings spot_finding;   // FullAnalysis spot finding (and Calibration by spots)

    // Calibration: how the powder rings are measured, and the calibrant's rings as q = 2*pi/d (1/A).
    // The library takes the ring list, not a calibrant name - the CLI resolves it (CalibrantRings).
    CalibrationMethod calibration_method = CalibrationMethod::Rings;
    std::vector<float> calibrant_ring_q;
    // Fit the detector tilt (PONI rot1/rot2) along with the beam centre and the distance. False holds
    // the tilt where the header put it, for a calibration destined for a program that cannot express
    // one - XDS. On stills it also holds the tilt (DecideStillsTilt).
    bool calibration_refine_tilt = true;

    // Measure the spot budget instead of taking experiment.GetMaxSpotCount() as given (FullAnalysis,
    // rotation only; the rugnux CLI sets it unless --max-spots pinned the budget). The first pass reads
    // how deep into each image's spot list the spots still lie on the lattice it found, and the run
    // keeps that many - see AddSpotBudgetEvidence. Off by default, so the online receiver and the viewer
    // keep the fixed budget they are configured with.
    bool measure_spot_budget = false;

    // The images arrive while the run goes on, from a collection still being written (rugnux following
    // a broker, or --simulate-live), rather than all being there from the start. Decides how near ties
    // are decided (Rugnux::decide_late_).
    bool live = false;

    // Live in the broker, where the run has to end a fixed time after the last frame: every decision
    // stands where it was first taken, and nothing the run would otherwise do again once the sweep is
    // in - the near-tie re-checks and the run made again, the rotation-scale walk, the metric-symmetry
    // arms, the geometry walk, the supercell and quality guards, the doubled cell - is done. A
    // difficult crystal can come out worse; an easy one comes out the same, sooner.
    bool fast_live = false;

    // Rotation indexing (FullAnalysis)
    bool rotation_indexing = false;
    int rotation_indexing_image_count = 100;
    // The geometry pre-pass integrates this fraction of the sweep, from its start (pass 2 reads all of it).
    double prepass_fraction = 0.5;
    std::optional<CrystalLattice> forced_rotation_lattice;

    // Stills global geometry-refinement two-pass (FullAnalysis, stills only). When set, an extra first
    // pass indexes a spread sample of frames, a single joint bundle adjustment over the strongest ones
    // determines the shared beam/distance/cell that per-image refinement cannot reach, and the main pass
    // re-indexes with it. The value is the number of strong frames fed to the bundle (--refine-geometry).
    std::optional<int> refine_geometry;
    // Fewer strong frames than this in the sample and the geometry is not refined: the distance and cell stay as
    // given, the centre as the trial decides it (DecideStillsGeometry). 0: the fit takes the strong frames there are.
    int stills_geometry_min_frames = 0;
    // Within that bundle adjustment, a detector of several modules (the experiment's DetectorModules: the
    // file's, the reader's panels, or --module-geometry) has each module placed as a rigid block, where
    // moving them predicts the spots better on frames the move was not fitted to; the placement found is
    // used from there on; each module keeps its move only where that predicts its own held-out spots better.
    // Off (--panel-refine=off), the modules stay where they were given.
    bool refine_modules = false;
    // Every module the spots place keeps its move, without the held-out tests (--panel-refine).
    bool force_modules = false;
    // With it, a run of tests on the placement (ModuleDiagnostics.h) goes to the log (--panel-refine=diagnose).
    bool module_diagnostics = false;

    // Beam-stop shadow detection (--detect-beam-stop). When set, a pre-pass projects this many
    // frames, finds where the beam stop and its holder shadow the detector and marks them in the
    // pixel mask, so nothing behind them is integrated. The value is the number of frames projected.
    std::optional<int> detect_beam_stop;
    // Off (--detect-beam-stop=off): the frames are projected all the same and no shadow is added to the
    // mask. Everything else read off the projection stays: the beam-centre check, the polarization plane
    // and the detector picture.
    bool mask_beam_stop = true;

    // Beam centre from the scattered background, measured on EVERY run and reported (--beam-center-check,
    // on by default). The fit reads the projection --detect-beam-stop has already built and no frame of
    // its own, so it is close to free, and its result is worth having on a run that comes out right:
    // it is what lets a job reprocessing a database say a deposited header is 73 px out. It also
    // indexes a SECOND first pass at that centre, where the move is significant, and compares the
    // two answers - the one comparison an on-failure trigger cannot make, because a centre wrong
    // along the spindle does not fail.
    bool beam_center_check = true;
    // The detector distance was given on the command line: on stills it is held - not searched
    // (DecideStillsGeometry), not refined (RefineStillsGeometry).
    bool detector_distance_given = false;
    // Rotation: the detector distance is held where the experiment has it - post-refinement fits no distance, so
    // no geometry walk moves it either. A joint run (--sweeps joint) sets it on the sweeps it processes again at
    // the one distance it decided for their detector setting.
    bool hold_detector_distance = false;
    // The beam centre likewise: post-refinement holds it where the run was given it (the beam-centre check is
    // off then too).
    bool hold_beam_center = false;
    // Rotation: the distance check (Rugnux::FixedPointDistance) runs. A joint run's first look at each sweep
    // turns it off: where the sweeps of a detector setting agree on one distance fitted on all their frames
    // together, that answers the question for every one of them, and the run only notes that the check would
    // have run (ProcessResult::distance_check_deferred) so that a sweep the setting does not answer for is
    // processed again with it.
    bool distance_check = true;
    // Rotation: the run is made for its distance check alone - where the check leaves the header distance standing,
    // the run ends there (ProcessResult::distance_check_stood): what would follow is the run made without the check.
    bool distance_check_only = false;
    // Rotation: the run is the triclinic lattice hypothesis's alone (Rugnux::Run) - the lattice held triclinic from
    // the start, the run with the lattice as indexed not made. A joint run processes a sweep again this way where
    // the sweep's first run took that hypothesis: the same frames have already answered the question.
    bool triclinic_hypothesis = false;
    // Stills with a cell: the distance is searched over the whole range (DecideStillsGeometry) - for files whose
    // distance can be off by a factor. Off where it comes from the beamline (the broker's pre-pass); it is still
    // refined (RefineStillsGeometry).
    bool stills_distance_search = true;
    // The detector tilt was given on the command line (--rot1/--rot2): on stills it is held, not refined
    // (DecideStillsTilt).
    bool detector_tilt_given = false;
    // Neither the input nor the command line states the distance (an XTC): the input's value is a
    // placeholder, which the stills search does not hold against the others and nothing refines from.
    bool detector_distance_unknown = false;
    // The pixels outside the detector's active area (RugnuxMeasuredGain::constant, non-zero = inactive), which the
    // caller has masked as dead; empty where there are none. The beam-stop search reads them as data (PreScan).
    std::vector<uint32_t> inactive_pixels;
    // Whether a saturation level the frames show below the file's limit replaces it (DetectSaturation):
    // for every input but a Jungfraujoch-written file, whose stated limit is trusted.
    bool detect_saturation = false;

    // Adaptive integration radius (--adaptive-integration-radius). When set, the pre-scan measures how
    // wide the recorded spots are - r80, the radius holding 80 % of a spot's flux, over a fixed
    // aperture that owes nothing to the integrator (SpotWidth.h) - and sets r1 from it. r1 is the
    // aperture the integrator learns the profile WIDTH over, and a second moment over a disk of radius
    // a saturates at a^2/4, so at the shipped r1 = 4 a spot wider than sigma = 2 px is fitted with a
    // profile the model cannot represent. On stills the signal disk is kept and the pre-scan measures
    // the background ring's outer radius instead, on empty apertures (BackgroundAperture.h). Ignored
    // where the radii were set by hand.
    bool adaptive_integration_radius = false;

    // Rotation two-pass geometry post-refinement (FullAnalysis, rotation only; on by default in the rugnux
    // CLI, --rotation-no-postrefine disables it). When set, a first pass integrates and post-refines the
    // detector distance + beam (from the observed spot positions) and the cell scale + rotation axis (from the
    // observed rocking centroids phi_obs), each committed only for a small, cross-validated move; the second
    // pass re-indexes de novo and re-integrates with the refined geometry. Only the refined (second) pass is
    // written, as the CANONICAL "<prefix>_*" output; the first pass writes no merged files of its own.
    bool rotation_postrefine_geometry = false;

    // Manual goniometer rotation scale (--rotation-scale): the factor by which the stage really turned
    // relative to the angles stored in the file, which are the COMMANDED ones. Applied to the goniometer
    // before anything reads it, so BOTH passes use the corrected angles and the post-refine then reports
    // whatever scale error is LEFT. Overrides the fitted correction.
    std::optional<float> rotation_scale;
    // The rotation axis and the step were given on the command line (--rotation-axis, --oscillation) in place of the
    // file's. A given axis is never turned round or replaced: the first pass's sign check reports where the frames
    // index better about the opposite one, the axis hypotheses (FirstPassRun::AxisOpen) are not asked, and the run
    // warns where the refined axis lies far from it. A given step
    // is the starting point of the rotation-scale check as the file's would be, which warns with both numbers.
    bool rotation_axis_given = false;
    bool oscillation_given = false;
    // The step the file states, where --oscillation gave another: the first pass indexes it beside the given one and
    // warns where the frames prefer it (FirstPassRun::StepCheck).
    std::optional<float> file_oscillation_deg;

    // Scaling / merging (FullAnalysis). reference_data (from a reference MTZ) also drives the
    // per-image live scaling path when present.
    bool run_scaling = false;
    int64_t scaling_iter = 100;   // the cap; the loop stops once the scales settle
    std::vector<MergedReflection> reference_data;

    // When the reference MTZ carried a FreeR_flag column, reference_data reflections carry its
    // free/work partition and the merged reflections inherit it (one shared test set per campaign).
    bool reference_has_free_flags = false;
    // The reference MTZ's cell and its space group in the setting it is written in: the frame its
    // intensities and free-R flags are indexed in, which the merge is put into before either is used.
    std::optional<UnitCell> reference_cell;
    std::optional<gemmi::SpaceGroup> reference_space_group;
    // Where reference_data came from, only so RugnuxCommandLine can state it (-z / --reference-column);
    // processing reads reference_data, never the path.
    std::string reference_path;
    std::string reference_column;
    // The module geometry file the run was set up with and the rugnux option that gives it
    // (RugnuxGeometryOption), only so RugnuxCommandLine can state them: processing uses the modules of the
    // experiment and the frames of the reader it is handed, never the path. Empty: none.
    std::string geometry_path;
    std::string geometry_option;
    // --free-flags: reflections whose R-free test set (rfree_flag) the merge takes once it is on the model's axes,
    // and nothing else - unlike reference_data they fix no group, cell or frame and scale nothing. Their
    // intensities only check that they are this crystal form on these axes. The path, as above, for the command line.
    std::vector<MergedReflection> free_flags;
    std::string free_flags_path;

    // Diagnostic: if set, handed the unmerged fulls of every -P rot3d combine as text, for comparison
    // with XDS (--dump-observations).
    std::function<void(const std::string &)> observation_dump;

    // Make the integrated observations as <prefix>_unmerged.mtz (RugnuxOutputs::unmerged), for aimless /
    // pointless / careless and anything else that scales unmerged data itself - each rocking event summed
    // into one full. On by default (--no-export-unmerged turns it off): it is how a run's observations
    // reach the rest of the field, and a user who does not know the flag exists should still get the
    // file. It is the largest file a run produces, so a batch that only wants the merged numbers turns
    // it off. Rotation runs only: a stills run writes it where export_unmerged_stills says.
    bool export_unmerged = true;
    // The same file of a stills run - one row per observation of every crystal on the run's cell, hundreds of
    // millions on a long serial run - written only where asked for (an explicit --export-unmerged).
    bool export_unmerged_stills = false;
    // Where that file (and _unmerged_partials.mtz) goes: opens the stream of the file named by its suffix.
    // The library writes no file of its own, so rugnux gives one that opens <prefix><suffix>, and without it
    // nothing is exported (the broker's live run).
    std::function<std::unique_ptr<std::ostream>(const std::string &suffix)> unmerged_stream;

    // The same as <prefix>_unmerged_partials.mtz, with each partial written as its own row for the
    // reader to sum (--export-unmerged-partials). Off by default; independent of the above, and a
    // run can write both.
    bool export_unmerged_partials = false;

    // Diagnostic, stills: every integrated observation with what the merge made of it, as <prefix>_obs.mtz
    // (WriteObservationMtz; --export-observations). Off by default; it does not change the processing.
    bool export_observations = false;

    // Stills: the prediction window's half-width, in run rocking widths (--stills-window-sigmas). Wider
    // predicts, integrates and exports more of the rocking curve's tails.
    double stills_window_sigmas = 2.0;

    // If set, after merging, validate the merged intensities against this atomic model: compute
    // R-free with an optimized bulk solvent and write 2Fo-Fc / Fo-Fc maps (--model). The caller parses
    // it (ParseRugnuxModel, writer/RugnuxModelFile.h).
    std::shared_ptr<const RugnuxModel> model;

    // --mr: the model is searched for by molecular replacement straight away, without the rigid-body
    // placement first. Without it a --model that is a prediction, or an experimental structure the rigid body
    // did not place, is searched for anyway.
    bool force_mr = false;

    // A placed model refined against the merge it was placed on - each chain as a rigid body and a B per residue,
    // then every atom restrained (Refinement.h) - and what it leaves in the difference map listed (DensityBlobs.h).
    // Reported in keys of its own; it decides nothing about the processing or the files the run writes otherwise.
    // On in the rugnux CLI (--no-refine turns it off), the viewer and the broker's live mode: giving a model is the
    // opt-in.
    bool refine = false;
    // With `refine`: waters built and removed and ions relabelled between refinements, and the solvent audited
    // (RefinementSettings::solvent); off by default for now (--refine-solvent turns it on): the solvent stays as given.
    bool refine_solvent = false;
    // With `refine`: the user's restraint dictionary (--restraints), over the embedded one
    RestraintDictionary restraints;

    // --finalist-ledger: report-only symmetry evidence table (and the twin-immune zones), folded from
    // a merge of its own in P1 that only this flag makes.
    bool finalist_ledger = false;

    // Where a rotation run would reuse its first-pass memos - a probe's validation evidence, a frame's
    // spot list, an indexing outcome - recompute instead and throw if the two differ. Set by the tests
    // that prove the reuse exact; not on the command line.
    bool verify_first_pass_memo = false;
};

// A rotation lattice's score on the validation frames spread over the whole sweep: their spots (off
// the ice rings unless those are indexed), how many lie on the lattice, and how many still do at a
// wrong spindle angle - the median over displaced angles, which is what chance and the per-frame
// orientation polish give for free.
//
// Whether there is a lattice at all is asked of distinct reflections rather than spots: a reflection
// that stays in diffraction across several validation frames (one near the spindle axis, or any one
// when the frames are a few degrees apart) is one piece of evidence however many frames it lies on.
// `reflections` counts the distinct Miller indices the lattice takes; `reflections_by_chance` sums
// the same count over every displaced angle (VALIDATION_NULL_DISPLACEMENTS of them).
struct ValidationSpotEvidence {
    int64_t spots = 0;
    int64_t on_lattice = 0;
    int64_t by_chance = 0;
    int64_t reflections = 0;
    int64_t reflections_by_chance = 0;
};

constexpr int VALIDATION_NULL_DISPLACEMENTS = 5;

// Whether the lattice puts more distinct reflections on itself at the recorded spindle angles than
// a wrong angle does. With no crystal, the recorded angles are just one more of the
// 1 + VALIDATION_NULL_DISPLACEMENTS arrangements, so each of the reflections the arrangements take
// between them falls on the recorded one with probability 1 / (1 + VALIDATION_NULL_DISPLACEMENTS);
// the lattice is this crystal's when the recorded arrangement takes so many that the binomial tail
// is below `significance` - by default that of SPOT_BUDGET_SIGNIFICANCE_Z.
bool ValidationEvidenceBeatsChance(const ValidationSpotEvidence &e);
bool ValidationEvidenceBeatsChance(const ValidationSpotEvidence &e, double significance);
// The binomial tail ValidationEvidenceBeatsChance compares with its significance, as log10.
double ValidationEvidenceLog10Tail(const ValidationSpotEvidence &e);

// The significance the run's no-crystal test (RejectChanceLattice) asks of the lattice the first
// pass ended on - Z ~ 6 instead of the 0.001 the comparisons between candidate lattices use. The
// binomial null holds for a lattice chosen independently of the validation frames, and this one is
// not: it is the winner of some fifty indexing attempts (schemes, ladder rungs, beam centres), each fitting the orientation, cell and geometry to an accumulated cloud that
// already holds the long-lived reflections it then re-finds on the validation frames, while the
// displaced arrangements get none of that selection. That makes the 0.001 null optimistic by about
// the number of attempts, ~1.7 decades, before the fit's own freedom is counted. A real crystal's
// lattice, even a weak one on a few frames, clears the test by tens of decades, so the strict level
// costs a crystal nothing; with no crystal it asks about three times the stray reflections the
// selection can supply.
constexpr double NO_CRYSTAL_SIGNIFICANCE = 1e-9;

// Whether `candidate` puts a larger share of its validation spots on its lattice, over and above what
// a wrong spindle angle puts there, than `current` does - by more than the binomial noise of the two
// shares (SPOT_BUDGET_SIGNIFICANCE_Z). Each is measured against its own null, so a denser lattice is
// not credited for the spots it catches by accident.
bool ValidationEvidencePrefers(const ValidationSpotEvidence &current, const ValidationSpotEvidence &candidate);
// What ValidationEvidencePrefers compares: the candidate's excess share minus the current one's, and
// the binomial standard error of that difference.
std::pair<double, double> ValidationEvidenceDifference(const ValidationSpotEvidence &current,
                                                       const ValidationSpotEvidence &candidate);

// The frames of another crystal form a stills merge left out, for the report: how many, of how many the
// forms were told apart among, and their mean cell on the run's axes (AlignedCell). left_out counts every
// frame left out, a stray one beyond the other form included.
struct OtherCellForm {
    size_t frames = 0;
    size_t of = 0;
    std::optional<UnitCell> cell;
    size_t left_out = 0;
};

// Stills given a cell: only the frames whose refined cell belongs to its population (GivenCellPopulation)
// are merged - a second crystal form, fitted to the same cell, is left out, its reflections cleared.
OtherCellForm LeaveOutOtherCellForms(std::vector<IntegrationOutcome> &outcomes, const UnitCell &given_cell, Logger &logger);

// Stills with the cell found by the run: where the frames on `cell` are two crystal forms (SeparateCellForms),
// the minor one is left out of the merge, its reflections cleared.
OtherCellForm LeaveOutMinorCellForm(std::vector<IntegrationOutcome> &outcomes, const UnitCell &cell,
                                    const IndexingSettings &settings, Logger &logger);

// What the crystals' own cells say of the indexing ambiguity (CellMetric): their scatter, and per operator the
// median log-likelihood of as indexed over the operator (metric_log_odds).
void LogCellMetric(Logger &logger, const CellMetric &metric, const std::vector<gemmi::Op> &ops,
                   const std::vector<double> &metric_log_odds);

// The stills scale and merge, the one both --mode mx and --mode scale make: each image scaled against the
// merge of all, the partialities post-refined against it (unless for_search or --simple-stills), the error
// model fitted, the observations merged, cut at the resolution fall-off and the statistics taken.
// run_width is the rocking curve the frames were predicted through (measured here where there is none);
// verdicts asks for each observation's merge verdict (--export-observations).
struct StillsMergeResult {
    std::vector<MergedReflection> merged;
    MergeStatistics statistics;
    std::optional<MergeStatistics> reference_statistics;   // --report-resolution
    std::optional<double> d_min;                            // the cut applied to merged
    std::optional<double> resolution_fit_A;
    std::optional<StillsRunWidth> used_width;               // the curve the post-refinement used
    std::optional<StillsPartialityRefine::CrystalPrior> used_prior;   // ... and the prior of its last cycle
    ObservationVerdicts verdicts;
    double isa = 0.0, a = 0.0, b = 0.0, c = 0.0;            // error model, XDS convention (c: partiality term)
    std::optional<std::array<double, 3>> error_model;      // ... in MergeOnTheFly's terms (ErrorModelA/B/C)
    bool isa_resolved = true;
};
StillsMergeResult StillsScaleMerge(const DiffractionExperiment &experiment, std::vector<IntegrationOutcome> &outcomes,
                                   const std::optional<UnitCell> &reference_cell,
                                   const std::optional<StillsRunWidth> &run_width,
                                   const std::vector<MergedReflection> &reference_data, bool for_search,
                                   bool verdicts, int nthreads, Logger &logger,
                                   const std::function<void(const std::string &)> &phase,
                                   const ObservationSpill &spill = {});
// The tail of StillsScaleMerge on frames already scaled and post-refined: the error model, the merge, the
// resolution cut and the statistics, into `out`.
// error_model_start: the error model of an earlier merge of most of these frames
// (StillsMergeResult::error_model), to fit this one from at a fixed cost (MergeOnTheFly::ErrorModelStart).
// group: merge only the frames of this group (IntegrationOutcome::group), with error_model_start as it is,
// not refitted - a group of a split run, merged as the whole run was.
// store: the frames' observations sorted by reflection (StillsObservationStore, built with reference_cell
// and refreshed to the frames), which the error model, the merge and the statistics then walk instead of
// the frames.
class StillsObservationStore;
void StillsMergeScaled(const DiffractionExperiment &experiment, const std::vector<IntegrationOutcome> &outcomes,
                       const std::optional<UnitCell> &reference_cell,
                       const std::vector<MergedReflection> &reference_data, bool for_search, bool verdicts,
                       int nthreads, Logger &logger, const std::function<void(const std::string &)> &phase,
                       StillsMergeResult &out,
                       const std::optional<std::array<double, 3>> &error_model_start = std::nullopt,
                       std::optional<int32_t> group = std::nullopt,
                       const StillsObservationStore *store = nullptr);

// The longest real-space axis whose lattice rows this detector can still separate. Neighbouring rows of
// an axis of length L lie 1/L apart in reciprocal space, which near the beam is D * lambda / L on the
// detector; they stay apart while that exceeds the recorded spot width. So L = D * lambda /
// (pixel * width), every length in the units given (mm for D and the pixel, A for lambda).
float ResolvableAxisLength_A(float distance_mm, float wavelength_A, float pixel_mm, float spot_width_px);

// Whether `super` is a superlattice of `sub`: every node of `super` is a node of `sub` (its basis an
// integer combination of sub's, both in the same orientation), and it has fewer nodes - an integer
// multiple of sub's primitive volume, 2 or more. Primitive bases.
bool IsSuperLattice(const CrystalLattice &super, const CrystalLattice &sub);

// The long-axis hypothesis's choice among lattices the wide coarse pass offered, each re-indexed and
// counted on the pooled validation spots: the one whose share of the spots beyond chance is highest,
// where the standing lattice's evidence is preferred to (ValidationEvidencePrefers) and the candidate
// is not a superlattice of the standing one - the pooled count is biased toward the larger of an
// exactly related pair, so that question is left to the merge's supercell probe. None where no
// candidate qualifies.
struct LongAxisCandidate {
    ValidationSpotEvidence evidence;
    bool superlattice_of_standing = false;
};
std::optional<size_t> LongAxisChoice(const ValidationSpotEvidence &standing,
                                     const std::vector<LongAxisCandidate> &candidates);

// The twin-composite test at one index n (see Rugnux::FirstPassRun::TwinCompositeHypothesis): of the
// index-n sub-lattices of the standing cell `prim` - the kernels of the forms f.h = 0 (mod n) - the
// pair with congruent cells whose union holds the most of the indexed spots `hkl`, the stronger
// first, with the spots on each class and the per-node densities the verdict compares. `chance_share`
// is the share of the standing cell's spots a wrong spindle angle puts on it. None where no two
// index-n sub-lattices have congruent cells.
struct TwinCompositeEvidence {
    std::array<int, 3> f1{}, f2{};
    int both = 0, only1 = 0, only2 = 0, neither = 0;
    double p_both = 0.0;           // the share of the nodes on both sub-lattices
    // The other domain's share of the crystal (the twin fraction): of the summed intensity of the spots
    // on one domain alone, the share on the other's - the two classes sample the same reflections of
    // one crystal. Zero where no intensities were given.
    double fraction = 0.0;
    double other_density = 0.0, neither_density = 0.0;
    bool composite = false;        // two domains on their coincidence lattice
    CrystalLattice domain;         // the stronger domain's cell, Niggli-reduced
    // The proper rotation taking `domain` onto the other domain's cell, where their reduced bases
    // agree to one (the twin law, up to the lattice's own rotations).
    std::optional<RotMatrix> rotation;
    double neither_expected = 0.0;  // what chance puts on the class on neither
};
std::optional<TwinCompositeEvidence> TwinCompositeAt(const CrystalLattice &prim,
                                                     const std::vector<std::array<int, 3>> &hkl, int n,
                                                     double chance_share, const std::vector<float> &intensity = {});

// Whether a sub-lattice of the standing cell - the same orientation, half its nodes - explains the
// pooled validation spots as well as the standing cell does: it beats chance, and of the spots on the
// standing cell (as its own fit indexes them) those on the nodes the sub-lattice drops, `dropped`, are
// not more than what a wrong spindle angle puts on those nodes, `chance`, by SPOT_BUDGET_SIGNIFICANCE_Z
// Poisson standard errors. Where they are not, the dropped nodes hold nothing of their own, and the
// smaller cell is the hypothesis the spots support - provided they could have held something: the
// standing cell's spots, had they been its own, would have put `expected` there, beyond that noise.
// Nodes the sweep cannot see are empty under either cell and decide nothing.
bool SubLatticeSuffices(int64_t dropped, double chance, double expected, const ValidationSpotEvidence &sub);

// The goniometer rotation scale - the factor by which the stage turned relative to the angles stored
// in the file - walked to the fit's fixed point and decided on the whole sweep. The fit only sees the
// frames the angles it was measured at still track, and a stage at the wrong rate is exactly what
// stops them tracking the rest, so one fit reads only part of the error. So: index the lattice under
// the fitted scale and under the angles in hand; where the fitted one scores better on the validation
// frames (ValidationEvidencePrefers), adopt it, fit again there and repeat. The stored angles (k = 1)
// are the first hypothesis, and stand unless the evidence moves the run off them; once off them, a
// refit step is taken unless the frames score it worse.
//   index_at(k): the validation evidence of the lattice indexed with the stored angles scaled by k
//   refit_at(k): the scale the post-refinement fits on reflections integrated at k, relative to k;
//                empty where it fitted none
//   sweep_images: the frames of the sweep, against which a step too small to refit for is measured
struct RotationScaleWalk {
    float scale = 1.0f;                 // adopted; 1 = the stored angles stand
    ValidationSpotEvidence evidence;    // at the adopted scale
    std::string trail;                  // every scale tried, with its validation score
};
RotationScaleWalk WalkRotationScale(double first_fit,
                                    const std::function<ValidationSpotEvidence(float)> &index_at,
                                    const std::function<std::optional<double>(float)> &refit_at,
                                    int max_rounds, int64_t sweep_images);

struct ProcessResult;

// The first pass found no lattice of the crystal in the frames - what a sample with no crystal in the
// beam ends in. A statement about the data, not an error in the input: the CLI writes a report with
// a FAILED verdict for it. `reason` is the explanation without the exception category.
class NoLatticeFound : public JFJochException {
public:
    std::string reason;
    // The per-image pass Run() makes of every frame after it (SpotFindingPass): spot finding and the
    // per-image analysis without indexing, its _process.h5 handed back as on a run that indexed nothing.
    // None where Run() had no observer or was cancelled.
    std::shared_ptr<ProcessResult> per_image;
    explicit NoLatticeFound(const std::string &r)
            : JFJochException(JFJochExceptionCategory::InputParameterInvalid, r), reason(r) {}
};

// The numbers of a search merge (ProcessResult::search_merge_*) the beam-centre arms are judged on
// (MeasuredCentreWins), with the counts their noise is read from.
// The CC1/2 here are the internal weighted ones (MergeStatisticsShell::cc_half_internal), not the reported.
struct SearchMergeSignal {
    int64_t strong = 0;            // reflections at I/sigma >= 2
    int64_t reflections = 0;
    double cc_half = NAN;
    double inner_cc_half = NAN;    // in the lowest-resolution shell ...
    int64_t inner_reflections = 0; // ... of this many reflections
};

// The reflection files of one merge, <prefix><suffix>.mtz and .cif (and the answer's .hkl): the MTZ as its
// table, and what the mmCIF and the HKLF-4 file are written from (WriteReflections.h).
struct MergedOutput {
    std::string suffix;                          // "", "_twin_<group>" or "_mr"
    MtzTable mtz;
    std::vector<MergedReflection> reflections;
    UnitCell cell{};
    DiffractionExperiment experiment;            // in the group the files are written in
    MergeStatistics statistics;
    ErrorModelReport error_model;
    TwinningAnalysisResult twinning;             // a twin hypothesis' law and fraction, for its mmCIF
    std::vector<ScaledFull> scaled_fulls;        // the .hkl's records, where the merge made them (rotation)
    std::optional<CellEsd> cell_esd;             // the cell's e.s.d.s: the mmCIF's _cell.*_esd and the .ins's ZERR
    std::optional<UnitCell> frames_cell;         // a split run's group: the median of its frames' refined cells
};

// The groups of a split run (RugnuxSplit.h; image_group by index in `outcomes`, -1 in none), each merged on its own from
// `outcomes` as the merge of all of them (`all`) scaled them, with that merge's error model: the groups then differ by
// their frames only, not by a model fitted to each. Each is cut where its own CC1/2 falls off. Their amplitudes take the whole
// run's anisotropy as the prior, and their free set is that of `all`. Stills; each is written as <prefix>_<group>.
std::vector<MergedOutput> MergeStillsGroups(const DiffractionExperiment &experiment,
                                            std::vector<IntegrationOutcome> &outcomes,
                                            const std::vector<int32_t> &image_group,
                                            const std::vector<std::string> &group_names,
                                            const std::optional<std::array<double, 3>> &error_model,
                                            const std::vector<MergedReflection> &all,
                                            const UnitCell &cell, const gemmi::SpaceGroup *twin_sg,
                                            const std::vector<MergedReflection> &reference_data,
                                            const OutputProvenance &provenance, const ErrorModelReport &em_report,
                                            const TwinningAnalysisResult &twinning, int nthreads, Logger &logger,
                                            const ObservationSpill &spill = {});

// An atomic model as placed against the data (<prefix>_model.cif, WritePlacedModel): `cell` and
// `space_group` are those of the reflection files beside it.
struct PlacedModelOutput {
    std::shared_ptr<gemmi::Structure> model;
    UnitCell cell{};
    gemmi::SpaceGroup space_group;
};

// A group of a split run (RugnuxSplit.h) against the run's placed model: the model's maps on the group's merge and the
// model refined against it, written as <prefix>_<group>_maps.mtz and <prefix>_<group>_refined_*; and the difference
// map of the group and the reference group (GroupDifferenceMaps).
struct GroupModelOutput {
    std::string suffix;                                // "_<group>", as the group's MergedOutput
    std::shared_ptr<ModelMaps> maps;                   // <prefix>_<group>_maps.mtz
    std::optional<PlacedModelOutput> refined_model;    // <prefix>_<group>_refined_model.cif/.pdb
    std::shared_ptr<ModelMaps> refined_maps;           // <prefix>_<group>_refined_maps.mtz
    std::optional<MtzTable> difference;                // <prefix>_<group>_diff.mtz: minus the reference group
};

// What a run makes for its caller to keep - the files rugnux writes, each named here after the file it
// goes to at the caller's prefix. Made by the output pass, the one whose result the run returns.
struct RugnuxOutputs {
    std::optional<MergedOutput> merged;                       // <prefix>.mtz/.cif/.hkl
    std::optional<MergedOutput> twin;                         // the twin hypothesis' merge
    std::optional<MergedOutput> model_prior;                  // the model's choice, <prefix>_mr.mtz/.cif
    std::shared_ptr<ModelMaps> maps;                          // <prefix>_maps.mtz
    std::shared_ptr<ModelMaps> model_prior_maps;              // the same at <prefix>_mr
    std::optional<PlacedModelOutput> placed_model;            // <prefix>_model.cif/.pdb
    std::optional<PlacedModelOutput> model_prior_placed_model;   // <prefix>_mr_model.cif/.pdb
    std::optional<PlacedModelOutput> refined_model;           // <prefix>_refined_model.cif/.pdb (ProcessConfig::refine)
    std::shared_ptr<ModelMaps> refined_maps;                  // <prefix>_refined_maps.mtz
    std::optional<std::vector<DensityBlob>> blobs;            // <prefix>_blobs.json
    std::optional<std::vector<SolventSite>> solvent;          // <prefix>_solvent.json
    std::optional<SolventBuildResult> solvent_build;         // and the water build, in it
    std::optional<MtzTable> unmerged;                         // <prefix>_unmerged.mtz of a joint merge (JointUnmergedMtzTable)
    std::vector<MtzTable::Batch> unmerged_batches;            // the batch headers of the <prefix>_unmerged.mtz written
    std::vector<MergedOutput> groups;                         // <prefix>_<group>.mtz/.cif of a split run
    std::vector<GroupModelOutput> group_models;               // their maps and refined models, where a model was placed
    std::string detector_jpeg;                                // <prefix>_detector.jpg; empty: none drawn
    std::string detector_tiff;                                // <prefix>_detector.tiff, the pixel mask used
    std::optional<PerImagePlot> plot;                         // <prefix>_plot.txt
    // A run that indexed nothing, with no per-image analysis streamed (ProcessConfig::image_sink): the
    // start message of a <prefix>_process.h5 holding the end message (ProcessResult::end_message), so
    // there is a file that says why nothing indexed.
    std::optional<StartMessage> process_start;
};

// One of several _process.h5 files --mode scale merged as one: its frames, those of them indexed, and those of
// them that went into the merge (MergeStatistics::image_merged).
struct ScaleInputCount {
    std::string file;
    int64_t images = 0, indexed = 0, merged = 0;
};

// One of several inputs read as one stills run (JFJochMultiReader): its images processed, and those indexed.
struct DatasetInputCount {
    std::string file;
    int64_t images = 0, indexed = 0;
};

struct ProcessResult {
    bool cancelled = false;
    uint64_t images_processed = 0;
    // Images of the range the last image pass did not process: gaps in the input (no frame there - a missing
    // file or data file), and frames that are there but could not be read. Counted, not warned about one by one.
    uint64_t images_missing = 0;
    uint64_t images_unreadable = 0;
    std::vector<ScaleInputCount> scale_inputs;   // --mode scale of several files, in the order given
    std::vector<DatasetInputCount> dataset_inputs;   // several inputs read as one stills run, in the order given
    // The file image of processed-image ordinal f is first_image + f * image_stride (-s, --stride).
    int first_image = 0;
    int image_stride = 1;
    double processing_time_s = 0.0;
    // Wall time of the per-image loop alone; processing_time_s additionally covers the first-pass
    // indexing and the scaling/merging around it, which no per-stage timer sees.
    double image_loop_time_s = 0.0;
    // Wall time of the WHOLE run: every pass the rotation two-pass ran, plus the beam-stop /
    // beam-centre pre-scan that runs before the first one. processing_time_s is the last pass alone
    // and so understates a two-pass run by more than a factor of two.
    double total_time_s = 0.0;
    // Where the detector's modules ended up (the placement the run started from, moved where it placed
    // them); empty for a detector of one module.
    DetectorModules modules;
    // The run moved them (RefineStillsGeometry).
    bool modules_placed = false;
    // The end message of this pass, as the _process.h5 records it: the lattice, refined geometry,
    // reindexing and the run means - what the broker puts into its own when it runs rugnux live.
    EndMessage end_message;
    // What this pass made for the caller to keep - the output pass's only; null on every other pass.
    std::shared_ptr<RugnuxOutputs> outputs;
    // Workers the per-image loop actually ran, which is not config.nthreads once the loop is capped.
    int image_loop_threads = 0;
    double frame_rate_hz = 0.0;
    double throughput_MBs = 0.0;
    std::optional<float> indexing_rate;
    // Per image of this pass, by ordinal (image start + ordinal * stride): whether it indexed (> 0).
    std::vector<float> image_indexed;
    // This pass's images counted (absent where the pass did not count them): those the per-image indexer
    // indexed, the lattices it indexed on them (an image of two crystals counts two), and those integrated -
    // on the main lattice alone: an extra lattice of an image is indexed, not integrated.
    std::optional<int64_t> images_indexed, lattices_indexed, images_integrated;
    // How far the merged data are expected to reach, predicted from spot finding alone (the median of
    // the per-image estimates, see SpotUtils.h GetResolution). Independent of the merge, so it can be
    // read against INCLUDE_RESOLUTION_RANGE - or on a run that never merges.
    std::optional<float> spot_resolution_estimate_A;
    // The adaptive spot finder's operating point (noise pixels a frame) where the run had to loosen it
    // to find a lattice at all (Rugnux::Run); unset on every run that indexed at the one it was given.
    std::optional<float> spot_false_pixels_loosened;
    // Where the automatic CC1/2 fit says these data reach - the crossing of the CC1/2 target, without
    // the one-shell extension the written reflections deliberately carry (see INCLUDE_RESOLUTION_RANGE).
    // Truncating cannot be undone and refinement can downweight, so the data are cut generously and this
    // is the number to quote. Empty when no automatic cut ran (a manual limit, or the method turned off).
    std::optional<double> resolution_fit_A;
    // Diagnostic (rotation): the same fit on the plain CC1/2 - crossing and the cut it would give; never
    // applied (RotationScaleMerge::Result::resolution_fit_plain_A).
    std::optional<double> resolution_fit_plain_A;
    std::optional<double> resolution_cut_plain_A;
    // Detector tilt (PONI rot1/rot2, degrees) as rotation indexing MEASURED it, which is not what the
    // run integrated at - nothing writes a refined tilt back onto the experiment. Reported so the value
    // can be checked against a powder calibration or handed to another program; empty on stills and
    // when no rotation lattice was finalized.
    std::optional<std::array<double, 2>> refined_detector_tilt_deg;
    // The tilt the free fit walked to where rotation indexing REFUSED it - further from the tilt the
    // pass started at than a mounted detector can be off square by (see RotationIndexer) - so that
    // refined_detector_tilt_deg above is the tilt the pass started at, not a fit. Empty otherwise.
    std::optional<std::array<double, 2>> refused_detector_tilt_deg;
    // The tilt this pass integrated at, and where the beam actually lands under it - taken from the
    // same experiment_ as used_beam_*/used_distance_mm, so the four describe ONE geometry. Reading any
    // of them off the caller's pre-run copy instead would mix a post-refined centre with the file's
    // rotations, which is a geometry no pass ever ran at.
    std::array<double, 3> used_detector_tilt_deg{};
    double used_direct_beam_x_pxl = 0.0, used_direct_beam_y_pxl = 0.0;
    // Stills: the frames the geometry refinement on the sample fitted the centre and distance on
    // (RefineStillsGeometry); 0 where it kept the input geometry (too few strong frames).
    int stills_geometry_frames = 0;
    // A sweep of a joint run: its fulls under the rocking width fitted beside the single one, on the axes of
    // outputs->merged's scaled_fulls, for the joint merge to decide the width on (empty: none); and that width.
    std::vector<ScaledFull> rocking_width_fulls;
    double rocking_width_kappa = NAN;
    // Rotation, a sweep of a joint run (sweep_member): its validation frames as stills - each frame's spots
    // with the indices its lattice gives them, and the sweep's lattice turned to the frame's angle - for a
    // detector geometry fitted on the sweeps of one setting together (rugnux_cli). Empty otherwise.
    std::vector<GeomRefineFrame> rotation_geometry_frames;
    // The rotation axis the same pass integrated at - the sign rescue can adopt the opposite of the
    // file's. The report's XDS keyword block reads it. Empty on stills.
    std::optional<Coord> used_rotation_axis;
    std::optional<UnitCell> consensus_cell;
    // Serial stills: the other crystal form left out of the merge (frames == 0 where the frames are one form).
    std::optional<OtherCellForm> other_cell_form;
    // The e.s.d.s of consensus_cell (CellEsd.h); rotation only.
    std::optional<CellEsd> cell_esd;
    // The centring `consensus_cell` is written in; empty when nothing named one (the stills path
    // averages per-image cells and has no lattice search behind them). A conventional cell says
    // nothing about size on its own - a centred one is an exact integer multiple of its primitive
    // cell - so two cells can only be compared for volume once this has brought both to primitive.
    std::optional<char> consensus_centering;
    bool rotation_lattice_found = false;
    // The rotation lattice's score on the validation frames; all zero where no lattice was scored.
    ValidationSpotEvidence validation_evidence;
    // The metric symmetry the rotation lattice was classified in - the class GeometryRefiner holds the
    // cell to and the space-group search enumerates under. Empty when no rotation lattice was found.
    std::optional<LatticeMessage> rotation_lattice_type;
    // The system of that class as the indexer named it, kept when the merge re-expresses the lattice in
    // another class: what the cell was refined, predicted and integrated under.
    std::optional<gemmi::CrystalSystem> indexed_lattice_system;
    // Where that class asserts a = b: how far apart the FREE (triclinic) refinement of the same
    // candidate - which the indexer runs anyway, as its pseudo-symmetry guard - leaves those two
    // axes, relative. The class was decided against a fixed relative tolerance on an UNREFINED FFT
    // cell; this is the same equality measured on a refined one, and it is what RunAllPasses turns
    // into pixels to ask whether this crystal's spot positions resolve the equality at all. Empty
    // where the class asserts no length equality, or where the free refinement is not available.
    std::optional<double> lattice_length_split;
    // The same for a class carried by its angles alone (monoclinic, orthorhombic): the largest
    // departure, in degrees, of an angle the class holds at 90 on the free refinement. Empty for
    // every other class, or where the free refinement is not available.
    std::optional<double> lattice_angle_departure_deg;
    MeanProcessingTime mean_processing_time{};
    std::string merge_statistics_text;   // populated when scaling/merging ran

    // Structured merge statistics (per-shell + overall), populated when scaling/merging ran. ISa is
    // the error-model asymptotic I/sigma (the strong-reflection tier; the whole-range XDS-equivalent is 1/b); has_reference is true when a reference MTZ drove CCref.
    bool has_merge_statistics = false;
    MergeStatistics merge_statistics;
    double error_model_isa = 0.0;            // whole-range 1/sqrt(a*b), XDS's meaning; on stills 1/b of
                                             // the stills model, used inside (space-group search), not reported
    double error_model_isa_asymptotic = 0.0;  // strong-reflection tier; rotation path only, 0 on stills
    bool error_model_isa_resolved = true;     // false: b is zero within two SE of the bin fit (the files' ISa "?")
    // The report's ISa: its 95% interval by a bootstrap over the reflections (rotation only). high is
    // infinite where b's interval reaches zero (printed ISa >= low); both NaN where nothing was resampled.
    double error_model_isa_low = std::numeric_limits<double>::quiet_NaN();
    double error_model_isa_high = std::numeric_limits<double>::quiet_NaN();
    double error_model_a = 0.0;               // XDS convention: sigma^2 = a*(sigma0^2 + b*I^2)
    double error_model_b = 0.0;
    // Stills only: the partiality term, in the same convention,
    // sigma^2 = a*(sigma0^2 + b*I^2 + c*((1-p)/p)^2*I^2).
    double error_model_c = 0.0;
    bool has_reference = false;
    // How the reference MTZ was matched: the operator the merged indices were put through to reach
    // its frame (h,k,l where none), the intensity CC and matched fraction in that frame, and whether
    // its free-R flags were inherited - they are not where the match is too poor to trust.
    std::string reference_operator;
    double reference_cc = NAN;
    double reference_matched_fraction = NAN;
    bool reference_free_flags_inherited = false;
    // The test set the model was validated and refined with: DRAWN here, inherited from the REFERENCE (-z) or
    // taken from the --free-flags FILE.
    std::string free_flags_source = "DRAWN";
    // The setting the files are written in: the operator taking the indices the run determined its
    // space group on to the indices written (h,k,l where the two agree), and what chose it -
    // STANDARD (the ITA reference setting), CELL (the axis order given with -C), SPACE_GROUP (the
    // setting of the group given with -S), MODEL (a --model that fits) or REFERENCE (a -z MTZ).
    // A relabelling only: every decision was taken before it.
    std::string setting_operator = "h,k,l";
    std::string setting_source;
    // The per-frame scaling loops of the merge this result is built on (rotation): iterations used
    // by the partials loop and by the fulls loop, and whether both settled before the cap. A merge
    // whose scales were still moving when the cap stopped them is reported as such.
    int scaling_iterations_partials = 0;
    int scaling_iterations_fulls = 0;
    bool scaling_converged = true;

    // The reflections the run kept, binned over the reference range of --report-resolution
    // (ScalingSettings::ReportResolutionRange_A) instead of the run's own range: a second table, not
    // a second processing, so a run can be read against another program's numbers at that program's
    // range. Shells finer than the run's own limit are empty. reference_isa is the error model
    // refitted on that table's reflections alone (rotation; 0 where not measured). Absent when no
    // range was given.
    std::optional<MergeStatistics> reference_merge_statistics;
    double reference_isa = 0.0;

    // The same two numbers for the pass's FIRST merge - P1 when the pass searches for a space group,
    // otherwise the group the user fixed - which is what the rotation two-pass quality guard compares.
    // The final merges of the two passes can be in different groups, where completeness and CC1/2 are
    // no longer the same measurement; this merge is in the same terms on both sides.
    double search_merge_completeness = 0.0;
    // False when the merge had no cell to enumerate possible reflections against, so the guard is told
    // not to test a number it does not have and the log says so instead of printing a zero.
    bool search_merge_completeness_measured = false;
    // Internal, not reported: the weighted CC1/2 the decisions read (MergeStatisticsShell::cc_half_internal).
    double search_merge_cc_half = NAN;
    // ... and in its lowest-resolution shell alone, where every reflection is strong and noise cannot
    // pull the number down: what reads low there is equivalents that disagree, i.e. a geometry that
    // assigns the wrong index to part of the sweep (see the beam-centre arbitration in RunAllPasses).
    double search_merge_inner_cc_half = NAN;
    // How many reflections that merge holds on the three principal axial rows (h00, 0k0, 00l), at
    // low order. These are the reflections whose systematic absences decide the screw axes, they
    // number a few dozen against the merge's tens of thousands, and a bulk statistic therefore cannot
    // see them at all - which is why the two-pass quality guard counts them separately.
    int64_t search_merge_axial_reflections = 0;
    // The index n of a twin overlap the pass left out of integration (RotationIndexerResult::
    // TwinOverlap), 0 where there was none: its merges then hold (n - 1)/n of the lattice's nodes.
    int twin_overlap_index = 0;
    // How much signal that merge holds: reflections at I/sigma >= 2, and how many reflections it holds
    // at all. This is what the two-pass quality guard compares the passes on - see RefinedPassIsWorse
    // for why it is these and not CC1/2.
    int64_t search_merge_strong_reflections = 0;
    int64_t search_merge_reflections = 0;
    // The three counts (strong, negative, all) again over the reflections off the ice rings: a pass that
    // found ice leaves the rings out of the merge and one that did not merges them, so where the two passes
    // decided ice differently the guard compares these, the reflections both merges hold.
    std::array<int64_t, 3> search_merge_off_ice{};
    // ... and at I/sigma <= -2: the same tail of the merge's noise on the other side, which no signal
    // reaches. An empty reflection is as likely to land in one tail as in the other, so this is the
    // share of the strong count that is noise rather than signal (see RefinedPassIsWorse).
    int64_t search_merge_negative_reflections = 0;
    // The reflections of that merge's lowest-resolution shell, which search_merge_inner_cc_half is over.
    int64_t search_merge_inner_reflections = 0;
    // The same search merge made of the pre-pass subset alone (Rugnux::PrepassSubset), on a geometry
    // pre-pass followed by a beam-centre arm: that arm integrates those frames first, and the two
    // centres are compared on them (see RunAllPasses).
    std::optional<SearchMergeSignal> prepass_subset_merge;

    // Per-reflection (I, sigma) of the final merged reflections, for the ISa diagnostic: I/sigma
    // plotted against I flattens off at the asymptote the error model reports as ISa, so the plot shows
    // whether that number describes the data. Strided down to a few thousand points - this is a shape,
    // not a reflection list, and the reflections themselves are in the .mtz/.cif. Empty when no merge ran.
    std::vector<std::pair<float, float>> merged_i_sigma;

    // Two-pass second pass: the lattice this pass indexed does not have the centring of the space group
    // the USER fixed - most often because it landed on the primitive sub-cell of a centred lattice. The
    // group cannot describe this lattice, so the pass is not trustworthy whatever its statistics say.
    // Always false on a first / single pass (which refuses outright) and when no group was fixed.
    bool lattice_conflicts_with_fixed_sg = false;

    // Twinning analysis of the final merged intensities (l_test_pairs == 0 when not computed).
    TwinningAnalysisResult twinning;
    // Translational pseudo-symmetry of the same merge. Measured BEFORE the twinning analysis,
    // because a non-half-integer pseudo-translation contaminates the L-test and the twin verdict
    // has to know that.
    TranslationalNCSResult tncs;

    // Higher-order contamination of the beam, read off the spots the lattice did not take. Measured
    // on the images themselves, so it is there whether or not anything merged.
    HarmonicContaminationResult harmonic;
    // The strongest index-2 superstructure class the supercell probe read (20-3 A, 60 frames): which
    // parity class of the primitive cell, its mean intensity and the part that rocks like a Bragg
    // reflection, both against the lattice's own, and the cell the lattice would double to were it
    // real. What reads it is the doubled-cell hypothesis (Rugnux::DoubledCellHypothesis).
    struct SupercellClass {
        int h = 0, k = 0, l = 0;   // parity of the primitive indices
        double occupancy_pct = 0.0, rock_pct = 0.0, rock_se_pct = 0.0, i_over_sigma = 0.0;
        UnitCell doubled_cell{};
        // The class out to the run's limit (SupercellTrend), by resolution shell, less the median of the
        // six other classes: its mean intensity against the lattice's (excess) and in its own standard
        // errors (z), the largest such z among the six beside it, the lattice's own <I/sigma>, and the
        // share of the class resolved from the lattice.
        struct Shell {
            float d_low_A = 0.0f, d_high_A = 0.0f;
            int64_t n = 0;
            double excess = 0.0, z = 0.0, sibling_z = 0.0, lattice_i_over_sigma = 0.0;
            // The class's reflections clear of the lattice's by r3, per lattice reflection: how much of
            // the class this geometry resolves at all.
            double resolved = 0.0;
            // The part of the class that rocks like a Bragg reflection (FitSupercellProbe's b), less the
            // six other classes' median, against the lattice's own rocking part, with its standard error;
            // and the lattice's rocking part in its own standard errors - whether this shell measures the
            // lattice at all.
            double rock_excess = 0.0, rock_se = INFINITY, lattice_rock_z = 0.0;
        };
        std::vector<Shell> trend;
        // Every class that stands clear of its null out to the limit (DoubledCellWorthMerging), strongest
        // first, and whether the first two close into a group with their sum (it stands clear as well).
        std::vector<std::array<int, 3>> occupied;
        bool closed = false;
    };
    std::optional<SupercellClass> supercell;
    // Rotation: what the spots the crystal's lattice leaves over index to (split-crystal domains, twin
    // domains, a second crystal). Measured once the first pass has its lattice; report only - nothing
    // downstream uses it. Empty where the first pass did not index (a forced lattice, stills).
    std::optional<LeftoverLatticeCensus> leftover_lattices;
    // Rotation: the mosaic spread the merge computed partiality from - Kabsch's sigma_M in degrees, as
    // XDS's REFLECTING_RANGE_E.S.D. - fitted per frame and smoothed in frame order; median and the 10th
    // and 90th percentiles over the frames. NaN where nothing was merged.
    double mosaicity_deg = NAN, mosaicity_deg_p10 = NAN, mosaicity_deg_p90 = NAN;
    // Powder contamination measured in the pre-scan: a crystalline phase other than the crystal,
    // diffracting as rings among its reflections. Measured and reported on every run.
    PowderRings powder;
    // False where nothing measured it - the live serial analysis, which has no pre-scan: then the summary
    // does not say "no rings detected".
    bool powder_measured = true;
    // Whether this run acted on it - left the rings out of indexing - and the resolution it stopped
    // the indexing spot list at where it did.
    bool powder_excluded_from_indexing = false;
    std::optional<float> powder_indexing_d_min_A;
    // Hexagonal ice, as the merge's ice-ring handling measured it: the ring score on the radial
    // profile and the spot pile-up on the ring positions (1 = no ice on either), whether either
    // passed its gate, and the share of the integrated reflections then flagged as on a ring (left
    // out of scaling). Report only; unset where the merge did not run.
    std::optional<float> ice_ring_score;
    std::optional<float> ice_spot_ratio;
    bool ice_rings_detected = false;
    // ... and the same as sums over the run's frames, for a joint merge of sweeps to pool (SweepIce).
    SweepIce ice_sums;
    double ice_flagged_fraction = 0.0;
    // What the rotation merge did with each ice-ring band (DecideIceRings): merged, down-weighted or
    // rejected. Empty on stills and where nothing was flagged.
    std::vector<IceRingZoneVerdict> ice_ring_verdicts;
    // Ice as the merged intensities show it (MeasureIceRingIntensity), measured on every written
    // merge whether or not the gate above found any: the ring cores against the off-ring reflections
    // beside them, and the ice hypothesis fitted across the rings.
    IceRingIntensity ice_intensity;
    // The reindex operators a rotation run's cell and space group admit (" ; "-joined), where no
    // reference or model fixed the choice. Within one sweep the choice is arbitrary but consistent;
    // it matters only against other data. Empty where there is none, or where it was resolved.
    std::string indexing_ambiguity_operators;

    // Serial stills: the indexing ambiguity resolved (ReferenceFreeReindex.h), where the cell and space
    // group admit one, from the data - and, with a reference MTZ, against it as well
    // (ambiguity_reference_free_applied = false; ambiguity_reindexed is then the number of crystals the data
    // and their cells put into another indexing than the reference alone would).
    bool ambiguity_reference_free = false;
    bool ambiguity_reference_free_applied = false;
    size_t ambiguity_crystals = 0;
    size_t ambiguity_reindexed = 0;
    double ambiguity_separation_sigma = NAN;
    double ambiguity_decided_fraction = NAN;
    double ambiguity_time_s = NAN;

    // The same analysis measured BEFORE the space group was decided, on the subgroup merge the search
    // was given. It is the only twinning number a promotion cannot contaminate: once a higher Laue
    // class is adopted, its own twinning test can say no more than "no twin law exists inside this
    // class", and the promotion is what a twin would have caused. Empty when no de-novo search ran.
    std::optional<TwinningAnalysisResult> pre_promotion_twinning;
    // Whether a pseudo-translation was looked for on that same merge, so its L-test could be repaired
    // for one. False when there was no cell to run the Patterson on.
    bool pre_promotion_tncs_measured = false;

    // Twin-immune zone evidence for the 2-folds of the adopted group, on the finalist ledger's P1
    // merge (AnalyzeTwinImmuneZones). Report-only. Unset without --finalist-ledger.
    std::optional<TwinImmuneZoneResult> twin_immune_zones;

    // The twin hypothesis written beside the answer: where the adopted group may have absorbed a twin
    // law (a twin gate overruled, or a group adopted on data that read twin-like before the search), the
    // same observations merged in a subgroup, to the same resolution and with the same free set, as
    // <prefix>_twin_<SG>.mtz / .cif in the subgroup's standard setting, carrying the law. The answer's
    // own files are not touched by it. Unset where none was written.
    struct TwinSubgroupMerge {
        std::string reason;                  // why the hypothesis was written
        std::string adopted_space_group;     // the group of the answer, as written
        std::string space_group;             // the subgroup, as written (standard setting)
        std::string file_suffix;             // _twin_<SG>, or _mr: the files are <prefix><file_suffix>
        std::string twin_law;                // hkl triplet, on the subgroup file's axes
        double twin_fraction = NAN;          // EstimateTwinLawFraction: a lower bound
        int twin_fraction_pairs = 0;
        std::vector<std::string> other_subgroups;   // other confirmed subgroups that qualified
        // --model: the model scored against this merge (plain and as twinned by the law), and whether
        // the maps and the placed model come from it rather than from the answer's merge.
        std::optional<ModelValidationResult> model_validation;
        bool maps_from_this_merge = false;
    };
    std::optional<TwinSubgroupMerge> twin_subgroup_merge;
    // --model: the merge in the model's own subgroup, where it is not the one above - made for the model to
    // test, and written (as the model's choice, <prefix>_mr) only where it chose it; otherwise unset.
    std::optional<TwinSubgroupMerge> model_twin_subgroup_merge;

    // The doubled-cell hypothesis (Rugnux::DoubledCellHypothesis): where the supercell probe's class
    // stands clear of the crystal's own null out to the limit, the run integrates and merges in the
    // doubled cell as well, and one of the two cells is the answer. What the other one is, and where its
    // merged files are. Unset where the hypothesis was not run.
    struct DoubledCell {
        bool adopted = false;              // the answer is the doubled cell, the other one the probed cell
        bool rise_on_merge = false;        // the class's rise was read on the doubled merge, not the probe
        std::string decision;              // why, in the words the run reports it in
        std::string other_suffix;          // _halfcell or _doubled: the other cell's files are <prefix><other_suffix>;
                                           // empty where the doubled cell was not merged (other_* then unset)
        std::shared_ptr<RugnuxOutputs> other_outputs;
        UnitCell other_cell{};
        std::string other_space_group;
        double other_d_min_A = NAN, other_cc_half = NAN, other_r_free = NAN;
    };
    std::optional<DoubledCell> doubled_cell;
    // The merged reflections as written, kept only where the run asks for them (the doubled-cell pass,
    // whose merge the hypothesis reads). Empty otherwise.
    std::vector<MergedReflection> merged_reflections;

    // What --model found, when one was given. Set even when the validation could not run - its
    // failure_reason then says why - so the report can report the failure rather than leave a run
    // that was asked to validate looking like one that was not. Unset when no model was asked for.
    std::optional<ModelValidationResult> model_validation;

    // How the --model was placed: RIGID_BODY (it fits against its null in the answer's merge or the twin
    // hypothesis' one), MR (molecular replacement placed it) or NOT_PLACED. Empty without a model.
    std::string model_placement;
    // The one test of whether the model was accepted: it was placed. A model that was not - of another
    // lattice, not placed by molecular replacement, a rigid-body fit no better than its null - leaves every
    // line of the report outside its own section as a run without it writes them (the wrong-model null).
    bool ModelPlaced() const { return model_placement == "RIGID_BODY" || model_placement == "MR"; }
    // What molecular replacement found, where it ran; failure_reason says why where it could not.
    std::optional<MolecularReplacementResult> model_prior;
    // What refinement made of the placed model; unset where nothing was placed (or refine was off).
    std::optional<RefinementResult> refinement;
    // The file suffix the model's choice of another group or the twin hypothesis' subgroup is written under
    // (_mr), and that group; empty where nothing was.
    std::string model_prior_file_suffix;
    std::string model_prior_file_space_group;
    std::string model_prior_file_twin_law;   // the law that file carries; empty where it carries none
    // VALIDATION where the model's choice was the unrefined fit's alone, REFINEMENT where two hypotheses were
    // refined and the refined R-free decided (rival_refinement). Empty without a model.
    std::string model_choice_decided_by;
    // The other symmetry hypothesis refined beside the model's choice (RivalPlacement in RugnuxScaleMerge.cpp):
    // where the model fitted the answer's merge and the twin hypothesis' within a margin, both were refined.
    struct RivalRefinement {
        std::string space_group;           // the rival's, as refined
        std::string merge;                 // MERGE or TWIN_SUBGROUP_MERGE
        double r_work = NAN, r_free = NAN;
        std::string twin, twin_law;        // its refinement's twin decision
        std::string chosen_space_group;    // the validation's choice, as refined
        double chosen_r_free = NAN;
        bool replaced = false;             // the rival refined better and became the model's choice
    };
    std::optional<RivalRefinement> rival_refinement;

    // The symmetry hypotheses the merged intensities cannot separate, where the search refused a higher
    // point group: the adopted group, and each other index-2 subgroup of the refused group perfectly
    // twinned by a law of its coset (SiblingTwinSubgroups) - each merges into the refused group alike, so
    // only a model decides. The groups are symmorphic where the screws are open; in the written axes.
    // Empty where nothing was refused.
    struct SymmetryHypothesis {
        std::string space_group;
        std::string twin_law;              // empty: untwinned
        std::string kind;                  // ADOPTED, ADOPTED_TWINNED, SIBLING_TWINNED
        bool tested_by_model = false;      // the model was scored on this hypothesis' merge
    };
    std::vector<SymmetryHypothesis> symmetry_hypotheses;

    // Space group used for the final re-scale/merge and written to the master file: determined by the
    // search when the user did not fix one, otherwise the fixed group. The whole group, so it keeps
    // its setting - a number only ever names the reference one.
    std::optional<gemmi::SpaceGroup> space_group;

    // Calibration mode: the geometry fitted to the powder rings of the whole run.
    std::optional<CalibrationResult> calibration;

    // Structured result of the de-novo space-group search (point group + ranked candidate scores),
    // populated only when a search ran (no space group was fixed). The library no longer renders it to
    // text - the CLI formats it for stdout, the viewer draws it as a table.
    std::optional<SearchSpaceGroupResult> space_group_search;
    // How the written group's centre of symmetry was settled, where a glide group was adopted (empty for
    // a Sohncke group): IMPLIED_BY_ABSENCES (centrosymmetric, and no group without a centre predicts its
    // absences), ABSENT_BY_ABSENCES (the reverse), NOT_DETERMINED (a group with the same absences and the
    // other answer exists; the centrosymmetric one is written by default) or ABSENT_BY_STATISTICS (the
    // intensity distribution read acentric with twinning excluded, so the one without is written).
    std::string space_group_centre;
    // The intensity statistics read for it, and whether the lattice excluded twinning (the metric admits
    // no rotation beyond the Laue class, and no twin-domain lattice was found among the leftover spots).
    std::optional<CentreOfSymmetryResult> centre_statistics;
    bool centre_twinning_excluded = false;
    // When the two search arms (all observations / Lorentz-filtered) disagreed and the higher point
    // group was taken from one of them: what the other arm said - which gate refused the promotion,
    // or that it never confirmed the operators. Empty when the arms agreed.
    std::string space_group_arm_override;
    // The twin-immune zone read for a promotion a twin gate refused (the H ratio or the added-operator
    // R), and what it decided. Empty where no zone DECIDED one: where no gate fired, and equally where
    // a zone was read and came out undecided (too few reflections, or inside the margin), which leaves
    // the rule as it was and is reported to the log rather than here. The report renders this field as
    // the decision that was taken, so a read that took none must not appear in it.
    std::string twin_zone_decision;
    // What that zone DECIDED, carried as a value beside the text: true where the refusal STOOD (the
    // added operators read acentric and are recorded as a twin law), false where the zone overturned
    // the refusal or decided nothing. A run reads the zone up to four times and each read rewrites
    // the text, so the decision cannot be recovered from the text - matching on it named the twin law
    // of whichever comparison happened to be made last rather than of the refusal that stood.
    bool twin_zone_refusal_stood = false;
    // Per lattice twin law outside the adopted group: the operator's own H, the fraction it implies
    // and its correlation, on the final merge. Report-only.
    std::vector<std::string> twin_law_evidence;

    // ---- Material for the results report (<prefix>_report.txt, see rugnux/ResultReport.h) ----

    // The detector geometry this pass integrated at - not necessarily the header geometry, since the
    // rotation two-pass post-refines it between the passes.
    float used_beam_x_pxl = NAN;
    float used_beam_y_pxl = NAN;
    float used_distance_mm = NAN;
    // The distance check would have run on this sweep, and did not (ProcessConfig::distance_check).
    bool distance_check_deferred = false;
    // The run ended after its distance check, which left the header distance standing
    // (ProcessConfig::distance_check_only): nothing else in this result is to be read.
    bool distance_check_stood = false;
    // The run that made this result held the lattice triclinic (the triclinic lattice hypothesis, Rugnux::Run).
    bool triclinic_hypothesis = false;

    // Rotation two-pass geometry post-refinement, as measured by the first pass. Empty on a run that
    // did not post-refine (stills, single pass, or the refinement did not converge).
    std::optional<PostRefineResult> post_refine;

    // The beam centre the scattered background puts the direct beam at (the pre-scan's check), and
    // how far the centre may be wrong on this crystal (BeamCenterNeed_pxl, with the run's cell where
    // it has one). Report only: the file's centre is read off the experiment the report is given, the
    // refined one off used_direct_beam_*. Empty / NaN where the check did not run.
    std::optional<BeamCenterEstimate> background_beam_centre;
    float beam_centre_need_pxl = NAN;

    // Overloads: integrated reflections (partial observations, every frame) a saturated pixel of the
    // signal disk made unmeasurable (Reflection::overloaded), over the whole range and over the
    // reflections coarser than OVERLOAD_LOW_RES_A, where they concentrate. Counted on the integration
    // outcome before the merge; zero where nothing was integrated.
    int64_t integrated_reflections = 0, overloaded_reflections = 0;
    int64_t integrated_reflections_low_res = 0, overloaded_reflections_low_res = 0;
    // Frames at the start and at the end of a rotation sweep that recorded no diffraction - a shutter
    // or beam that was not on them - and were left out before scaling (TrimBlankSweepEnds).
    int blank_start_frames = 0, blank_end_frames = 0;
    // Overlapping spots, as the integrator's overlap treatment measured them (BraggIntegrationCounts):
    // predicted reflections whose signal disk a nearer neighbour takes pixels from, and of those the
    // ones left with less than --overlap-minpk of it. Zero with --overlap off.
    uint64_t predicted_reflections = 0, overlapped_reflections = 0, overlapped_reflections_major = 0;
    // Overloaded reflections of stills, which are not flagged but kept as a lower bound
    // (BraggIntegrationCounts::overloads_kept).
    uint64_t overloads_kept = 0;

    // Which pass this result is (1-based) and how many ran, plus one line saying which pass became the
    // canonical output and on what evidence. pass_count == 1 outside the rotation two-pass.
    int pass_number = 1;
    int pass_count = 1;
    std::string pass_decision;
    // The rotation geometry walk used every round it was given and its fit still asked for a move: the
    // geometry this result was integrated at is the best round the walk reached, not a settled one.
    bool geometry_not_converged = false;

    // The radiation-damage report (rotation), the same text the log prints. Empty when not measured.
    std::string radiation_damage_text;

    // Conditions that need a person's attention (an ambiguous space group, a symmetry axis on the
    // spindle, an indexing ambiguity). The same messages the log warns about, each carrying a closed
    // PathologyCode for machinery beside the open sentence for a person.
    std::vector<ReportWarning> warnings;
    // A joint merge of several sweeps (Rugnux::RunIntegrated, --sweeps joint): what its merge measured per sweep
    // segment (RotationScaleMerge::Result::segments, in segment order) and how it modelled the decay, and
    // what the run knows of each sweep (filled by the caller, in input order). Empty on a run of one input.
    struct JointSegment { double scale = NAN, relative_b = NAN; int dose_rank = -1; double isa = NAN; };
    std::vector<JointSegment> segment_results;
    std::string segment_decay_model;
    struct JointSweep {
        std::string input;
        int64_t images = 0;
        bool included = false;
        int segment = -1;                 // its segment of the joint merge, where it is in it
        std::string space_group_alone;
        std::optional<UnitCell> cell_alone;
        std::string reindex_op;           // onto the reference sweep's axes
        double reindex_cc = NAN;
        double isomorphism_ratio = NAN, isomorphism_se = NAN;   // SweepIsomorphism against the reference
        std::string decision;                                   // JointSweepRelation::Sweep::decision
        double held_out_change = NAN, held_out_se = NAN;        // a doubtful sweep's MeasureHeldOutGain
        int64_t held_out_added = 0;
        double distance_mm = NAN, reprocessed_from_mm = NAN;    // JointMemberSweep's
        int64_t batch_first = 0, batch_last = -1;
        double cc_half_alone = NAN, completeness_alone = NAN, d_min_alone = NAN, cc_anom_alone = NAN;
    };
    std::vector<JointSweep> joint_sweeps;
    int joint_reference_sweep = -1;

    // How the crystal sat on the spindle: the angle to the nearest symmetry axis and that axis's
    // order. A property of the mounting rather than of the data, and the one number that says whether
    // a single sweep could have been complete, so it is reported whether or not it triggered a
    // warning. Absent on stills, or where no space group was determined.
    std::optional<double> spindle_symmetry_axis_deg;
    int spindle_symmetry_axis_order = 0;
    // Fraction of unique reflections (to the processing resolution limit) the mounting made
    // unmeasurable: the part of the sweep's blind double cone that no operator of the measured
    // point group maps onto measured territory, in the crystal's actual indexed orientation.
    // Exact, not the per-image worst-case bound. 0 = symmetry (or the mounting) recovered
    // everything a sweep can lose.
    std::optional<double> spindle_lost_unique_fraction;
};

// Overloads are counted separately over the reflections coarser than this (A) - the Wilson-plot
// convention's 4 A (CalcGlobalWilsonB), where the strong low-resolution reflections that saturate sit.
constexpr float OVERLOAD_LOW_RES_A = 4.0f;

// The rotation two-pass quality guard: whether the refined-geometry pass (pass2) is worse than the
// header-geometry pass (pass1), judged on their search merges. Returns why, in the words the run
// reports it in, or an empty string when the refined pass stands.
std::string RefinedPassIsWorse(const ProcessResult &pass1, const ProcessResult &pass2);

// The doubled-cell hypothesis (Rugnux::DoubledCellHypothesis), read off the supercell probe's class out
// to the limit (SupercellClass::trend). Worth merging: the class stands clear of the crystal's own null.
// Rocks: its rocking part over 20-3 A is significant and accounts for at least half its mean in most
// shells - Bragg intensity, not what sits between the nodes. Rises (read together with Rocks): over the
// shells where it is Bragg intensity it grows significantly with resolution, the shape of a pseudo-
// translation breaking down; empty where it does not, otherwise the reason in the words the run reports it in.
bool DoubledCellWorthMerging(const ProcessResult::SupercellClass &sc);
bool DoubledCellRocks(const ProcessResult::SupercellClass &sc);
std::string DoubledCellRises(const ProcessResult::SupercellClass &sc);
// Lattice: the class is part of the lattice the half cell misses - a quarter of its intensity or more in
// every measured shell. Empty where it is not, otherwise the reason in the words the run reports it in.
std::string DoubledCellIsLattice(const ProcessResult::SupercellClass &sc);
// The same hypothesis on a sweep too weak for the probe's frames to measure the lattice in any shell: worth
// merging where the class stands clear of the six empty ones in at least two shells, and the rise is then
// read on the doubled merge - the added class against the lattice's own, per probe shell (MergedDoubledClassTrend).
bool DoubledCellWorthMergingWeak(const ProcessResult::SupercellClass &sc);
// Whether the merges of the probed cell and of the doubled one fit a card of `card_bytes` together, the probed
// cell's pass having integrated `n_reflections` and the doubled one at most about twice as many. Decided on the card's
// total, as everything that runs side by side; true without a card (0).
bool DoubledPassFitsBeside(size_t n_reflections, size_t card_bytes);
// The rise read on the class's mean (the probe's trend or the doubled merge's): it grows by three standard
// errors to a quarter of the lattice's intensity, over the shells where a single lattice reflection reads
// I/sigma 1. One pseudo-translation then has to explain the class on the doubled merge.
std::string DoubledCellMeanRises(const ProcessResult::SupercellClass &trend);
std::optional<std::array<int, 3>> DoubledClassParity(const UnitCell &doubled_cell, char doubled_centering,
                                                     const UnitCell &half_cell, char half_centering);
std::vector<ProcessResult::SupercellClass::Shell> MergedDoubledClassTrend(const std::vector<MergedReflection> &merged,
                                                                          const std::array<int, 3> &parity);

// The added class of a doubled merge against the lattice reflections beside it. What the tails of the
// lattice's nodes put on a half-integer node - along a long axis the two lattice reflections either side
// of it lie within its profile and its rocking curve - is proportional to those neighbours' intensity; a
// superstructure's class is structure factors of its own (|F_A - F_B|^2 beside the |F_A + F_B|^2 of other
// indices), independent of them. Per probe shell the class is regressed on the mean intensity of its
// nearest lattice neighbours ((hkl) +- e_i on each axis the class is odd on, or the shortest steps the cell's centring
// allows): `independent` is the
// intercept - the class where its neighbours are weak - in units of the lattice's shell mean, with its
// standard error, `slope` the part that follows them. `lattice_i_over_sigma` says whether the shell
// measures the lattice at all: where it does not, a class reads independent of neighbours that are noise.
struct DoubledClassNeighbours {
    struct Shell {
        float d_low_A = 0.0f, d_high_A = 0.0f;
        int64_t n = 0;
        double lattice_i_over_sigma = 0.0, excess = 0.0;
        double independent = 0.0, independent_se = 0.0, slope = 0.0;
    };
    std::vector<Shell> shells;
};
DoubledClassNeighbours FitDoubledClassNeighbours(const std::vector<MergedReflection> &merged, const gemmi::SpaceGroup &sg,
                                                 const std::array<int, 3> &parity);
// The table read: the class is the crystal's own where, in at least half of the shells that measure the
// lattice, two at least, its part independent of the neighbours stands three standard errors above zero, and
// where that part reaches a twentieth of the lattice at the finest of those shells. `text` says so either
// way, in the words the decision reports.
struct DoubledClassReading {
    bool independent = false;
    std::string text;
};
DoubledClassReading ReadDoubledClassNeighbours(const DoubledClassNeighbours &nb);
// The doubled merge's second reading: between the coarsest and finest shells that measure the lattice the
// added class at least doubles its share of the lattice, by three standard errors (a superstructure's does; a
// lattice beside the crystal's whose nodes fall on the half-integer positions, or a pseudo-centring, holds its
// share at every resolution). Non-empty, and says so, where it does.
std::string DoubledClassRisesOnMerge(const std::vector<ProcessResult::SupercellClass::Shell> &trend);

// How much of a doubled-cell merge's added class ONE pseudo-translation explains. Two copies related by
// half a doubled-cell vector plus eps put |F|^2 sin^2(pi h.eps) on the added reflections and cos^2 on
// the others, so the added class, in units of the others' shell mean, is fitted as A sin^2(pi h.eps) + B:
// eps over the whole class, A and B shell by shell. B is what is there whatever the direction - copies
// that differ in content, or intensity that is not the crystal's (twin domains, neighbours) - and
// `modulated_share` is 1 - B over the shell's mean. `tested` is false where the added class could not
// be identified in the written cell (no parity class whose sub-lattice is the half cell) or too few of
// its reflections were measured.
struct DoubledClassTranslation {
    struct Shell {
        float d_low_A = 0.0f, d_high_A = 0.0f;
        int64_t n = 0;
        double mean = 0.0, modulated_share = 0.0;
        double share_se = 0.0;   // standard error of modulated_share, from the fit's residual
    };
    bool tested = false;
    std::array<int, 3> parity{};
    std::array<double, 3> eps{};
    std::vector<Shell> shells;
    // The same share over every shell at once - read within each shell, one slope for all - and its standard
    // error.
    double share = 0.0, share_se = 0.0;
};
// min_rows: the fewest added reflections the translation is fitted on at all (the probe arm's 1000); the
// weak-sweep arm passes 0 and judges the fitted share by its standard error instead.
DoubledClassTranslation FitDoubledClassTranslation(const std::vector<MergedReflection> &merged,
                                                   const UnitCell &doubled_cell, const UnitCell &half_cell,
                                                   char half_centering = 'P', size_t min_rows = 1000,
                                                   char doubled_centering = 'P');

// Whether two passes hold the same lattice: the same Bravais class and primitive volumes within 2 %.
bool ArmsHoldSameLattice(const ProcessResult &a, const ProcessResult &b);

// The beam-centre arbitration between two first passes, one at the file's centre and one at the
// centre the background measured (RunAllPasses). Returns why the measured centre wins, or an empty
// string when the file's centre stays. Where the two hold the same lattice the question is which
// geometry is the more accurate, answered on the signal each measured; where they differ it is which
// metric the crystal has, answered on the search merges.
std::string MeasuredCentreWins(const ProcessResult &file_arm, const ProcessResult &measured_arm);
// The search-merge numbers of a pass, as MeasuredCentreWins reads them.
SearchMergeSignal SearchSignal(const ProcessResult &r);
// Whether the measured centre is behind on the strong-reflection count by more than `sigmas` times
// its Poisson noise - and, on the same lattice, also behind on the inner-shell CC1/2 line
// MeasuredCentreWins draws - with both arms merged from the same frames. The run asks it at the
// near-tie distance of its first passes (FirstPassRun::NEAR_TIE_SIGMA); anything else, a near tie or
// a win, is decided on all the frames.
bool MeasuredCentreClearlyLoses(const SearchMergeSignal &file_arm, const SearchMergeSignal &measured_arm,
                                bool same_lattice, double sigmas);

// What a cell refined UNDER a group's own constraint leaves of that group's metric violation: float
// rounding on the lattice vectors, and nothing else (the constraint holds the angles at 90 exactly,
// so the residue is 1e-6 and below: CELL_FLOAT_NOISE). A cell scoring above that was refined under
// something else - which is what has happened wherever the group was adopted AFTER integration, on a
// metric no constrained fit ever produced. Up to this bound such a cell is the usual drift of a free
// fit (alpha 90.03 on a monoclinic cell) and is only projected onto the group's metric, without a
// word (CellConstrainedToGroup); above it the deviation is worth a re-refinement and a warning. Two
// orders below MAX_METRIC_VIOLATION, which bounds a cell that is WRONG for its group rather than
// merely unconstrained: the first says re-refine, the second refuse.
constexpr double MAX_CONSTRAINED_METRIC_NOISE = 1e-3;
constexpr double CELL_FLOAT_NOISE = 1e-5;

// The nearest cell the metric of `sg` fixes (SymmetrizeMetric), where `uc`'s violation of it lies
// between CELL_FLOAT_NOISE and MAX_METRIC_VIOLATION; empty where there is nothing to change. What is
// written - report, mmCIF, .ins, MTZ, _process.h5 - has to be a cell its group can describe.
std::optional<UnitCell> CellConstrainedToGroup(const UnitCell &uc, const gemmi::SpaceGroup &sg);

// Callbacks for progress and live results. Methods may be called from worker threads, so an
// implementation must be thread-safe. The default no-ops suit the CLIs.
//
// OnStep and OnNote are the run as a person follows it: a step is a stage of the pipeline (pre-scan,
// indexing, an integration pass, scaling and merging, ...) and starts where the previous one ends,
// a note is a one-line result inside the current step ("lattice found", "space group P 21"). They
// come from the main thread only, and only from the passes that make the result - a probe pass run
// to measure something posts neither.
class RugnuxObserver {
public:
    virtual ~RugnuxObserver() = default;
    virtual void OnPhase(const std::string &phase) {}
    virtual void OnProgress(uint64_t done, uint64_t total) {}
    virtual void OnImageProcessed(const DataMessage &msg) {}
    // An image pass starts: OnImageProcessed then reports its images. `canonical` on the pass whose
    // per-image results the run keeps - every image once, at the final geometry; a pre-pass or a probe pass
    // reports some of the images again, or at another geometry.
    virtual void OnImagePass(bool canonical) {}
    virtual void OnStep(const std::string &title) {}
    virtual void OnNote(const std::string &text) {}
    // The merge of the result is made: its group, axes and resolution are those the data decide (a placed model
    // can still change the hand), the analyses and the model work are still to come. Called with the merge's
    // statistics, before the "Analyses" step; on the main thread, from the passes that make the result.
    virtual void OnMerge(const ProcessResult &result, const MergeStatistics &statistics) {}
};

class Rugnux {
    // The base interface, so a sweep can come from any reader: an HDF5 master, or a
    // directory of PILATUS miniCBF. Only the _process.h5 image links need the concrete
    // HDF5 reader, and that block asks for it by dynamic_cast.
    JFJochReader &reader_;
    DiffractionExperiment experiment_;
    // While a pass of a sub-range or strided run is running, experiment_'s goniometer is moved so that the pass's
    // ordinal i stands at the angle of image start + i * stride (RunPipeline); this is the goniometer it was moved
    // from. A copy of the run taken during a pass carries both.
    std::optional<GoniometerAxis> unshifted_goniometer_;
    PixelMask pixel_mask_;
    ProcessConfig config_;
    // The host memory budget (ProcessConfig::host_memory_budget_bytes, else the machine's), decided once.
    size_t host_budget_ = 0;
    // The run's cancel flag, shared with the copies the run makes of itself to run passes side by
    // side (see RunAllPasses), so cancelling the run cancels those too.
    class CancelFlag {
        std::shared_ptr<std::atomic<bool>> flag = std::make_shared<std::atomic<bool>>(false);
        // The run's flag, on a copy whose work can be called off by itself (Own).
        std::shared_ptr<std::atomic<bool>> run;
    public:
        operator bool() const { return flag->load() || (run && run->load()); }
        CancelFlag &operator=(bool v) { flag->store(v); return *this; }
        // A flag of its own that cancelling the run still sets.
        CancelFlag Own() const { CancelFlag f; f.run = flag; return f; }
        // The flag Cancel() on the run sets, for work that takes a plain atomic (RefinementSettings::cancel).
        const std::atomic<bool> *RunFlag() const { return run ? run.get() : flag.get(); }
    };
    CancelFlag cancelled_;
    // fast_live: the last pass that ran to its end. Where a cancel cuts the pass after it short, Run()
    // returns this one, so the broker sends what is established (lattice, geometry) rather than nothing.
    std::optional<ProcessResult> established_;

    // Where the steps and notes of the pass now running go: the observer on a pass that makes the
    // result, nullptr on a probe pass and on a copy run beside the main one. Set by RunPipeline.
    RugnuxObserver *steps_ = nullptr;
    void Step(const std::string &title) const { if (steps_) steps_->OnStep(title); }
    void Note(const std::string &text) const { if (steps_) steps_->OnNote(text); }

    // Per-frame (by image number) mosaicity fitted by RotationScaleMerge in the two-pass geometry pre-pass,
    // fed to the second pass's Bragg prediction. Empty outside the rotation two-pass.
    std::vector<float> prepass_mosaicity_;

    // The steps RefineStillsGeometry moved the modules by (empty: not moved).
    std::vector<ModuleShift> module_shifts_;
    int stills_geometry_frames_ = 0;   // ProcessResult::stills_geometry_frames
    std::vector<GeomRefineFrame> rotation_geometry_frames_;   // ProcessResult::rotation_geometry_frames
    // Placed once, by the first RefineStillsGeometry.
    bool modules_placed_ = false;

    // Two-pass geometry pre-pass: the detector geometry the first pass ends on - beam_x, beam_y in px,
    // distance in mm, then rot1 and rot2 in rad - applied by Run() before the second pass. Empty when
    // the pre-pass committed no change (the second pass then reproduces the first).
    //
    // The tilt is carried with the beam, not left behind: post-refinement fits the beam and the distance
    // ABOUT a given tilt, so a beam fitted about the first pass's tilt and then applied at the header's
    // describes neither geometry. The two travel together or not at all.
    std::optional<std::array<float, 5>> prepass_detector_geometry_;

    // The space group a search of the geometry pre-pass's P1 merge finds. A prediction only: the canonical
    // pass merges in it ahead, on a copy of its engine, and keeps that merge only where its own decision
    // lands on the same group on the same ingest (ScaleMergeAndSymmetry). It decides nothing.
    // One per pre-pass, with the lattice it was made in: the beam-centre check's pre-pass predicts too, in its
    // own lattice, and a pass uses only the latest prediction made in the lattice it runs in.
    struct GroupPrediction {
        std::optional<LatticeMessage> lattice;
        std::shared_future<std::optional<gemmi::SpaceGroup>> group;
    };
    std::vector<GroupPrediction> predicted_groups_;
    std::optional<std::optional<gemmi::SpaceGroup>> predicted_group_for_test_;   // see SetPredictedGroupForTest

    // The goniometer rotation scale the run adopted (WalkRotationScale, in RunAllPasses), applied to the
    // second pass's goniometer - and, while the walk runs, the scale its current probe pass is at.
    // Empty where the stored angles stand.
    std::optional<float> prepass_rotation_scale_;

    // Two-pass geometry pre-pass: pass-1's FULL indexing result (correct lattice + orientation + refined
    // search-result metadata + geometry + axis, found at the header geometry). Kept as a fallback seed: if the
    // second pass's de-novo re-index at the refined geometry collapses onto a spurious supercell (a bistable
    // lattice search that the tiny geometry move tips out of the true-cell basin - seen on a periodically-
    // modulated dataset), Run() re-runs the second pass with this whole result FORCED (via
    // force_rotation_result_), so it integrates on the correct cell with pass-1's refined orientation/axis - a
    // lattice-only force loses that metadata and integrates markedly worse.
    std::optional<RotationIndexerResult> prepass_result_;
    // What the pre-scan measured about powder contamination - a crystalline phase other than the
    // crystal, diffracting as rings. Measured on every run and reported whatever it says; acted on
    // only where a pass that failed indexes better with the rings set aside.
    PowderRings powder_;
    // Resolutions a quarter and a half of the pre-scan's spots lie coarser than. Rungs of the
    // first-pass ladder: they say how DEEP a pass reads without a resolution written into the program.
    std::vector<float> prescan_spot_quantile_d_A_;

    // <prefix>_detector.jpg and <prefix>_detector.tiff (RenderDetectorDiagnostic, RenderDetectorMask),
    // rendered once the pre-scan's masks are in pixel_mask_ (DrawDetector) and held until the canonical
    // pass writes its files. Kept as the finished files rather than as the projection: the picture is
    // a few hundred kilobytes where the projection is four bytes a pixel. Empty where the pre-scan
    // projected nothing. Rendered in the background from copies of what it reads; taken when written.
    std::shared_future<std::pair<std::string, std::string>> detector_diagnostic_;

    // Set by Run()'s supercell-collapse guard to force pass-1's full result into the second-pass indexer
    // (RunPipeline calls indexer->ForceRotationIndexerResult when this is set); reset right after that re-run.
    std::optional<RotationIndexerResult> force_rotation_result_;
    // The indexing result the last full pass integrated on, which the doubled-cell hypothesis doubles.
    std::optional<RotationIndexerResult> last_rotation_result_;
    // Keep the merged reflections on the result (ProcessResult::merged_reflections).
    bool keep_merged_reflections_ = false;
    // The doubled-cell pass's bounds on its space-group search (DoubledCellHypothesis): the centrings
    // (SearchSpaceGroupOptions::min_primitive_volume_A3, 0 outside it) and the groups with a glide
    // (SearchSpaceGroupOptions::enumerate_non_sohncke, true outside it).
    double min_primitive_volume_A3_ = 0.0;
    bool search_non_sohncke_ = true;
    // What the image sink is told the output pass is (RugnuxImageSink::Start): "_doubled" for the doubled
    // cell's pass, empty otherwise.
    std::string output_label_;
    // This run is the pass in the doubled cell (DoubledCellHypothesis): it probes no supercell of its own and
    // is never superseded.
    bool doubled_cell_pass_ = false;

    // The doubled-cell hypothesis (DoubledCellHypothesis) as its two passes share it. What the probe read of
    // the class before either merge, and the lattice doubled along it (ReadDoubledCellProbe):
    struct DoubledCellProbe {
        bool on_probe = false, on_merge = false, bragg = false, offered = false;
        std::string rises, mean_rises, lattice_class;
        double probed_volume_A3 = 0.0;   // of the primitive cell the half cell was integrated on
        RotationIndexerResult doubled;   // that lattice doubled along the class, the rest of the indexing kept
        // Whether the probe has read the class before the pass (the doubled merge's search is then not offered
        // what would read it as absences - see DoubledCellSearchBounds).
        [[nodiscard]] bool ReadOnProbe() const { return bragg || !lattice_class.empty(); }
        // Whether the probe alone has decided against the doubled cell: only the class's rocking part argues
        // for it (DecideDoubledCell adopts on the mean's rise or a lattice class, neither read here), so a
        // doubled merge would decide nothing and the doubled cell is reported, not merged.
        [[nodiscard]] bool DecidedOnProbe() const { return on_probe && mean_rises.empty() && lattice_class.empty(); }
    };
    // The pass in the doubled cell runs on a copy of the run beside the half cell's merge
    // (StartDoubledCellBeside), and the two meet before their analyses (ScaleMergeAndSymmetry): the half
    // cell's pass decides with both merges in hand, the answer goes on to its analyses, model and files in
    // full, and the other writes its reflection files. What the two share.
    struct DoubledCellBeside {
        DoubledCellProbe probe;
        std::shared_ptr<Rugnux> run;   // the copy, integrating and merging the doubled cell
        std::mutex m;
        std::condition_variable cv;
        // The half cell's space group, once its search has decided it: the copy's search is bounded by it.
        bool half_group_known = false;
        std::optional<gemmi::SpaceGroup> half_group;
        // The copy's merge, before its analyses - null where its pass merged nothing.
        bool merged = false;
        ProcessResult *doubled = nullptr;
        // ... because the card or the host ran out beside the half cell's pass: the pass is made again after
        // it (DoubledCellHypothesis). Set before SetMerged.
        bool out_of_resources = false;
        // The decision, made by the half cell's pass with both merges in hand. Abandoned: the half cell's
        // pass is superseded or failed, so the copy's merge is not read.
        enum Outcome { Pending, HalfCellStands, DoubledCellAdopted, Abandoned } outcome = Pending;
        std::optional<ProcessResult::DoubledCell> verdict;
        void SetHalfGroup(const std::optional<gemmi::SpaceGroup> &g) {
            { std::lock_guard lock(m); if (!half_group_known) { half_group = g; half_group_known = true; } }
            cv.notify_all();
        }
        std::optional<gemmi::SpaceGroup> WaitHalfGroup() {
            std::unique_lock lock(m);
            cv.wait(lock, [&] { return half_group_known; });
            return half_group;
        }
        void SetMerged(ProcessResult *d) {
            { std::lock_guard lock(m); if (!merged) { doubled = d; merged = true; } }
            cv.notify_all();
        }
        ProcessResult *WaitMerged() {
            std::unique_lock lock(m);
            cv.wait(lock, [&] { return merged; });
            return doubled;
        }
        void Decide(Outcome o) {
            { std::lock_guard lock(m); if (outcome == Pending) outcome = o; }
            cv.notify_all();
        }
        Outcome WaitDecision() {
            std::unique_lock lock(m);
            cv.wait(lock, [&] { return outcome != Pending; });
            return outcome;
        }
        // The half cell's pass ends without deciding: nothing the copy waits for is still to come.
        void Abandon() {
            SetHalfGroup(std::nullopt);
            Decide(Abandoned);
        }
        // Its pass; last, so that it is waited for first when this goes.
        std::future<ProcessResult> done;
    };
    // On the half cell's pass: the hypothesis running beside it, or to run after it where the card or the
    // image sink keep it from running beside (run is then null). On the copy: the same struct, let go of by
    // the half cell's pass once the copy's is over (JoinDoubledCellBeside) - never the last owner, since the
    // struct's own thread cannot be the one to destroy it.
    std::shared_ptr<DoubledCellBeside> doubled_beside_;

    // The space group the USER fixed (-S on the CLI, the settings panel in the viewer), captured before
    // anything can clear it - a pass that determines a group of its own writes it onto the experiment,
    // so after that point the experiment can no longer say whether the group in force was asserted or
    // determined. A group the user asserted is treated differently from one the run determined: it is
    // re-seated onto its own Bravais lattice if the metric has that setting, and the run refuses rather
    // than merging in it if the metric does not. Each pass is also restored to it before it starts.
    const std::optional<gemmi::SpaceGroup> user_fixed_sg_;
    // The cell the user gave (-C, or a reference MTZ's), captured for the same reason: the run writes its
    // own cell onto the experiment. Its axis order is the order the files are written in.
    const std::optional<UnitCell> user_cell_;

    // What the scattered background makes the beam centre, measured in the pre-scan (--beam-center-check)
    // and never committed there: the run keeps the centre it was given. RunPipeline consumes it for
    // the second first pass, and clears it, so the two-pass loop does not re-ask on a post-refined
    // geometry the pre-scan estimate says nothing about.
    std::optional<BeamCenterEstimate> background_center_;
    // The pre-scan's capture of it while it is still running beside what follows; JoinBeamCenterCapture
    // waits for it and sets background_center_ and measured_beam_center_ from it, wherever they are read.
    // The measurement, and the strongest point-symmetry centre the capture found on the way to it - a
    // second reading of the same background, by a different estimator, which stills decide between.
    struct BackgroundCentres {
        std::optional<BeamCenterEstimate> measured;
        std::optional<std::pair<float, float>> point_symmetry;
        float point_symmetry_margin = 0.0f;   // (best - runner-up) / best of the capture's peaks
        std::array<float, 5> geometry{};      // DetectorGeometry the measurement was made at
        bool rings_about_measured = false;    // CompareRingCentres: the background's rings prefer it
    };
    std::shared_future<BackgroundCentres> background_center_capture_;
    // Rotation: the centre the background measured, where the background's rings prefer it to the one in
    // `geometry` (DetectorGeometry), which the run had when it was measured. While the run still integrates
    // at that geometry - no refined one was committed - its resolution rings, and the radial background
    // curve read off them, are drawn about the measured centre; the crystal's geometry stays as it is
    // (RingMappingExperiment).
    struct RingCentre {
        std::array<float, 5> geometry;
        float beam_x_pxl, beam_y_pxl;
    };
    std::optional<RingCentre> ring_centre_;
    [[nodiscard]] static std::array<float, 5> DetectorGeometry(const DiffractionExperiment &e) {
        return {e.GetBeamX_pxl(), e.GetBeamY_pxl(), e.GetDetectorDistance_mm(), e.GetPoniRot1_rad(),
                e.GetPoniRot2_rad()};
    }
    // The experiment to draw the rings of an image pass in, where they are not the ones `mapped` before the
    // first pass: about the measured centre, or about the one the first pass adopted.
    [[nodiscard]] std::optional<DiffractionExperiment> RingMappingExperiment(bool geometry_prepass,
                                                                             const AzimuthalIntegrationMapping &mapped) const;
    std::optional<std::pair<float, float>> point_symmetry_center_;   // a direct beam, not a PONI
    float point_symmetry_margin_ = 0.0f;
    void JoinBeamCenterCapture();
    // The centre the background measured, kept when the two centres index the SAME cell but a
    // different metric symmetry off it and the disagreement is by itself large enough to have decided
    // that symmetry (RunPipeline's beam-centre check). Set by the two-pass first pass and consumed by
    // RunAllPasses, which runs the first pass again there and keeps whichever arm merges better: the
    // promotion is a length equality read off an unrefined FFT candidate, both centres index the same
    // frames, and only the intensities can say which metric the crystal actually has. Also kept when
    // neither centre indexes the whole spot list but both index the same lattice once the pass reads
    // less of each frame: the frame counts cannot say which centre is right, the merges can.
    std::optional<std::array<float, 2>> beam_center_alternative_;
    // The measured centre where the two centres index the same lattice in the same class but lie
    // further apart than this geometry absorbs. Indexing cannot separate them - a centre off by about
    // one reflection spacing indexes the same cell, every reflection one index out over part of the
    // sweep - so it is carried forward only as a hypothesis, and RunAllPasses runs the first pass there
    // only when the file's centre merged inconsistently (search_merge_inner_cc_half).
    std::optional<std::array<float, 2>> beam_center_same_lattice_alternative_;
    // How deep into each frame's spot list a first pass reads: powder rings set aside, the strongest
    // `seed` spots an image (0 = the indexer's default), spot finding stopped at `d_min`.
    struct FirstPassState { bool rings = false; size_t seed = 0; std::optional<float> d_min; };
    // Where the carried centre was found by reading less of each frame, the depth it was found at,
    // for the measured-centre arm to start from.
    std::optional<FirstPassState> beam_center_alternative_state_;
    // Whether this geometry pre-pass is the beam-centre arm at the measured centre (RunAllPasses). The
    // pre-pass at the file's centre merges the pre-pass subset as well where that arm follows it
    // (ProcessResult::prepass_subset_merge); the arm itself does not.
    bool measured_centre_arm_ = false;
    // Rotation: the prior the passes after the geometry pre-pass refine each integrated frame under,
    // measured on that pre-pass's own per-frame refinement (IndexAndRefine::EstimateRefinementPrior).
    std::optional<RefinementPrior> refinement_prior_;
    // Whether a geometry pre-pass integrates only the pre-pass subset (PrepassSubset): the beam-centre
    // arm at the measured centre, first.
    bool prepass_subset_only_ = false;

    // The same pre-scan measurement, kept for the whole run instead of being consumed by the first
    // pass. Post-refinement measures how far it may move the beam from the nearer of the nominal
    // centre and this one, so a header that is far out does not cap the correction at its own error.
    std::optional<BeamCenterEstimate> measured_beam_center_;

    // The recorded spot width the pre-scan measured (config_.adaptive_integration_radius), kept so the
    // two-pass rotation run measures it once and both passes integrate at the same radius.
    bool spot_width_measured_ = false;
    // The r80 it measured, in pixels: how close two lattice rows may lie on the detector and still
    // be told apart (ResolvableAxisLength_A, the long-axis hypothesis).
    std::optional<float> spot_width_r80_px_;
    // The pixels the pre-scan's own frames show to be defective (HotPixelFinder) are measured once,
    // on the pre-scan that also measures the width, and stay in pixel_mask_ for every pass after it.
    bool hot_pixels_measured_ = false;
    // The polarization the pre-scan took from the background where it turned the stated plane, kept with
    // the shadow it was decided with (PreScan).
    std::optional<float> polarization_from_background_;
    // The pre-scan projected the frames and masked no shadow (config_.mask_beam_stop off), so there is
    // no shadow in pixel_mask_ to tell the passes after it that it has run.
    bool background_projected_ = false;
    // The integration radii in force before the measured spot width widened them, so a widening that
    // turns out to cost data can be given back exactly rather than to a written-down default.
    std::optional<BraggIntegrationSettings> bragg_before_adaptive_;
    // The widened radii themselves, held back over the two-pass rotation GEOMETRY pre-pass and applied
    // to the canonical pass alone. The pre-pass exists to fit the detector geometry to reflection
    // POSITIONS and throws its intensities away, so a wider signal disk buys it nothing there - while
    // the observed centroids, the weights and the very set of reflections it fits all move with the
    // disk, and the post-refined distance and beam move with them (measured: 33 um and 0.02 px between
    // r1 = 4 and r1 = 6). The second pass then re-indexes DE NOVO at that geometry, and that search can
    // be bistable at the micron: on one crystal 0.01 px of beam decides between a lattice that indexes
    // 60 of 60 validation frames and one that indexes 50, i.e. a fifth of the dataset. Deciding the
    // radius before the pre-pass and applying it after keeps the geometry - and so the lattice - exactly
    // what the fixed radius produced, and still integrates the canonical pass at the measured width.
    std::optional<BraggIntegrationSettings> bragg_adaptive_;
    // The spot footprint as the pre-scan measured it, about each spot (SpotFootprint.h), whether or
    // not it was adopted. The geometry pre-pass adds to it how far the spots sit from their predicted
    // reflections - which takes a lattice the pre-scan does not have - and the sum goes to the
    // canonical pass in bragg_adaptive_. Kept apart so a repeated pre-pass starts from it again.
    std::optional<SpotFootprint> prescan_footprint_;
    // Fraction of the predicted reflections the last completed pass dropped because NEIGHBOURING
    // reflections left their background ring below six clean pixels. Measured, not predicted - it is
    // the only thing that tells a radius the pattern can take from one it cannot (see RunAllPasses).
    std::optional<double> bkg_starved_fraction_;
    // The same neighbour crowding at the widened radii, counted without integrating there
    // (BraggIntegrationEngineCPU::CountNeighbourCrowding) on CROWDING_FRAMES frames spread over a
    // pass: over the geometry pre-pass, where the canonical pass's radius is decided on it before that
    // pass runs (RefinedPasses), and over the whole sweep in a canonical pass that a near tie left at
    // the fixed radius (radius_recheck_). se is the standard error of the fraction over those frames.
    struct RingCrowding {
        double fraction = NAN;
        double se = NAN;
        size_t images = 0;
    };
    static constexpr int CROWDING_FRAMES = 20;
    std::optional<RingCrowding> widened_crowding_;
    // The widened radii a near tie left out of the canonical pass: that pass counts their crowding,
    // and where all the frames put it under the bound the run is made again deciding late.
    std::optional<BraggIntegrationSettings> radius_recheck_;
    // The header-geometry pass, for as long as the refined passes that are judged against it run (see
    // the quality guard in RunAllPasses). Held here so a refined pass can ask the guard's own question
    // of itself as soon as its search merge is in, which is where it learns that its report and its
    // files are about to be superseded.
    std::optional<ProcessResult> quality_guard_pass1_;
    // Whether a canonical pass also MEASURES the post-refinement (it never applies it). The fit the
    // pre-pass committed was made on reflections integrated at the geometry before the move, so
    // whether it has finished walking is a question only reflections integrated after the move can
    // answer; RunAllPasses turns this on for the passes that answer it.
    bool postrefine_probe_ = false;
    // Whether such a pass exists ONLY for that measurement. The lattice-class arms (see RunAllPasses)
    // read the held-out residual the probe returns and nothing else, so a pass run for one of them
    // stops as soon as the probe has measured - which is before the scaling engine is built.
    // Everything below that point - the merges, the space-group search, the correction surfaces, the
    // reports - is work no comparison looks at, and on a long sweep it is four fifths of the pass.
    bool postrefine_probe_only_ = false;
    // Whether such a probe integrates only the frames the geometry pre-pass read (PrepassEnd). The
    // hypothesis arms that read nothing but a probe's post-refinement - the demoted class of the
    // metric-symmetry check, the rotation-scale walk's refits - ask it there, as the pre-pass asked
    // its own fit: the frames the run decides on early.
    bool prepass_frames_only_ = false;
    // Whether RunAllPasses re-runs this pass at the fixed integration radius when its background
    // ring is starved (bkg_starved_fraction_ over the bound). Such a pass learns it at integration,
    // and what is read from it afterwards - the post-refinement and the validation evidence the
    // geometry walk decides on - is in hand at the same point as on a probe pass, so it stops there.
    bool rerun_if_starved_ = false;
    // The demoted arm of an ANGLE promotion (see RunAllPasses): the first pass takes the indexer's
    // free (triclinic) refinement in place of a monoclinic or orthorhombic class.
    bool lattice_angles_demoted_ = false;
    // The metric-symmetry check of the refined passes (see RefinedPasses): the demoted arm has run as
    // a probe, and the canonical pass after it is the promoted arm. That pass fits its post-refinement
    // before it merges, compares the held-out residual against the demoted arm's, and stops there if
    // it loses (lost), so the class that wins is integrated once.
    struct LatticeArmCheck {
        std::optional<PostRefineResult> demoted;    // the demoted arm's post-refinement
        std::optional<PostRefineResult> promoted;   // the canonical pass's own, on the same frames
        bool prepass_frames = false;                // the demoted arm integrated the pre-pass frames only
        bool asked = false;
        bool lost = false;
        bool near_tie = false;                      // decided early on a margin within the noise ...
        std::optional<PostRefineResult> promoted_all;   // ... so the canonical pass's fit over all frames
    };
    std::optional<LatticeArmCheck> lattice_arm_check_;
    // Whether a pass exists only to index: it stops as soon as its first-pass indexing has scored the
    // lattice on the validation frames (ProcessResult::validation_evidence), before a single image is
    // integrated. The rotation-scale walk (see RunAllPasses) compares angle models on that score.
    bool indexing_probe_only_ = false;
    // Where a pass stops right after its first pass: when that pass ends exactly on this outcome
    // (first_pass_outcome_). The demoted arm of the metric-symmetry check (see RefinedPasses) is
    // given the promoted class's own, because a demoted arm that indexes the same lattice the same
    // way integrates the same reflections and can only tie.
    std::string stop_at_first_pass_outcome_;

    // --- Near ties: offline decided late, live decided early and re-checked late (see FirstPassRun::DecideLate) ---
    //
    // Offline every frame is there from the start, and a first pass decides a near tie on the later
    // frames as well as its validation frames. Live (ProcessConfig::live), a first pass acts on its
    // validation frames at once. Where it decided a near tie that the rest of the sweep could re-check,
    // the copy of the run taken as its pass began is kept, and once the run is over - every frame is in
    // by then - that pass is run again on it as a probe, deciding late. Only where a re-check's first
    // pass ends elsewhere than the pass's did is the run made again, deciding everything late; no near
    // tie holds the run up while the collection goes on.
    //
    // Whether the first passes decide their near ties on all the frames: offline, on a re-check, and on
    // the run made again.
    bool decide_late_ = false;
    // RunIntegrated's frames, lattice and ice, for the one pass it makes (RunPipeline); empty otherwise.
    std::optional<std::vector<IntegrationOutcome>> integrated_outcomes_;
    std::optional<CrystalLattice> integrated_lattice_;
    LatticeMessage integrated_lattice_type_{};
    std::vector<SweepIce> integrated_ice_;
    // Whether what the run otherwise decides on the pre-pass frames - the rotation-scale walk's refits,
    // the demoted metric-symmetry arm, the integration radius (RefinedPasses) - is decided on all the
    // frames: only on the run made again. Offline too these are decided on the pre-pass frames, and a near
    // tie among them is re-checked after the run.
    bool decide_all_late_ = false;
    // Whether this copy of the run is the one made again with a looser spot finder after no lattice was
    // found (Run): it is not made again a second time, and it leaves the per-image report to the run it
    // came from.
    bool looser_spots_ = false;
    // Whether this copy of the run is the one made again with the lattice held triclinic (Run). It holds
    // the geometry and the integration triclinic, as a cell given with -C holds them to its system, but
    // unlike -C it fixes nothing about the lattice the merge may ask: the space-group search still asks
    // the metric's classes, so it can reach again the group the run it repeats had found.
    bool triclinic_hypothesis_ = false;
    // Whether this copy of the run is a re-check (for the log).
    bool near_tie_recheck_ = false;
    // Set by the first pass now running where it decided a near tie the later frames can re-check.
    bool near_tie_carried_ = false;
    // What the last first pass ended on - the lattice, the path to it, the centre and the spot-finding
    // settings it stands on, the centres it carries forward - for its re-check to compare with.
    std::string first_pass_outcome_;
    // The inputs that first pass read (FirstPassInputKey), for re-checks of the same pass to be run once.
    std::vector<double> first_pass_input_key_;
    // The re-checks of the whole run, shared with the copies the run makes of itself: a probe on a copy
    // leaves its re-check here too.
    struct NearTieRechecks {
        struct Pending {
            std::shared_ptr<Rugnux> run;   // the run as the pass found it
            bool geometry_prepass;
            std::string outcome;           // what its first pass ended on
            std::vector<double> key;       // the inputs that first pass read
        };
        // A metric-symmetry check decided on the pre-pass frames within its noise (see RefinedPasses):
        // the demoted arm, to run again on every frame and be judged against the promoted arm's fit
        // over every frame.
        struct PendingArm {
            std::shared_ptr<Rugnux> demoted;
            PostRefineResult promoted;
            bool lost;                     // what the check decided early
        };
        std::mutex m;
        std::atomic<bool> carried = false;   // a first pass decided a near tie early
        std::vector<Pending> pending;
        std::vector<PendingArm> arms;
        // The integration radius decided on the pre-pass frames within its noise ends elsewhere on
        // all of them (see RefinedPasses).
        std::atomic<bool> radius_elsewhere = false;
    };
    std::shared_ptr<NearTieRechecks> near_tie_rechecks_ = std::make_shared<NearTieRechecks>();
    // Leaves the first pass the pass just run made to be re-checked; `run` is the copy of this run taken
    // as the pass began.
    void StartNearTieRecheck(std::shared_ptr<Rugnux> run, bool geometry_prepass);
    // Runs the re-checks. Whether one ended elsewhere than its pass.
    bool NearTieOverturned();
    // The validation evidence of the last canonical-pass or probe first pass, keyed by the inputs that
    // pass read (FirstPassInputKey). The first pass is deterministic in them, so an indexing probe
    // whose key matches takes the stored evidence instead of indexing again - the geometry walk's
    // probe at the geometry in hand is the canonical pass's own first pass run over. With
    // ProcessConfig::verify_first_pass_memo the probe runs anyway and the run fails if the two differ.
    struct FirstPassMemo {
        std::vector<double> key;
        ValidationSpotEvidence evidence;
    };
    std::vector<FirstPassMemo> first_pass_memo_;
    // The larger cells of the index-2 axis-harmonic pairs a first pass of this run left behind (ScoreSchemes
    // keeps the smaller), Niggli-reduced primitive: the cells an indexing scheme found as lattices in their own
    // right, which DoubledCellHypothesis reads the added class of.
    std::vector<UnitCell> harmonic_offers_;
    // The first pass's spot lists, kept across passes under everything a frame's list depends on
    // (SpotFindingKey): a probe and the canonical pass after it, or a pass repeating an earlier
    // pass's rescue, find the spots of the same frames under the same settings again. Shared with the
    // copies the run makes of itself. ProcessConfig::verify_first_pass_memo finds them again and
    // throws on a difference.
    struct FirstPassSpots {
        std::mutex m;
        std::vector<std::pair<std::vector<double>, std::map<int, std::vector<SpotToSave>>>> entries;
    };
    std::shared_ptr<FirstPassSpots> first_pass_spots_ = std::make_shared<FirstPassSpots>();
    // The per-pixel geometry of the last azimuthal mapping the run built, so that the next one for the
    // same geometry - the first pass after the pre-scan, a probe and the canonical pass after it - does
    // not evaluate it again. Shared with the copies the run makes of itself.
    std::shared_ptr<AzimuthalIntegrationGeometryCache> azint_geometry_ =
            std::make_shared<AzimuthalIntegrationGeometryCache>();
    // Mappings built into azint_geometry_ ahead of the step that reads them, as soon as their geometry is known:
    // the step then finds the geometry there - or waits for it, under the cache's lock - instead of building it
    // on its own path. The mask does not enter what is kept (the cache keeps the geometry alone). Waited for
    // when the last copy of the run goes.
    struct MappingsAhead {
        std::mutex m;
        std::vector<std::future<void>> built;
        void Build(DiffractionExperiment x, PixelMask mask, std::shared_ptr<AzimuthalIntegrationGeometryCache> cache,
                   int nthreads) {
            if (!x.IsGeometryTransformed())   // only a converted geometry is kept (AzimuthalIntegrationMapping)
                return;
            std::lock_guard lock(m);
            built.push_back(std::async(std::launch::async, [x = std::move(x), mask = std::move(mask),
                                                            cache = std::move(cache), nthreads] {
                AzimuthalIntegrationMapping(x, mask, *cache, static_cast<size_t>(std::max(nthreads, 1)));
            }));
        }
    };
    std::shared_ptr<MappingsAhead> mappings_ahead_ = std::make_shared<MappingsAhead>();
    [[nodiscard]] std::vector<double> SpotFindingKey(const AzimuthalIntegrationMapping &mapping) const {
        return SpotFindingKey(experiment_, mapping);
    }
    // The same, for spots found at another experiment (a trial beam centre) against its mapping.
    [[nodiscard]] std::vector<double> SpotFindingKey(const DiffractionExperiment &x,
                                                     const AzimuthalIntegrationMapping &mapping) const;
    void AddFirstPassMemo(const FirstPassMemo &memo);
    // The geometry walk's next indexing probes - at the fit's geometry, then at the geometry in hand
    // (a memo hit where the pass's own first pass left one) - started on copies of the run as soon as
    // the canonical pass has post-refined - they depend on nothing that pass does afterwards - so that
    // they run beside the pass's scaling, merge and output. They leave their evidence in the copies'
    // first-pass memos, and the walk's own probes take it from there through the usual key check
    // (CollectSpeculativeProbe).
    // RunAllPasses sets speculate_geometry_probe_ on the passes whose post-refinement the walk will
    // probe with an indexing pass.
    struct SpeculativeProbe {
        std::shared_ptr<Rugnux> run;
        std::shared_ptr<Rugnux> hand;   // the walk's probe at the geometry in hand, after run's
        std::future<void> done;
        size_t gpu_bytes = 0;   // what it holds of the card at its most (IndexingProbeGPUBytes)
    };
    std::shared_ptr<SpeculativeProbe> speculative_probe_;
    bool speculate_geometry_probe_ = false;
    // fast_live, with a prediction (or --mr): its molecular replacement, started on the geometry pre-pass's merge
    // and run beside the second pass; the answer's merge takes it over where it holds there
    // (CarryMolecularReplacement) and searches itself where not. RugnuxScaleMerge.cpp.
    struct EarlyMolecularReplacement;
    std::shared_ptr<EarlyMolecularReplacement> early_mr_;
    // Whether this run is a probe pass running beside the main line under a GPUWorkBeside - the
    // speculative probe, the rotation-scale walk's indexing probes. Its indexer pools then wait for the
    // main line's image pass, never for that work, being that work themselves (IndexerThreadPool).
    bool gpu_work_beside_ = false;
    // run: the copy of this run the probe runs on, taken by the caller on the thread that owns the
    // run - the post-refinement that decides whether to start it runs beside the merge, which does
    // not leave the run's members alone.
    void StartSpeculativeGeometryProbe(std::shared_ptr<Rugnux> run, const std::array<float, 5> &geometry);
    void CollectSpeculativeProbe();
    [[nodiscard]] std::vector<double> FirstPassInputKey() const;
    // The same, with another experiment in place of the run's.
    [[nodiscard]] std::vector<double> FirstPassInputKey(const DiffractionExperiment &e) const;
    // Whether the geometry walk after the canonical pass will take a round, asked by that pass from
    // what it already has in hand; `fit` is its post-refinement running beside the merge (RefinedPasses).
    [[nodiscard]] bool GeometryWalkTakesRound(const ProcessResult &result, const std::future<void> &fit) const;
    // For a pass about to spend its model stage on a merge the walk may replace: waits for `fit`, and says whether
    // GeometryWalkTakesRound's answer still waits on the speculative probe.
    [[nodiscard]] bool GeometryWalkProbePending(const ProcessResult &result, const std::future<void> &fit) const;
    // Wait for that probe, where it can start beside what the merge still holds of the card (`merge_on_card`,
    // said to GPUMerge); return at once where it cannot - it waits for that merge.
    void AwaitGeometryWalkProbe(GPUMerge *gpu_merge, size_t merge_on_card) const;
    // The part of FirstPassInputKey that is the experiment and the spot-finding settings; without the
    // goniometer's angles where rotation_angles is false (SpotFindingKey).
    [[nodiscard]] std::vector<double> ExperimentKey(bool rotation_angles = true) const {
        return ExperimentKey(experiment_, rotation_angles);
    }
    // The same, of another experiment beside the run's settings.
    [[nodiscard]] std::vector<double> ExperimentKey(const DiffractionExperiment &x, bool rotation_angles = true) const;
    // The file's detector distance, from before the first pass of the rotation two-pass: a pass whose
    // distance is still this one asks the post-refinement to test "the header distance is right"
    // (PostRefineSettings::distance_at_header); a pass that has walked off it does not.
    double header_distance_mm_ = std::numeric_limits<double>::quiet_NaN();
    bool distance_check_deferred_ = false;   // ProcessResult::distance_check_deferred
    bool distance_check_ran_ = false;        // FixedPointDistance walked the distances on this run

    // Pre-scan: read a spread sample of frames and take what the run needs off them - the shadow of the
    // beam stop and its holder, added to the pixel mask (config_.detect_beam_stop, mask_beam_stop), the
    // polarization plane the background shows, the beam centre the
    // scattered background measures (reported and tested, not committed; config_.beam_center_check),
    // the defective pixels, and the recorded spot width that sets the integration radius
    // (config_.adaptive_integration_radius).
    void PreScan(int start_image, int images_to_process, int frame_count, RugnuxObserver *observer);
    // The shadow of an obstruction at the edge of the beam path (FindOuterShadow), found on the projection
    // the pre-scan built and added to the beam-stop shadow. Called once the beam centre is settled, so
    // that the rays it is found along start at the beam.
    void MaskOuterShadow();
    // The detector picture and the mask beside it (detector_diagnostic_), started once the mask holds
    // everything the pre-scan adds to it; the projection is let go of here.
    void DrawDetector();
    std::shared_ptr<const std::vector<float>> background_projection_;   // the pre-scan's
    uint32_t outer_shadow_frames_ = 0;
    // The first part of a rotation sweep, [start_image, PrepassEnd): what the geometry pre-pass
    // integrates, and the only frames the decisions taken before the canonical pass read - the
    // pre-scan sample (mask, spot width, background beam centre) and the first pass's schemes and
    // validation frames. So those decisions are made from frames that exist while the rest of the
    // sweep is still being collected, and an offline run makes them from the same frames. It is the
    // first config_.prepass_fraction of the sweep, but at least PREPASS_MIN_ROTATION_DEG (Rugnux.cpp).
    [[nodiscard]] int PrepassEnd(int start_image, int end_image) const;
    // A third of the pre-pass frames in blocks spread over its whole arc: the arc is cut into 3k + 1
    // blocks of about PREPASS_SUBSET_BLOCK_DEG and every third is kept, the first and the last among
    // them. What the beam-centre arm at the measured centre integrates first (prepass_subset_only_):
    // its first pass and the angular reach of its post-refinement are a whole pre-pass's, and the two
    // centres are merged from the same frames. Indexed by the pre-pass ordinal.
    [[nodiscard]] std::vector<bool> PrepassSubset(int prepass_images) const;
    // The rotation axis as the file gives it, the frames' choice once the first pass has made one: what
    // PrepassEnd and PrepassSubset read their angles from.
    [[nodiscard]] std::optional<GoniometerAxis> FileGoniometer() const;

    // The rotation axis where the file leaves it open (JFJochReaderDataset::other_turning_axes,
    // rotation_axis_unstated): decided once by the first pass (FirstPassRun::AxisHypotheses), after
    // which later passes and the run's copies take the sign rescue only.
    bool rotation_axis_decided_ = false;
    // Another of the file's turning axes, adopted by the first pass: its angles differ from those the
    // run was started on, so the run starts again from it (Run) - the frames the first part of the
    // sweep holds, the shift of a sub-range, the restore between the passes all read the file's angles.
    std::optional<GoniometerAxis> adopted_file_axis_;
    struct RotationAxisAdopted {
        GoniometerAxis file_axis;
    };
    ProcessResult RunOnce(RugnuxObserver *observer);
    // The pre-scan's defective-pixel mask (HotPixelFinder), read on `sample` with the rings drawn
    // about `ring_centre` where the background measured one. frame(i, scratch) is sample frame i, as
    // the pre-scan kept it or read into scratch; null where it cannot be read.
    // What the pre-scan measures on its frames besides the beam stop - the spots, the defective pixels
    // and the background gain - kept under everything they read (measure_key in PreScan), for the same
    // reason as the beam stop below: a copy of the run that pre-scans again on the same inputs would
    // measure the same again. Shared with the copies the run makes of itself.
    struct PreScanMemo {
        static constexpr size_t MAX_ENTRIES = 4;
        struct Spots {
            std::vector<spot_width::FluxCurve> width_curves, shape_curves;
            std::vector<FootprintSpot> footprint;
            std::vector<float> spot_q;
            size_t width_images = 0;
            std::vector<background_aperture::Tally> apertures;   // one per candidate stencil
        };
        struct Defects {
            size_t pixels = 0;
            std::vector<std::pair<uint32_t, uint32_t>> mask;   // the mask's non-zero pixels
            size_t hot = 0, error = 0, dead = 0, unstable = 0;
            uint32_t frames = 0;
        };
        struct Entry {
            std::vector<double> key;
            size_t frames_read = 0;
            std::optional<Spots> spots;
            std::optional<Defects> defects;
        };
        std::mutex m;
        std::vector<Entry> entries;
    };
    std::shared_ptr<PreScanMemo> prescan_memo_ = std::make_shared<PreScanMemo>();
    // `defects` is the answer kept from an earlier pre-scan, or empty and then filled in here.
    void MaskDefectivePixels(int start_image, const std::vector<int> &sample,
                             const std::optional<std::pair<float, float>> &ring_centre,
                             const std::function<const CompressedImage *(size_t, JFJochReaderRawImage &)> &frame,
                             std::optional<PreScanMemo::Defects> &defects);
    // The beam-stop detection of the pre-scan, kept under everything it reads (the key in PreScan): a
    // detection that finds no shadow leaves the mask as it was, and every copy of the run that
    // pre-scans after it would detect again on the same frames, geometry and mask. Shared with the
    // copies the run makes of itself.
    struct BeamStopMemo {
        // A handful covers the geometries a run's probes pre-scan at; each holds the mean projection,
        // 4 bytes a pixel, which the beam-centre capture and the diagnostic picture read.
        static constexpr size_t MAX_ENTRIES = 4;
        struct Entry {
            std::vector<double> key;
            std::vector<std::pair<uint32_t, uint32_t>> shadow;   // the mask's non-zero pixels
            std::shared_ptr<const std::vector<float>> projection;
            std::optional<std::pair<float, float>> ring_centre;
            std::string centre_line;   // what the detection said about the centre
            size_t frames_read = 0;
            size_t shadow_frames = 0;
            std::optional<float> polarization;   // ShadowFinder::GetAppliedPolarization
        };
        std::mutex m;
        std::vector<Entry> entries;
    };
    std::shared_ptr<BeamStopMemo> beam_stop_memo_ = std::make_shared<BeamStopMemo>();
    // Powder calibration, second pass: re-integrate the same images into a profile binned with the
    // geometry the first fit produced, and fit that. Nothing but the binning changes, which is the
    // point - which pixel went into which (q, phi) bin was decided by the geometry the run started
    // from, and no later fit can undo it. Returns nothing when the geometry moved too little for the
    // binning to differ, or when the second fit found no rings, in which case the first stands.
    std::optional<CalibrationResult> RebinAndRefit(const CalibrationResult &first,
                                                   int start_image, int end_image,
                                                   int images_to_process,
                                                   const AzimuthalIntegrationMapping &mapping,
                                                   const std::vector<SpotToSave> &spots);
    // Powder calibration of the whole run, once the image pass has accumulated it - the summed (q x
    // azimuth) profile in the plots, or the pooled spot list - fitted, re-binned and fitted again.
    void FitCalibration(PipelineLocals &p, const std::vector<SpotToSave> &calibration_spot_list);

    // Stills global geometry-refinement first pass (config_.refine_geometry): index a spread sample of
    // frames, bundle-adjust the shared beam/distance/cell from the strongest ones, and apply the result
    // to experiment_ so the main pass re-indexes with it. No-op (leaves experiment_ unchanged) if it
    // cannot run. Stills only; rotation has its own two-pass.
    void RefineStillsGeometry(int start_image, int end_image, int images_to_process,
                              RugnuxObserver *observer);

    // Stills: the beam centre and the detector distance as hypotheses, each indexed on the same sample
    // of frames and decided on what that sample shows (see DecideStillsGeometry).
    struct StillsTrial {
        int frames = 0;            // frames read
        int indexed = 0;           // frames that indexed
        int64_t spots = 0;         // spots found on the frames that indexed
        int64_t on_lattice = 0;    // ... of which on the lattice
        std::optional<UnitCell> cell;   // a hypothesis without a cell: the cell most of its frames indexed to
    };
    std::vector<DataMessage> FindStillsSampleSpots(const std::vector<int> &ordinals, int start_image);
    // A geometry hypothesis and the frames it is indexed on.
    struct StillsHypothesis {
        DiffractionExperiment x;
        const std::vector<DataMessage> *frames;
    };
    // Every hypothesis indexed on its frames, all frames of all hypotheses side by side.
    std::vector<StillsTrial> IndexStillsSample(const std::vector<StillsHypothesis> &hypotheses, IndexerThreadPool &pool);
    // Returns whether the run's geometry was moved off the file's.
    bool DecideStillsGeometry(int start_image, int images_to_process);
    // Stills: the detector tilt as a hypothesis, refined or held, kept where the frames it was not fitted to
    // say so. Decided once the beam centre is (RunPipeline, after DecideStillsGeometry), on the frames the last
    // RefineStillsGeometry fitted: on frames indexed at a wrong centre, the centre's error reads as a tilt.
    struct StillsTiltBundle {
        std::vector<GeomRefineFrame> frames;
        // Where the modules were placed on these frames (empty: as the frames have them).
        std::vector<ModuleShift> modules;
    };
    std::optional<StillsTiltBundle> stills_tilt_bundle_;
    // The tilt hypothesis tried on a bundle: the held-out residuals with the tilt held and refined, the tilted fit
    // on every frame, and the geometry and cell the fits started from.
    struct StillsTiltTrial {
        DiffractionGeometry start;
        UnitCell cell;
        gemmi::CrystalSystem crystal_system;
        double held = 0, refined = 0;
        GeometryRefinerResult tilted;
    };
    // The same fits started as soon as the first RefineStillsGeometry made the bundle, beside the pre-scan and the
    // geometry trial; DecideStillsTilt takes them where nothing in between moved the geometry or the bundle.
    static StillsTiltTrial TryStillsTilt(const StillsTiltBundle &bundle, const DiffractionGeometry &start,
                                         const UnitCell &cell, GeometryRefinerSettings st);
    GeometryRefinerSettings StillsTiltSettings() const;
    std::shared_future<StillsTiltTrial> stills_tilt_ahead_;
    void StartStillsTiltAhead();
    // bundle_refitted: RefineStillsGeometry ran again after StartStillsTiltAhead.
    void DecideStillsTilt(bool bundle_refitted);
    // Stills: the cell the user gave (-C / reference), kept apart from the one the geometry refinement
    // writes into experiment_. See RefineStillsGeometry.
    std::optional<UnitCell> stills_user_cell_;
    // Stills: the rocking width measured before the image pass, on a sample of its frames, which every
    // frame is then predicted through (ImagePass) and the partialities are computed from (ScaleMerge).
    std::optional<StillsPartialityRefine::RunWidth> stills_run_width_;
    // Stills: where the scaling's per-observation arrays live - in memory, or in files when the plan says the
    // observations do not fit the host (PlanStillsMemory).
    ObservationSpill stills_spill_;
    // The error model of the last stills merge: the one every group of a split run is merged with.
    std::optional<std::array<double, 3>> stills_error_model_;
    std::optional<StillsWindow> stills_window_;   // ... and the window made from it
    // --export-observations: the written stills merge's verdict on every observation, its resolution cut and
    // the rocking curve its partialities were computed from.
    std::shared_ptr<const ObservationVerdicts> observation_verdicts_;   // shared by a copy of the run
    std::optional<double> observation_d_min_;
    std::optional<StillsRunWidth> observation_run_width_;
    // the sample: a tenth of the run, at least this, at most StillsPartialityRefine::WIDTH_MAX_FRAMES
    static constexpr int STILLS_WINDOW_MIN_FRAMES = 2000;
    static constexpr int STILLS_WINDOW_FRACTION = 10;
    static constexpr size_t STILLS_PLAN_MIN_FRAMES = 200;   // of the sample, integrated again for the memory plan
    void PlanStillsMemory(PipelineLocals &p, const std::vector<int> &sample,
                          std::optional<HostWorkerPool::Held> &held);
    // Stills: where the frames' pixel values pile up, against the file's saturation limit (see there).
    static constexpr int SATURATION_SAMPLE_FRAMES = 40;
    saturation_ceiling::Histogram SampleSaturation(int start_image, int images_to_process);
    void DetectSaturation(const saturation_ceiling::Histogram &histogram, int images_to_process);

    // One full run of the pipeline (index + integrate + optional scale/merge/space-group + output).
    // write_output == false makes no outputs (ProcessResult::outputs) and streams nothing to the image sink;
    // nor does the geometry pre-pass.
    // geometry_prepass == true stops after post-refining the detector geometry from the first integration
    // and applies it (+ the refined lattice) to experiment_, so the next pass re-integrates with it.
    ProcessResult RunPipeline(RugnuxObserver *observer, bool write_output, bool geometry_prepass);
    // Puts back the goniometer a pass moved (unshifted_goniometer_), keeping an axis direction the pass changed.
    void UnshiftGoniometer();
    // The phases of RunPipeline that live in files of their own; each reads and writes RunPipeline's
    // locals through `p` (RugnuxPipeline.h).
    // The per-image loop over the sweep (azimuthal integration, or the full per-image analysis), what is
    // read off it once it ends, and the end message.
    // The first pass of the two-pass rotation indexing: index the sweep and hand the lattice to the
    // indexer. True where the pass ends there - an indexing probe, whose result is its validation score.
    bool FirstPassRotationIndexing(PipelineLocals &p);
    // Its steps and the state they share (RugnuxFirstPass.h).
    struct FirstPassRun;
    void ImagePass(PipelineLocals &p);
    // How many workers with GPU engines of their own - at most `most` - one card takes: decided from
    // the card's total memory and the detector, never from what is free (RugnuxImagePass.cpp).
    [[nodiscard]] int GPUWorkersPerCard(int most) const;
    // The card of one of the run's roles (RoleCard) on this machine.
    [[nodiscard]] int32_t Card(int32_t role) const;
    // How many workers a loop analysing whole frames on the cards runs - the image pass, and the stills
    // samples ahead of it (RugnuxImagePass.cpp).
    [[nodiscard]] int ImageWorkers() const;
    // The FFT indexers of a first pass's pool: two, for its two schemes at once; one for a probe pass on a
    // card too small for it beside the main line, which then indexes the schemes one after the other.
    // An FFT indexer holds 0.3-0.6 GB of the card, and which one indexes a frame does not change what it
    // finds.
    [[nodiscard]] int FirstPassIndexerThreads() const;
    // The indexers of a stills pool: eight where each holds card memory; one per worker for the CPU
    // fast-feedback indexer, which holds next to nothing.
    [[nodiscard]] int StillsIndexerThreads() const;
    // The first pass's spot-finding workers, each with GPU engines of its own where there is a card.
    [[nodiscard]] int FirstPassSpotWorkers() const;
    // What a probe pass that only indexes holds of a card at its most: its first pass's workers and FFT
    // indexers (Rugnux.cpp).
    [[nodiscard]] size_t IndexingProbeGPUBytes() const;
    // The pre-scan's workers (RugnuxPreScan.cpp).
    [[nodiscard]] size_t PrescanWorkers() const;
    // After the image pass of a rotation sweep: the decisions taken on the sweep's first part
    // against what pass 2 measured on the rest of it. Log only (RugnuxFarEnd.cpp).
    void FarEndCheck(PipelineLocals &p, const RotationIndexerResult &rot);
    // Scaling and merging, the space-group search, the analyses of the merge and the merged output.
    // True where the pass ends early without merging: a post-refinement probe, or a starved pass.
    bool ScaleMergeAndSymmetry(PipelineLocals &p);

    // Every pass of the run, returning the canonical one. Run() wraps this to time the whole thing.
    ProcessResult RunAllPasses(RugnuxObserver *observer);
    // After a run that found no lattice: one output pass over every frame with spot finding and the
    // per-image analysis but no indexing, so each frame still reports its spots, resolution and
    // background, and shows it did not index. At the file's geometry and the run's own spot finding.
    ProcessResult SpotFindingPass(RugnuxObserver *observer, const DiffractionExperiment &header_experiment,
                                  const SpotFindingSettings &spot_finding);

    // The rotation-scale walk of the rotation two-pass and the refined passes after it run side by side
    // (see RunAllPasses): the refined passes on a copy of the run, at the stored angles, and the walk
    // beside them, its probes on copies of their own.
    // What the two share.
    struct RotationScaleCheck {
        std::mutex m;
        std::condition_variable cv;
        bool output_indexed = false;   // the output pass has indexed: the walk can start
        bool output_ended = false;     // the refined passes have returned
        bool called_off = false;       // the walk has called them off
        bool done = false;             // the walk has ended
        bool overturns = false;        // the walk adopted a scale, so the refined passes run again
        int passes = 0;                // the probe passes the walk ran
        std::string text;              // its trail, for the pass decision
        void Set(bool &flag) {
            { std::lock_guard lock(m); flag = true; }
            cv.notify_all();
        }
        void Wait(const bool &flag) {
            std::unique_lock lock(m);
            cv.wait(lock, [&] { return flag; });
        }
        // Whether the refined passes are to be thrown away, once the walk has ended or called them off.
        bool Overturns() {
            std::unique_lock lock(m);
            cv.wait(lock, [&] { return done || called_off; });
            return overturns || called_off;
        }
    };
    // Set on the copy that runs the refined passes beside the walk.
    std::shared_ptr<RotationScaleCheck> rotation_scale_check_;
    // The walk's part of the canonical pass's record: the probe passes it ran and its trail.
    struct RotationScaleOutcome {
        int passes = 0;
        std::string text;
    };
    // What the refined passes start from.
    struct RefinedPassStart {
        std::optional<GoniometerAxis> gonio_snapshot;
        std::array<float, 5> header_geometry{};
        RotationScaleOutcome scale_walk;   // where the walk has ended before they start
        int distance_passes = 0;           // the pre-passes the fixed-point distance ran (FixedPointDistance)
    };
    // The detector distance as the fixed point of the integration, where pass 1 held the header but its
    // free fit asked for a move of a step or more (see RunAllPasses). Returns the geometry to start the
    // refined passes from, or nothing where the header stands; `passes` counts the pre-passes it ran.
    std::optional<std::array<float, 5>> FixedPointDistance(RugnuxObserver *observer, const ProcessResult &pass1,
                                                           const DiffractionExperiment &first_pass_start,
                                                           int &passes);
    // The refined passes of the rotation two-pass, from the second pass on. Empty where they ran beside
    // the rotation-scale walk and it overturned them.
    // The doubled-cell hypothesis: where the supercell probe's class stands clear, the doubled cell is
    // integrated and merged too, and one of the two cells is the answer (ProcessResult::doubled_cell).
    // What the probe read of the class, and the doubled lattice; nothing where the class is not worth merging.
    std::optional<DoubledCellProbe> ReadDoubledCellProbe(const ProcessResult &half);
    // Whether the half cell's own merge holds the class already (a centring whose absent class it is).
    static bool DoubledCellHeldByCentring(const DoubledCellProbe &probe, const ProcessResult &half);
    // The bounds of the doubled pass's space-group search, from the probe and the half cell's group.
    void DoubledCellSearchBounds(const DoubledCellProbe &probe, const std::optional<gemmi::SpaceGroup> &half_group);
    // After the output pass's image pass: where the class is worth merging, the pass in the doubled cell is
    // started beside this pass's merge on a copy of the run (doubled_beside_), or left to run after it.
    void StartDoubledCellBeside(const ProcessResult &half, const std::vector<IntegrationOutcome> &outcomes);
    // As an output pass supersedes the one that left the hypothesis: the copy is not left waiting on it, its
    // pass is over, and the hypothesis is dropped.
    void JoinDoubledCellBeside();
    // With both merges in hand: which cell is the answer, and why.
    ProcessResult::DoubledCell DecideDoubledCell(const DoubledCellProbe &probe, const ProcessResult &half,
                                                 ProcessResult &d);
    // After the refined passes: the hypothesis's answer - the pass beside joined, or run now - or the half
    // cell where there is none.
    ProcessResult DoubledCellHypothesis(RugnuxObserver *observer, ProcessResult half);
    std::optional<ProcessResult> RefinedPasses(RugnuxObserver *observer, ProcessResult pass1,
                                               const RefinedPassStart &start);
    // The rotation-scale walk, its probes on copies of the run, while the refined passes run on a copy
    // of their own; `check` is what the two share, and output_cancel calls that copy off.
    RotationScaleWalk WalkRotationScaleBeside(const ProcessResult &pass1, RotationScaleCheck &check,
                                              CancelFlag output_cancel);

public:
    Rugnux(JFJochReader &reader, DiffractionExperiment experiment,
                  PixelMask pixel_mask, ProcessConfig config);

    // Runs the configured workflow to completion or until Cancel(). Throws on setup failure.
    ProcessResult Run(RugnuxObserver *observer = nullptr);

    // The run from frames already integrated, nothing read from the images: the merge, the space-group search
    // and everything after them run as in Run, on `outcomes` indexed on `lattice` of Bravais class
    // `lattice_type`. `ice` is the ice measured on the images, one entry for each sweep the frames are from.
    // Two callers: --mode scale on a rotation _process.h5, whose frames are as its image pass left them, and
    // the joint merge of several sweeps (--sweeps joint), whose frames are the sweeps' fulls laid end to end,
    // each sweep's combined on its own (ScalingSettings::SweepSegments says which frames are whose).
    ProcessResult RunIntegrated(std::vector<IntegrationOutcome> outcomes, const CrystalLattice &lattice,
                                const LatticeMessage &lattice_type, std::vector<SweepIce> ice,
                                RugnuxObserver *observer = nullptr);

    // The pinned host buffers the engines of a run kept for each other (CUDAMemHelpers.h), handed back to the
    // driver. Not part of Run: a process that outlives the run (the broker, the viewer) calls it once the
    // results are out, as it takes a tenth of a second the user would otherwise wait for; one that ends
    // after the run does not need it.
    static void ReleasePinnedPool();
    // The pre-scan's powder measurement, for a report on a run that ended without a result.
    const PowderRings &GetPowderRings() const { return powder_; }
    // The mask the run ended with: the input's, plus the beam-stop shadow and the defective pixels the
    // pre-scan found.
    const PixelMask &GetPixelMask() const { return pixel_mask_; }
    // The experiment the run ended with: the geometry and the settings its frames were integrated at.
    const DiffractionExperiment &GetExperiment() const { return experiment_; }
    // Stills: the rocking width the run measured and the prediction window it made from it (ImagePass).
    const std::optional<StillsRunWidth> &GetStillsRunWidth() const { return stills_run_width_; }
    const std::optional<StillsWindow> &GetStillsWindow() const { return stills_window_; }

    // Request cancellation; safe to call from any thread (the worker loop checks between images).
    // fast_live makes it a cut: a pass that is past its images still merges and makes its outputs, the
    // canonical pass cut in its images merges those it read, only the model is left out, and any other
    // pass cut short gives way to the last complete one.
    void Cancel() { cancelled_ = true; }
    bool IsCancelled() const { return cancelled_; }

    // Tests only: the group the geometry pre-pass is taken to have predicted, in place of its search's, for every
    // pass that merges ahead (ScaleMergeAndSymmetry); an empty group: no prediction.
    void SetPredictedGroupForTest(std::optional<gemmi::SpaceGroup> g) { predicted_group_for_test_ = std::move(g); }

private:
    // The last pass's integrated observations being handed back (RunPipeline); last, so it is waited for first.
    std::shared_future<void> retired_outcomes_;
};
