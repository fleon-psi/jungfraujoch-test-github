// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <chrono>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <utility>
#include <vector>

class RugnuxStructure;   // RugnuxStructure.h
struct ProcessResult;     // rugnux/Rugnux.h
struct ReportDocument;    // rugnux/ReportDocument.h
struct MergeStatistics;   // image_analysis/scale_merge/Merge.h
struct SweepQuality;      // image_analysis/scale_merge/Merge.h
struct ModelValidationResult;   // image_analysis/structure_refinement/ModelValidation.h
struct RefinementResult;        // image_analysis/structure_refinement/Refinement.h

// Where the live rugnux run of the last collection is.
// Times come from the image puller (when a message came off the socket) and are in seconds since the first image arrived.
// The START message comes earlier, by start_to_first_image_s. The frame rate is (images_received - 1) / last_image_s.
enum class RugnuxLiveState { Idle, Running, Done, Failed, Cancelled, Skipped };

struct RugnuxLiveStep {
    std::string title;
    double started_s = 0.0;               // since the first image
    std::optional<double> duration_s;     // set once the next step starts or the run ends
    std::vector<std::string> notes;
};

// A blob of the refined model's mFo-DFc map it leaves unexplained (DensityBlob), with its likely reading.
struct RugnuxLiveBlob {
    std::string kind;                     // DensityBlobKindName: WATER | ION | LIGAND | MODEL_ERROR | UNASSIGNED
    double x = 0, y = 0, z = 0;           // the centroid, A, in the refined model's frame
    double peak_sigma = 0;
    double volume_A3 = 0;
    std::string nearest_atom;
    std::optional<double> nearest_atom_distance_A;   // unset where no atom is within reach
    // The anomalous difference map's peak height at the blob, in its rms; unset where there is no anomalous map.
    // Signal only where the data carry anomalous signal (RugnuxLiveSnapshot::anomalous_signal).
    std::optional<double> anomalous_sigma;
};

// The placed model refined (ProcessResult::refinement), in the numbers of the report's REFINE_ keys.
struct RugnuxLiveRefinement {
    // The strongest blobs the status lists; blob_count says how many there are
    static constexpr size_t MAX_BLOBS = 50;
    bool performed = false;
    bool cancelled = false;                // cut short by the deadline or a cancel: the trials that ran
    std::string reason;                    // why it did not run to the end
    bool on_gpu = false;
    double seconds = 0;
    // After the restrained stage, else after the rigid body and grouped B
    std::optional<double> r_work, r_free;
    std::optional<double> rmsd_bonds_A, rmsd_angles_deg;   // where the restrained stage ran
    std::optional<int64_t> waters_added, waters_removed;   // where the solvent was built (refine_solvent)
    int64_t blob_count = 0;
    std::vector<RugnuxLiveBlob> blobs;     // strongest first
};

// What the run made of the model it was given, as the report's MODEL VALIDATION; unset: not computed
struct RugnuxLiveModel {
    std::string placement;                 // RIGID_BODY | MR | NOT_PLACED
    std::string model_name;
    bool predicted = false;                // searched as a predicted model
    std::string reason;                    // why it was not placed or not validated
    // The placed model against the merge, with nothing refined: coordinates and B factors as given
    std::optional<double> r_work, r_free;
    std::optional<double> cc_model;        // CC(model, data) of the intensities, all reflections
    std::optional<double> fit_sigma;       // R-work above its random-orientation null, in sd
    std::optional<double> map_atom_sigma;  // mean 2mFo-DFc at the atom centres, in sigma
    std::optional<double> rigid_body_angle_deg, rigid_body_shift_A;
    // Molecular replacement's choice
    std::string mr_decision;
    std::string mr_space_group;
    std::optional<int64_t> copies;
    std::optional<double> tf_z, rf_z, llg_z;
    std::optional<double> mr_d_min;        // the search's high-resolution limit
    // The strongest peak of the anomalous difference map at the model's atoms
    std::string anomalous_site;
    std::optional<double> anomalous_site_sigma;
    std::optional<RugnuxLiveRefinement> refinement;
};

// A line of the report's pathology checklist (ReportDocument::checks), as the SUMMARY of _report.txt has it:
// Ok - looked for and not found; Attention - its warning fired; Serious - a pathology that leaves no result
// to use (PathologyIsSerious); NotMeasured - it could not be looked for on this run.
enum class RugnuxLiveTriageSeverity { Ok, Attention, Serious, NotMeasured };

struct RugnuxLiveTriage {
    std::string label;                    // the summary row's label, e.g. "Twinning"
    std::vector<std::string> codes;       // the PATHOLOGY_FLAGS codes it stands for
    RugnuxLiveTriageSeverity severity = RugnuxLiveTriageSeverity::NotMeasured;
    std::string text;                     // the summary row's own words
    std::string detail;                   // the warnings that fired, one per line
};

// A resolution shell of a merge: a row of the shell table of the report (operator<< of MergeStatistics), with
// R_split from its serial table and R-free from MODEL VALIDATION's table on the same shells.
// Fractions, not percent; unset: not measured for this shell or this run.
struct RugnuxLiveShell {
    double d_min = 0, d_max = 0;
    int64_t n_obs = 0, n_unique = 0;
    std::optional<double> completeness, multiplicity, i_over_sigma;
    std::optional<double> r_meas;          // rotation only, as the report
    std::optional<double> cc_half;
    std::optional<double> cc_ref;          // against a reference
    std::optional<double> r_split;         // stills only
    // Of the placed model, where a model was given. The overall row: of the model the run ended with - refined
    // where the refinement ran (RugnuxLiveRefinement's), else as placed.
    std::optional<double> r_free;
};

// A stretch of a rotation sweep the merge downgraded or rejected (SweepQuality), with what was seen there
struct RugnuxLiveFrameRange {
    int64_t first_image = 0, last_image = 0;   // inclusive, numbered as the collection's images
    std::string disposition;                   // "downgraded" | "rejected" (FrameDispositionCode)
    std::string reason;                        // SweepQualityReasonText of the range it lies in
};

// Serial frames analysed on the GPU after a pre-pass (StillsGPUAnalysis)
enum class RugnuxLivePrePass { Holding, Running, Done, Failed };

struct RugnuxLiveStills {
    RugnuxLivePrePass prepass = RugnuxLivePrePass::Holding;
    int64_t images_held = 0;               // towards the pre-pass, while it is holding
    int64_t images_needed = 0;
    std::optional<double> prepass_s;       // how long it took
    // As stated, and as the pre-pass decided them
    double file_beam_x_pxl = 0, file_beam_y_pxl = 0, file_distance_mm = 0;
    std::optional<double> beam_x_pxl, beam_y_pxl, distance_mm;
    std::optional<int64_t> shadow_pixels, bad_pixels;   // the beam-stop shadow and the defective pixels it masked
    int64_t images_analysed = 0;
    int64_t images_indexed = 0;
    std::optional<double> analysis_rate_hz;   // images analysed per second since the pre-pass
};

struct RugnuxLiveSnapshot {
    RugnuxLiveState state = RugnuxLiveState::Idle;
    std::string message;                  // why it failed or was skipped
    int64_t images_expected = 0;
    std::optional<double> expected_collection_s; // images_expected x the image time, as set up
    int64_t images_received = 0;
    double elapsed_s = 0.0;
    std::optional<float> step_progress;   // fraction of the current pass's images
    std::vector<RugnuxLiveStep> steps;
    // The lattice probe on the first 60 degrees (JFJochReceiverRugnuxRotation::ProbeThread)
    std::string probe;
    std::optional<double> probe_s;        // when it answered
    std::optional<double> start_to_first_image_s; // from the START message to the first image
    std::optional<double> last_image_s;   // when the last image arrived; set once the collection is over
    // The analysis was cut, "deadline" or "cancel", at cut_s
    std::string cut;
    std::optional<double> cut_s;
    std::optional<double> last_image_to_written_s;
    std::string verdict;                  // OK | WARNINGS | UNUSABLE | FAILED | CANCELLED
    std::string verdict_text;
    std::vector<std::pair<std::string, std::string>> summary;
    std::vector<std::string> warnings;
    // The report's pathology checklist, in its order: rotation once the run is over, serial at each merge
    std::vector<RugnuxLiveTriage> triage;
    bool anomalous_signal = false;        // the summary's "Anomalous" row says the data carry usable signal
    std::optional<RugnuxLiveModel> model; // where a model was given
    // The headline numbers of the result, once the run is over
    std::string space_group;
    std::optional<double> d_min;          // of the merge: the written range
    std::optional<double> resolution_fit; // where the CC1/2 fall-off is fitted, the resolution to quote; none without a fit
    std::optional<double> isa;            // where the error model determined it
    // The placed and refined models and their maps, for the viewer routes
    std::shared_ptr<const RugnuxStructure> structure;
    std::shared_ptr<const RugnuxStructure> refined_structure;
    std::optional<RugnuxLiveStills> stills;
    // The shell table of the latest merge: the merge of the collection, or on stills a provisional one
    std::string shells_merge;             // which merge, e.g. "the collection" or "50% of the images"
    std::vector<RugnuxLiveShell> shells;
    std::optional<RugnuxLiveShell> overall;   // the same merge's overall row
    // Rotation, with the merge: the per-image scale factor (NaN where an image got none) and the stretches
    // the merge downgraded or rejected
    std::vector<float> frame_scales;
    std::vector<RugnuxLiveFrameRange> frame_ranges;
};

class RugnuxLiveStatus {
    mutable std::mutex status_mutex;
    RugnuxLiveSnapshot snapshot;
    // Kept since the START message, shifted to the first image by Get().
    std::chrono::steady_clock::time_point start;
    std::optional<std::chrono::steady_clock::time_point> last_image;
    bool lattice = false;   // the run has its lattice: the probe's answer is overtaken
    double Since(std::chrono::steady_clock::time_point t) const;
    double Now() const;
    void CloseStep();
    void CapImages(std::string &title) const;
public:
    // start_received, received: when the message came off the socket; expected_collection_s: none if not known
    void Start(int64_t images_expected, std::optional<double> expected_collection_s,
               std::chrono::steady_clock::time_point start_received);
    void ImageReceived(std::chrono::steady_clock::time_point received);
    void Step(const std::string &title);
    void Note(const std::string &text);
    void Progress(uint64_t done, uint64_t total);
    void Finish(RugnuxLiveState state, const std::string &message = "");
    void Result(const std::string &verdict, const std::string &verdict_text,
                const std::vector<std::pair<std::string, std::string>> &summary,
                const std::vector<std::string> &warnings, bool anomalous_signal = false);
    void Triage(const std::vector<RugnuxLiveTriage> &triage);
    void Model(const RugnuxLiveModel &model);
    void Headline(const std::string &space_group, std::optional<double> d_min, std::optional<double> isa,
                  std::optional<double> resolution_fit = std::nullopt);
    void Latency(double last_image_to_written_s);
    // The collection is over: last_image_s is set, and the last image's time is returned (none if no image came).
    std::optional<std::chrono::steady_clock::time_point> LastImage();
    void Cut(const std::string &reason);
    // The probe's answer, unless the run has its lattice already; Lattice: the run's, in the probe's place
    void Probe(const std::string &text);
    void Lattice(const std::string &text);
    void Warning(const std::string &text);
    void Structure(std::shared_ptr<const RugnuxStructure> structure,
                   std::shared_ptr<const RugnuxStructure> refined_structure = nullptr);
    void Stills(const RugnuxLiveStills &stills);
    void Shells(const std::string &merge, const std::vector<RugnuxLiveShell> &shells,
                const std::optional<RugnuxLiveShell> &overall);
    // The R-free by shell of a model placed on a merge, if that merge's table is the one shown; overall that of the
    // refined model where it was refined
    void ShellRFree(const std::string &merge, const ModelValidationResult &validation,
                    const RefinementResult *refinement = nullptr);
    void Frames(const std::vector<float> &scales, const std::vector<RugnuxLiveFrameRange> &ranges);
    // Back to Idle with nothing of the last run, as before any collection.
    void Clear();
    RugnuxLiveSnapshot Get() const;
};

// The pathology checklist of a report, for the live status
std::vector<RugnuxLiveTriage> LiveTriage(const ReportDocument &doc);

// What the run made of the model it was given, for the live status; none where no model was given.
std::optional<RugnuxLiveModel> LiveModel(const ProcessResult &result);

// The shell table of a merge as the report prints it, with the R-free by shell of the model validated on it
std::vector<RugnuxLiveShell> LiveShells(const MergeStatistics &statistics,
                                        const ModelValidationResult *validation = nullptr);

// The overall row of the same table, with the overall R-free of the model validated on it - or of the model refined,
// where it was
RugnuxLiveShell LiveOverall(const MergeStatistics &statistics, const ModelValidationResult *validation = nullptr,
                            const RefinementResult *refinement = nullptr);

// The stretches of the sweep that were not merged at face value: the runs of one disposition in the
// per-image array of the sweep-quality diagnostic, each with the reason of the range it lies in
std::vector<RugnuxLiveFrameRange> LiveFrameRanges(const SweepQuality &sweep);
