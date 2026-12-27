// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "StillsGPUAnalysis.h"

#include <cmath>
#include <thread>

#include "../common/CUDAWrapper.h"
#include "../common/ThreadAffinity.h"
#include "../image_analysis/MXAnalysisWithoutFPGA.h"
#include "../image_analysis/WriteReflections.h"
#include "../reader/DatasetFromStartMessage.h"
#include "../rugnux/ResultReport.h"
#include "../rugnux/RugnuxDefaults.h"
#include "../writer/RugnuxResultBlocks.h"
#include "RugnuxStructure.h"

void CheckStillsPrePassFits(int64_t slots, int64_t slot_size, int64_t prepass_images) {
    if (prepass_images <= slots / 2)
        return;
    const double slot_MiB = static_cast<double>(slot_size) / (1024.0 * 1024.0);
    throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                          fmt::format("Serial collection refused: the pre-pass needs its first {} images in the image "
                                      "buffer, one image to a slot of {:.1f} MiB, in half of the slots, but the buffer "
                                      "has {} slots ({} for the pre-pass). Make the image buffer (image_buffer_MiB) at "
                                      "least {:.0f} MiB (2 x {} x {:.1f} MiB), or lower stills_prepass_images to {}.",
                                      prepass_images, slot_MiB, slots, slots / 2,
                                      std::ceil(2.0 * static_cast<double>(prepass_images) * slot_MiB),
                                      prepass_images, slot_MiB, slots / 2));
}

StillsGPUAnalysis::StillsGPUAnalysis(const DiffractionExperiment &in_experiment, const PixelMask &in_mask,
                                     const StartMessage &in_start, IndexerThreadPool *in_indexing_thread_pool,
                                     int64_t nthreads, int64_t max_held, Logger &in_logger, StillsSink &in_sink,
                                     RugnuxLiveStatus &in_status, bool in_merge,
                                     std::shared_ptr<const RugnuxModel> in_model, double in_deadline_s,
                                     bool in_refine_solvent)
    : experiment(in_experiment), mask(in_mask), start(in_start), indexing_thread_pool(in_indexing_thread_pool),
      logger(in_logger), sink(in_sink), status(in_status), merge_frames(in_merge),
      hold_limit(std::max<int64_t>(1, max_held)), model(std::move(in_model)), deadline_s(in_deadline_s),
      refine_solvent(in_refine_solvent) {
    live.images_needed = std::min(experiment.GetImageNum(), hold_limit);
    live.file_beam_x_pxl = experiment.GetBeamX_pxl();
    live.file_beam_y_pxl = experiment.GetBeamY_pxl();
    live.file_distance_mm = experiment.GetDetectorDistance_mm();
    status.Start(experiment.GetImageNum(),
                 static_cast<double>(experiment.GetImageNum())
                 * std::chrono::duration<double>(experiment.GetImageTime()).count(),
                 std::chrono::steady_clock::now());
    status.Step("Pre-pass");
    Publish();
    prepass_future = std::async(std::launch::async, &StillsGPUAnalysis::PrePassThread, this);
    for (int64_t i = 0; i < nthreads; i++)
        analysis_futures.emplace_back(std::async(std::launch::async, &StillsGPUAnalysis::AnalysisThread, this));
    logger.Info("GPU analysis: {} threads, the first {} images held for the pre-pass", nthreads, live.images_needed);
}

StillsGPUAnalysis::~StillsGPUAnalysis() {
    try {
        if (prepass_future.valid())
            Finish();
    } catch (const std::exception &e) {
        logger.Error("GPU analysis: {}", e.what());
    }
    StopModel(true);
    ReportOutcome();
}

void StillsGPUAnalysis::AnalysisError(const std::string &text) {
    logger.Error("GPU analysis: {}", text);
    std::unique_lock ul(error_mutex);
    if (analysis_error.empty())
        analysis_error = text;
}

void StillsGPUAnalysis::Publish() {
    std::unique_lock ul(live_mutex);
    if (live.prepass == RugnuxLivePrePass::Done || live.prepass == RugnuxLivePrePass::Failed) {
        const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - ready_time).count();
        if (t > 0 && live.images_analysed > 0)
            live.analysis_rate_hz = static_cast<double>(live.images_analysed) / t;
    }
    status.Stills(live);
}

void StillsGPUAnalysis::Hold(const std::shared_ptr<HeldImage> &image) {
    queue.PutBlocking(image);
    {
        std::unique_lock ul(prepass_mutex);
        if (prepass_state != PrePassState::Over && static_cast<int64_t>(prepass_images.size()) < hold_limit) {
            prepass_images[image->message.number] = image;
            std::unique_lock ul_live(live_mutex);
            live.images_held = static_cast<int64_t>(prepass_images.size());
        }
    }
    prepass_cv.notify_all();
    Publish();
}

void StillsGPUAnalysis::StartPrePass() {
    {
        std::unique_lock ul(prepass_mutex);
        if (prepass_state == PrePassState::Holding)
            prepass_state = PrePassState::Closing;
    }
    prepass_cv.notify_all();
}

void StillsGPUAnalysis::Finish() {
    const auto finish_start = std::chrono::steady_clock::now();
    StartPrePass();
    prepass_future.get();
    for (size_t i = 0; i < analysis_futures.size(); i++)
        queue.PutBlocking(nullptr);
    for (auto &f: analysis_futures)
        f.get();
    const auto last_image = status.LastImage();
    Publish();
    if (merge_future.valid()) {
        status.Step("Merge");
        merge_queue.Put(-1);
        merge_future.get();
        if (merged) {
            PublishMerge(*merged, "the collection");
            status.Headline(merge_experiment.GetSpaceGroupOrP1().xhm(), merged->merge.statistics.overall.d_min,
                            std::nullopt);
        }
    }
    if (model_future.valid()) {
        // The step on the merge of the collection, until the deadline; the provisional one running is cut, this starts from it
        if (merged && model_left_out.empty()) {
            const auto deadline = last_image.value_or(finish_start) + std::chrono::duration_cast<
                    std::chrono::steady_clock::duration>(std::chrono::duration<double>(deadline_s));
            SubmitModel(*merged, "the collection", true);
            StopModel(false);
            if (deadline_s > 0 && model_future.wait_until(deadline) == std::future_status::timeout) {
                {
                    std::unique_lock ul(model_mutex);
                    step_cut = true;
                    if (model_next)
                        model_next->cut = true;
                }
                logger.Warning("Model step cut at the deadline, {:.1f} s after the last image", deadline_s);
                status.Cut("deadline");
            }
            model_future.get();
        } else
            StopModel(true);
        std::unique_lock ul(model_mutex);
        model_over = true;
    }
    if (setup_error) {
        status.Finish(RugnuxLiveState::Failed, "GPU analysis setup failed");
        std::rethrow_exception(setup_error);
    }
    // Reported by ReportOutcome, once everything is written - the end message and the writer go on meanwhile.
    status.Step("Writing");
    std::unique_lock ul(error_mutex);
    if (analysis_error.empty())
        outcome.emplace(RugnuxLiveState::Done, "");
    else
        outcome.emplace(RugnuxLiveState::Failed, analysis_error);
}

void StillsGPUAnalysis::ReportOutcome() {
    if (!outcome)
        return;
    status.Finish(outcome->first, outcome->second);
    outcome.reset();
}

void StillsGPUAnalysis::PrePassThread() {
    const auto masked = [](const PixelMask &pixel_mask) {
        return std::count_if(pixel_mask.GetMask().begin(), pixel_mask.GetMask().end(), [](uint32_t v) { return v != 0; });
    };
    setup.experiment = experiment;
    {
        // The counts a particle leaves in the frames the receiver converted, as the pre-pass and `rugnux` on the
        // master file take them: kept where the pre-pass fails
        SpotFindingSettings pre_pass_spot_finding;
        ApplyRugnuxPixelGain(setup.experiment, pre_pass_spot_finding,
                             RugnuxJungfrauGain(DatasetFromStartMessage(start, experiment)->experiment));
    }
    setup.mask = mask;
    const int64_t needed = std::min(experiment.GetImageNum(), hold_limit);
    std::optional<StillsPrePassResult> result;
    const auto prepass_start = std::chrono::steady_clock::now();
    std::map<int64_t, std::shared_ptr<HeldImage>> sample;
    {
        std::unique_lock ul(prepass_mutex);
        prepass_cv.wait(ul, [&] {
            return prepass_state != PrePassState::Holding || static_cast<int64_t>(prepass_images.size()) >= needed;
        });
        sample = prepass_images;
    }
    if (!sample.empty()) {
        {
            std::unique_lock ul(live_mutex);
            live.prepass = RugnuxLivePrePass::Running;
        }
        Publish();
        try {
            const auto t0 = std::chrono::steady_clock::now();
            auto ret = RunStillsPrePass(start, sample, static_cast<int>(std::thread::hardware_concurrency()),
                                        experiment.GetMaxSpotCountGiven());
            logger.Info("Pre-pass on {} images ({:.1f} s): beam centre ({:.2f}, {:.2f}) -> ({:.2f}, {:.2f}) px, "
                        "distance {:.2f} -> {:.2f} mm on {} frames, masked pixels {} -> {}", ret.images,
                        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                        experiment.GetBeamX_pxl(), experiment.GetBeamY_pxl(), ret.beam_x_pxl, ret.beam_y_pxl,
                        experiment.GetDetectorDistance_mm(), ret.distance_mm, ret.geometry_frames,
                        masked(mask), masked(ret.mask));
            result = std::move(ret);
        } catch (const std::exception &e) {
            logger.Warning("Pre-pass on {} images failed - {}", sample.size(), e.what());
        }
    }
    {
        // The frames are analysed from here on: their slots go back to the buffer once they are sent.
        std::unique_lock ul(prepass_mutex);
        prepass_state = PrePassState::Over;
        prepass_images.clear();
    }
    const bool failed = !result;
    // One decision: the geometry the pre-pass refined on enough strong frames, or the distance and cell given at the
    // centre that indexed better, the file's or the background's
    const bool refined = result && result->geometry_frames > 0;
    // Spots kept per frame: as given for the collection, else rugnux's default (below: the budget the pre-pass kept)
    setup.experiment.MaxSpotCount(experiment.GetMaxSpotCountGiven().value_or(RUGNUX_MAX_SPOT_COUNT));
    if (result) {
        setup.experiment.BeamX_pxl(result->beam_x_pxl).BeamY_pxl(result->beam_y_pxl);
        if (refined) {
            setup.experiment.DetectorDistance_mm(result->distance_mm);
            // The frames are indexed on the cell refined beside that distance, as offline: the stated cell at the
            // refined distance is off in scale by as much as the distance moved (1.7% on a set whose header was that far off)
            if (result->cell)
                setup.experiment.SetUnitCell(*result->cell);
        }
        // and on as many spots as the pre-pass kept, as offline: the count given, or the budget it measured (the
        // broker's per-image default of 250 left a 9M frame of ~380 spots a third short of what its lattice is refined on)
        setup.experiment.MaxSpotCount(result->max_spot_count);
        // The frames are integrated as the pre-pass integrated its own: its polarization and background ring
        setup.experiment.PolarizationFactor(result->polarization);
        setup.experiment.ImportBraggIntegrationSettings(result->integration);
        setup.mask = result->mask;
        const auto &result_mask = result->mask.GetMask();
        std::unique_lock ul(live_mutex);
        live.beam_x_pxl = setup.experiment.GetBeamX_pxl();
        live.beam_y_pxl = setup.experiment.GetBeamY_pxl();
        live.distance_mm = setup.experiment.GetDetectorDistance_mm();
        live.shadow_pixels = std::count_if(result_mask.begin(), result_mask.end(), [](uint32_t v) {
            return (v & (1u << PixelMask::BeamStopPixelBit)) != 0;
        });
        live.bad_pixels = std::count_if(result_mask.begin(), result_mask.end(), [](uint32_t v) {
            return (v & (1u << PixelMask::HotPixelBit)) != 0;
        });
    } else
        logger.Warning("Pre-pass failed, the images are analysed with the stated beam centre and mask");
    if (refined) {
        const std::string text = fmt::format(
                "Geometry refined from {} of {} frames: distance {:.2f} -> {:.2f} mm, beam centre ({:.2f}, {:.2f}) -> "
                "({:.2f}, {:.2f}) px", result->geometry_frames, result->images, experiment.GetDetectorDistance_mm(),
                setup.experiment.GetDetectorDistance_mm(), experiment.GetBeamX_pxl(), experiment.GetBeamY_pxl(),
                setup.experiment.GetBeamX_pxl(), setup.experiment.GetBeamY_pxl());
        logger.Info("{}", text);
        status.Note(text);
    } else if (result) {
        const std::string why = experiment.GetUnitCell()
                                ? fmt::format("Fewer than {} strong frames in the first {}",
                                              RUGNUX_LIVE_GEOMETRY_MIN_FRAMES, result->images)
                                : std::string("No unit cell given, the geometry is not refined");
        const bool centre_moved = setup.experiment.GetBeamX_pxl() != experiment.GetBeamX_pxl()
                                  || setup.experiment.GetBeamY_pxl() != experiment.GetBeamY_pxl();
        std::string text = centre_moved
                ? fmt::format("{}: header distance {:.2f} mm, beam centre ({:.2f}, {:.2f}) px from the scattered "
                              "background, which indexes better than the header's ({:.2f}, {:.2f}) px", why,
                              experiment.GetDetectorDistance_mm(), setup.experiment.GetBeamX_pxl(),
                              setup.experiment.GetBeamY_pxl(), experiment.GetBeamX_pxl(), experiment.GetBeamY_pxl())
                : fmt::format("{}: header geometry used - distance {:.2f} mm, beam centre ({:.2f}, {:.2f}) px", why,
                              experiment.GetDetectorDistance_mm(), experiment.GetBeamX_pxl(),
                              experiment.GetBeamY_pxl());
        if (result->background_centre && !centre_moved)
            text += fmt::format("; the scattered background puts the beam at ({:.2f}, {:.2f}) px, not applied",
                                result->background_centre->beam_x_pxl, result->background_centre->beam_y_pxl);
        logger.Warning("{}", text);
        status.Note(text);
    }
    try {
        setup.mapping = std::make_unique<AzimuthalIntegrationMapping>(setup.experiment, setup.mask);
        // Retained for the merge, which takes each image's reflections as soon as it is analysed. The frames
        // wait in the buffer, so the per-frame refinement is bounded by iterations as offline, not by the
        // clock: the same frames give the same lattices whatever else the machine is doing.
        indexer = std::make_unique<IndexAndRefine>(setup.experiment, indexing_thread_pool, merge_frames, false);
        // Every frame predicts through the window of the rocking width the pre-pass measured, as offline
        if (result)
            indexer->SetStillsWindow(result->window);
        if (merge_frames) {
            merge_experiment = setup.experiment;
            merge_experiment.ImportScalingSettings(RugnuxDefaultScalingSettings(false));
            // The frames refine their own cell (IndexAndRefine), and at a distance the pre-pass did not refine its
            // error is in their scale: the given cell then cannot pick the crystals by size, and they are picked as
            // without one - the major form by shape
            merge = std::make_unique<StillsLiveMerge>(merge_experiment, experiment.GetImageNum(),
                                                      refined ? experiment.GetUnitCell() : std::nullopt,
                                                      result ? result->run_width : std::nullopt,
                                                      setup.experiment.IsDetectIceRings(),
                                                      SpotFindingSettings().ice_ring_width_Q_recipA, logger);
            // The model's thread first: the merge thread hands it its merges
            if (model)
                model_future = std::async(std::launch::async, &StillsGPUAnalysis::ModelThread, this);
            merge_future = std::async(std::launch::async, &StillsGPUAnalysis::MergeThread, this);
        }
        sink.StillsReady(setup);
    } catch (const std::exception &e) {
        // Nothing can be written without the start message: the frames are dropped, the collection is stopped
        const auto *jfjoch_error = dynamic_cast<const JFJochException *>(&e);
        const JFJochException error = jfjoch_error ? *jfjoch_error : JFJochException(JFJochExceptionCategory::WrongDAQState,
                                                               std::string("GPU analysis setup failed: ") + e.what());
        logger.ErrorException(error);
        setup_error = jfjoch_error ? std::current_exception() : std::make_exception_ptr(error);
        sink.StillsSetupFailed(error);
        prepass_done.count_down();
        return;
    }
    {
        std::unique_lock ul(live_mutex);
        live.prepass = failed ? RugnuxLivePrePass::Failed : RugnuxLivePrePass::Done;
        live.prepass_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - prepass_start).count();
        ready_time = std::chrono::steady_clock::now();
    }
    status.Step("GPU analysis");
    Publish();
    prepass_done.count_down();
}

void StillsGPUAnalysis::AnalysisThread() {
    try {
        pin_gpu();
    } catch (const std::exception &e) {
        logger.Warning("Error pinning GPU {}", e.what());
    }

    prepass_done.wait();

    if (setup_error) {
        while (queue.GetBlocking()) {}
        return;
    }

    // A thread whose analysis cannot be built still passes its frames on, unanalysed.
    std::unique_ptr<MXAnalysisWithoutFPGA> analysis;
    try {
        analysis = std::make_unique<MXAnalysisWithoutFPGA>(setup.experiment, *setup.mapping, setup.mask,
                                                           *indexer, /*enable_fused_adaptive_gpu=*/true);
    } catch (const std::exception &e) {
        AnalysisError(std::string("analysis thread could not start, its frames are written unanalysed - ")
                      + e.what());
    }

    while (auto held = queue.GetBlocking()) {
        DataMessage &message = held->message;
        std::optional<AzimuthalIntegrationProfile> profile;
        const auto start_time = std::chrono::steady_clock::now();
        profile.emplace(*setup.mapping);
        try {
            if (analysis && held->analyse) {
                SpotFindingSettings settings = sink.AnalysisSettings();
                // In the frames' counts, as they are integrated
                settings.adu_per_photon = setup.experiment.GetBraggIntegrationSettings().GetPixelGain();
                analysis->AnalyzeStreamImage(message, *profile, settings);
            }
        } catch (const JFJochException &e) {
            // The frame is still written, without its analysis.
            logger.ErrorException(e);
        } catch (const std::exception &e) {
            AnalysisError(fmt::format("image {} written unanalysed - {}", message.number, e.what()));
        }
        message.processing_time_s = std::chrono::duration<float>(std::chrono::steady_clock::now()
                                                                  - start_time).count();
        try {
            sink.SendAnalysedImage(message, *profile);
            if (held->analyse) {
                if (merge)
                    merge_queue.Put(message.number);
                std::unique_lock ul(live_mutex);
                ++live.images_analysed;
                if (message.indexing_result.value_or(false))
                    ++live.images_indexed;
            }
            status.Progress(++images_done, experiment.GetImageNum());
            Publish();
        } catch (const std::exception &e) {
            // The thread goes on with the next frame, so that the queue is drained.
            AnalysisError(fmt::format("image {} lost - {}", message.number, e.what()));
        }
    }
}

std::optional<UnitCell> StillsGPUAnalysis::GetConsensusUnitCell() const {
    return indexer->GetConsensusUnitCell();
}

float StillsGPUAnalysis::GetBeamX_pxl() const {
    return setup.experiment.GetBeamX_pxl();
}

float StillsGPUAnalysis::GetBeamY_pxl() const {
    return setup.experiment.GetBeamY_pxl();
}

float StillsGPUAnalysis::GetDetectorDistance_mm() const {
    return setup.experiment.GetDetectorDistance_mm();
}

const std::optional<StillsMergeOutput> &StillsGPUAnalysis::GetMerged() const {
    return merged;
}

const DiffractionExperiment &StillsGPUAnalysis::GetMergeExperiment() const {
    return merge_experiment;
}

const std::optional<ModelStepResult> &StillsGPUAnalysis::GetModel() const {
    return model_final;
}

void StillsGPUAnalysis::MergeThread() {
    constexpr int64_t PREPARE_EVERY = 200;   // frames between two Prepare calls after a checkpoint
    const int64_t images = experiment.GetImageNum();
    // The cell merged in, as rugnux merges it: the consensus of the frames indexed by the first merge
    bool cell_set = false;
    const auto have_cell = [&] {
        if (!cell_set)
            if (const auto cell = indexer->GetConsensusUnitCell()) {
                merge_experiment.SetUnitCell(*cell);
                merge->Cell(*cell);
                cell_set = true;
                if (model) {
                    const ModelStepGroup group = ModelStepSpaceGroup(merge_experiment.GetGemmiSpaceGroup(), *cell, *model);
                    if (!group.space_group) {
                        model_left_out = "the model is left out: " + group.reason;
                        logger.Warning("{}", model_left_out);
                        status.Warning(model_left_out);
                    } else if (!merge_experiment.GetGemmiSpaceGroup()) {
                        merge_experiment.SetSpaceGroup(*group.space_group);
                        merge->SpaceGroup(*group.space_group);
                        logger.Info("Merged in the model's space group {}", group.space_group->xhm());
                    }
                }
            }
        return cell_set;
    };
    size_t next = 0;
    try {
        const auto add = [&](int64_t n, IntegrationOutcome &&outcome) {
            merge->Add(n, std::move(outcome));
            if (next < CHECKPOINTS.size()
                && merge->Added() >= std::llround(CHECKPOINTS[next] * static_cast<double>(images))) {
                if (have_cell()) {
                    StillsMergeOutput checkpoint = merge->Checkpoint(MERGE_THREADS);
                    // By count: the fraction is of the images the collection declared, which a cut or a lost
                    // frame makes fewer, and the merge is of those that were analysed and indexed by then
                    const std::string title = fmt::format("{} of {} images (provisional)", merge->Added(), images);
                    PublishMerge(checkpoint, title);
                    if (model_future.valid() && model_left_out.empty())
                        SubmitModel(checkpoint, title, false);
                }
                ++next;
            } else if (next > 0 && merge->Added() % PREPARE_EVERY == 0)
                merge->Prepare(MERGE_THREADS);
        };
        for (int64_t n = merge_queue.GetBlocking(); n >= 0; n = merge_queue.GetBlocking())
            add(n, indexer->TakeIntegrationOutcome(n));
        if (have_cell()) {
            merged = merge->Final(static_cast<int>(AvailableCpus()), FINAL_FULL_SCALING);
            logger.Info("Stills merge after the last image: {:.2f} s", merged->seconds);
        }
        // The frames' reflections are not read again: what the model step and the end message need is the merge
        merge.reset();
    } catch (const std::exception &e) {
        logger.Warning("Stills merge failed: {}", e.what());
        merged.reset();
    }
}

void StillsGPUAnalysis::PublishMerge(const StillsMergeOutput &out, const std::string &title) {
    // The pathology checklist of the report `rugnux` writes, for this merge
    int64_t analysed, indexed;
    {
        std::unique_lock ul(live_mutex);
        analysed = live.images_analysed;
        indexed = live.images_indexed;
    }
    status.Triage(LiveTriage(BuildReportDocument(experiment.GetFilePrefix(), experiment.GetFilePrefix(), merge_experiment,
                                                 StillsLiveResult(merge_experiment, out, analysed, indexed))));
    const auto &overall = out.merge.statistics.overall;
    const auto &shells = out.merge.statistics.shells;
    // The resolution is the CC1/2 fall-off where one was found. Where none was - a few hundred crystals
    // rarely show one - the merge reaches the data's edge, which is not a resolution and is not reported as
    // one. The lowest shell beside the overall numbers: the overall ones move with the cut, the shell does not.
    const std::string resolution = out.merge.d_min
            ? fmt::format("{:.2f} A", *out.merge.d_min)
            : fmt::format("no CC1/2 fall-off found, data to {:.2f} A (<I/sigma> {:.1f} in the last shell)",
                          overall.d_min, shells.empty() ? overall.mean_i_over_sigma : shells.back().mean_i_over_sigma);
    const std::string lowest_shell = shells.empty() ? std::string()
            : fmt::format(", lowest shell CC1/2 {:.3f}, R_split {:.3f}", shells.front().cc_half, shells.front().r_split);
    const std::string text = fmt::format("Merge of {}: {} crystals, {}, CC1/2 {:.3f}, R_split {:.3f}{}, "
                                         "completeness {:.1f}%, <I/sigma> {:.1f} ({:.1f} s)", title, out.images,
                                         resolution, overall.cc_half, overall.r_split, lowest_shell,
                                         overall.possible_unique_reflections > 0
                                         ? 100.0 * overall.unique_reflections / overall.possible_unique_reflections : 0.0,
                                         overall.mean_i_over_sigma, out.seconds);
    logger.Info("{}", text);
    status.Note(text);
    status.Shells(title, LiveShells(out.merge.statistics), LiveOverall(out.merge.statistics));
}

void StillsGPUAnalysis::SubmitModel(StillsMergeOutput &out, const std::string &title, bool final) {
    ModelJob job;
    // The merge of the collection is kept for the end message
    job.merged = final ? out.merge.merged : std::move(out.merge.merged);
    for (const auto &sh : out.merge.statistics.shells)
        job.shells.push_back(sh.d_min);
    job.title = title;
    job.final = final;
    {
        std::unique_lock ul(model_mutex);
        step_cut = true;
        if (model_next)
            logger.Info("Model step on the merge of {} left out: the merge of {} is there", model_next->title, title);
        model_next = std::move(job);
    }
    model_cv.notify_all();
}

void StillsGPUAnalysis::Cut(const std::string &reason) {
    if (!model)
        return;
    {
        std::unique_lock ul(model_mutex);
        if (model_cut || model_over)
            return;
        model_cut = true;
        step_cut = true;
    }
    logger.Info("Model step cut: {}", reason);
    status.Cut(reason);
}

void StillsGPUAnalysis::StopModel(bool cut) {
    if (!model_future.valid())
        return;
    {
        std::unique_lock ul(model_mutex);
        model_stop = true;
        if (cut) {
            model_next.reset();
            step_cut = true;
        }
    }
    model_cv.notify_all();
    if (cut)
        model_future.get();
}

void StillsGPUAnalysis::ModelThread() {
    try {
        pin_gpu();
    } catch (const std::exception &e) {
        logger.Warning("Error pinning GPU {}", e.what());
    }
    while (true) {
        ModelJob job;
        {
            std::unique_lock ul(model_mutex);
            model_cv.wait(ul, [this] { return model_next || model_stop; });
            if (!model_next)
                return;
            job = std::move(*model_next);
            model_next.reset();
            step_cut = model_cut || job.cut;
        }
        try {
            ModelStepSettings settings;
            // Beside the analysis on as many threads as a provisional merge, on every thread after the last image
            settings.nthreads = job.final ? AvailableCpus() : MERGE_THREADS;
            // The analysis's indexers stay on the card for the broker's life
            settings.gpu_resident_bytes = indexing_thread_pool ? indexing_thread_pool->DeviceBytes() : 0;
            settings.rfree_fraction = merge_experiment.GetScalingSettings().GetRfreeFraction();
            settings.refine_solvent = refine_solvent;
            settings.cut = &step_cut;
            if (job.final)
                settings.step = [this](const std::string &title) { status.Step(title); };
            ModelStepResult result = RunModelStep(job.merged, merge_experiment.GetUnitCell().value(),
                                                  merge_experiment.GetSpaceGroupOrP1(), *model,
                                                  merge_experiment.GetWavelength_A(),
                                                  merge_experiment.GetScalingSettings().GetMergeFriedel(), job.shells,
                                                  settings, model_placed ? &*model_placed : nullptr, logger);
            PublishModel(result, job.title);
            if (result.placed_model)
                model_placed = result;
            if (job.final)
                model_final = std::move(result);
        } catch (const std::exception &e) {
            logger.Warning("Model step on the merge of {} failed: {}", job.title, e.what());
        }
    }
}

void StillsGPUAnalysis::PublishModel(const ModelStepResult &result, const std::string &title) {
    std::string text = fmt::format("Model on the merge of {}: ", title);
    if (result.placement == "NOT_PLACED")
        text += "not placed";
    else
        text += fmt::format("placed by {}{}", result.placement == "MR" ? "molecular replacement" : "its rigid body",
                            result.warm ? " (from the earlier placement)" : "");
    if (result.validation && result.validation->ok)
        text += fmt::format(", R-work {:.3f}, R-free {:.3f}", result.validation->r_work, result.validation->r_free);
    if (result.refinement && result.refinement->ok)
        text += fmt::format("; refined{} R-work {:.3f}, R-free {:.3f}, {} blobs", result.refinement->cancelled
                            ? " (cut short)" : "", result.refinement->r_work, result.refinement->r_free,
                            result.refinement->blobs.size());
    for (const auto &left_out : result.left_out)
        text += "; " + left_out + " left out";
    text += fmt::format(" ({:.1f} s placement, {:.1f} s refinement)", result.placement_s, result.refinement_s);
    logger.Info("{}", text);
    status.Note(text);
    if (const auto live_model = LiveModel(ModelStepReport(result)))
        status.Model(*live_model);
    if (result.validation)
        status.ShellRFree(title, *result.validation, result.refinement ? &*result.refinement : nullptr);
    if (!result.placed_model)
        return;
    std::optional<PlacedModelOutput> refined;
    if (result.refinement && result.refinement->ok && result.refinement->model)
        refined = PlacedModelOutput{result.refinement->model, result.placed_model->cell, result.placed_model->space_group};
    PublishStructures(status, *result.placed_model, result.maps.get(), refined ? &*refined : nullptr,
                      refined && result.refinement->maps ? result.refinement->maps.get() : nullptr);
}

void StillsGPUAnalysis::FillEndMessage(EndMessage &message) const {
    message.unit_cell = GetConsensusUnitCell();
    message.refined_beam_center_x = GetBeamX_pxl();
    message.refined_beam_center_y = GetBeamY_pxl();
    message.refined_detector_distance_mm = GetDetectorDistance_mm();
    if (const auto &merge_output = GetMerged())
        message.image_merged = merge_output->merge.statistics.image_merged;
    // In the model's frame where a model was placed against them
    if (const auto &model_step = GetModel()) {
        DiffractionExperiment model_experiment(GetMergeExperiment());
        model_experiment.SetSpaceGroup(model_step->space_group);
        message.merged = MergedMtzTable(model_step->merged, model_step->cell, model_experiment, OutputProvenance{});
        if (model_step->maps)
            message.map_coefficients = model_step->maps->coefficients;
        if (model_step->placed_model)
            message.placed_model = PlacedModelFromStructure(*model_step->placed_model->model, model_step->placed_model->cell,
                                                            model_step->placed_model->space_group.xhm());
        if (const auto &refinement = model_step->refinement; refinement && refinement->ok && refinement->model) {
            message.refined_model = PlacedModelFromStructure(*refinement->model, model_step->cell, model_step->space_group.xhm());
            if (refinement->maps)
                message.refined_map_coefficients = refinement->maps->coefficients;
            message.blobs = DensityBlobsToMessage(refinement->blobs);
        }
    } else if (const auto &merge_output = GetMerged(); merge_output && GetMergeExperiment().GetUnitCell())
        message.merged = MergedMtzTable(merge_output->merge.merged, *GetMergeExperiment().GetUnitCell(),
                                        GetMergeExperiment(), OutputProvenance{});
    if (message.merged)
        DropResultBlocksThatDoNotFit(message, &status, logger);
}
