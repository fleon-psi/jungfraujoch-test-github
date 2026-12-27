// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RugnuxLive.h"

#include <future>

#include "RugnuxDefaults.h"
#include "../common/CUDAWrapper.h"
#include "../image_analysis/indexing/IndexerThreadPool.h"

RugnuxLiveSetup MakeRugnuxLiveSetup(const JFJochReaderDataset &dataset, int nthreads,
                                    std::shared_ptr<const RugnuxModel> model) {
    RugnuxLiveSetup s;

    // The experiment as rugnux_cli.cpp sets it up for a rotation sweep with no options given.
    DiffractionExperiment &x = s.experiment;
    x = dataset.experiment;
    ApplyRugnuxExperimentDefaults(x);
    x.NumTriggers(1);
    ClearStoredCrystal(x);
    x.MaxSpotCount(RUGNUX_MAX_SPOT_COUNT);

    IndexingSettings indexing;
    indexing.Algorithm(IndexingAlgorithmEnum::Auto);
    indexing.RotationIndexing(true);
    indexing.GeomRefinementAlgorithm(GeomRefinementAlgorithmEnum::BeamCenter);
    indexing.IndexIceRings(false);
    x.ImportIndexingSettings(indexing);
    x.DetectIceRings(RugnuxDetectIceRings(dataset.file_detect_ice_rings, true));

    ScalingSettings scaling = RugnuxDefaultScalingSettings(true);
    scaling.ScaleFulls(true);
    scaling.RelativeBDegrees(0.0);
    scaling.MergeFriedel(true);
    scaling.MinPartiality(0.02);
    scaling.MinCCForImage(0.0);
    x.ImportScalingSettings(scaling);

    ProcessConfig &c = s.config;
    c.mode = ProcessMode::FullAnalysis;
    c.nthreads = nthreads;
    // As a bare `rugnux` with no -N: the per-image loop keeps to what a card can take (ImagePass).
    c.nthreads_auto = true;
    c.export_unmerged = false;
    c.spot_finding = RugnuxDefaultSpotFinding(true);
    // The receiver converted the frames at the energy of one count the start message states: a photon on an
    // X-ray run, a keV or so on an electron run, where an electron leaves many counts (as `rugnux` on the master).
    ApplyRugnuxPixelGain(x, c.spot_finding, RugnuxJungfrauGain(dataset.experiment));
    c.rotation_indexing = true;
    c.rotation_postrefine_geometry = true;
    c.rotation_indexing_image_count = RUGNUX_ROTATION_INDEXING_IMAGES;
    c.detect_beam_stop = RUGNUX_DETECT_BEAM_STOP_FRAMES;
    c.beam_center_check = true;
    c.measure_spot_budget = true;
    c.run_scaling = true;
    c.model = std::move(model);
    // The placed model is refined, as in `rugnux`: the uploaded model is the opt-in.
    c.refine = true;
    c.live = true;
    c.fast_live = true;
    // The signal radius from the spot width of the pre-scan frames, as in `rugnux`; where the pre-pass
    // counts the widened radius crowding the background rings the canonical pass keeps the default, and
    // a near tie stays where it was decided (fast_live re-checks nothing on the whole sweep).
    c.adaptive_integration_radius = true;
    return s;
}

RugnuxLiveSetup MakeRugnuxStillsPrePassSetup(const JFJochReaderDataset &dataset, int nthreads,
                                             std::optional<int64_t> max_spot_count) {
    RugnuxLiveSetup s;

    // The experiment as rugnux_cli.cpp sets it up for serial data with no options given.
    DiffractionExperiment &x = s.experiment;
    x = dataset.experiment;
    ApplyRugnuxExperimentDefaults(x);
    x.NumTriggers(1);
    x.MaxSpotCount(max_spot_count.value_or(RUGNUX_MAX_SPOT_COUNT));

    IndexingSettings indexing;
    indexing.Algorithm(IndexingAlgorithmEnum::Auto);
    indexing.RotationIndexing(false);
    indexing.GeomRefinementAlgorithm(GeomRefinementAlgorithmEnum::BeamCenter);
    indexing.IndexIceRings(false);
    x.ImportIndexingSettings(indexing);
    x.DetectIceRings(RugnuxDetectIceRings(dataset.file_detect_ice_rings, false));
    ApplyRugnuxIntegrationRadii(x, false);

    ProcessConfig &c = s.config;
    c.mode = ProcessMode::FullAnalysis;
    c.nthreads = nthreads;
    c.nthreads_auto = true;
    c.export_unmerged = false;
    c.spot_finding = RugnuxDefaultSpotFinding(false);
    // As MakeRugnuxLiveSetup: the counts a particle leaves in the frames the receiver converted.
    ApplyRugnuxPixelGain(x, c.spot_finding, RugnuxJungfrauGain(dataset.experiment));
    c.rotation_indexing = false;
    c.detect_beam_stop = RUGNUX_DETECT_BEAM_STOP_FRAMES;
    c.beam_center_check = true;
    c.adaptive_integration_radius = true;
    // A count given is kept, as `rugnux --max-spots` keeps it
    c.measure_spot_budget = !max_spot_count.has_value();
    // As `rugnux -C`: the geometry bundle adjustment needs the cell.
    if (x.GetUnitCell().has_value())
        c.refine_geometry = RUGNUX_REFINE_GEOMETRY_FRAMES;
    // Refined from enough strong frames; on fewer the distance and cell as given, at the centre the trial decides
    c.stills_geometry_min_frames = RUGNUX_LIVE_GEOMETRY_MIN_FRAMES;
    // The broker's distance is the beamline's: refined, not searched for.
    c.stills_distance_search = false;
    // The receiver analyses the frames with the detector square to the beam, so the centre and distance are
    // refined for that detector: with a tilt refined beside them they belong to a tilted one (a tilt of 0.18 deg
    // fitted on 54 frames took the distance 1.7 mm away from the untilted fit).
    c.detector_tilt_given = true;
    c.run_scaling = false;
    return s;
}

void WarmUpRugnuxLiveGPU(const RugnuxLiveSetup &setup) {
#ifdef JFJOCH_USE_CUDA
    // As Rugnux sets them for its first-pass pool (the measured centre's indexing and pass 2 use it as
    // well). Should they part, the run builds its own, as without this.
    IndexingSettings first_pass = setup.experiment.GetIndexingSettings();
    first_pass.RefineThreads(std::clamp(setup.config.nthreads / 2, 1, MAX_REFINE_THREADS));

    // Each pool has two workers, on consecutive cards.
    const int gpus = get_gpu_count();
    const int per_card = gpus == 1 ? 2 : 1;
    std::vector<std::future<void>> cards;
    for (int32_t i = 0; i < gpus; i++)
        cards.push_back(std::async(std::launch::async, [&, i] {
            ScopedGpuPin pin(i);
            KeepFFTIndexers(first_pass, per_card);
        }));
    for (auto &c: cards)
        c.get();
#endif
}
