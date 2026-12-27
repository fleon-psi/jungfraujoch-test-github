// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <atomic>
#include <map>
#include <memory>
#include <vector>

#include "../common/BraggIntegrationSettings.h"
#include "../common/JFJochMessages.h"
#include "../common/PixelMask.h"
#include "../common/StillsRunWidth.h"
#include "../common/ZeroCopyReturnValue.h"
#include "../image_analysis/IndexAndRefine.h"   // StillsWindow
#include "../image_analysis/geom_refinement/BeamCenterFromBackground.h"

// An image held until analysed, pointing into `slot`, which goes back unsent with the last copy (the slot is
// forgotten then, so that the copy sent with the analysis is the only one the image buffer finds).
struct HeldImage {
    DataMessage message;
    ZeroCopyReturnValue *slot = nullptr;
    bool analyse = true;   // false: written without its analysis (stills_downsample)

    HeldImage() = default;
    HeldImage(const HeldImage &) = delete;
    HeldImage &operator=(const HeldImage &) = delete;
    ~HeldImage() {
        if (slot)
            slot->discard();
    }
};

struct StillsPrePassResult {
    float beam_x_pxl;
    float beam_y_pxl;
    float distance_mm;
    PixelMask mask;
    size_t images = 0;
    // The strong frames the distance, centre and cell were refined on; 0: fewer than RUGNUX_LIVE_GEOMETRY_MIN_FRAMES
    // (or no cell), the geometry kept as stated
    int geometry_frames = 0;
    // Where the scattered background puts the beam (the pre-scan's walk), reported only
    std::optional<BeamCenterEstimate> background_centre;
    // The cell the pre-pass indexed its frames on: the one stated, or found de novo, as refined beside the distance
    // (its scale trades with the distance, so the two go together)
    std::optional<UnitCell> cell;
    int64_t max_spot_count = 0;   // the spots kept per frame, the strongest
    // What the pre-pass integrated its frames with, for the frames after it: the polarization, the integration
    // radii and background ring as the pre-scan measured them, and the run's rocking width with the prediction
    // window made from it (empty where the pre-pass could not measure it).
    std::optional<float> polarization;
    BraggIntegrationSettings integration;
    std::optional<StillsRunWidth> run_width;
    std::optional<StillsWindow> window;
};

// The first frames of a serial collection through rugnux: beam centre, distance (with a cell), mask and
// integration settings it decides
// max_spot_count: as given for the collection (DiffractionExperiment::GetMaxSpotCountGiven)
StillsPrePassResult RunStillsPrePass(const StartMessage &start, const std::map<int64_t, std::shared_ptr<HeldImage>> &images,
                                     int nthreads, std::optional<int64_t> max_spot_count = {});
