// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "../common/DiffractionExperiment.h"
#include "../common/ScalingSettings.h"
#include "../image_analysis/spot_finding/SpotFindingSettings.h"
#include "../image_analysis/bragg_integration/BackgroundGain.h"
#include "../reader/JFJochReader.h"

// What "process this dataset with nothing set" means, in one place.
//
// The rugnux CLI and the viewer's "Analyze dataset" are two front ends onto the same Rugnux library,
// and they are meant to give the same answer on the same data. They used to decide these defaults
// separately, and the two lists drifted: the viewer had lost the polarization factor, five rotation
// scaling defaults, and - worst - the step that forgets the crystal the input file happens to carry,
// which silently skipped the whole de-novo space-group search and reported back whatever group was
// stored (P1, on a file written by an earlier P1 run). Both front ends now start here and then apply
// their own explicit overrides on top.

// Spots kept per image (the strongest ones) and handed to indexing. Offline reprocessing is not
// bound by the online spot budget, so this is rugnux's own default rather than the 250 the
// DatasetSettings constructor uses for the detector. Measured over the 37-crystal rotation battery,
// lifting it to 1000 leaves low-resolution R_meas better or equal on every crystal (16 better, 0
// worse, the rest untouched because their frames never reach the cap), with R_meas 14/4 and ISa 14/6
// in its favour and no measurable cost in wall clock. A run left at this value measures its budget
// from the data instead (ProcessConfig::measure_spot_budget); --max-spots pins it.
constexpr int64_t RUGNUX_MAX_SPOT_COUNT = 1000;

// Frames the beam-stop pre-scan projects (--detect-beam-stop, on by default).
constexpr int RUGNUX_DETECT_BEAM_STOP_FRAMES = 60;

// Images the rotation first pass indexes the lattice on (-R).
constexpr int RUGNUX_ROTATION_INDEXING_IMAGES = 100;

// Strong frames the stills geometry bundle adjustment takes (--refine-geometry), on by default for
// stills with a known cell.
constexpr int RUGNUX_REFINE_GEOMETRY_FRAMES = 200;

// Strong frames the live stills pre-pass needs among its images to refine the geometry; with fewer, the
// collection is analysed at the distance and cell as given (ProcessConfig::stills_geometry_min_frames). A fit on
// 3-4 strong frames took a distance 1.4% the wrong way and the merge with it; 6 gave what 200 give.
constexpr int RUGNUX_LIVE_GEOMETRY_MIN_FRAMES = 6;

// Analysis policy. Output policy (file names, formats, compression) belongs to the caller - the CLI
// and the viewer write different things in different places. A front end that exposes one of these as
// a user option (the CLI's --polarization) applies it AFTER this call, or it is overwritten here.
void ApplyRugnuxExperimentDefaults(DiffractionExperiment &experiment);

// Forget the space group and unit cell stored in the input file, so indexing and the space-group
// search start de novo. A stored cell otherwise resolves the indexing algorithm to ffbidx and drives
// it to that lattice, and a stored space group skips the search outright. The CLI calls this and then
// applies -C / -S (or a reference MTZ) on top; the viewer instead takes the crystal straight from its
// settings panel, which clears both fields when "Unit cell known" is unticked - as it is when a file is
// opened or a run's results are shown.
void ClearStoredCrystal(DiffractionExperiment &experiment);

// Scaling/merging defaults for the workflow. Several differ between rotation and stills because the
// rotation path has a 3D combine and the stills path does not; each is explained at its setter.
ScalingSettings RugnuxDefaultScalingSettings(bool rotation);

// Whether the dataset is rotation data: a goniometer axis that turns. A stationary axis records where
// the head was, not that the crystal turned - processed as rotation, the indexer would see a zero
// stride and never index anything - so such a dataset is stills.
bool RugnuxRotationData(const DiffractionExperiment &experiment);

// --oscillation and --rotation-axis: the file's goniometer with the step and the axis the user gave in place
// of its own. A file with no goniometer, or one that does not turn, becomes a
// rotation sweep only with both (a file without one starts at 0 deg): with one of them missing this throws
// std::invalid_argument naming it.
std::optional<GoniometerAxis> RugnuxUserGoniometer(const std::optional<GoniometerAxis> &file,
                                                   std::optional<float> oscillation_deg, std::optional<Coord> axis);

// Spot finding of a bare run: adaptive detection for both workflows, out to the detector edge. min-pix
// is chosen per image on stills; rotation indexing builds ONE lattice from all frames, so it keeps a
// fixed value.
SpotFindingSettings RugnuxDefaultSpotFinding(bool rotation);

// Integration radii of a run that did not set them by hand. Stills widen the signal box (see the
// setter); rotation keeps the shipped radii and has r1 measured in the pre-scan instead
// (ProcessConfig::adaptive_integration_radius, which the caller sets to `rotation`).
void ApplyRugnuxIntegrationRadii(DiffractionExperiment &experiment, bool rotation);

// Ice-ring flagging where the file says nothing about it: on for rotation, off for stills. A rotation
// sweep sits on the same rings for the whole run, so ice there is a coherent systematic worth handling,
// and the ice-presence gate keeps it inert on a clean crystal; a serial stills run has too few spots per
// image to spend any of them on flagging. A file that states it is followed.
bool RugnuxDetectIceRings(std::optional<bool> file_detect_ice_rings, bool rotation);

// The unmerged MTZ (<prefix>_unmerged.mtz) where --export-unmerged / --no-export-unmerged was not given: on for
// rotation, off for stills. A sweep's file is what another scaling program is handed; a serial run's holds
// one row per observation, hundreds of millions on a long run, and is written only where asked for.
bool RugnuxExportUnmerged(std::optional<bool> given, bool rotation);

// The gain of an input in detector units whose file states none, ADU per photon, measured on a few frames
// spread over the run both ways (BackgroundGain.h): the spacing of the photon peaks of the pixel values,
// with the baseline they sit on, where the background resolves single photons, and the background's
// variance per unit mean.
//
// The same frames show the pixels outside the detector's active area: the corners of a round CCD, a
// border or a seam a CCD's corrections leave at zero. Such a pixel holds one value on every frame, which
// no pixel read out through an amplifier does - its read noise alone makes two readings differ. A pixel
// that read the same value on every one of the GAIN_MAX_FRAMES frames is listed in `constant` (non-zero
// = constant, the file's mask layout). That reasoning holds only where the frames carry read noise, so
// the list is left empty where they show that they do not: a detector that resolves single photons
// (`peaks`), or frames whose live pixels - those that vary - read zero on MAX_LIVE_ZERO_SHARE of their
// readings or more (counted photons with no peaks to show it, a file cut at a threshold), where a pixel
// that read zero on every frame may simply have had nothing to record. A CCD's live pixels sit on its
// offset and read zero on under 0.3% of their readings; frames in whole photons on 8%. Empty as well on
// a run of fewer frames.
constexpr double MAX_LIVE_ZERO_SHARE = 0.01;
struct RugnuxMeasuredGain {
    std::optional<background_gain::GainEstimate> peaks;
    std::optional<float> variance;
    std::vector<uint32_t> constant;
    size_t constant_pixels = 0;
};
RugnuxMeasuredGain RugnuxMeasureGain(JFJochReader &reader, size_t nthreads);

// The gain the frames are analysed at, into everything that takes a photon count from them: the
// integration (BraggIntegrationSettings::pixel_gain, which the defective-pixel tests read too) and the
// spot finding. A gain below 1 - a CCD read out binned, whose pixels scatter less than their mean through
// the point spread, not through a gain - is taken as 1.
void ApplyRugnuxPixelGain(DiffractionExperiment &experiment, SpotFindingSettings &spot_finding, float adu_per_photon);

// The counts a photon or an electron of the beam leaves in JUNGFRAU images converted at the energy of one count
// the experiment states (JungfrauConversionFactor_keV): 200 for 200 keV electrons at 1 keV per count. One where the
// images count the particles themselves, to the rounding of the stored factor, or state no factor.
float RugnuxJungfrauGain(const DiffractionExperiment &experiment);
