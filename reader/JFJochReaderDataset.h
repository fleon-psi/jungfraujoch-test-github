// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>
#include <array>
#include <optional>
#include <vector>
#include <map>
#include <memory>

#include "../common/DiffractionGeometry.h"
#include "../common/DiffractionExperiment.h"
#include "../common/StillsRunWidth.h"
#include "../common/CrystalLattice.h"
#include "../common/JFJochMessages.h"   // LatticeMessage
#include "../common/PixelMask.h"
#include "../common/AzimuthalIntegrationMapping.h"

// One rotation scan of a file that holds several: its frames [first_image, first_image + images), numbered as the
// reader numbers them, and its goniometer, stated so that image i of the file is at GetAngle_deg(i) of this scan's
// own ramp (the start is the one the ramp puts at image 0). `parked_deg` holds the other rotation axes of the
// file at their values for this scan.
struct JFJochReaderScan {
    int64_t first_image = 0;
    int64_t images = 0;
    GoniometerAxis goniometer;
    std::map<std::string, double> parked_deg;
};

struct JFJochReaderDataset {
    std::string arm_date;

    DiffractionExperiment experiment;
    // Shared, not copied, across dataset snapshots: the mask is constant for a run, so a per-frame
    // dataset refresh / mutable copy must not clone the full-detector (~tens of MB) mask. Held as
    // shared_ptr<const>; the rare edit (user mask) builds a fresh mask (copy-on-write). Never null.
    std::shared_ptr<const PixelMask> pixel_mask = std::make_shared<const PixelMask>();

    // The rotation scans of a file that holds more than one (an HDF5 master whose per-frame axis arrays restart,
    // reverse or step a parked axis part way through). Empty for a file of one scan, whose goniometer is
    // experiment's; where there are several, experiment's is the first scan's.
    std::vector<JFJochReaderScan> scans;

    std::optional<int64_t> error_value;

    // The master file's detect_ice_rings key, kept as written rather than collapsed to a bool, so a
    // consumer can tell "the file asked for this" from "the file said nothing". Offline processing
    // defaults ice handling by geometry when the file is silent (see rugnux_cli).
    std::optional<bool> file_detect_ice_rings;

    std::string jfjoch_release;

    // Change of basis (3x3 integers, row major) from the setting the per-image reflections and
    // lattices in this file were written in to the setting of experiment's unit cell and space group:
    // hkl_cell = M . hkl_written. The per-image data are written as each image is processed, but the
    // space group - and the conventional setting that comes with it - is only settled after the merge,
    // so the two are not always the same setting. Empty means they are. Read straight from
    // /entry/MX/reindexMatrix; the reader applies it, so everything this class hands out is already in
    // the cell's setting.
    std::optional<std::array<int32_t, 9>> reindex_matrix;
    // The e.s.d.s of the experiment's unit cell, a b c alpha beta gamma (/entry/sample/unit_cell_esd); empty
    // where the file has none.
    std::optional<UnitCell> unit_cell_esd;
    // Stills: the rocking curve the run's frames were predicted through (/entry/MX/stillsRockingWidth*).
    std::optional<StillsRunWidth> stills_run_width;
    // Stills: the cell the run was given, whose population of frames it merged (/entry/MX/stillsGivenUnitCell).
    std::optional<UnitCell> stills_given_cell;
    // Rotation: the run's lattice (/entry/MX/rotationLatticeIndexed), in the setting of experiment's cell and group.
    std::optional<CrystalLattice> rotation_lattice;
    // Rotation: the lattice the images were integrated on and its Bravais class (/entry/MX/integrationLattice*), in
    // the setting the per-image data are written in - read with ReadReflections(as_written). Absent in files
    // written before it was recorded.
    std::optional<CrystalLattice> integration_lattice;
    std::optional<LatticeMessage> integration_lattice_type;

    // Stills read from rotation sweeps (--force-still): each image's spindle angle (deg, NaN where unknown), the
    // wedge - an unbroken series turning by one step a frame - it was taken in (-1: none), and the spindle axis.
    // Empty for stills that never turned (XFEL, serial): nothing there relates one frame's lattice to another's.
    std::vector<float> spindle_angle_deg;
    std::vector<int32_t> spindle_wedge;
    std::optional<GoniometerAxis> spindle;

    // Where the file leaves the rotation axis open, the rotation first pass decides it from the frames
    // (Rugnux AxisHypotheses). The other axes the file reports turning beside experiment's goniometer,
    // which is the first of them; and whether the file turned the sample without saying about which axis
    // (experiment's goniometer then holds the turn with an axis in the detector plane taken only as a start).
    std::vector<GoniometerAxis> other_turning_axes;
    bool rotation_axis_unstated = false;

    std::vector<float> az_int_bin_to_q;
    std::vector<float> az_int_bin_to_phi;
    size_t azimuthal_bins = 0;
    size_t q_bins = 0;

    std::vector<float> spot_count;
    std::vector<float> spot_count_indexed;
    std::vector<float> spot_count_low_res;
    std::vector<float> spot_count_ice_rings;
    std::vector<float> spot_count_ice_control;

    std::vector<float> indexing_result;
    std::vector<float> merge_result;   // /entry/MX/imageMerged: 1 merged, 0 not; empty in a file without it
    std::vector<float> indexing_lattice_count;
    std::vector<float> bkg_estimate;
    // The XFEL pulse ID and event code of each image (/entry/xfel), where the file records them.
    std::vector<uint64_t> xfel_pulse_id;
    std::vector<uint64_t> xfel_event_code;
    std::vector<uint64_t> storage_cell;   // JUNGFRAU storage cell of each image, where the file records it
    std::vector<uint64_t> timestamp;      // detector timestamp of each image, where the file records it
    // NaN entries are frames with no value (CANNOT SAY), not zeros.
    std::vector<float> spindle_blind_fraction;
    std::vector<float> ice_ring_score;
    std::vector<float> resolution_estimate;
    std::vector<float> efficiency;
    std::vector<float> profile_radius;
    std::vector<float> mosaicity_deg;
    std::vector<float> b_factor;
    std::vector<float> integrated_reflections;
    std::vector<float> image_scale_factor;
    std::vector<float> image_scale_cc;
    std::vector<int64_t> max_value;
    std::vector<int64_t> pixel_sum;

    // Per-image sweep-quality code from /entry/MX/sweepQuality: 0 = the image is in no flagged range,
    // otherwise a 1-based index into sweep_quality_reasons (the vocabulary stored beside it, so the
    // codes read back without this source). Both empty when the file carries no sweep quality, which
    // means the run never looked - not that every image was clean.
    std::vector<uint8_t> sweep_quality;
    std::vector<std::string> sweep_quality_reasons;

    // Per-image disposition from /entry/MX/frameDisposition: a 0-based index into
    // frame_disposition_codes (merged, downgraded, rejected). What was DONE with the image, where
    // sweep_quality above says what was SEEN.
    std::vector<uint8_t> frame_disposition;
    std::vector<std::string> frame_disposition_codes;

    // Maps this dataset's image index -> the original/collected image number it came from.
    // Empty means identity (image i == original image i). Lets a dataset be a subset (or strided
    // selection) of the truly collected images: reprocessing snapshots over a sub-range, and (in
    // future) a main dataset that was filtered on-the-fly during collection.
    std::vector<int> source_image_number;

    std::vector<std::string> roi;
    std::vector<std::vector<int64_t>> roi_sum;
    std::vector<std::vector<int64_t>> roi_sum_sq;
    std::vector<std::vector<int64_t>> roi_max;
    std::vector<std::vector<int64_t>> roi_npixel;
    std::vector<std::vector<float>> roi_x;
    std::vector<std::vector<float>> roi_y;

    // ROI definitions stored in the master file. The logical definitions populate
    // experiment.ROI() (they re-derive with the current geometry); roi_map is the
    // per-pixel bitmask as written (constant footprint), with roi_bit_index mapping
    // each ROI name to its bit.
    std::vector<uint16_t> roi_map;
    std::map<std::string, uint16_t> roi_bit_index;

    std::vector<std::string> calibration_data;

    JFJochReaderDataset() = default;
    JFJochReaderDataset(const JFJochReaderDataset &other) = default;
};



