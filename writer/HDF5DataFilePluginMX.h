// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <map>

#include "HDF5DataFilePlugin.h"
#include "../common/AutoIncrVector.h"

class HDF5DataFilePluginMX : public HDF5DataFilePlugin {
    const size_t max_spots;
    const size_t max_extra_lattices;
    const bool indexing;
    // spots: max_spots per image, padded. A run of millions of images would hold hundreds of GB of them, so
    // they go to the file a block of SPOT_BLOCK_IMAGES images at a time, as soon as a block is complete (images
    // arrive nearly in order); what is held is the few blocks in flight.
    struct SpotBlock {
        size_t images = 0;   // written into the block so far
        std::vector<float> x, y, intensity, dist_ewald;
        std::vector<int8_t> indexed, ice_ring, lattice;
        std::vector<int32_t> h, k, l;
        std::vector<int16_t> panel;
    };
    static constexpr size_t SPOT_BLOCK_IMAGES = 1024;
    std::map<uint64_t, SpotBlock> spot_blocks;   // by image_number / SPOT_BLOCK_IMAGES
    HDF5File *file = nullptr;
    hsize_t spot_rows = 0;                       // the peak datasets' extent, in images
    bool spot_panel_present = false; // written only for a detector with a panel table
    SpotBlock &Block(uint64_t image_number);
    void FlushBlock(uint64_t block, SpotBlock &b);

    AutoIncrVector<float> beam_corr_x{NAN};
    AutoIncrVector<float> beam_corr_y{NAN};

    AutoIncrVector<uint32_t> npeaks;
    AutoIncrVector<uint32_t> strong_pixel_count;

    AutoIncrVector<uint32_t> spot_count_total;
    AutoIncrVector<uint32_t> spot_count_ice;
    AutoIncrVector<float> spot_count_ice_control{NAN};
    AutoIncrVector<uint32_t> spot_count_indexed;
    AutoIncrVector<uint32_t> spot_count_low_res;

    // indexing
    AutoIncrVector<uint8_t> indexed;
    AutoIncrVector<uint32_t> indexing_lattice_count;
    std::vector<float> indexed_lattice;
    std::vector<float> extra_lattices; // [nimages, max_extra_lattices, 9], NaN-filled

    // crystal
    AutoIncrVector<float> profile_radius{NAN};
    AutoIncrVector<float> mosaicity_deg{NAN};
    AutoIncrVector<float> b_factor{NAN};

    // bkg_estimate
    AutoIncrVector<float> bkg_estimate{NAN};
    AutoIncrVector<float> ice_ring_score{NAN};
    // NaN = the frame had no value (CANNOT SAY), which is not a zero - see SpindleTrigger.
    AutoIncrVector<float> spindle_blind_fraction{NAN};

    // resolution_estimation
    AutoIncrVector<float> resolution_estimate{NAN};

    AutoIncrVector<uint32_t> niggli_class;
    AutoIncrVector<std::string> bravais_lattice;

    AutoIncrVector<int64_t> integrated_reflections;

    // scaling
    bool image_scale_present = false;
    AutoIncrVector<float> image_scale_factor{NAN};
    AutoIncrVector<float> image_scale_cc{NAN};
    AutoIncrVector<float> image_scale_mosaicity{NAN};
public:
    explicit HDF5DataFilePluginMX(const StartMessage& msg);
    void OpenFile(HDF5File &data_file, const DataMessage& msg, size_t images_per_file) override;
    void Write(const DataMessage& msg, uint64_t image_number) override;
    void WriteFinal(HDF5File &data_file, size_t images) override;
};
