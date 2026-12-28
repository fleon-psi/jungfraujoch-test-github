// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <map>

#include "HDF5DataFilePlugin.h"

class HDF5DataFilePluginAzInt : public HDF5DataFilePlugin {
    const size_t azimuthal_bins;
    const size_t q_bins;

    std::vector<float> az_int_bin_to_q;
    std::vector<float> az_int_bin_to_two_theta;
    std::vector<float> az_int_bin_to_phi;

    // The profiles go to the file a block of PROFILE_BLOCK_IMAGES images at a time, as soon as a block is
    // complete: a run of millions of images would hold tens of GB of them.
    struct ProfileBlock {
        size_t images = 0;
        std::vector<float> image, image_std;
    };
    static constexpr size_t PROFILE_BLOCK_IMAGES = 1024;
    std::map<uint64_t, ProfileBlock> blocks;   // by image_number / PROFILE_BLOCK_IMAGES
    HDF5File *file = nullptr;
    hsize_t rows = 0;                          // the profile datasets' extent, in images
    void FlushBlock(uint64_t block, const ProfileBlock &b);

    bool save_profile_std = false;
public:
    explicit HDF5DataFilePluginAzInt(const StartMessage &start);
    void OpenFile(HDF5File &data_file, const DataMessage& msg, size_t images_per_file) override;
    void Write(const DataMessage& msg, uint64_t image_number) override;
    void WriteFinal(HDF5File &data_file, size_t images) override;
};
