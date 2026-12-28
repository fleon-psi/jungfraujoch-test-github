// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <queue>
#include <string>
#include <chrono>

#include "HDF5Objects.h"
#include "../common/SpotToSave.h"
#include "../common/JFJochMessages.h"

#include "HDF5DataFilePlugin.h"

struct HDF5DataFileStatistics {
    std::string filename;
    uint64_t file_number; // counting from 1!
    size_t max_image_number;
    uint64_t total_images;
};

class HDF5DataFile {
    const std::string filename;
    const uint64_t file_number;
    const bool write_images;

    // Pixel format the START message declared. The data files are typed from the images themselves
    // and the master from the start message, so these two have to agree - see CreateFile.
    const uint64_t declared_bit_depth;
    const bool declared_pixel_signed;

    std::string tmp_filename;

    std::shared_ptr<HDF5File> data_file = nullptr;
    std::unique_ptr<HDF5DataSet> data_set = nullptr;
    std::vector<std::unique_ptr<HDF5DataFilePlugin>> plugins;
    size_t images_per_file;
    size_t xpixel;
    size_t ypixel;
    size_t max_image_number;
    size_t nimages;

    std::string image_units;

    std::vector<uint64_t> timestamp;
    std::vector<uint32_t> exptime;
    std::vector<uint64_t> number;

    int32_t image_low;

    void ResizePerImageArrays(size_t images);

    bool closed = false;

    bool overwrite = false;
    bool new_file = true;
    bool manage_file = false;
public:
    HDF5DataFile(const StartMessage &msg, uint64_t file_number, const std::string &filename);
    ~HDF5DataFile();
    // images_in_run: images of the whole run, lost ones included. The file is closed at its full length - only
    // the last file of a run is shorter - and the slot of a lost image reads as the error marker: a reader finds
    // an image by counting images_per_file for each file before it.
    std::optional<HDF5DataFileStatistics> Close(uint64_t images_in_run);
    void Write(const DataMessage& msg, uint64_t image_number);
    size_t GetNumImages() const;

    void CreateFile(const DataMessage& msg, std::shared_ptr<HDF5File> data_file);
    // The file of images that were all lost
    void CreateEmptyFile(const StartMessage &msg, CompressionAlgorithm compression);
};
