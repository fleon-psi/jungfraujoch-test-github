// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only AND BSD-3-Clause

// Based on Durin plugin code from Diamond Light Source Ltd. and Global Phasing (BSD-3 license)

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <shared_mutex>
#include <string>
#include <vector>

#include "../writer/HDF5Objects.h"

#include "plugin.h"

#include "JFJochDecompress.h"
#include "../common/GitInfo.h"
#include "../common/JFJochMessages.h"

namespace {
    // Error flags of the XDS plugin interface
    constexpr int CANNOT_OPEN_FRAME = -2; // there is no such image

    class PluginError : public std::runtime_error {
        int err_code;
    public:
        PluginError(int code, const std::string &message) : std::runtime_error(message), err_code(code) {}
        int Code() const { return err_code; }
    };

    std::shared_mutex plugin_mutex;
    std::unique_ptr<HDF5ReadOnlyFile> hdf5_file;
    FileWriterFormat format = FileWriterFormat::NoFile;

    // NXmxLegacy: where the frames (counted from 1) of each data file are in the run. Not to be computed from
    // the length of the first file: Jungfraujoch up to 1.0.2 ended a data file at the last image that arrived,
    // and wrote none if no image did.
    struct LegacyFile {
        std::string dataset;
        int64_t first_frame;
        int64_t frames;
    };
    std::vector<LegacyFile> legacy_files;

    size_t image_size_x, image_size_y;
    float pixel_size_x, pixel_size_y;
    size_t total_image_number;
    uint32_t pixel_byte_depth = 0;
    bool pixel_signed = false;

    std::vector<uint8_t> one_byte_mask;

    template<class T>
    void ConvertAndMaskTyped(const std::vector<uint8_t> &in_8bit, int *out) {
        auto in = reinterpret_cast<const T *>(in_8bit.data());
        size_t size = in_8bit.size() / sizeof(T);

        for (size_t i = 0; i < size; ++i) {
            if (!one_byte_mask.empty() && (one_byte_mask.at(i) == 1))
                out[i] = -1;
            else if (!one_byte_mask.empty() && (one_byte_mask.at(i) == 2))
                out[i] = -2;
            // The error marker: INTx_MIN in a signed image (caught as negative), UINTx_MAX in an
            // unsigned one. INTx_MAX in a signed image is a saturated pixel and is passed through,
            // so XDS sees it above OVERLOAD and flags the reflection as overloaded.
            else if (std::is_signed_v<T> && in[i] < 0)
                out[i] = -1;
            else if (!std::is_signed_v<T> && in[i] == std::numeric_limits<T>::max())
                out[i] = -1;
            else if (in[i] > INT32_MAX)
                out[i] = INT32_MAX;
            else
                out[i] = static_cast<int>(in[i]);
        }
    }

    void LoadLegacyFiles() {
        legacy_files.clear();
        int64_t next_frame = 1;
        for (int i = 1; ; i++) {
            char name[255];
            snprintf(name, sizeof(name), "/entry/data/data_%06d", i);

            if (!hdf5_file->Exists(name)) {
                if (hdf5_file->IsExternalLink(name))
                    continue; // the data file is missing
                break;
            }
            HDF5DataSet data(*hdf5_file, name);
            const auto dim = HDF5DataSpace(data).GetDimensions();
            if (dim.size() != 3)
                throw PluginError(-1, "Wrong dimension of " + std::string(name));
            if (data.AttrExists("image_nr_low"))
                next_frame = data.ReadAttrInt("image_nr_low");
            legacy_files.push_back({name, next_frame, static_cast<int64_t>(dim[0])});
            next_frame += dim[0];
        }
    }

    void LoadDataset() {
        std::string dataset_name = "/entry/data/data";
        if (hdf5_file->Exists(dataset_name)) {
            format = FileWriterFormat::NXmxVDS;
        } else {
            format = FileWriterFormat::NXmxLegacy;
            LoadLegacyFiles();
            if (legacy_files.empty())
                throw PluginError(-1, "Could not locate detector dataset");
            dataset_name = legacy_files.front().dataset;
        }

        HDF5DataSet data(*hdf5_file, dataset_name);
        HDF5DataSpace dataspace(data);
        HDF5DataType datatype(data);

        auto dim = dataspace.GetDimensions();
        if (dim.size() != 3)
            throw PluginError(-1, "Wrong dimension of /entry/data/data");
        image_size_x = dim[2];
        image_size_y = dim[1];
        total_image_number = dim[0];

        if (format == FileWriterFormat::NXmxLegacy) {
            for (const auto &file: legacy_files) {
                const auto leg_dims = hdf5_file->GetDimension(file.dataset);
                if (leg_dims[2] != image_size_x || leg_dims[1] != image_size_y)
                    throw PluginError(-1, "Image size of " + file.dataset + " does not match");
            }
            total_image_number = legacy_files.back().first_frame + legacy_files.back().frames - 1;
        }

        if (!datatype.IsInteger())
            throw PluginError(-1, "Data type of /entry/data/data is not integer");
        pixel_signed = datatype.IsSigned();
        pixel_byte_depth = datatype.GetElemSize();

        pixel_size_x = hdf5_file->GetFloat("/entry/instrument/detector/x_pixel_size");
        pixel_size_y = hdf5_file->GetFloat("/entry/instrument/detector/y_pixel_size");

        one_byte_mask = std::vector<uint8_t>(image_size_x * image_size_y, 0);

        auto mask_tmp = hdf5_file->ReadVector<uint32_t>(
                "/entry/instrument/detector/pixel_mask",
                {0, 0},
                {image_size_y, image_size_x}
        );

        // Module edge (bit 30) and chip edge (bit 31) pixels are not defective, but they do not measure
        // like the rest: a module edge pixel is larger and reads high, a chip edge pixel is split from
        // a larger one with integer division and at low counts reads low.
        for (int i = 0; i < mask_tmp.size(); i++) {
            if (mask_tmp[i] & ((1u << 30) | (1u << 31)))
                one_byte_mask[i] = 2;
            else if (mask_tmp[i] & 0xFFFF)
                one_byte_mask[i] = 1;
        }
    }

    void ConvertToIntAndMask(const std::vector<uint8_t> &in_8bit, int *out_buffer) {
        switch (pixel_byte_depth) {
            case 1:
                if (pixel_signed)
                    return ConvertAndMaskTyped<int8_t>(in_8bit, out_buffer);
                else
                    return ConvertAndMaskTyped<uint8_t>(in_8bit, out_buffer);
            case 2:
                if (pixel_signed)
                    return ConvertAndMaskTyped<int16_t>(in_8bit, out_buffer);
                else
                    return ConvertAndMaskTyped<uint16_t>(in_8bit, out_buffer);
            case 4:
                if (pixel_signed)
                    return ConvertAndMaskTyped<int32_t>(in_8bit, out_buffer);
                else
                    return ConvertAndMaskTyped<uint32_t>(in_8bit, out_buffer);
            default:
                throw PluginError(-1, "Unsupported conversion to int");
        }
    }

    void FillInfoArray(int info[1024]) {
        info[0] = 0x01;
        info[1] = VERSION_MAJOR;
        info[2] = VERSION_MINOR;
        info[3] = VERSION_PATCH;
        info[4] = VERSION_TIMESTAMP;
        info[5] = 0;
        info[6] = -1;
    }
} // namespace

extern "C" {
void plugin_open(const char *filename, int info[1024], int *error_flag) {
    std::unique_lock sl(plugin_mutex);

    std::cout << "********** Jungfraujoch XDS plugin **********" << std::endl;
    std::cout << "Jungfraujoch version " << jfjoch_version() << std::endl;
    std::cout << "Plugin version " << JFJOCH_XDS_PLUGIN_VERSION << std::endl << std::endl;
    std::cout << "Copyright (C) 2024-2026 Paul Scherrer Institute" << std::endl;
    std::cout << "This program comes with ABSOLUTELY NO WARRANTY" << std::endl;
    std::cout << "This is free software, and you are welcome to redistribute it" << std::endl;
    std::cout << "under certain conditions (GPLv3)" << std::endl << std::endl;
    std::cout << "Based on durin plugin from Diamond Light Source Ltd. with modification from the Global Phasing Ltd." << std::endl;
    std::cout << "(BSD-3 license)" << std::endl << std::endl;
    try {
        FillInfoArray(info);

        RegisterHDF5Filter();
        hdf5_file = std::make_unique<HDF5ReadOnlyFile>(filename);
        LoadDataset();
        *error_flag = 0;
    } catch (std::exception &e) {
        std::cerr << e.what() << std::endl;
        *error_flag = -1;
        hdf5_file.reset();
        total_image_number = 0;
    }
}

void plugin_get_header(int *nx, int *ny, int *nbytes, float *qx, float *qy,
                       int *number_of_frames, int info[1024], int *error_flag) {
    std::shared_lock sl(plugin_mutex);

    try {
        FillInfoArray(info);

        if (!hdf5_file)
            throw PluginError(-1, "HDF5 file not open");

        *nx = image_size_x;
        *ny = image_size_y;
        *nbytes = pixel_byte_depth;
        *number_of_frames = total_image_number;
        *qx = pixel_size_x * 1e3; // mm
        *qy = pixel_size_y * 1e3; // mm
        *error_flag = 0;
    } catch (std::exception &e) {
        std::cerr << e.what() << std::endl;
        *error_flag = -1;
    }
}

void plugin_get_data(int *frame_number, int *nx, int *ny, int *data_array,
                     int info[1024], int *error_flag) {
    std::shared_lock sl(plugin_mutex);
    std::vector<uint8_t> tmp;
    CompressionAlgorithm algorithm = CompressionAlgorithm::NO_COMPRESSION;

    try {
        {
            std::unique_lock h5l(hdf5_mutex);
            if (!hdf5_file)
                throw PluginError(-1, "HDF5 file not open");

            FillInfoArray(info);

            if (*frame_number <= 0 || *frame_number > total_image_number)
                throw PluginError(-1, "Frame number out of range");

            std::string dataset_name;
            hsize_t image_id;

            if (format == FileWriterFormat::NXmxLegacy) {
                const auto file = std::find_if(legacy_files.begin(), legacy_files.end(), [&](const LegacyFile &f) {
                    return *frame_number >= f.first_frame && *frame_number < f.first_frame + f.frames;
                });
                if (file == legacy_files.end())
                    throw PluginError(CANNOT_OPEN_FRAME,
                                      "Frame " + std::to_string(*frame_number) + " is not in any data file");
                dataset_name = file->dataset;
                image_id = *frame_number - file->first_frame;
            } else {
                dataset_name = "/entry/data/data";
                image_id = *frame_number - 1;
            }

            HDF5DataSet dataset(*hdf5_file, dataset_name);
            HDF5Dcpl dcpl(dataset);

            std::vector<hsize_t> start = {image_id, 0, 0};

            auto chunk_size = dcpl.GetChunking();

            if ((chunk_size.size() == 3)
                && (chunk_size[0] == 1)
                && (chunk_size[1] == image_size_y)
                && (chunk_size[2] == image_size_x)
                && dcpl.ChunkDecodedHere()) {
                if (!dataset.ChunkWritten(start))
                    throw PluginError(CANNOT_OPEN_FRAME,
                                      "Frame " + std::to_string(*frame_number) + " was not recorded");
                dataset.ReadDirectChunk(tmp, start);
                algorithm = dcpl.GetCompression();
            } else {
                dataset.ReadVectorToU8(tmp, start, {1, image_size_y, image_size_x});
                algorithm = CompressionAlgorithm::NO_COMPRESSION;
            }
        }
        if (algorithm != CompressionAlgorithm::NO_COMPRESSION) {
            std::vector<uint8_t> decompressed_image(image_size_x * image_size_y * pixel_byte_depth);
            JFJochDecompressPtr(decompressed_image.data(),
                                algorithm,
                                tmp.data(),
                                tmp.size(),
                                image_size_x * image_size_y,
                                pixel_byte_depth);
            ConvertToIntAndMask(decompressed_image, data_array);
        } else {
            ConvertToIntAndMask(tmp, data_array);
        }
        *error_flag = 0;
    } catch (PluginError &e) {
        std::cerr << e.what() << std::endl;
        *error_flag = e.Code();
    } catch (std::exception &e) {
        std::cerr << e.what() << std::endl;
        *error_flag = -1;
    }
}

void plugin_close(int *error_flag) {
    std::unique_lock sl(plugin_mutex);
    try {
        hdf5_file.reset();
        one_byte_mask.clear();
        total_image_number = 0;
        format = FileWriterFormat::NoFile;
        legacy_files.clear();
        image_size_x = 0;
        image_size_y = 0;
        pixel_size_x = 0;
        pixel_size_y = 0;
        *error_flag = 0;
    } catch (std::exception &e) {
        std::cerr << e.what() << std::endl;
        *error_flag = -1;
    }
}
} /* extern "C" */
