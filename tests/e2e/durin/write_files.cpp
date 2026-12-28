// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// Writes one dataset of known content (test_case.h) with the Jungfraujoch file writer, into the current
// directory. An optional fault makes the file differ from what check_plugin expects, to show it notices;
// old_layout gives the files an earlier Jungfraujoch wrote when images were lost.

#include <algorithm>
#include <filesystem>
#include <iostream>

#include "../../../common/DiffractionExperiment.h"
#include "../../../compression/JFJochCompressor.h"
#include "../../../writer/FileWriter.h"
#include "test_case.h"

namespace {
    CompressionAlgorithm Algorithm(const std::string &s) {
        if (s == "none") return CompressionAlgorithm::NO_COMPRESSION;
        if (s == "lz4") return CompressionAlgorithm::BSHUF_LZ4;
        if (s == "zstd") return CompressionAlgorithm::BSHUF_ZSTD;
        if (s == "zstd_rle") return CompressionAlgorithm::BSHUF_ZSTD_RLE;
        if (s == "zstd_huff") return CompressionAlgorithm::BSHUF_ZSTD_RLE_HUFF;
        throw std::runtime_error("Unknown compression " + s);
    }

    FileWriterFormat Layout(const std::string &s) {
        if (s == "legacy") return FileWriterFormat::NXmxLegacy;
        if (s == "vds") return FileWriterFormat::NXmxVDS;
        if (s == "integrated") return FileWriterFormat::NXmxIntegrated;
        throw std::runtime_error("Unknown layout " + s);
    }

    // The data files of an NXmxLegacy run as Jungfraujoch up to 1.0.2 left them: a file ended with the last image
    // that arrived, and there was none if no image did.
    void MakeOldLayout(const TestCase &c, const std::string &prefix) {
        for (int first = 1, file = 1; first <= c.frames; first += c.images_per_file, file++) {
            int last = std::min(c.frames, first + c.images_per_file - 1);
            while (last >= first && c.lost.contains(last))
                last--;

            char number[16];
            snprintf(number, sizeof(number), "%06d", file);
            const std::string name = prefix + "_data_" + number + ".h5";
            if (last < first) {
                std::filesystem::remove(name);
                continue;
            }
            const hid_t f = H5Fopen(name.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
            const hid_t d = H5Dopen2(f, "/entry/data/data", H5P_DEFAULT);
            const hid_t a = H5Aopen(d, "image_nr_high", H5P_DEFAULT);
            const hsize_t dim[3] = {static_cast<hsize_t>(last - first + 1), static_cast<hsize_t>(c.height),
                                    static_cast<hsize_t>(c.width)};
            if (H5Dset_extent(d, dim) < 0 || H5Awrite(a, H5T_NATIVE_INT, &last) < 0)
                throw std::runtime_error("Cannot shorten " + name);
            H5Aclose(a);
            H5Dclose(d);
            H5Fclose(f);
        }
    }

    template<class T>
    void Write(const TestCase &c, const std::string &prefix, const std::string &fault) {
        DetectorSetup detector = DetDECTRIS(c.width, c.height, "Plugin test detector", {});
        detector.BitDepthImage(8 * c.ByteDepth());
        DiffractionExperiment x(detector);
        x.FilePrefix(prefix).ImagesPerTrigger(c.frames).ImagesPerFile(c.images_per_file).OverwriteExistingFiles(true);
        x.SetFileWriterFormat(Layout(c.layout));
        x.PixelSigned(c.IsSigned()).Compression(Algorithm(c.compression));
        x.BeamX_pxl(c.width / 2.0f).BeamY_pxl(c.height / 2.0f).DetectorDistance_mm(150).IncidentEnergy_keV(WVL_1A_IN_KEV);

        StartMessage start;
        x.FillMessage(start);
        start.pixel_size_x = PIXEL_SIZE_X_M;
        start.pixel_size_y = fault == "pixel_size" ? PIXEL_SIZE_X_M : PIXEL_SIZE_Y_M;
        start.pixel_mask_enabled = c.mask_applied;

        const size_t npixel = static_cast<size_t>(c.width) * c.height;
        std::vector<uint32_t> mask(npixel);
        for (int y = 0; y < c.height; y++)
            for (int col = 0; col < c.width; col++)
                mask[static_cast<size_t>(y) * c.width + col] = MaskValue(col, y);
        if (fault == "mask")
            mask[npixel / 2 + 7] ^= 1;
        start.pixel_mask["default"] = mask;

        FileWriter writer(start);
        const auto mode = CalcImageMode(sizeof(T), false, std::is_signed_v<T>);
        JFJochBitShuffleCompressor compressor(Algorithm(c.compression == "none" ? "lz4" : c.compression));
        std::vector<T> image(npixel);

        for (int frame = 1; frame <= c.frames; frame++) {
            if (c.lost.contains(frame))
                continue;

            int content = frame;
            if (fault == "swap")   // the two frames either side of the first data file boundary
                content = frame == c.images_per_file ? frame + 1 : frame == c.images_per_file + 1 ? frame - 1 : frame;
            for (int y = 0; y < c.height; y++)
                for (int col = 0; col < c.width; col++)
                    image[static_cast<size_t>(y) * c.width + col] = StoredValue<T>(c, content, col, y);
            if (fault == "pixel" && frame == c.frames)
                image[npixel - 1] ^= 1;

            DataMessage message{};
            message.number = frame - 1;
            std::vector<uint8_t> compressed;
            if (c.compression == "none") {
                message.image = CompressedImage(image.data(), npixel * sizeof(T), c.width, c.height, mode);
            } else {
                compressed = compressor.Compress(image);
                message.image = CompressedImage(compressed, c.width, c.height, mode, Algorithm(c.compression));
            }
            writer.WriteHDF5(message);
        }

        EndMessage end{};
        end.max_image_number = c.frames;
        writer.WriteHDF5(end);
        writer.Finalize();
        if (fault == "old_layout")
            MakeOldLayout(c, prefix);
    }
}

int main(int argc, char **argv) {
    if (argc < 2 + TEST_CASE_ARGS) {
        std::cerr << "Usage: " << argv[0] << " <prefix> " << TEST_CASE_USAGE << " [pixel|swap|mask|pixel_size|old_layout]" << std::endl;
        return EXIT_FAILURE;
    }
    try {
        RegisterHDF5Filter();
        const TestCase c = ParseTestCase(argv + 2);
        const std::string fault = argc > 2 + TEST_CASE_ARGS ? argv[2 + TEST_CASE_ARGS] : "";
        DispatchType(c.type, [&](auto t) { Write<decltype(t)>(c, argv[1], fault); });
    } catch (const std::exception &e) {
        std::cerr << e.what() << std::endl;
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
