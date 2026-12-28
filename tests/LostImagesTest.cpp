// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// Images that never reach the writer. Every pixel of image i holds 100 + i, so an image read back under the
// wrong number shows.

#include <catch2/catch_all.hpp>

#include <filesystem>
#include <set>

#include "../common/DiffractionExperiment.h"
#include "../reader/JFJochHDF5Reader.h"
#include "../writer/FileWriter.h"
#include "../xds-plugin/plugin.h"

namespace {
    constexpr int IMAGES = 23;
    constexpr int IMAGES_PER_FILE = 5;
    constexpr int DATA_FILES = 5; // the last one holds 3 images

    std::string DataFile(const std::string &prefix, int file) {
        char name[256];
        snprintf(name, sizeof(name), "%s_data_%06d.h5", prefix.c_str(), file + 1);
        return name;
    }

    // Images of data file `file` when none is lost
    int FullLength(int file) {
        return std::min(IMAGES_PER_FILE, IMAGES - file * IMAGES_PER_FILE);
    }

    bool FileLost(const std::set<int> &lost, int file) {
        for (int i = 0; i < FullLength(file); i++)
            if (!lost.contains(file * IMAGES_PER_FILE + i))
                return false;
        return true;
    }

    // The images our reader finds. An NXmxLegacy data file is not there if all its images were lost, and the
    // reader's sweep goes from the first data file to the last one there is.
    struct Sweep {
        int first = 0;
        int end = IMAGES;
        Sweep(FileWriterFormat format, const std::set<int> &lost) {
            if (format != FileWriterFormat::NXmxLegacy)
                return;
            while (FileLost(lost, first / IMAGES_PER_FILE))
                first += IMAGES_PER_FILE;
            for (int file = DATA_FILES - 1; FileLost(lost, file); file--)
                end = file * IMAGES_PER_FILE;
        }
    };

    struct Pattern {
        std::string name;
        std::set<int> lost;
    };

    template<class T>
    void WriteRun(const std::string &prefix, FileWriterFormat format, const std::set<int> &lost) {
        DetectorSetup detector = DetDECTRIS(130, 70, "Lost images", {});
        detector.BitDepthImage(sizeof(T) * 8);
        DiffractionExperiment x(detector);
        x.FilePrefix(prefix).ImagesPerTrigger(IMAGES).ImagesPerFile(IMAGES_PER_FILE).OverwriteExistingFiles(true);
        x.SetFileWriterFormat(format).PixelSigned(std::is_signed_v<T>);
        x.Compression(CompressionAlgorithm::NO_COMPRESSION);

        StartMessage start_message;
        x.FillMessage(start_message);
        start_message.max_spot_count = 0; // writing the empty spot arrays would take most of the test's time
        start_message.pixel_mask["default"] = std::vector<uint32_t>(x.GetPixelsNum(), 0);

        RegisterHDF5Filter();
        FileWriter writer(start_message);
        for (int i = 0; i < IMAGES; i++) {
            if (lost.contains(i))
                continue;
            std::vector<T> image(x.GetPixelsNum(), static_cast<T>(100 + i));
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            message.timestamp = 1000 + i;
            message.bkg_estimate = 10.0f + i;
            writer.WriteHDF5(message);
        }
        EndMessage end_message{};
        end_message.max_image_number = IMAGES;
        for (int i = 0; i < IMAGES; i++)
            end_message.v_bkg_estimate.push_back(lost.contains(i) ? NAN : 10.0f + i);
        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    void RemoveRun(const std::string &prefix) {
        std::filesystem::remove(prefix + "_master.h5");
        for (int file = 0; file < DATA_FILES; file++)
            std::filesystem::remove(DataFile(prefix, file));
    }

    template<class T>
    void CheckImages(const std::string &prefix, const std::set<int> &lost, const Sweep &sweep) {
        JFJochHDF5Reader reader;
        reader.ReadFile(prefix + "_master.h5");
        REQUIRE(reader.GetNumberOfImages() == sweep.end - sweep.first);
        for (int i = sweep.first; i < sweep.end; i++) {
            INFO("image " << i);
            const auto raw = reader.GetRawImage(i - sweep.first);
            CHECK((raw == nullptr) == lost.contains(i));
            if (!raw)
                continue;
            std::vector<uint8_t> buffer;
            const auto *pixel = reinterpret_cast<const T *>(raw->image.GetUncompressedPtr(buffer));
            const size_t pixels = raw->image.GetWidth() * raw->image.GetHeight();
            CHECK(std::all_of(pixel, pixel + pixels, [&](T p) { return p == static_cast<T>(100 + i); }));
        }
    }

    void CheckPerImageArrays(const std::string &prefix, const std::set<int> &lost, const Sweep &sweep) {
        JFJochHDF5Reader reader;
        reader.ReadFile(prefix + "_master.h5");
        const auto dataset = reader.GetDataset();
        REQUIRE(dataset->bkg_estimate.size() == sweep.end - sweep.first);
        for (int i = sweep.first; i < sweep.end; i++) {
            INFO("image " << i);
            if (!lost.contains(i))
                CHECK(dataset->bkg_estimate[i - sweep.first] == 10.0f + i);
        }
    }

    // Any other program: through HDF5 a lost image is one of error markers.
    template<class T>
    void CheckThroughHDF5(const std::string &prefix, FileWriterFormat format, const std::set<int> &lost) {
        constexpr T marker = std::is_signed_v<T> ? std::numeric_limits<T>::min() : std::numeric_limits<T>::max();
        HDF5ReadOnlyFile master(prefix + "_master.h5");
        for (int i = 0; i < IMAGES; i++) {
            INFO("image " << i);
            std::string name = "/entry/data/data";
            int index = i;
            if (format == FileWriterFormat::NXmxLegacy) {
                name += "_00000" + std::to_string(i / IMAGES_PER_FILE + 1);
                index = i % IMAGES_PER_FILE;
                if (FileLost(lost, i / IMAGES_PER_FILE)) {
                    CHECK_FALSE(master.Exists(name));
                    continue;
                }
            }
            HDF5DataSet data(master, name);
            const auto dim = HDF5DataSpace(data).GetDimensions();
            std::vector<uint8_t> image(dim[1] * dim[2] * sizeof(T), 77);
            data.ReadVectorToU8(image, {static_cast<hsize_t>(index), 0, 0}, {1, dim[1], dim[2]});
            const auto *pixel = reinterpret_cast<const T *>(image.data());
            const T expected = lost.contains(i) ? marker : static_cast<T>(100 + i);
            CHECK(std::all_of(pixel, pixel + dim[1] * dim[2], [&](T p) { return p == expected; }));
        }
    }

    void CheckPlugin(const std::string &prefix, FileWriterFormat format, const std::set<int> &lost) {
        int info[1024] = {}, error_flag = 0, nx = 0, ny = 0, nbytes = 0, frames = 0;
        float qx = 0, qy = 0;
        plugin_open((prefix + "_master.h5").c_str(), info, &error_flag);
        if (format == FileWriterFormat::NXmxLegacy && FileLost(lost, 0)) {
            CHECK(error_flag == -1); // the run is refused
            return;
        }
        REQUIRE(error_flag == 0);
        plugin_get_header(&nx, &ny, &nbytes, &qx, &qy, &frames, info, &error_flag);
        REQUIRE(error_flag == 0);
        // NXmxLegacy: only the frames before the first data file that is not there, each under its own number
        int expected_frames = IMAGES;
        for (int file = DATA_FILES - 1; format == FileWriterFormat::NXmxLegacy && file > 0; file--)
            if (FileLost(lost, file))
                expected_frames = file * IMAGES_PER_FILE;
        CHECK(frames == expected_frames);
        for (int frame = 1; frame <= IMAGES; frame++) {
            INFO("frame " << frame);
            std::vector<int> data(static_cast<size_t>(nx) * ny, 12345);
            plugin_get_data(&frame, &nx, &ny, data.data(), info, &error_flag);
            if (frame > expected_frames) {
                CHECK(error_flag == -1);
            } else if (lost.contains(frame - 1)) {
                // No image, or through a virtual dataset one of masked pixels
                CHECK((error_flag == -1
                       || (error_flag == 0 && std::all_of(data.begin(), data.end(), [](int p) { return p == -1; }))));
            } else {
                CHECK(error_flag == 0);
                CHECK(std::all_of(data.begin(), data.end(), [&](int p) { return p == 100 + frame - 1; }));
            }
        }
        plugin_close(&error_flag);
        REQUIRE(error_flag == 0);
    }

    Pattern LostPattern() {
        return GENERATE(
            Pattern{"start of a file", {0, 10}},
            Pattern{"middle of a file", {2, 12}},
            Pattern{"end of the first file", {3, 4}},
            Pattern{"end of a later file", {14}},
            Pattern{"a whole file", {15, 16, 17, 18, 19}},
            Pattern{"the first file", {0, 1, 2, 3, 4}},
            Pattern{"the last file", {20, 21, 22}},
            Pattern{"end of the run", {21, 22}},
            Pattern{"all of these", {4, 5, 7, 14, 15, 16, 17, 18, 19, 22}});
    }
}

TEMPLATE_TEST_CASE("LostImages_ReadBack", "[HDF5][LostImages]", uint16_t, int16_t, uint32_t) {
    const auto pattern = LostPattern();
    const auto format = GENERATE(FileWriterFormat::NXmxLegacy, FileWriterFormat::NXmxVDS,
                                 FileWriterFormat::NXmxIntegrated);
    INFO("lost: " << pattern.name << ", format " << static_cast<int>(format));

    const std::string prefix = "test_lost_images";
    RemoveRun(prefix);
    WriteRun<TestType>(prefix, format, pattern.lost);
    const Sweep sweep(format, pattern.lost);
    CheckImages<TestType>(prefix, pattern.lost, sweep);
    CheckPerImageArrays(prefix, pattern.lost, sweep);
    CheckThroughHDF5<TestType>(prefix, format, pattern.lost);
    RemoveRun(prefix);
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// NXmxLegacy: a data file that is there has its full length, as readers count images through these lengths.
TEST_CASE("LostImages_LegacyFileLength", "[HDF5][LostImages]") {
    const auto pattern = LostPattern();
    INFO("lost: " << pattern.name);

    const std::string prefix = "test_lost_length";
    RemoveRun(prefix);
    WriteRun<uint16_t>(prefix, FileWriterFormat::NXmxLegacy, pattern.lost);
    for (int file = 0; file < DATA_FILES; file++) {
        INFO("data file " << file + 1);
        REQUIRE(std::filesystem::exists(DataFile(prefix, file)) != FileLost(pattern.lost, file));
        if (FileLost(pattern.lost, file))
            continue;
        const hsize_t length = FullLength(file);
        HDF5ReadOnlyFile f(DataFile(prefix, file));
        HDF5DataSet data(f, "/entry/data/data");
        CHECK(f.GetDimension("/entry/data/data")[0] == length);
        CHECK(data.ReadAttrInt("image_nr_low") == file * IMAGES_PER_FILE + 1);
        CHECK(data.ReadAttrInt("image_nr_high") == file * IMAGES_PER_FILE + static_cast<int64_t>(length));
        for (const char *name : {"/entry/detector/timestamp", "/entry/detector/number", "/entry/detector/exptime",
                                 "/entry/detector/data_collection_efficiency_image"})
            CHECK(f.GetDimension(name)[0] == length);
    }
    RemoveRun(prefix);
}

TEST_CASE("LostImages_XDSPlugin", "[HDF5][LostImages][XDS][Plugin]") {
    const auto pattern = LostPattern();
    const auto format = GENERATE(FileWriterFormat::NXmxLegacy, FileWriterFormat::NXmxVDS,
                                 FileWriterFormat::NXmxIntegrated);
    INFO("lost: " << pattern.name << ", format " << static_cast<int>(format));

    const std::string prefix = "test_lost_plugin";
    RemoveRun(prefix);
    WriteRun<uint16_t>(prefix, format, pattern.lost);
    CheckPlugin(prefix, format, pattern.lost);
    RemoveRun(prefix);
}
