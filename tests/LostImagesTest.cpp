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

    // What writers up to 1.0.2 left of the same run: a data file ended with the last image written to it, and
    // one that got no image was not there. Returns the images up to the last one there is.
    int MakeOldLayout(const std::string &prefix, const std::set<int> &lost) {
        int images = 0;
        for (int file = 0; file < DATA_FILES; file++) {
            int length = FullLength(file);
            while (length > 0 && lost.contains(file * IMAGES_PER_FILE + length - 1))
                length--;
            if (length == 0) {
                std::filesystem::remove(DataFile(prefix, file));
                continue;
            }
            const hid_t f = H5Fopen(DataFile(prefix, file).c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
            const hid_t d = H5Dopen2(f, "/entry/data/data", H5P_DEFAULT);
            hsize_t dims[3];
            const hid_t space = H5Dget_space(d);
            H5Sget_simple_extent_dims(space, dims, nullptr);
            dims[0] = length;
            REQUIRE(H5Dset_extent(d, dims) >= 0);
            const hid_t a = H5Aopen(d, "image_nr_high", H5P_DEFAULT);
            images = file * IMAGES_PER_FILE + length;
            REQUIRE(H5Awrite(a, H5T_NATIVE_INT, &images) >= 0);
            H5Aclose(a);
            H5Sclose(space);
            H5Dclose(d);
            H5Fclose(f);
        }
        return images;
    }

    void RemoveRun(const std::string &prefix) {
        std::filesystem::remove(prefix + "_master.h5");
        for (int file = 0; file < DATA_FILES; file++)
            std::filesystem::remove(DataFile(prefix, file));
    }

    template<class T>
    void CheckImages(const std::string &prefix, const std::set<int> &lost, int images = IMAGES) {
        JFJochHDF5Reader reader;
        reader.ReadFile(prefix + "_master.h5");
        REQUIRE(reader.GetNumberOfImages() == images);
        for (int i = 0; i < images; i++) {
            INFO("image " << i);
            const auto raw = reader.GetRawImage(i);
            CHECK((raw == nullptr) == lost.contains(i));
            if (!raw)
                continue;
            std::vector<uint8_t> buffer;
            const auto *pixel = reinterpret_cast<const T *>(raw->image.GetUncompressedPtr(buffer));
            const size_t pixels = raw->image.GetWidth() * raw->image.GetHeight();
            CHECK(std::all_of(pixel, pixel + pixels, [&](T p) { return p == static_cast<T>(100 + i); }));
        }
    }

    void CheckPerImageArrays(const std::string &prefix, const std::set<int> &lost) {
        JFJochHDF5Reader reader;
        reader.ReadFile(prefix + "_master.h5");
        const auto dataset = reader.GetDataset();
        CHECK(dataset->source_image_number.empty()); // image i of the file is image i of the run
        REQUIRE(dataset->bkg_estimate.size() == IMAGES);
        for (int i = 0; i < IMAGES; i++) {
            INFO("image " << i);
            if (!lost.contains(i))
                CHECK(dataset->bkg_estimate[i] == 10.0f + i);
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

    void CheckPlugin(const std::string &prefix, const std::set<int> &lost, int images = IMAGES) {
        int info[1024] = {}, error_flag = 0, nx = 0, ny = 0, nbytes = 0, frames = 0;
        float qx = 0, qy = 0;
        plugin_open((prefix + "_master.h5").c_str(), info, &error_flag);
        REQUIRE(error_flag == 0);
        plugin_get_header(&nx, &ny, &nbytes, &qx, &qy, &frames, info, &error_flag);
        REQUIRE(error_flag == 0);
        CHECK(frames == images);
        for (int frame = 1; frame <= images; frame++) {
            INFO("frame " << frame);
            std::vector<int> data(static_cast<size_t>(nx) * ny, 12345);
            plugin_get_data(&frame, &nx, &ny, data.data(), info, &error_flag);
            if (lost.contains(frame - 1)) {
                // No image, or through a virtual dataset one of masked pixels
                CHECK((error_flag == -2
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
    CheckImages<TestType>(prefix, pattern.lost);
    CheckPerImageArrays(prefix, pattern.lost);
    CheckThroughHDF5<TestType>(prefix, format, pattern.lost);
    RemoveRun(prefix);
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// NXmxLegacy: any reader counts images_per_file images for each data file, and takes an unwritten one for lost.
TEST_CASE("LostImages_LegacyFileLength", "[HDF5][LostImages]") {
    const auto pattern = LostPattern();
    INFO("lost: " << pattern.name);

    const std::string prefix = "test_lost_length";
    RemoveRun(prefix);
    WriteRun<uint16_t>(prefix, FileWriterFormat::NXmxLegacy, pattern.lost);
    for (int file = 0; file < DATA_FILES; file++) {
        INFO("data file " << file + 1);
        REQUIRE(std::filesystem::exists(DataFile(prefix, file)));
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

// One writer of several: it cannot tell which of the missing data files is another writer's, unless told.
TEST_CASE("LostImages_LegacyOneWriterOfTwo", "[HDF5][LostImages]") {
    const std::string prefix = "test_lost_two";
    RemoveRun(prefix);
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix(prefix).ImagesPerTrigger(IMAGES).ImagesPerFile(IMAGES_PER_FILE).OverwriteExistingFiles(true);
    x.SetFileWriterFormat(FileWriterFormat::NXmxLegacy).BitDepthImage(16).PixelSigned(false);
    StartMessage start_message;
    x.FillMessage(start_message);
    start_message.write_master_file = false;
    start_message.socket_number = 1;
    start_message.writer_index = 1;
    start_message.writer_count = 2;
    FileWriter writer(start_message);
    EndMessage end_message{};
    end_message.max_image_number = IMAGES;
    writer.WriteHDF5(end_message);
    writer.Finalize();
    for (int file = 0; file < DATA_FILES; file++)
        CHECK(std::filesystem::exists(DataFile(prefix, file)) == (file % 2 == 1));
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
    CheckPlugin(prefix, pattern.lost);
    RemoveRun(prefix);
}

// Files written before a data file kept its full length
TEST_CASE("LostImages_OldLayout", "[HDF5][LostImages][XDS][Plugin]") {
    const auto pattern = LostPattern();
    INFO("lost: " << pattern.name);

    const std::string prefix = "test_lost_old";
    RemoveRun(prefix);
    WriteRun<uint16_t>(prefix, FileWriterFormat::NXmxLegacy, pattern.lost);
    const int images = MakeOldLayout(prefix, pattern.lost);
    CheckPlugin(prefix, pattern.lost, images);
    // The project's reader starts a sweep at the first data file there is, by design
    if (std::filesystem::exists(DataFile(prefix, 0)))
        CheckImages<uint16_t>(prefix, pattern.lost, images);
    RemoveRun(prefix);
}
