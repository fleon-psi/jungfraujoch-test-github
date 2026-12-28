// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include "../common/DiffractionExperiment.h"
#include "../common/ScanResultGenerator.h"
#include "../writer/FileWriter.h"
#include "../writer/HDF5DataFilePluginReflection.h"
#include "../reader/JFJochHDF5Reader.h"
#include "../reader/HDF5ImageLocator.h"
#include "../broker/ModulePlacementConvert.h"
#include "../reader/JFJochCBFReader.h"
#include "../reader/JFJochMultiReader.h"
#include "../reader/JFJochMarCCDReader.h"
#include "../reader/JFJochSMVReader.h"
#include "../reader/JFJochTIFFReader.h"
#include "../preview/JFJochTIFF.h"
#include "../reader/JFJochXTCReader.h"
#include "../reader/MiniCBF.h"
#include "../reader/NXmxModules.h"
#include "../reader/FileNamePatterns.h"
#include "../rugnux/RugnuxDefaults.h"
#include "../compression/JFJochCompressor.h"
#include "../frame_serialize/CBORStream2Serializer.h"
#include "../frame_serialize/CBORStream2Deserializer.h"

#include <array>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <future>
#include <iomanip>
#include <random>
#include <regex>
#include <sstream>

TEST_CASE("HDF5DataType_Sign","[HDF5]") {
    HDF5DataType type_u8((uint8_t)0), type_fl(0.0f), type_i32((int32_t) 0), type_u32((uint32_t) 0);

    CHECK(!type_u8.IsSigned());
    CHECK(type_fl.IsSigned());
    CHECK(type_i32.IsSigned());
    CHECK(!type_u32.IsSigned());
}

TEST_CASE("HDF5DataType_ElemSize","[HDF5]") {
    HDF5DataType type_u8((uint8_t)0), type_fl(0.0f), type_i32((int32_t) 0), type_u32((uint32_t) 0);

    CHECK(type_u8.GetElemSize() == 1);
    CHECK(type_fl.GetElemSize() == 4);
    CHECK(type_i32.GetElemSize() == 4);
    CHECK(type_u32.GetElemSize() == 4);
}

TEST_CASE("HDF5DataType_ElemType","[HDF5]") {
    HDF5DataType type_u8((uint8_t)0), type_fl(0.0f), type_i32((int32_t) 0), type_u32((uint32_t) 0);

    CHECK(type_u8.IsInteger());
    CHECK(!type_fl.IsInteger());
    CHECK(type_fl.IsFloat());
    CHECK(type_i32.IsInteger());
    CHECK(type_u32.IsInteger());
}

TEST_CASE("JFJochReader_SpaceGroupSetting", "[HDF5][Full]") {
    // A space group is carried through the master file as its name, not its number, because a number
    // only ever names the reference setting. Both groups here are non-reference settings that a
    // number destroys: "P 1 1 2" comes back from 3 as "P 1 2 1", and "R 3:R" from 146 as "R 3:H"
    // (short_name() loses that one too - only xhm() is faithful).
    const auto setting = GENERATE(std::string("P 1 1 2"), std::string("R 3:R"));
    const gemmi::SpaceGroup *sg = gemmi::find_spacegroup_by_name(setting);
    REQUIRE(sg != nullptr);

    // The number is not a carrier for it, which is the whole reason the name is written.
    DiffractionExperiment by_number(DetJF(1));
    by_number.SpaceGroupNumber(sg->number);
    CHECK(by_number.GetGemmiSpaceGroup()->xhm() != setting);

    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test_sg_setting").ImagesPerTrigger(1).OverwriteExistingFiles(true);
    x.SetSpaceGroup(*sg);
    CHECK(x.GetGemmiSpaceGroup()->xhm() == setting);
    CHECK(x.GetSpaceGroupNumber() == sg->number);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);

        EndMessage end_message;
        end_message.max_image_number = 0;
        end_message.space_group_name = sg->xhm();
        std::unique_ptr<NXmx> master = std::make_unique<NXmx>(start_message);
        master->Finalize(end_message);
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_sg_setting_master.h5"));
        auto dataset = reader.GetDataset();
        REQUIRE(dataset->experiment.GetGemmiSpaceGroup().has_value());
        CHECK(dataset->experiment.GetGemmiSpaceGroup()->xhm() == setting);
    }
    remove("test_sg_setting_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_SpaceGroupNumberOnly", "[HDF5][Full]") {
    // A file written before the name was recorded carries only the number; it still reads back, as
    // the reference setting the number names.
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test_sg_number").ImagesPerTrigger(1).OverwriteExistingFiles(true);
    x.SpaceGroupNumber(96);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);

        EndMessage end_message;
        end_message.max_image_number = 0;
        std::unique_ptr<NXmx> master = std::make_unique<NXmx>(start_message);
        master->Finalize(end_message);
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_sg_number_master.h5"));
        auto dataset = reader.GetDataset();
        REQUIRE(dataset->experiment.GetGemmiSpaceGroup().has_value());
        CHECK(dataset->experiment.GetGemmiSpaceGroup()->xhm() == "P 43 21 2");
    }
    remove("test_sg_number_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_MasterFile", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));


    x.FilePrefix("test08").ImagesPerTrigger(950).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10))
            .SetUnitCell(UnitCell{.a= 10, .b= 20, .c= 30, .alpha= 90, .beta= 101, .gamma = 90});
    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);

        EndMessage end_message;
        end_message.max_image_number = 0;
        std::unique_ptr<NXmx> master = std::make_unique<NXmx>(start_message);
        master->Finalize(end_message);
        master.reset();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test08_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetBeamX_pxl() == Catch::Approx(x.GetBeamX_pxl()));
        CHECK(dataset->experiment.GetBeamY_pxl() == Catch::Approx(x.GetBeamY_pxl()));
        CHECK(dataset->experiment.GetDetectorDistance_mm() == Catch::Approx(x.GetDetectorDistance_mm()));
        CHECK(dataset->experiment.GetFrameTime() == x.GetFrameTime());
        CHECK(dataset->experiment.GetFrameCountTime() == x.GetFrameCountTime());
        CHECK(dataset->experiment.GetWavelength_A() == Catch::Approx(x.GetWavelength_A()));
        CHECK(dataset->experiment.GetImageNum() == 0);
        REQUIRE(dataset->experiment.GetUnitCell().has_value());
        CHECK(dataset->experiment.GetUnitCell()->b == 20.0);
        CHECK(dataset->experiment.GetUnitCell()->beta == 101.0);
        CHECK(dataset->calibration_data.empty());
    }
    remove("test08_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_MasterFile_Calibration", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test_reader_calibration").ImagesPerTrigger(1).OverwriteExistingFiles(true);
    RegisterHDF5Filter();

    std::vector<uint16_t> calib_1(200*300, 10);
    std::vector<int32_t> calib_2(100*400, 55);
    std::vector<float> calib_f(100*400, 1234.56f);
    JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_LZ4);
    auto calib_1_compressed = compressor.Compress(calib_1);

    {
        StartMessage start_message;
        x.FillMessage(start_message);

        CompressedImage calibration_01(calib_1, 200, 300);
        CompressedImage calibration_02(calib_2, 100, 400);
        CompressedImage calibration_f(calib_f, 100, 400);
        CompressedImage calibration_01_lz4(
            calib_1_compressed.data(), calib_1_compressed.size(),
            200, 300, CompressedImageMode::Uint16, CompressionAlgorithm::BSHUF_LZ4
        );

        calibration_01.Channel("c1");
        calibration_02.Channel("c2");
        calibration_f.Channel("cf");
        calibration_01_lz4.Channel("c1_lz4");

        EndMessage end_message;
        end_message.max_image_number = 0;
        std::unique_ptr<NXmx> master = std::make_unique<NXmx>(start_message);
        master->WriteCalibration(calibration_01);
        master->WriteCalibration(calibration_01_lz4);
        master->WriteCalibration(calibration_02);
        master->WriteCalibration(calibration_f);
        master->Finalize(end_message);
        master.reset();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_reader_calibration_master.h5"));
        auto dataset = reader.GetDataset();
        REQUIRE(dataset->calibration_data.size() == 4);
        CHECK(dataset->calibration_data[0] == "c1");
        CHECK(dataset->calibration_data[1] == "c1_lz4");
        CHECK(dataset->calibration_data[2] == "c2");
        CHECK(dataset->calibration_data[3] == "cf");

        std::vector<uint8_t> buffer;
        std::vector<uint8_t> buff_2;
        REQUIRE_THROWS(reader.ReadCalibration(buffer, "c3"));
        CompressedImage test;
        REQUIRE_NOTHROW(test = reader.ReadCalibration(buffer, "c1"));
        CHECK(test.GetByteDepth() == 2);
        CHECK(test.GetHeight() == 300);
        CHECK(test.GetWidth() == 200);
        CHECK(test.GetMode() == CompressedImageMode::Uint16);
        CHECK(reinterpret_cast<const uint16_t *>(test.GetUncompressedPtr(buff_2))[76] == 10);

        REQUIRE_NOTHROW(test = reader.ReadCalibration(buffer, "c1_lz4"));
        CHECK(test.GetByteDepth() == 2);
        CHECK(test.GetHeight() == 300);
        CHECK(test.GetWidth() == 200);
        CHECK(test.GetMode() == CompressedImageMode::Uint16);
        CHECK(reinterpret_cast<const uint16_t *>(test.GetUncompressedPtr(buff_2))[76] == 10);

        REQUIRE_NOTHROW(test = reader.ReadCalibration(buffer, "c2"));
        CHECK(test.GetByteDepth() == 4);
        CHECK(test.GetHeight() == 400);
        CHECK(test.GetWidth() == 100);
        CHECK(test.GetMode() == CompressedImageMode::Int32);
        CHECK(reinterpret_cast<const int32_t *>(test.GetUncompressedPtr(buff_2))[76] == 55);

        REQUIRE_NOTHROW(test = reader.ReadCalibration(buffer, "cf"));
        CHECK(test.GetByteDepth() == 4);
        CHECK(test.GetHeight() == 400);
        CHECK(test.GetWidth() == 100);
        CHECK(test.GetMode() == CompressedImageMode::Float32);
        CHECK(reinterpret_cast<const float *>(test.GetUncompressedPtr(buff_2))[76] == Catch::Approx(1234.56f));
    }
    remove("test_reader_calibration_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_DefaultExperiment", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test_def").OverwriteExistingFiles(true);
    RegisterHDF5Filter();

    {
        StartMessage start_message;
        x.FillMessage(start_message);

        EndMessage end_message;
        end_message.max_image_number = 0;
        std::unique_ptr<NXmx> master = std::make_unique<NXmx>(start_message);
        master->Finalize(end_message);
        master.reset();
    }
    {
        JFJochHDF5Reader reader;
        DiffractionExperiment x1;
        IndexingSettings is;
        is.FFT_NumVectors(1024);
        x1.ImportIndexingSettings(is);
        reader.Experiment(x1);

        REQUIRE_NOTHROW(reader.ReadFile("test_def_master.h5"));
        auto dataset = reader.GetDataset();
        REQUIRE(x1.GetIndexingSettings().GetFFT_NumVectors() == 1024);
    }
    remove("test_def_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_PixelMask", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test16").ImagesPerTrigger(950).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    RegisterHDF5Filter();

    std::vector<uint32_t> pixel_mask(x.GetPixelsNum(), 0);
    pixel_mask[5767] = 1;
    pixel_mask[x.GetPixelsNum() - 1] = 4;
    pixel_mask[0] = 256;
    pixel_mask[3] = 1u << PixelMask::BeamStopPixelBit;

    ScanResultGenerator generator(x);

    std::vector<uint16_t> image(x.GetPixelsNum(), 0);
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        start_message.pixel_mask["default"] = pixel_mask;

        FileWriter file_set(start_message);

        DataMessage message{};
        message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 0;

        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        REQUIRE_NOTHROW(generator.Add(message));
        EndMessage end_message;
        end_message.max_image_number = 1;
        generator.FillEndMessage(end_message);

        file_set.WriteHDF5(end_message);

        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        reader.ReadFile("test16_master.h5");
        auto dataset = reader.GetDataset();
        REQUIRE(dataset->pixel_mask->GetMask().size() == x.GetPixelsNum());
        CHECK(dataset->pixel_mask->GetMask() == pixel_mask);
        std::shared_ptr<JFJochReaderImage> reader_image;

        REQUIRE_NOTHROW(reader_image = reader.LoadImage(0));
        REQUIRE(reader_image);
        
        CHECK(reader_image->Image().at(5767) == GAP_PXL_VALUE);
        CHECK(reader_image->Image().at(0) == ERROR_PXL_VALUE);
        CHECK(reader_image->Image().at(1) == 0);
        CHECK(reader_image->Image().at(2) == 0);
        // The beam-stop shadow reads back as its own marker, not as a bad pixel
        CHECK(reader_image->Image().at(3) == BEAM_STOP_PXL_VALUE);
        CHECK(reader_image->Image().at(x.GetPixelsNum() - 1) == ERROR_PXL_VALUE);
    }
    remove("test16_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A saturation value written as a float beyond any integer (2e32): HDF5 reads it as INT64_MAX, and the
// limit becomes the most the stored pixels hold. A value that fits is used as it is.
TEST_CASE("JFJochReader_SaturationValueBeyondPixels", "[HDF5][Full]") {
    const bool is_signed = GENERATE(true, false);
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test_saturation").ImagesPerTrigger(1).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150).IncidentEnergy_keV(WVL_1A_IN_KEV)
            .PixelSigned(is_signed).BitDepthImage(is_signed ? 32 : 16);
    RegisterHDF5Filter();

    int64_t saturation_value = 0;
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        saturation_value = start_message.saturation_value;
        FileWriter file_set(start_message);
        DataMessage message{};
        std::vector<int32_t> image_32(x.GetPixelsNum(), 0);
        std::vector<uint16_t> image_16(x.GetPixelsNum(), 0);
        message.image = is_signed ? CompressedImage(image_32, x.GetXPixelsNum(), x.GetYPixelsNum())
                                  : CompressedImage(image_16, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 0;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        EndMessage end_message;
        end_message.max_image_number = 1;
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_saturation_master.h5"));
        CHECK(reader.GetDataset()->experiment.GetDetectorSetup().GetSaturationLimit()
              == SaturationLimitFromValue(saturation_value));
    }
    {
        const hid_t file = H5Fopen("test_saturation_master.h5", H5F_ACC_RDWR, H5P_DEFAULT);
        REQUIRE(file >= 0);
        REQUIRE(H5Ldelete(file, "/entry/instrument/detector/saturation_value", H5P_DEFAULT) >= 0);
        const hid_t scalar = H5Screate(H5S_SCALAR);
        const hid_t ds = H5Dcreate2(file, "/entry/instrument/detector/saturation_value", H5T_IEEE_F64LE, scalar,
                                    H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        const double value = 2e32;
        REQUIRE(H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &value) >= 0);
        H5Dclose(ds);
        H5Sclose(scalar);
        H5Fclose(file);
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_saturation_master.h5"));
        CHECK(reader.GetDataset()->experiment.GetDetectorSetup().GetSaturationLimit()
              == (is_signed ? INT32_MAX : UINT16_MAX));
    }
    remove("test_saturation_master.h5");
    remove("test_saturation_data_000001.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_PixelMask_Compressed", "[HDF5][Full]") {
    // A JUNGFRAU module is wider than tall, so a pixel read back with x and y swapped, or the rows of the
    // mask flipped, lands on another index.
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test_mask_compressed").ImagesPerTrigger(1).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    RegisterHDF5Filter();

    const size_t width = x.GetXPixelsNum();
    std::vector<uint32_t> pixel_mask(x.GetPixelsNum(), 0);
    pixel_mask[10 * width + 1000] = 4;
    pixel_mask[500 * width + 3] = 8;

    {
        StartMessage start_message;
        x.FillMessage(start_message);
        start_message.pixel_mask["default"] = pixel_mask;
        FileWriter file_set(start_message);

        std::vector<uint16_t> image(x.GetPixelsNum(), 0);
        DataMessage message{};
        message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 0;
        file_set.WriteHDF5(message);
        EndMessage end_message;
        end_message.max_image_number = 1;
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }

    {
        // The mask is stored with the bitshuffle filter, as rows of the frame's width
        HDF5ReadOnlyFile file("test_mask_compressed_master.h5");
        CHECK(file.GetDimension("/entry/instrument/detector/pixel_mask")
              == std::vector<hsize_t>{static_cast<hsize_t>(x.GetYPixelsNum()), static_cast<hsize_t>(x.GetXPixelsNum())});
        HDF5DataSet ds(file, "/entry/instrument/detector/pixel_mask");
        HDF5Dcpl dcpl(ds);
        REQUIRE(H5Pget_nfilters(dcpl.GetID()) == 1);
        unsigned flags = 0;
        size_t nelements = 0;
        CHECK(H5Pget_filter2(dcpl.GetID(), 0, &flags, &nelements, nullptr, 0, nullptr, nullptr) == 32008);
    }

    {
        JFJochHDF5Reader reader;
        reader.ReadFile("test_mask_compressed_master.h5");
        const auto &mask = reader.GetDataset()->pixel_mask->GetMask();
        REQUIRE(mask.size() == x.GetPixelsNum());
        CHECK(mask[10 * width + 1000] == 4);
        CHECK(mask[500 * width + 3] == 8);
        CHECK(mask == pixel_mask);
    }

    {
        // A mask whose stored bytes are not a bitshuffle/LZ4 stream: the file still opens, without it
        const hid_t f = H5Fopen("test_mask_compressed_master.h5", H5F_ACC_RDWR, H5P_DEFAULT);
        REQUIRE(f >= 0);
        const hid_t ds = H5Dopen2(f, "/entry/instrument/detector/pixel_mask", H5P_DEFAULT);
        REQUIRE(ds >= 0);
        std::vector<uint8_t> junk(4096);
        for (size_t i = 0; i < junk.size(); i++)
            junk[i] = static_cast<uint8_t>(i * 37 + 11);
        hsize_t offset[2] = {0, 0};
        REQUIRE(H5Dwrite_chunk(ds, H5P_DEFAULT, 0, offset, junk.size(), junk.data()) >= 0);
        H5Dclose(ds);
        H5Fclose(f);
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_mask_compressed_master.h5"));
        const auto &mask = reader.GetDataset()->pixel_mask->GetMask();
        REQUIRE(mask.size() == x.GetPixelsNum());
        CHECK(std::all_of(mask.begin(), mask.end(), [](uint32_t m) { return m == 0; }));
        CHECK(reader.LoadImage(0));
    }
    remove("test_mask_compressed_master.h5");
    remove("test_mask_compressed_data_000001.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("HDF5ReadOnlyFile_ReadVector_BitshuffleZstdMask", "[HDF5]") {
    // The bitshuffle filter decodes its zstd variant too, so a mask stored that way reads like one with LZ4
    RegisterHDF5Filter();
    const hsize_t width = 7, height = 64;
    std::vector<uint32_t> mask(width * height);
    for (size_t i = 0; i < mask.size(); i++)
        mask[i] = i % 5 == 0 ? static_cast<uint32_t>(i) : 0;
    {
        HDF5File file("scratch_mask_zstd.h5");
        file.SaveVector("mask", mask, {height, width}, CompressionAlgorithm::BSHUF_ZSTD);
    }
    {
        HDF5ReadOnlyFile file("scratch_mask_zstd.h5");
        CHECK(file.ReadVector<uint32_t>("mask", {0, 0}, {height, width}) == mask);
    }
    remove("scratch_mask_zstd.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_ROIDefinitions", "[HDF5][Full]") {
    RegisterHDF5Filter();

    // ROI definitions and the bitmap live in the master file for every format.
    auto format = GENERATE(FileWriterFormat::NXmxVDS, FileWriterFormat::NXmxIntegrated);

    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test_roi").ImagesPerTrigger(950).OverwriteExistingFiles(true)
            .SetFileWriterFormat(format);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));

    ROIDefinition defs;
    defs.boxes.emplace_back("mybox", 10, 20, 30, 40);
    defs.circles.emplace_back("mycircle", 100, 200, 15);
    defs.azimuthal.emplace_back("mywedge", 2.0f, 4.0f, 30.0f, 90.0f);
    x.ROI().SetROI(defs);

    ScanResultGenerator generator(x);
    std::vector<uint16_t> image(x.GetPixelsNum(), 0);
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        start_message.rois = x.ROI().ExportMetadata();
        start_message.roi_map = x.ExportROIMap();

        FileWriter file_set(start_message);
        DataMessage message{};
        message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 0;
        for (const auto &name : {"mybox", "mycircle", "mywedge"})
            message.roi[name] = ROIMessage{.sum = 100, .sum_square = 1000, .max_count = 50,
                                           .pixels = 10, .x_weighted = 500, .y_weighted = 600};
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        generator.Add(message);

        EndMessage end_message;
        end_message.max_image_number = 1;
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_roi_master.h5"));
        auto dataset = reader.GetDataset();

        const auto &rd = dataset->experiment.ROI().GetROIDefinition();
        REQUIRE(rd.boxes.size() == 1);
        REQUIRE(rd.circles.size() == 1);
        REQUIRE(rd.azimuthal.size() == 1);
        CHECK(rd.boxes[0].GetName() == "mybox");
        CHECK(rd.boxes[0].GetXMin() == 10);
        CHECK(rd.boxes[0].GetXMax() == 20);
        CHECK(rd.circles[0].GetName() == "mycircle");
        CHECK(rd.circles[0].GetRadius_pxl() == 15.0f);
        CHECK(rd.azimuthal[0].GetName() == "mywedge");
        CHECK(rd.azimuthal[0].HasPhi());
        CHECK(rd.azimuthal[0].GetPhiMin_deg() == 30.0f);

        // bitmap read back with the per-pixel footprint and the name->bit index
        CHECK(dataset->roi_map.size() == x.GetXPixelsNumConv() * x.GetYPixelsNumConv());
        CHECK(dataset->roi_bit_index.size() == 3);
        CHECK(dataset->roi_bit_index.at("mybox") == 0);

        // per-image ROI results surface from the master (VDS-linked for VDS format)
        REQUIRE(dataset->roi.size() == 3);
        auto it = std::find(dataset->roi.begin(), dataset->roi.end(), "mybox");
        REQUIRE(it != dataset->roi.end());
        const size_t idx = std::distance(dataset->roi.begin(), it);
        CHECK(dataset->roi_sum.at(idx).at(0) == 100);
    }
    remove("test_roi_master.h5");
    remove("test_roi_data_000001.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_Goniometer", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test17").ImagesPerTrigger(950).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    x.Goniometer(GoniometerAxis("omega", 95, 0.1f, Coord(0,-1,0),{}).ScreeningWedge(0.01f));

    RegisterHDF5Filter();

    ScanResultGenerator generator(x);
    std::vector<uint16_t> image(x.GetPixelsNum(), 0);
    {
        StartMessage start_message;
        x.FillMessage(start_message);

        FileWriter file_set(start_message);

        DataMessage message{};
        for (int i = 0; i < 5; i++) {
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;

            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            REQUIRE_NOTHROW(generator.Add(message));
        }

        EndMessage end_message;
        end_message.max_image_number = 5;
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);

        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        reader.ReadFile("test17_master.h5");
        auto dataset = reader.GetDataset();

        REQUIRE(!dataset->experiment.GetGridScan().has_value());
        REQUIRE(dataset->experiment.GetGoniometer().has_value());

        CHECK(dataset->experiment.GetGoniometer()->GetStart_deg() == 95.0);
        CHECK(dataset->experiment.GetGoniometer()->GetIncrement_deg() == Catch::Approx(0.1f).margin(0.00001f));
        CHECK(dataset->experiment.GetGoniometer()->GetWedge_deg() == Catch::Approx(0.01f).margin(0.00001f));

        CHECK(dataset->experiment.GetGoniometer()->GetName() == "omega");
        CHECK(dataset->experiment.GetGoniometer()->GetAxis().x == 0);
        CHECK(dataset->experiment.GetGoniometer()->GetAxis().y == -1);
        CHECK(dataset->experiment.GetGoniometer()->GetAxis().z == 0);
    }
    remove("test17_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A sweep stored with decreasing angles is read as the same rotation with the angles increasing about the
// opposite axis: read as stored, it merged a fraction of its observations.
TEST_CASE("JFJochReader_Goniometer_DecreasingAngles", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test17_decreasing").ImagesPerTrigger(950).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    x.Goniometer(GoniometerAxis("omega", 95, -0.1f, Coord(0,-1,0),{}));

    RegisterHDF5Filter();

    ScanResultGenerator generator(x);
    std::vector<uint16_t> image(x.GetPixelsNum(), 0);
    {
        StartMessage start_message;
        x.FillMessage(start_message);

        FileWriter file_set(start_message);

        DataMessage message{};
        for (int i = 0; i < 5; i++) {
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;

            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            REQUIRE_NOTHROW(generator.Add(message));
        }

        EndMessage end_message;
        end_message.max_image_number = 5;
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);

        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        reader.ReadFile("test17_decreasing_master.h5");
        const auto g = reader.GetDataset()->experiment.GetGoniometer();

        REQUIRE(g.has_value());
        CHECK(g->GetStart_deg() == -95.0);
        CHECK(g->GetIncrement_deg() == Catch::Approx(0.1f).margin(0.00001f));
        CHECK(g->GetWedge_deg() == Catch::Approx(0.1f).margin(0.00001f));
        CHECK(g->GetAxis().x == 0);
        CHECK(g->GetAxis().y == 1);
        CHECK(g->GetAxis().z == 0);
        // The crystal is where the file put it, on every image.
        const GoniometerAxis stored("omega", 95, -0.1f, Coord(0,-1,0),{});
        const Coord v(0.3f, 0.5f, -0.7f);
        const Coord a = g->GetTransformationAngle(g->GetAngle_deg(3)) * v;
        const Coord b = stored.GetTransformationAngle(stored.GetAngle_deg(3)) * v;
        CHECK((a - b).Length() < 1e-5f);
    }
    remove("test17_decreasing_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// h5py writes str attributes and datasets as variable-length UTF-8 strings; our writer writes
// fixed-length ASCII. A reader that only understood the second read transformation_type of the
// first as garbage and processed a third-party rotation sweep as stills.
TEST_CASE("JFJochReader_Goniometer_VariableLengthStrings", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test_reader_vlen_str").ImagesPerTrigger(5).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    x.Goniometer(GoniometerAxis("omega", 95, 0.1f, Coord(1,0,0),{}));

    RegisterHDF5Filter();

    ScanResultGenerator generator(x);
    std::vector<uint16_t> image(x.GetPixelsNum(), 0);
    {
        StartMessage start_message;
        x.FillMessage(start_message);

        FileWriter file_set(start_message);

        DataMessage message{};
        for (int i = 0; i < 5; i++) {
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            REQUIRE_NOTHROW(generator.Add(message));
        }

        EndMessage end_message;
        end_message.max_image_number = 5;
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);

        file_set.Finalize();
    }

    const bool variable_length = GENERATE(false, true);
    if (variable_length) {
        hid_t file = H5Fopen("test_reader_vlen_str_master.h5", H5F_ACC_RDWR, H5P_DEFAULT);
        REQUIRE(file >= 0);
        hid_t str_type = H5Tcopy(H5T_C_S1);
        H5Tset_size(str_type, H5T_VARIABLE);
        H5Tset_cset(str_type, H5T_CSET_UTF8);
        hid_t scalar = H5Screate(H5S_SCALAR);

        hid_t omega = H5Dopen2(file, "/entry/sample/transformations/omega", H5P_DEFAULT);
        REQUIRE(omega >= 0);
        for (const auto &[name, value] : std::vector<std::pair<std::string, std::string>>{
                 {"transformation_type", "rotation"}, {"depends_on", "."}, {"units", "deg"}}) {
            H5Adelete(omega, name.c_str());
            const char *ptr = value.c_str();
            hid_t attr = H5Acreate2(omega, name.c_str(), str_type, scalar, H5P_DEFAULT, H5P_DEFAULT);
            REQUIRE(attr >= 0);
            REQUIRE(H5Awrite(attr, str_type, &ptr) >= 0);
            H5Aclose(attr);
        }
        H5Dclose(omega);

        H5Ldelete(file, "/entry/sample/depends_on", H5P_DEFAULT);
        const char *dep = "/entry/sample/transformations/omega";
        hid_t ds = H5Dcreate2(file, "/entry/sample/depends_on", str_type, scalar,
                              H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        REQUIRE(ds >= 0);
        REQUIRE(H5Dwrite(ds, str_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, &dep) >= 0);
        H5Dclose(ds);

        H5Sclose(scalar);
        H5Tclose(str_type);
        H5Fclose(file);
    }
    {
        JFJochHDF5Reader reader;
        reader.ReadFile("test_reader_vlen_str_master.h5");
        auto dataset = reader.GetDataset();

        REQUIRE(dataset->experiment.GetGoniometer().has_value());
        CHECK(dataset->experiment.GetGoniometer()->IsScanning());
        CHECK(dataset->experiment.GetGoniometer()->GetName() == "omega");
        CHECK(dataset->experiment.GetGoniometer()->GetStart_deg() == Catch::Approx(95.0));
        CHECK(dataset->experiment.GetGoniometer()->GetIncrement_deg() == Catch::Approx(0.1f).margin(0.00001f));
        CHECK(dataset->experiment.GetGoniometer()->GetAxis().x == 1);
        CHECK(dataset->experiment.GetGoniometer()->GetAxis().y == 0);
        CHECK(dataset->experiment.GetGoniometer()->GetAxis().z == 0);
    }
    remove("test_reader_vlen_str_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// The axis name is free-form in the API, on the wire and in the writer - tests/CBORTest.cpp round
// trips one literally called "z". The reader used to look only for "omega", so a sweep recorded
// under any other name came back as stills, with nothing to indicate it. This is that case.
TEST_CASE("JFJochReader_Goniometer_NonOmegaName", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test17b").ImagesPerTrigger(950).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    x.Goniometer(GoniometerAxis("phi", 12, 0.2f, Coord(-1,0,0),{}));

    RegisterHDF5Filter();

    std::vector<uint16_t> image(x.GetPixelsNum(), 0);
    {
        StartMessage start_message;
        x.FillMessage(start_message);

        FileWriter file_set(start_message);

        DataMessage message{};
        for (int i = 0; i < 5; i++) {
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = 5;
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        reader.ReadFile("test17b_master.h5");
        auto dataset = reader.GetDataset();

        REQUIRE(dataset->experiment.GetGoniometer().has_value());
        CHECK(dataset->experiment.GetGoniometer()->GetName() == "phi");
        CHECK(dataset->experiment.GetGoniometer()->GetStart_deg() == 12.0);
        CHECK(dataset->experiment.GetGoniometer()->GetIncrement_deg() == Catch::Approx(0.2f).margin(0.00001f));
        CHECK(dataset->experiment.GetGoniometer()->IsScanning());
        CHECK(dataset->experiment.GetGoniometer()->GetAxis().x == -1);
    }
    remove("test17b_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_GridScan", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.PixelSigned(false).BitDepthImage(16).OverwriteExistingFiles(true);
    x.FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));

    DatasetSettings d;
    d.FilePrefix("test_reader_grid_scan").ImagesPerTrigger(5);
    d.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .PhotonEnergy_keV(WVL_1A_IN_KEV)
            .GridScan(GridScanSettings(3, -7.5, 8.0, true, true));
    x.ImportDatasetSettings(d);

    RegisterHDF5Filter();
    ScanResultGenerator generator(x);

    std::vector<uint16_t> image(x.GetPixelsNum(), 0);
    {
        StartMessage start_message;
        x.FillMessage(start_message);

        FileWriter file_set(start_message);

        DataMessage message{};
        for (int i = 0; i < 5; i++) {
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;

            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            generator.Add(message);
        }

        EndMessage end_message;
        end_message.max_image_number = 5;
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);

        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        reader.ReadFile("test_reader_grid_scan_master.h5");
        auto dataset = reader.GetDataset();


        // A grid scan carries a stationary spindle: NXmx cannot say "no rotation", and a chain of
        // translations alone is not readable (dxtbx raises on it). It must not read back as a sweep.
        REQUIRE(dataset->experiment.GetGoniometer().has_value());
        CHECK(!dataset->experiment.GetGoniometer()->IsScanning());
        CHECK(dataset->experiment.GetGoniometer()->GetIncrement_deg() == 0.0f);
        REQUIRE(dataset->experiment.GetGridScan().has_value());

        CHECK(dataset->experiment.GetGridScan()->IsSnakeScan());
        CHECK(dataset->experiment.GetGridScan()->IsVerticalScan());
        CHECK(dataset->experiment.GetGridScan()->GetNFast() == 3);
        CHECK(dataset->experiment.GetGridScan()->GetNSlow() == 2);
        CHECK(dataset->experiment.GetGridScan()->GetNElem() == 6);
        CHECK(dataset->experiment.GetGridScan()->GetGridStepX_um() == Catch::Approx(-7.5));
        CHECK(dataset->experiment.GetGridScan()->GetGridStepY_um() == Catch::Approx(8.0));
    }
    {
        // That placeholder spindle must carry one entry per image, not a scalar. Our own reader
        // copes with either, so the check has to be on the stored shape: a third-party reader takes
        // the image count from the innermost axis of the sample chain, and grid_scan_x/y are
        // translations and are passed over - so with a scalar here the whole scan reads as one image.
        hid_t file = H5Fopen("test_reader_grid_scan_master.h5", H5F_ACC_RDONLY, H5P_DEFAULT);
        REQUIRE(file >= 0);
        hid_t omega = H5Dopen2(file, "/entry/sample/transformations/omega", H5P_DEFAULT);
        REQUIRE(omega >= 0);
        hid_t space = H5Dget_space(omega);
        CHECK(H5Sget_simple_extent_ndims(space) == 1);
        hsize_t dim = 0;
        H5Sget_simple_extent_dims(space, &dim, nullptr);
        CHECK(dim == 5);
        H5Sclose(space);
        H5Dclose(omega);
        H5Fclose(file);
    }
    remove("test_reader_grid_scan_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_DataI16", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test09").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum());
    image[0] = INT16_MAX;
    image[1] = INT16_MIN;
    image[2] = 456;
    image[3] = -3456;

    ScanResultGenerator generator(x);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            std::vector<SpotToSave> spots;
            image[5678] = i;

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.spots = spots;
            message.indexing_result = (i % 2 == 0);
            message.bkg_estimate = i * 345.6;
            message.pixel_sum = -5'000'000'000LL + i;
            // Only one frame has a spindle severity: the others must come back ABSENT (stored as
            // NaN), because no value is the CANNOT-SAY trigger state and a zero is not.
            if (i == 2)
                message.spindle_blind_fraction = 0.75f;
            message.number = i;
            message.profile_radius = 123.09;
            generator.Add(message);
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));

        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test09_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 4);
        REQUIRE(dataset->spot_count.size() == 4);
        REQUIRE(dataset->bkg_estimate.size() == 4);
        REQUIRE(dataset->profile_radius.size() == 4);
        REQUIRE(dataset->spindle_blind_fraction.size() == 4);
        REQUIRE(dataset->pixel_sum.size() == 4);
        for (int i = 0; i < 4; i++) {
            CHECK(dataset->pixel_sum[i] == -5'000'000'000LL + i);
            if (i == 2)
                CHECK(dataset->spindle_blind_fraction[i] == Catch::Approx(0.75f));
            else
                CHECK(std::isnan(dataset->spindle_blind_fraction[i]));
        }
        REQUIRE_THROWS(reader.LoadImage(4));

        std::shared_ptr<JFJochReaderImage> reader_image;
        for (int i = 0; i < 4; i++) {
            REQUIRE_NOTHROW(reader_image = reader.LoadImage(i));

            REQUIRE(reader_image);
            CHECK(reader_image->Image()[0] == SATURATED_PXL_VALUE);
            CHECK(reader_image->Image()[1] == ERROR_PXL_VALUE);
            CHECK(reader_image->Image()[2] == image[2]);
            CHECK(reader_image->Image()[3] == image[3]);
            CHECK(reader_image->Image()[5678] == i);
            CHECK(reader_image->ImageData().pixel_sum == -5'000'000'000LL + i);
            CHECK(dataset->indexing_result[i] == (i % 2 == 0));
            CHECK(dataset->bkg_estimate[i] == Catch::Approx(i * 345.6));
            CHECK(dataset->profile_radius[i] == Catch::Approx(123.09));
        }
    }
    remove("test09_master.h5");
    remove("test09_data_000001.h5");
    remove("test09_data_000002.h5");
    remove("test09_data_000003.h5");
    remove("test09_data_000004.h5");

// No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// More data files than the reader keeps open (HDF5ImageLocator::MAX_OPEN_FILES): every image is read from
// its own file, forwards and back, after files closed to make room have to be opened again.
TEST_CASE("JFJochReader_MoreDataFilesThanKeptOpen", "[HDF5]") {
    DiffractionExperiment x(DetJF(1));
    const int images = HDF5ImageLocator::MAX_OPEN_FILES + 6;
    x.FilePrefix("test_many_files").ImagesPerTrigger(images).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);
    std::vector<int16_t> image(x.GetPixelsNum(), 0);
    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);
        for (int i = 0; i < images; i++) {
            image[5678] = static_cast<int16_t>(i);
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = images;
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_many_files_master.h5"));
        for (int pass = 0; pass < 2; pass++)
            for (int k = 0; k < images; k++) {
                const int i = pass == 0 ? k : images - 1 - k;
                std::shared_ptr<JFJochReaderImage> reader_image;
                REQUIRE_NOTHROW(reader_image = reader.LoadImage(i));
                REQUIRE(reader_image);
                CHECK(reader_image->Image()[5678] == i);
            }
    }
    remove("test_many_files_master.h5");
    for (int i = 1; i <= images; i++)
        remove(fmt::format("test_many_files_data_{:06d}.h5", i).c_str());
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_DataI16_OldMasterFormat", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test15").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxLegacy).PixelSigned(true)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum());
    image[0] = INT16_MAX;
    image[1] = INT16_MIN;
    image[2] = 456;
    image[3] = -3456;

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            std::vector<SpotToSave> spots;
            image[5678] = i;

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.spots = spots;
            message.indexing_result = (i % 2 == 0);
            message.bkg_estimate = i * 345.6;
            message.number = i;
            message.profile_radius = 1.64;

            REQUIRE_NOTHROW(file_set.WriteHDF5(message));

        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test15_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 4);
        REQUIRE(dataset->spot_count.size() == 4);
        REQUIRE(dataset->bkg_estimate.size() == 4);
        REQUIRE(dataset->profile_radius.size() == 4);

        REQUIRE_THROWS(reader.LoadImage(4));

        std::shared_ptr<JFJochReaderImage> reader_image;
        for (int i = 0; i < 4; i++) {
            REQUIRE_NOTHROW(reader_image = reader.LoadImage(i));

            REQUIRE(reader_image);
            CHECK(reader_image->Image()[0] == SATURATED_PXL_VALUE);
            CHECK(reader_image->Image()[1] == ERROR_PXL_VALUE);
            CHECK(reader_image->Image()[2] == image[2]);
            CHECK(reader_image->Image()[3] == image[3]);
            CHECK(reader_image->Image()[5678] == i);

            CHECK(dataset->profile_radius[i] == Catch::Approx(1.64));
            CHECK(dataset->indexing_result[i] == (i % 2 == 0));
            CHECK(dataset->bkg_estimate[i] == Catch::Approx(i * 345.6));
        }
    }
    remove("test15_master.h5");
    remove("test15_data_000001.h5");
    remove("test15_data_000002.h5");
    remove("test15_data_000003.h5");
    remove("test15_data_000004.h5");

// No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_DataU16", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test10").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(false)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<uint16_t> image(x.GetPixelsNum());
    image[0] = UINT16_MAX;
    image[1] = INT16_MAX;
    image[2] = 456;

    ScanResultGenerator generator(x);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            std::vector<SpotToSave> spots;
            image[5678] = i;

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.spots = spots;
            message.indexing_result = (i % 2 == 0);
            message.bkg_estimate = i * 345.6;
            message.number = i;

            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            generator.Add(message);
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test10_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 4);

        REQUIRE_THROWS(reader.LoadImage(4));

        std::shared_ptr<JFJochReaderImage> reader_image;
        for (int i = 0; i < 4; i++) {
            REQUIRE_NOTHROW(reader_image = reader.LoadImage(i));

            REQUIRE(reader_image);
            CHECK(reader_image->Image()[0] == SATURATED_PXL_VALUE);
            CHECK(reader_image->Image()[1] == INT16_MAX);
            CHECK(reader_image->Image()[2] == 456);
            CHECK(reader_image->Image()[5678] == i);
            CHECK(dataset->indexing_result[i] == (i % 2 == 0));
            CHECK(dataset->bkg_estimate[i] == Catch::Approx(i * 345.6));
        }
    }
    remove("test10_master.h5");
    remove("test10_data_000001.h5");
    remove("test10_data_000002.h5");
    remove("test10_data_000003.h5");
    remove("test10_data_000004.h5");

// No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_DataI32", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test11").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(32).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int32_t> image(x.GetPixelsNum());
    image[0] = INT32_MAX;
    image[1] = INT32_MIN;
    image[2] = 456;

    ScanResultGenerator generator(x);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            std::vector<SpotToSave> spots;
            image[5678] = i;

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.spots = spots;
            message.number = i;

            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            generator.Add(message);
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test11_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 4);

        REQUIRE_THROWS(reader.LoadImage(4));

        std::shared_ptr<JFJochReaderImage> reader_image;
        for (int i = 0; i < 4; i++) {
            REQUIRE_NOTHROW(reader_image = reader.LoadImage(i));

            REQUIRE(reader_image);
            CHECK(reader_image->Image()[0] == SATURATED_PXL_VALUE);
            CHECK(reader_image->Image()[1] == ERROR_PXL_VALUE);
            CHECK(reader_image->Image()[2] == 456);
            CHECK(reader_image->Image()[5678] == i);
        }
    }
    remove("test11_master.h5");
    remove("test11_data_000001.h5");
    remove("test11_data_000002.h5");
    remove("test11_data_000003.h5");
    remove("test11_data_000004.h5");

// No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_DataU32", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test12").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(32).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(false);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<uint32_t> image(x.GetPixelsNum());
    image[0] = UINT32_MAX;
    image[1] = static_cast<uint32_t>(INT32_MAX) + 50;
    image[2] = 456;
    image[3] = INT32_MAX;
    image[4] = INT32_MAX - 1;

    ScanResultGenerator generator(x);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            std::vector<SpotToSave> spots;
            image[5678] = i;

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.spots = spots;
            message.number = i;

            generator.Add(message);
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test12_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 4);

        REQUIRE_THROWS(reader.LoadImage(4));

        std::shared_ptr<JFJochReaderImage> reader_image;
        for (int i = 0; i < 4; i++) {
            REQUIRE_NOTHROW(reader_image = reader.LoadImage(i));

            REQUIRE(reader_image);
            CHECK(reader_image->Image()[0] == INT32_MAX);
            CHECK(reader_image->Image()[1] == INT32_MAX);
            CHECK(reader_image->Image()[2] == 456);
            CHECK(reader_image->Image()[3] == INT32_MAX);
            CHECK(reader_image->Image()[4] == INT32_MAX - 1);
            CHECK(reader_image->Image()[5678] == i);
        }
    }
    remove("test12_master.h5");
    remove("test12_data_000001.h5");
    remove("test12_data_000002.h5");
    remove("test12_data_000003.h5");
    remove("test12_data_000004.h5");

// No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_Summation", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test30").ImagesPerTrigger(3).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(3).SetFileWriterFormat(FileWriterFormat::NXmxVDS)
    .PixelSigned(true);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image_1(x.GetPixelsNum(),1);
    std::vector<int16_t> image_2(x.GetPixelsNum(),2);
    std::vector<int16_t> image_3(x.GetPixelsNum(),3);
    image_3[0] = INT16_MAX;
    image_2[1] = INT16_MIN;

    ScanResultGenerator generator(x);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        std::vector<SpotToSave> spots;

        DataMessage message{};
        message.spots = spots;

        message.image = CompressedImage(image_1, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 0;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        generator.Add(message);

        message.image = CompressedImage(image_2, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 1;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        generator.Add(message);

        message.image = CompressedImage(image_3, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 2;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        generator.Add(message);

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test30_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 3);

        std::shared_ptr<JFJochReaderImage> reader_image;

        REQUIRE_NOTHROW(reader_image = reader.LoadImage(0, 3));
        REQUIRE(reader_image);
        CHECK(reader_image->Image()[0] == SATURATED_PXL_VALUE);
        CHECK(reader_image->Image()[1] == ERROR_PXL_VALUE);
        CHECK(reader_image->Image()[2] == 1 + 2 +3);
        CHECK(reader_image->Image()[5678] == 1 + 2 +3);
        CHECK(reader_image->Image()[x.GetPixelsNum() - 1] == 1 + 2 +3);

        REQUIRE_THROWS(reader.LoadImage(1, 3));
    }
    remove("test30_master.h5");
    remove("test30_data_000001.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}


TEST_CASE("JFJochReader_Summation_5", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test31").ImagesPerTrigger(5).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(5).SetFileWriterFormat(FileWriterFormat::NXmxVDS)
            .PixelSigned(true);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image_1(x.GetPixelsNum(),1);
    std::vector<int16_t> image_2(x.GetPixelsNum(),2);
    std::vector<int16_t> image_3(x.GetPixelsNum(),3);
    std::vector<int16_t> image_4(x.GetPixelsNum(),4);
    std::vector<int16_t> image_5(x.GetPixelsNum(),5);
    image_3[0] = INT16_MAX;
    image_2[1] = INT16_MIN;

    ScanResultGenerator generator(x);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        std::vector<SpotToSave> spots;

        DataMessage message{};
        message.spots = spots;

        message.image = CompressedImage(image_1, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 0;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        generator.Add(message);

        message.image = CompressedImage(image_2, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 1;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        generator.Add(message);

        message.image = CompressedImage(image_3, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 2;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        generator.Add(message);

        message.image = CompressedImage(image_4, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 3;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        generator.Add(message);

        message.image = CompressedImage(image_5, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 4;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        generator.Add(message);

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test31_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 5);

        std::shared_ptr<JFJochReaderImage> reader_image;

        REQUIRE_NOTHROW(reader_image = reader.LoadImage(0, 5));
        REQUIRE(reader_image);
        CHECK(reader_image->Image()[0] == SATURATED_PXL_VALUE);
        CHECK(reader_image->Image()[1] == ERROR_PXL_VALUE);
        CHECK(reader_image->Image()[2] == 1 + 2 + 3 + 4 + 5);
        CHECK(reader_image->Image()[5678] == 1 + 2 + 3 + 4 + 5);
        CHECK(reader_image->Image()[x.GetPixelsNum() - 1] == 1 + 2 + 3 + 4 + 5);

        REQUIRE_THROWS(reader.LoadImage(1, 6));
    }
    remove("test31_master.h5");
    remove("test31_data_000001.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_Azint", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test27").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(false);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    AzimuthalIntegrationSettings azint_settings;
    azint_settings.AzimuthalBinCount(4);
    x.ImportAzimuthalIntegrationSettings(azint_settings);
    // The high-q limit is unset, i.e. "as far as the detector reaches", so read the settings back from
    // the experiment, where that has been resolved against the geometry - that is what the bins are.
    azint_settings = x.GetAzimuthalIntegrationSettings();

    std::vector<uint16_t> image(x.GetPixelsNum());

    AzimuthalIntegrationMapping azint(x, PixelMask(x));
    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        start_message.az_int_bin_to_q = azint.GetBinToQ();
        start_message.az_int_bin_to_phi = azint.GetBinToPhi();
        start_message.az_int_q_bin_count = azint.GetQBinCount();
        start_message.az_int_phi_bin_count = azint.GetAzimuthalBinCount();

        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            std::vector<SpotToSave> spots;

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.spots = spots;
            message.number = i;
            message.az_int_profile = std::vector<float>(azint_settings.GetBinCount(), 57);

            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test27_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 4);

        std::shared_ptr<JFJochReaderImage> reader_image;

        REQUIRE_NOTHROW(reader_image = reader.LoadImage(0));
        REQUIRE(reader_image);
        CHECK(reader_image->Dataset().az_int_bin_to_q.size() == azint_settings.GetBinCount());
        CHECK(reader_image->Dataset().azimuthal_bins == azint_settings.GetAzimuthalBinCount());
        CHECK(reader_image->Dataset().q_bins == azint_settings.GetQBinCount());
        REQUIRE(reader_image->ImageData().az_int_profile.size() == azint_settings.GetBinCount());
        CHECK(reader_image->ImageData().az_int_profile[23] == 57);
        CHECK(reader_image->GetAzInt1D_BinToQ().size() == azint_settings.GetQBinCount());
        REQUIRE(reader_image->GetAzInt1D().size() == azint_settings.GetQBinCount());
        CHECK(reader_image->GetAzInt1D()[23] == 4 * 57);
    }
    remove("test27_master.h5");
    remove("test27_data_000001.h5");
    remove("test27_data_000002.h5");
    remove("test27_data_000003.h5");
    remove("test27_data_000004.h5");
// No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// Files written by 1.0.0 and earlier carry the azimuthal-integration pixel count per image,
// /entry/azint/image_count in each data file; such a file still opens and reads.
TEST_CASE("JFJochReader_Azint_OldPerImageCount", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test27_old_count").ImagesPerTrigger(2).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(2).SetFileWriterFormat(FileWriterFormat::NXmxLegacy).PixelSigned(false);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    AzimuthalIntegrationMapping azint(x, PixelMask(x));
    const hsize_t nbins = azint.GetBinNumber();
    std::vector<uint16_t> image(x.GetPixelsNum());

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        start_message.az_int_bin_to_q = azint.GetBinToQ();
        start_message.az_int_q_bin_count = azint.GetQBinCount();
        start_message.az_int_phi_bin_count = azint.GetAzimuthalBinCount();

        FileWriter file_set(start_message);
        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            message.az_int_profile = std::vector<float>(nbins, 57);
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }

    // The old layout, added by hand to the data file
    {
        const std::vector<uint64_t> count(x.GetImageNum() * nbins, 1000);
        const hsize_t dims[3] = {static_cast<hsize_t>(x.GetImageNum()), 1, nbins};
        hid_t file = H5Fopen("test27_old_count_data_000001.h5", H5F_ACC_RDWR, H5P_DEFAULT);
        REQUIRE(file >= 0);
        hid_t space = H5Screate_simple(3, dims, nullptr);
        hid_t dataset = H5Dcreate2(file, "/entry/azint/image_count", H5T_NATIVE_UINT64, space,
                                   H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        REQUIRE(H5Dwrite(dataset, H5T_NATIVE_UINT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, count.data()) >= 0);
        H5Dclose(dataset);
        H5Sclose(space);
        H5Fclose(file);
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test27_old_count_master.h5"));
        std::shared_ptr<JFJochReaderImage> reader_image;
        REQUIRE_NOTHROW(reader_image = reader.LoadImage(1));
        REQUIRE(reader_image);
        REQUIRE(reader_image->ImageData().az_int_profile.size() == nbins);
        CHECK(reader_image->ImageData().az_int_profile[0] == 57);
    }
    remove("test27_old_count_master.h5");
    remove("test27_old_count_data_000001.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// Log10 Q bins end to end: the Q axis in the CBOR start message and in the HDF5 file is the bins' own
// (non-uniform) centres, and reads back as written.
TEST_CASE("JFJochReader_Azint_Log10", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test27log").ImagesPerTrigger(2).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(2).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(false);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    AzimuthalIntegrationSettings azint_settings;
    azint_settings.QRange_recipA(0.01f, 2.0f).QBinning(QBinSpacing::Log10, std::nullopt, 50).AzimuthalBinCount(2);
    x.ImportAzimuthalIntegrationSettings(azint_settings);

    AzimuthalIntegrationMapping azint(x, PixelMask(x));
    const auto centres = azint.Settings().GetQBinCentres_recipA();
    REQUIRE(centres.size() == 50);
    std::vector<float> expected_q(100);
    for (int i = 0; i < 100; i++)
        expected_q[i] = static_cast<float>(centres[i % 50]);
    // Non-uniform: the last bin is far wider than the first.
    CHECK(centres[49] - centres[48] > 50 * (centres[1] - centres[0]));

    StartMessage start_message;
    x.FillMessage(start_message);
    start_message.az_int_bin_to_q = azint.GetBinToQ();
    start_message.az_int_bin_to_phi = azint.GetBinToPhi();
    start_message.az_int_q_bin_count = azint.GetQBinCount();
    start_message.az_int_phi_bin_count = azint.GetAzimuthalBinCount();
    REQUIRE(start_message.az_int_bin_to_q == expected_q);

    {
        std::vector<uint8_t> buffer(16 * 1024 * 1024);
        CBORStream2Serializer serializer(buffer.data(), buffer.size());
        serializer.SerializeSequenceStart(start_message);
        auto deserialized = CBORStream2Deserialize(buffer.data(), serializer.GetBufferSize());
        REQUIRE(deserialized->start_message);
        CHECK(deserialized->start_message->az_int_bin_to_q == expected_q);
        CHECK(deserialized->start_message->az_int_q_bin_count == 50);
    }

    RegisterHDF5Filter();
    {
        FileWriter file_set(start_message);
        std::vector<uint16_t> image(x.GetPixelsNum());
        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            message.az_int_profile = std::vector<float>(azint_settings.GetBinCount(), 57);
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test27log_master.h5"));
        std::shared_ptr<JFJochReaderImage> reader_image;
        REQUIRE_NOTHROW(reader_image = reader.LoadImage(0));
        CHECK(reader_image->Dataset().az_int_bin_to_q == expected_q);
        CHECK(reader_image->Dataset().q_bins == 50);
        const auto q_1d = reader_image->GetAzInt1D_BinToQ();
        REQUIRE(q_1d.size() == 50);
        for (int i = 0; i < 50; i++)
            CHECK(q_1d[i] == expected_q[i]);
    }
    remove("test27log_master.h5");
    remove("test27log_data_000001.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_NiggliClass", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test95").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxLegacy).PixelSigned(true)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum());

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        LatticeMessage lm{
            .centering = 'F',
            .niggli_class = 1,
            .crystal_system = gemmi::CrystalSystem::Cubic,
        };

        DataMessage message{};
        message.number = 0;
        message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.indexing_result = true;
        message.indexing_lattice = CrystalLattice(40, 50, 60, 90, 90, 90);
        message.lattice_type = lm;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));

        message.number = 1;
        message.indexing_result = false;
        message.indexing_lattice = std::nullopt;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));

        EndMessage end_message;
        end_message.max_image_number = 2;
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test95_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 2);

        std::shared_ptr<JFJochReaderImage> reader_image, reader_image_2;

        REQUIRE_NOTHROW(reader_image = reader.LoadImage(0));

        REQUIRE(reader_image);
        CHECK(reader_image->ImageData().indexing_result.value() == true);
        REQUIRE(reader_image->ImageData().indexing_lattice);
        REQUIRE(reader_image->ImageData().lattice_type);
        CHECK(reader_image->ImageData().lattice_type->centering == 'F');
        CHECK(reader_image->ImageData().lattice_type->niggli_class == 1);
        CHECK(reader_image->ImageData().lattice_type->crystal_system == gemmi::CrystalSystem::Cubic);

        REQUIRE_NOTHROW(reader_image_2 = reader.LoadImage(1));

        REQUIRE(reader_image_2);
        CHECK(!reader_image_2->ImageData().indexing_result.value());
        REQUIRE(!reader_image_2->ImageData().indexing_lattice);
        REQUIRE(!reader_image_2->ImageData().lattice_type);
    }
    remove("test95_master.h5");
    remove("test95_data_000001.h5");
    remove("test95_data_000002.h5");

    // No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_NiggliClass_VDS", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test95").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum());

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        LatticeMessage lm{
            .centering = 'F',
            .niggli_class = 1,
            .crystal_system = gemmi::CrystalSystem::Cubic,
        };

        DataMessage message_0{};
        message_0.number = 0;
        message_0.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message_0.indexing_result = true;
        message_0.indexing_lattice = CrystalLattice(40, 50, 60, 90, 90, 90);
        message_0.lattice_type = lm;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message_0));

        DataMessage message_1{};
        message_1.number = 1;
        message_1.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message_1.indexing_result = false;
        message_1.indexing_lattice = std::nullopt;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message_1));

        EndMessage end_message;
        end_message.max_image_number = 2;
        end_message.image_indexed = {true, false};

        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test95_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 2);
        // Written without a merge, as every file before imageMerged existed: no merge status, no error.
        CHECK(dataset->merge_result.empty());

        std::shared_ptr<JFJochReaderImage> reader_image, reader_image_2;

        REQUIRE_NOTHROW(reader_image = reader.LoadImage(0));

        REQUIRE(reader_image);
        REQUIRE(reader_image->ImageData().indexing_result.has_value());
        CHECK(reader_image->ImageData().indexing_result.value() == true);
        REQUIRE(reader_image->ImageData().indexing_lattice.has_value());
        REQUIRE(reader_image->ImageData().lattice_type.has_value());
        CHECK(reader_image->ImageData().lattice_type->centering == 'F');
        CHECK(reader_image->ImageData().lattice_type->niggli_class == 1);
        CHECK(reader_image->ImageData().lattice_type->crystal_system == gemmi::CrystalSystem::Cubic);

        REQUIRE_NOTHROW(reader_image_2 = reader.LoadImage(1));

        REQUIRE(reader_image_2);
        CHECK(!reader_image_2->ImageData().indexing_result.value());
        REQUIRE(!reader_image_2->ImageData().indexing_lattice);
        REQUIRE(!reader_image_2->ImageData().lattice_type);
    }
    remove("test95_master.h5");
    remove("test95_data_000001.h5");
    remove("test95_data_000002.h5");

    // No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}


TEST_CASE("JFJochReader_MissingEntries", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test96").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(10).SetFileWriterFormat(FileWriterFormat::NXmxLegacy).PixelSigned(true)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum());

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        DataMessage message{};
        message.number = 0;
        message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.indexing_result = true;
        message.indexing_lattice = CrystalLattice(40, 50, 60, 90, 90, 90);
        message.spot_count_indexed = 56;
        message.spot_count = 85;
        message.b_factor = 123.45;
        message.spots = {SpotToSave{.x = 10, .y=50, .intensity =  80}};
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));

        message.number = 1;
        message.indexing_result = false;
        message.indexing_lattice = std::nullopt;
        message.spot_count_indexed = std::nullopt;
        message.spot_count = 70;
        message.b_factor = std::nullopt;
        message.spots = {SpotToSave{.x = 10, .y=50, .intensity =  80}};
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));

        EndMessage end_message;
        end_message.max_image_number = 2;
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test96_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 2);

        REQUIRE(dataset->b_factor.size() == 2);
        REQUIRE(dataset->spot_count_indexed.size() == 2);

        CHECK(dataset->b_factor[0] == Catch::Approx(123.45));
        CHECK(std::isnan(dataset->b_factor[1]));
        CHECK(dataset->spot_count_indexed[0] == 56);
        CHECK(dataset->spot_count_indexed[1] == 0);

        std::shared_ptr<JFJochReaderImage> reader_image, reader_image_2;

        REQUIRE_NOTHROW(reader_image = reader.LoadImage(0));
        REQUIRE(reader_image);
        REQUIRE(reader_image->ImageData().b_factor.has_value());
        CHECK(reader_image->ImageData().b_factor.value() == Catch::Approx(123.45));
        REQUIRE(reader_image->ImageData().spot_count_indexed.has_value());
        CHECK(reader_image->ImageData().spot_count_indexed.value() == 56);

        REQUIRE_NOTHROW(reader_image_2 = reader.LoadImage(1));
        REQUIRE(reader_image_2);
        CHECK(reader_image_2->ImageData().spot_count_indexed.has_value());
        CHECK(reader_image_2->ImageData().spot_count_indexed.value() == 0);
    }
    remove("test96_master.h5");
    remove("test96_data_000001.h5");

    // No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_Spots_OldMasterFormat", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test40").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxLegacy).PixelSigned(true)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum());

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            std::vector<SpotToSave> spots;
            spots.push_back(SpotToSave{
                .x = 1, .y = 2, .intensity = 376,
                .h = 11, .k = -3, .l = -5,
                .dist_ewald_sphere = 0.1234f,
                .ice_ring = true,
                .indexed = true
            });
            spots.push_back(SpotToSave{
                .x = 7, .y = -3, .intensity = 0.156f,
                .ice_ring = false,
                .indexed = false,
            });
            image[5678] = i;

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.spots = spots;
            message.indexing_result = (i % 2 == 0);
            message.number = i;
            message.spot_count = 72 + i;
            message.spot_count_ice_rings = 45 + 2 * i;
            message.spot_count_low_res = 12 + 3 * i;
            message.spot_count_indexed = 15 + 4 * i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));

        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test40_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 4);
        CHECK(dataset->spot_count[1] == 72 + 1);
        CHECK(dataset->spot_count_ice_rings[2] == 45 + 2 * 2);
        CHECK(dataset->spot_count_low_res[3] == 12 + 3 * 3);
        CHECK(dataset->spot_count_indexed[0] == 15);

        REQUIRE_THROWS(reader.LoadImage(4));

        std::shared_ptr<JFJochReaderImage> reader_image;
        for (int i = 0; i < 4; i++) {
            REQUIRE_NOTHROW(reader_image = reader.LoadImage(i));

            REQUIRE(reader_image);
            CHECK(reader_image->ImageData().spot_count == 72 + i);
            CHECK(reader_image->ImageData().spot_count_ice_rings == 45 + 2 * i);
            CHECK(reader_image->ImageData().spot_count_low_res == 12 + 3 * i);
            CHECK(reader_image->ImageData().spot_count_indexed == 15 + 4 * i);
            REQUIRE(reader_image->ImageData().spots.size() == 2);
            CHECK(reader_image->ImageData().spots[0].x == 1);
            CHECK(reader_image->ImageData().spots[0].y == 2);
            CHECK(reader_image->ImageData().spots[0].intensity == 376);
            CHECK(reader_image->ImageData().spots[0].ice_ring == true);
            CHECK(reader_image->ImageData().spots[0].indexed == true);
            CHECK(reader_image->ImageData().spots[0].h == 11);
            CHECK(reader_image->ImageData().spots[0].k == -3);
            CHECK(reader_image->ImageData().spots[0].l == -5);
            CHECK(reader_image->ImageData().spots[0].dist_ewald_sphere == Catch::Approx(0.1234f));
            CHECK(reader_image->ImageData().spots[1].x == 7);
            CHECK(reader_image->ImageData().spots[1].y == -3);
            CHECK(reader_image->ImageData().spots[1].intensity == Catch::Approx(0.156f));
            CHECK(reader_image->ImageData().spots[1].ice_ring == false);
            CHECK(reader_image->ImageData().spots[1].indexed == false);
        }
    }
    remove("test40_master.h5");
    remove("test40_data_000001.h5");
    remove("test40_data_000002.h5");
    remove("test40_data_000003.h5");
    remove("test40_data_000004.h5");

// No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_Spots_VDS", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test41").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxLegacy).PixelSigned(true)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum());

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            std::vector<SpotToSave> spots;
            spots.push_back(SpotToSave{
                .x = 1, .y = 2, .intensity = 376,
                .h = 11, .k = -3, .l = -5,
                .dist_ewald_sphere = 0.1234f,
                .ice_ring = true,
                .indexed = true
            });
            spots.push_back(SpotToSave{
                .x = 7, .y = -3, .intensity = 0.156f,
                .ice_ring = false,
                .indexed = false,
            });
            image[5678] = i;

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.spots = spots;
            message.indexing_result = (i % 2 == 0);
            message.number = i;
            message.spot_count = 72 + i;
            message.spot_count_ice_rings = 45 + 2 * i;
            message.spot_count_low_res = 12 + 3 * i;
            message.spot_count_indexed = 15 + 4 * i;

            REQUIRE_NOTHROW(file_set.WriteHDF5(message));

        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test41_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 4);

        CHECK(dataset->spot_count[1] == 72 + 1);
        CHECK(dataset->spot_count_ice_rings[2] == 45 + 2 * 2);
        CHECK(dataset->spot_count_low_res[3] == 12 + 3 * 3);
        CHECK(dataset->spot_count_indexed[0] == 15);
        REQUIRE_THROWS(reader.LoadImage(4));

        std::shared_ptr<JFJochReaderImage> reader_image;
        for (int i = 0; i < 4; i++) {
            REQUIRE_NOTHROW(reader_image = reader.LoadImage(i));

            REQUIRE(reader_image);
            CHECK(reader_image->ImageData().spot_count == 72 + i);
            CHECK(reader_image->ImageData().spot_count_ice_rings == 45 + 2 * i);
            CHECK(reader_image->ImageData().spot_count_low_res == 12 + 3 * i);
            CHECK(reader_image->ImageData().spot_count_indexed == 15 + 4 * i);

            REQUIRE(reader_image->ImageData().spots.size() == 2);
            CHECK(reader_image->ImageData().spots[0].x == 1);
            CHECK(reader_image->ImageData().spots[0].y == 2);
            CHECK(reader_image->ImageData().spots[0].intensity == 376);
            CHECK(reader_image->ImageData().spots[0].ice_ring == true);
            CHECK(reader_image->ImageData().spots[0].indexed == true);
            CHECK(reader_image->ImageData().spots[0].h == 11);
            CHECK(reader_image->ImageData().spots[0].k == -3);
            CHECK(reader_image->ImageData().spots[0].l == -5);
            CHECK(reader_image->ImageData().spots[0].dist_ewald_sphere == Catch::Approx(0.1234f));
            CHECK(reader_image->ImageData().spots[1].x == 7);
            CHECK(reader_image->ImageData().spots[1].y == -3);
            CHECK(reader_image->ImageData().spots[1].intensity == Catch::Approx(0.156f));
            CHECK(reader_image->ImageData().spots[1].ice_ring == false);
            CHECK(reader_image->ImageData().spots[1].indexed == false);
        }
    }
    remove("test41_master.h5");
    remove("test41_data_000001.h5");
    remove("test41_data_000002.h5");
    remove("test41_data_000003.h5");
    remove("test41_data_000004.h5");

// No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// The source told by the wavelength or the stated probe, and the counts per particle by the energy of one count
TEST_CASE("JFJochReader_ElectronSource", "[HDF5][Full]") {
    const bool electrons = GENERATE(true, false);
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test_electron").ImagesPerTrigger(0).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(750);
    if (electrons)
        x.IncidentEnergy_keV(200.0f).ElectronSource(true).JungfrauConversionFactor_keV(1.0f);
    else
        x.IncidentEnergy_keV(12.4f);
    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        EndMessage end_message;
        end_message.max_image_number = 0;
        NXmx master(start_message);
        master.Finalize(end_message);
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_electron_master.h5"));
        const auto &experiment = reader.GetDataset()->experiment;
        CHECK(experiment.IsElectronSource() == electrons);
        CHECK(experiment.GetIncidentEnergy_keV() == Catch::Approx(x.GetIncidentEnergy_keV()));
        CHECK(experiment.GetWavelength_A() == Catch::Approx(x.GetWavelength_A()));
        CHECK(RugnuxJungfrauGain(experiment) == Catch::Approx(electrons ? 200.0f : 1.0f));
    }
    // A stated probe goes before the wavelength
    {
        const hid_t file = H5Fopen("test_electron_master.h5", H5F_ACC_RDWR, H5P_DEFAULT);
        REQUIRE(file >= 0);
        const std::string probe = electrons ? "x-ray" : "electron";
        const hid_t scalar = H5Screate(H5S_SCALAR);
        const hid_t str_type = H5Tcopy(H5T_C_S1);
        H5Tset_size(str_type, probe.size());
        const hid_t ds = H5Dcreate2(file, "/entry/source/probe", str_type, scalar, H5P_DEFAULT, H5P_DEFAULT,
                                    H5P_DEFAULT);
        REQUIRE(H5Dwrite(ds, str_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, probe.data()) >= 0);
        H5Dclose(ds);
        H5Tclose(str_type);
        H5Sclose(scalar);
        H5Fclose(file);
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_electron_master.h5"));
        const auto &experiment = reader.GetDataset()->experiment;
        CHECK(experiment.IsElectronSource() == !electrons);
        CHECK(experiment.GetWavelength_A() == Catch::Approx(x.GetWavelength_A()));
    }
    remove("test_electron_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

static void WriteScalar(hid_t file, const std::string &path, double value) {
    H5E_BEGIN_TRY {
        H5Ldelete(file, path.c_str(), H5P_DEFAULT);
    } H5E_END_TRY;
    const hid_t space = H5Screate(H5S_SCALAR);
    const hid_t ds = H5Dcreate2(file, path.c_str(), H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    REQUIRE(H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &value) >= 0);
    H5Dclose(ds);
    H5Sclose(space);
}

// The read-back (time, angle) pairs of a microscope stage, as its software writes them: a table of strings
static void WriteStageRecord(hid_t file, const std::vector<std::pair<double, double>> &record) {
    std::vector<std::string> text;
    for (const auto &[t, angle]: record) {
        text.push_back(fmt::format("{:10.6f}", t));
        text.push_back(fmt::format("{:8.3f}", angle));
    }
    std::vector<const char *> ptr;
    for (const auto &s: text)
        ptr.push_back(s.c_str());
    const hsize_t dims[2] = {record.size(), 2};
    const hid_t space = H5Screate_simple(2, dims, nullptr);
    const hid_t str_type = H5Tcopy(H5T_C_S1);
    H5Tset_size(str_type, H5T_VARIABLE);
    const hid_t ds = H5Dcreate2(file, "/entry/instrument/stage/stage_tx_record", str_type, space, H5P_DEFAULT,
                                H5P_DEFAULT, H5P_DEFAULT);
    REQUIRE(H5Dwrite(ds, str_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, ptr.data()) >= 0);
    H5Dclose(ds);
    H5Tclose(str_type);
    H5Sclose(space);
}

// The stage group a transmission electron microscope's software writes beside the detector in place of an
// NXmx sample chain: each combination of the fields its files carry.
TEST_CASE("JFJochReader_MicroscopeStageTilt", "[HDF5][Full]") {
    enum class Stage {Turned, Recorded, RecordedWrongFrameTime, Backwards, NoAxis, NotTurned, None, NXmxAxis};
    const auto stage = GENERATE(Stage::Turned, Stage::Recorded, Stage::RecordedWrongFrameTime, Stage::Backwards,
                                Stage::NoAxis, Stage::NotTurned, Stage::None, Stage::NXmxAxis);

    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test_stage_tilt").ImagesPerTrigger(5).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(750)
            .IncidentEnergy_keV(200.0f).ElectronSource(true).JungfrauConversionFactor_keV(1.0f)
            .PixelSigned(false).BitDepthImage(16);
    if (stage == Stage::NXmxAxis)
        x.Goniometer(GoniometerAxis("omega", 10, 0.2f, Coord(1, 0, 0), {}));
    RegisterHDF5Filter();

    std::vector<uint16_t> image(x.GetPixelsNum(), 0);
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);
        DataMessage message{};
        for (int i = 0; i < 5; i++) {
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = 5;
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    if (stage != Stage::None) {
        const hid_t file = H5Fopen("test_stage_tilt_master.h5", H5F_ACC_RDWR, H5P_DEFAULT);
        REQUIRE(file >= 0);
        H5Gclose(H5Gcreate2(file, "/entry/instrument/stage", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
        // A 0.05 s frame; a file rewritten by the microscope's software can state 4x that
        WriteScalar(file, "/entry/instrument/detector/frame_time", (stage == Stage::RecordedWrongFrameTime) ? 0.2 : 0.05);
        WriteScalar(file, "/entry/instrument/stage/velocity_data_collection", 2.0);
        WriteScalar(file, "/entry/instrument/stage/stage_tx_start", (stage == Stage::Backwards) ? -59.5 : -60.0);
        WriteScalar(file, "/entry/instrument/stage/stage_tx_end", (stage == Stage::Backwards) ? -60.0
                                               : (stage == Stage::NotTurned) ? -60.0 : -59.5);
        if (stage != Stage::NoAxis) {
            // XDS's ROTATION_AXIS
            const double axis[3] = {0.9063, -0.4226, 0.0};
            const hsize_t three = 3;
            const hid_t space = H5Screate_simple(1, &three, nullptr);
            const hid_t ds = H5Dcreate2(file, "/entry/instrument/stage/stage_tx_axis", H5T_NATIVE_DOUBLE, space,
                                        H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            REQUIRE(H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, axis) >= 0);
            H5Dclose(ds);
            H5Sclose(space);
        }
        // Read back at 2.02 deg/s on the line -60.05 deg + 2.02 deg/s * t
        if (stage == Stage::Recorded || stage == Stage::RecordedWrongFrameTime)
            WriteStageRecord(file, {{0.0, -60.05}, {0.1, -59.848}, {0.2, -59.646}, {0.3, -59.444}});
        H5Fclose(file);
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_stage_tilt_master.h5"));
        const auto gonio = reader.GetDataset()->experiment.GetGoniometer();
        CHECK(reader.GetDataset()->rotation_axis_unstated == (stage == Stage::NoAxis));
        switch (stage) {
            case Stage::NoAxis:
                // A turn with no axis: a sweep whose axis the rotation first pass decides, started in the
                // detector plane
                REQUIRE(gonio.has_value());
                CHECK(gonio->GetName() == "stage_tx");
                CHECK(gonio->GetIncrement_deg() == Catch::Approx(0.1f));
                CHECK(gonio->GetAxis().z == 0.0f);
                break;
            case Stage::NotTurned:
            case Stage::None:
                CHECK(!gonio.has_value());
                break;
            case Stage::NXmxAxis:
                REQUIRE(gonio.has_value());
                CHECK(gonio->GetName() == "omega");
                CHECK(gonio->GetIncrement_deg() == Catch::Approx(0.2f));
                break;
            default:
                REQUIRE(gonio.has_value());
                CHECK(gonio->GetName() == "stage_tx");
                const float sign = (stage == Stage::Backwards) ? -1.0f : 1.0f;
                CHECK(gonio->GetAxis().x == Catch::Approx(-0.9063f * sign).margin(1e-4));
                CHECK(gonio->GetAxis().y == Catch::Approx(0.4226f * sign).margin(1e-4));
                CHECK(gonio->GetAxis().z == Catch::Approx(0.0f).margin(1e-6));
                if (stage == Stage::Recorded) {
                    CHECK(gonio->GetStart_deg() == Catch::Approx(-60.05f));
                    CHECK(gonio->GetIncrement_deg() == Catch::Approx(0.101f));
                } else {
                    // From the start and end angles: 0.5 deg over 5 images
                    // A backwards sweep from -59.5 deg is a forward one about the opposite axis from +59.5
                    CHECK(gonio->GetStart_deg() == Catch::Approx((stage == Stage::Backwards) ? 59.5f : -60.0f));
                    CHECK(gonio->GetIncrement_deg() == Catch::Approx(0.1f));
                }
                break;
        }
    }
    remove("test_stage_tilt_master.h5");
    remove("test_stage_tilt_data_000001.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_InstrumentMetadata_Sample_RingCurrent", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    // Set identifying names and ring current (mA in API; writer stores A)
    x.FilePrefix("test_meta").ImagesPerTrigger(0).OverwriteExistingFiles(true);

    InstrumentMetadata metadata;
    metadata.InstrumentName("PXI").SourceName("SLS");
    x.ImportInstrumentMetadata(metadata).SampleName("test_sample").RingCurrent_mA(399.5); // 0.3995 A
    x.TotalFlux(1e7).AttenuatorTransmission(0.56);
    x.DetectIceRings(false);

    // Minimal other required fields
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
     .IncidentEnergy_keV(WVL_1A_IN_KEV)
     .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));

    // also set fluorescence spectrum
    x.FluorescenceSpectrum(XrayFluorescenceSpectrum({1.0f, 2.0f, 3.0f}, {5.0f, 7.0f, 6.0f}));

    RegisterHDF5Filter();

    {
        StartMessage start_message;
        x.FillMessage(start_message);

        EndMessage end_message;
        end_message.max_image_number = 0;

        std::unique_ptr<NXmx> master = std::make_unique<NXmx>(start_message);
        master->Finalize(end_message);
        master.reset();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_meta_master.h5"));
        auto dataset = reader.GetDataset();

        auto meta = dataset->experiment.GetInstrumentMetadata();
        CHECK(meta.GetInstrumentName() == "PXI");
        CHECK(meta.GetSourceName() == "SLS");

        CHECK(dataset->experiment.GetAttenuatorTransmission() == Catch::Approx(0.56));
        CHECK(dataset->experiment.GetTotalFlux() == Catch::Approx(1e7));

        // Sample name
        CHECK(dataset->experiment.GetSampleName() == "test_sample");

        // Ring current read back in mA; allow small fp tolerance
        CHECK(dataset->experiment.GetRingCurrent_mA().has_value());
        CHECK(dataset->experiment.GetRingCurrent_mA().value() == Catch::Approx(399.5));

        CHECK(!dataset->experiment.IsDetectIceRings());
        // Fluorescence spectrum presence and values
        REQUIRE(!dataset->experiment.GetFluorescenceSpectrum().empty());
        const auto& fl = dataset->experiment.GetFluorescenceSpectrum();
        CHECK(fl.GetEnergy_eV().size() == 3);
        CHECK(fl.GetData().size() == 3);
        CHECK(fl.GetEnergy_eV()[0] == Catch::Approx(1.0f));
        CHECK(fl.GetData()[1] == Catch::Approx(7.0f));
    }

    remove("test_meta_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_NXmxIntegrated", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test_reader_integrated").ImagesPerTrigger(3).OverwriteExistingFiles(true);
    x.BitDepthImage(16).PixelSigned(false).SetFileWriterFormat(FileWriterFormat::NXmxIntegrated);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));

    AzimuthalIntegrationSettings azint_settings;
    azint_settings.AzimuthalBinCount(4);
    x.ImportAzimuthalIntegrationSettings(azint_settings);
    // The high-q limit is unset, i.e. "as far as the detector reaches", so read the settings back from
    // the experiment, where that has been resolved against the geometry - that is what the bins are.
    azint_settings = x.GetAzimuthalIntegrationSettings();

    std::vector<uint16_t> image(x.GetPixelsNum(), 0);
    image[0] = UINT16_MAX;
    image[1] = 123;
    image[5678] = 321;

    AzimuthalIntegrationMapping azint(x, PixelMask(x));
    RegisterHDF5Filter();

    {
        StartMessage start_message;
        x.FillMessage(start_message);
        start_message.az_int_bin_to_q = azint.GetBinToQ();
        start_message.az_int_bin_to_phi = azint.GetBinToPhi();
        start_message.az_int_q_bin_count = azint.GetQBinCount();
        start_message.az_int_phi_bin_count = azint.GetAzimuthalBinCount();

        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            image[5678] = 321 + i;
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            message.image_collection_efficiency = 0.9f + 0.01f * i;
            message.az_int_profile = std::vector<float>(azint_settings.GetBinCount(), static_cast<float>(50 + i));

            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_reader_integrated_master.h5"));
        auto dataset = reader.GetDataset();

        CHECK(dataset->experiment.GetImageNum() == 3);
        REQUIRE(dataset->efficiency.size() == 3);
        CHECK(dataset->efficiency[0] == Catch::Approx(0.90f));
        CHECK(dataset->efficiency[1] == Catch::Approx(0.91f));
        CHECK(dataset->efficiency[2] == Catch::Approx(0.92f));

        CHECK(dataset->az_int_bin_to_q.size() == azint_settings.GetBinCount());
        CHECK(dataset->azimuthal_bins == azint_settings.GetAzimuthalBinCount());
        CHECK(dataset->q_bins == azint_settings.GetQBinCount());

        std::shared_ptr<JFJochReaderImage> reader_image;
        REQUIRE_NOTHROW(reader_image = reader.LoadImage(1));
        REQUIRE(reader_image);

        CHECK(reader_image->Image()[0] == SATURATED_PXL_VALUE);
        CHECK(reader_image->Image()[1] == 123);
        CHECK(reader_image->Image()[5678] == 322);

        REQUIRE(reader_image->ImageData().image_collection_efficiency.has_value());
        CHECK(reader_image->ImageData().image_collection_efficiency.value() == Catch::Approx(0.91f));

        REQUIRE(reader_image->ImageData().az_int_profile.size() == azint_settings.GetBinCount());
        CHECK(reader_image->ImageData().az_int_profile[0] == Catch::Approx(51.0f));
        CHECK(reader_image->ImageData().az_int_profile[23] == Catch::Approx(51.0f));
    }
    remove("test_reader_integrated_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_GetRawImage_NXmxLegacy", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test_read_raw_image").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(2).SetFileWriterFormat(FileWriterFormat::NXmxLegacy).PixelSigned(true)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW);
    x.Compression(CompressionAlgorithm::BSHUF_ZSTD);

    std::vector<int16_t> image(x.GetPixelsNum());
    for (int i = 0; i < image.size(); i++)
        image[i] = static_cast<int16_t>((i * 7 + 33) % UINT16_MAX);

    RegisterHDF5Filter();
    JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_ZSTD);
    auto compressed_image = compressor.Compress(image);
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(compressed_image, x.GetXPixelsNum(), x.GetYPixelsNum(),
                                            CompressedImageMode::Int16, CompressionAlgorithm::BSHUF_ZSTD);
            message.number = i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_read_raw_image_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 4);

        std::shared_ptr<JFJochReaderRawImage> reader_image;
        for (int i = 0; i < 4; i++) {
            REQUIRE_NOTHROW(reader_image = reader.GetRawImage(i));

            CHECK(reader_image->image.GetMode() == CompressedImageMode::Int16);
            CHECK(reader_image->image.GetCompressionAlgorithm() == CompressionAlgorithm::BSHUF_ZSTD);
            CHECK(reader_image->image.GetWidth() == x.GetXPixelsNum());
            CHECK(reader_image->image.GetHeight() == x.GetYPixelsNum());
            CHECK(reader_image->image.GetCompressedSize() == compressed_image.size());
            CHECK(reader_image->image.GetCompressed() == reader_image->image_buffer.data());
            REQUIRE(reader_image->image_buffer.size() == compressed_image.size());
            CHECK(memcmp(reader_image->image_buffer.data(), compressed_image.data(), compressed_image.size()) == 0);
        }
    }
    remove("test_read_raw_image_master.h5");
    remove("test_read_raw_image_data_000001.h5");
    remove("test_read_raw_image_data_000002.h5");
// No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// GetRawImage takes the chunk address under the HDF5 lock, then reads the bytes outside it, so this
// is the one path where several workers are inside the reader at once - which is how rugnux uses it.
// The per-image cases above are all single-threaded and would not notice the file being pulled from
// under a read, nor a cache entry racing its own creation.
TEST_CASE("JFJochReader_GetRawImage_Concurrent", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test_raw_concurrent").ImagesPerTrigger(16).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(4).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true);
    x.Compression(CompressionAlgorithm::BSHUF_ZSTD);

    std::vector<int16_t> image(x.GetPixelsNum());
    for (size_t i = 0; i < image.size(); i++)
        image[i] = static_cast<int16_t>((i * 11 + 5) % UINT16_MAX);

    RegisterHDF5Filter();
    JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_ZSTD);
    const auto compressed_image = compressor.Compress(image);
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);
        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(compressed_image, x.GetXPixelsNum(), x.GetYPixelsNum(),
                                            CompressedImageMode::Int16, CompressionAlgorithm::BSHUF_ZSTD);
            message.number = i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_raw_concurrent_master.h5"));

        std::vector<std::future<bool>> workers;
        workers.reserve(8);
        for (int w = 0; w < 8; w++) {
            workers.push_back(std::async(std::launch::async, [&reader, &compressed_image, &x]() {
                for (int i = 0; i < x.GetImageNum(); i++) {
                    auto raw = reader.GetRawImage(i);
                    if (raw->image_buffer.size() != compressed_image.size())
                        return false;
                    if (memcmp(raw->image_buffer.data(), compressed_image.data(),
                               compressed_image.size()) != 0)
                        return false;
                }
                return true;
            }));
        }
        for (auto &worker: workers)
            CHECK(worker.get());
    }
    remove("test_raw_concurrent_master.h5");
    for (int f = 1; f <= 4; f++)
        remove(("test_raw_concurrent_data_00000" + std::to_string(f) + ".h5").c_str());
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_GetRawImage_VDS", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test_read_raw_image").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(2).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW);
    x.Compression(CompressionAlgorithm::BSHUF_ZSTD);

    std::vector<int16_t> image(x.GetPixelsNum());
    for (int i = 0; i < image.size(); i++)
        image[i] = static_cast<int16_t>((i * 7 + 33) % UINT16_MAX);

    RegisterHDF5Filter();
    JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_ZSTD);
    auto compressed_image = compressor.Compress(image);
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(compressed_image, x.GetXPixelsNum(), x.GetYPixelsNum(),
                                            CompressedImageMode::Int16, CompressionAlgorithm::BSHUF_ZSTD);
            message.number = i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_read_raw_image_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 4);

        std::shared_ptr<JFJochReaderRawImage> reader_image;
        for (int i = 0; i < 4; i++) {
            REQUIRE_NOTHROW(reader_image = reader.GetRawImage(i));

            CHECK(reader_image->image.GetMode() == CompressedImageMode::Int16);
            CHECK(reader_image->image.GetCompressionAlgorithm() == CompressionAlgorithm::BSHUF_ZSTD);
            CHECK(reader_image->image.GetWidth() == x.GetXPixelsNum());
            CHECK(reader_image->image.GetHeight() == x.GetYPixelsNum());
            CHECK(reader_image->image.GetCompressedSize() == compressed_image.size());
            CHECK(reader_image->image.GetCompressed() == reader_image->image_buffer.data());
            REQUIRE(reader_image->image_buffer.size() == compressed_image.size());
            CHECK(memcmp(reader_image->image_buffer.data(), compressed_image.data(), compressed_image.size()) == 0);
        }
    }
    remove("test_read_raw_image_master.h5");
    remove("test_read_raw_image_data_000001.h5");
    remove("test_read_raw_image_data_000002.h5");
// No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A data file missing from the archive is a gap of its images: the master still opens, the images of the
// other data files are all read, and the missing ones come back as nothing to read.
TEST_CASE("JFJochReader_GetRawImage_VDS_MissingDataFile", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test_vds_hole").ImagesPerTrigger(6).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(2).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true);
    x.Compression(CompressionAlgorithm::BSHUF_ZSTD);

    std::vector<int16_t> image(x.GetPixelsNum(), 5);
    RegisterHDF5Filter();
    JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_ZSTD);
    auto compressed_image = compressor.Compress(image);
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);
        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(compressed_image, x.GetXPixelsNum(), x.GetYPixelsNum(),
                                            CompressedImageMode::Int16, CompressionAlgorithm::BSHUF_ZSTD);
            message.number = i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    remove("test_vds_hole_data_000002.h5");
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_vds_hole_master.h5"));
        REQUIRE(reader.GetNumberOfImages() == 6);
        for (int i = 0; i < 6; i++) {
            std::shared_ptr<JFJochReaderRawImage> raw;
            REQUIRE_NOTHROW(raw = reader.GetRawImage(i));
            CHECK((raw != nullptr) == (i != 2 && i != 3));
        }
    }
    remove("test_vds_hole_master.h5");
    remove("test_vds_hole_data_000001.h5");
    remove("test_vds_hole_data_000003.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_VDS_AllDataFilesMissing", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test_vds_nodata").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(2).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true);
    x.Compression(CompressionAlgorithm::BSHUF_ZSTD);

    std::vector<int16_t> image(x.GetPixelsNum(), 5);
    RegisterHDF5Filter();
    JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_ZSTD);
    auto compressed_image = compressor.Compress(image);
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);
        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(compressed_image, x.GetXPixelsNum(), x.GetYPixelsNum(),
                                            CompressedImageMode::Int16, CompressionAlgorithm::BSHUF_ZSTD);
            message.number = i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    remove("test_vds_nodata_data_000001.h5");
    remove("test_vds_nodata_data_000002.h5");
    {
        // The master still reads, but there is no image to take the pixel format from: an error, not a hang.
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_vds_nodata_master.h5"));
        CHECK_THROWS_AS(reader.GetStoredPixelFormat(), JFJochException);
    }
    remove("test_vds_nodata_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_GetRawImage_Integrated", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("test_read_raw_image").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(2).SetFileWriterFormat(FileWriterFormat::NXmxIntegrated).PixelSigned(true)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW);
    x.Compression(CompressionAlgorithm::BSHUF_ZSTD);

    std::vector<int16_t> image(x.GetPixelsNum());
    for (int i = 0; i < image.size(); i++)
        image[i] = static_cast<int16_t>((i * 7 + 33) % UINT16_MAX);

    RegisterHDF5Filter();
    JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_ZSTD);
    auto compressed_image = compressor.Compress(image);
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(compressed_image, x.GetXPixelsNum(), x.GetYPixelsNum(),
                                            CompressedImageMode::Int16, CompressionAlgorithm::BSHUF_ZSTD);
            message.number = i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_read_raw_image_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == 4);

        std::shared_ptr<JFJochReaderRawImage> reader_image;
        for (int i = 0; i < 4; i++) {
            REQUIRE_NOTHROW(reader_image = reader.GetRawImage(i));

            CHECK(reader_image->image.GetMode() == CompressedImageMode::Int16);
            CHECK(reader_image->image.GetCompressionAlgorithm() == CompressionAlgorithm::BSHUF_ZSTD);
            CHECK(reader_image->image.GetWidth() == x.GetXPixelsNum());
            CHECK(reader_image->image.GetHeight() == x.GetYPixelsNum());
            CHECK(reader_image->image.GetCompressedSize() == compressed_image.size());
            CHECK(reader_image->image.GetCompressed() == reader_image->image_buffer.data());
            REQUIRE(reader_image->image_buffer.size() == compressed_image.size());
            CHECK(memcmp(reader_image->image_buffer.data(), compressed_image.data(), compressed_image.size()) == 0);
        }
    }
    remove("test_read_raw_image_master.h5");
// No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_HDF5DataSource_Integrated", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("source_integrated").ImagesPerTrigger(5).OverwriteExistingFiles(true);
    x.BitDepthImage(16).SetFileWriterFormat(FileWriterFormat::NXmxIntegrated).PixelSigned(true);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 17);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter writer(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            image[5678] = static_cast<int16_t>(100 + i);

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            REQUIRE_NOTHROW(writer.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("source_integrated_master.h5"));

        auto source = reader.GetHDF5DataSource(1, 3);
        REQUIRE(source.size() == 1);

        CHECK(source[0].filename == "source_integrated_master.h5");
        CHECK(source[0].dataset == "/entry/data/data");
        CHECK(source[0].source_first_image == 1);
        CHECK(source[0].virtual_first_image == 0);
        CHECK(source[0].image_count == 3);
    }

    remove("source_integrated_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_HDF5DataSource_VDS", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("source_vds_mapping").ImagesPerTrigger(5).ImagesPerFile(2).OverwriteExistingFiles(true);
    x.BitDepthImage(16).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 21);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter writer(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            image[5678] = static_cast<int16_t>(200 + i);

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            REQUIRE_NOTHROW(writer.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("source_vds_mapping_master.h5"));

        // Range crosses file boundary:
        // global images 1,2,3 map to:
        // data_000001 image 1
        // data_000002 images 0,1
        auto source = reader.GetHDF5DataSource(1, 3);
        REQUIRE(source.size() == 2);

        CHECK(source[0].filename == "source_vds_mapping_data_000001.h5");
        CHECK(source[0].dataset == "/entry/data/data");
        CHECK(source[0].source_first_image == 1);
        CHECK(source[0].virtual_first_image == 0);
        CHECK(source[0].image_count == 1);

        CHECK(source[1].filename == "source_vds_mapping_data_000002.h5");
        CHECK(source[1].dataset == "/entry/data/data");
        CHECK(source[1].source_first_image == 0);
        CHECK(source[1].virtual_first_image == 1);
        CHECK(source[1].image_count == 2);
    }

    remove("source_vds_mapping_master.h5");
    remove("source_vds_mapping_data_000001.h5");
    remove("source_vds_mapping_data_000002.h5");
    remove("source_vds_mapping_data_000003.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_HDF5DataSource_Legacy", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("source_legacy_mapping").ImagesPerTrigger(5).ImagesPerFile(2).OverwriteExistingFiles(true);
    x.BitDepthImage(16).SetFileWriterFormat(FileWriterFormat::NXmxLegacy).PixelSigned(true);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 31);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter writer(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            image[5678] = static_cast<int16_t>(300 + i);

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            REQUIRE_NOTHROW(writer.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("source_legacy_mapping_master.h5"));

        auto source = reader.GetHDF5DataSource(1, 3);
        REQUIRE(source.size() == 2);

        CHECK(source[0].filename == "source_legacy_mapping_data_000001.h5");
        CHECK(source[0].dataset == "/entry/data/data");
        CHECK(source[0].source_first_image == 1);
        CHECK(source[0].virtual_first_image == 0);
        CHECK(source[0].image_count == 1);

        CHECK(source[1].filename == "source_legacy_mapping_data_000002.h5");
        CHECK(source[1].dataset == "/entry/data/data");
        CHECK(source[1].source_first_image == 0);
        CHECK(source[1].virtual_first_image == 1);
        CHECK(source[1].image_count == 2);
    }

    remove("source_legacy_mapping_master.h5");
    remove("source_legacy_mapping_data_000001.h5");
    remove("source_legacy_mapping_data_000002.h5");
    remove("source_legacy_mapping_data_000003.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_ProcessingHDF5_FromVDS_MapsToDataFiles", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("proc_source_vds").ImagesPerTrigger(5).ImagesPerFile(2).OverwriteExistingFiles(true);
    x.BitDepthImage(16).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 51);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter writer(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            image[5678] = static_cast<int16_t>(500 + i);

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            REQUIRE_NOTHROW(writer.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    std::vector<HDF5DataSourceMessage> source_data;
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("proc_source_vds_master.h5"));
        source_data = reader.GetHDF5DataSource(1, 3);

        REQUIRE(source_data.size() == 2);
        CHECK(source_data[0].filename == "proc_source_vds_data_000001.h5");
        CHECK(source_data[1].filename == "proc_source_vds_data_000002.h5");
    }

    {
        DiffractionExperiment proc_x = x;
        proc_x.FilePrefix("proc_from_vds")
              .ImagesPerTrigger(3)
              .SetFileWriterFormat(FileWriterFormat::NXmxIntegrated)
              .OverwriteExistingFiles(true);

        StartMessage start_message;
        proc_x.FillMessage(start_message);
        start_message.number_of_images = 3;
        start_message.images_per_file = 3;
        start_message.write_images = false;
        start_message.write_master_file = true;
        start_message.hdf5_source_data = source_data;

        FileWriter writer(start_message);

        for (int i = 0; i < 3; i++) {
            DataMessage message{};
            message.number = i;
            message.original_number = i + 1;
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.spot_count = 200 + i;
            REQUIRE_NOTHROW(writer.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = 3;
        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    {
        HDF5ReadOnlyFile file("proc_from_vds_master.h5");
        HDF5DataSet data(file, "/entry/data/data");
        HDF5Dcpl dcpl(data);

        REQUIRE(dcpl.GetLayout() == HDF5DataSetLayout::VIRTUAL);

        auto mappings = dcpl.GetVirtualMappings();
        REQUIRE(mappings.size() == 2);

        CHECK(mappings[0].filename == "proc_source_vds_data_000001.h5");
        CHECK(mappings[1].filename == "proc_source_vds_data_000002.h5");
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("proc_from_vds_master.h5"));

        auto img0 = reader.LoadImage(0);
        REQUIRE(img0);
        CHECK(img0->Image()[5678] == 501);

        auto img2 = reader.LoadImage(2);
        REQUIRE(img2);
        CHECK(img2->Image()[5678] == 503);
    }

    remove("proc_source_vds_master.h5");
    remove("proc_source_vds_data_000001.h5");
    remove("proc_source_vds_data_000002.h5");
    remove("proc_source_vds_data_000003.h5");
    remove("proc_from_vds_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// rugnux --stride N processes every Nth image, so image i of the _process.h5 IS source image
// start + i*N. The mapping used to be built without the stride, linking the first N images instead,
// which put each frame's picture next to a different frame's analysis. Read the pixels back through
// the written VDS rather than only inspecting the mapping: that is what a user opening the file sees.
TEST_CASE("JFJochReader_ProcessingHDF5_Strided_LinksTheProcessedImages", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("proc_stride_src").ImagesPerTrigger(10).ImagesPerFile(2).OverwriteExistingFiles(true);
    x.BitDepthImage(16).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 51);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter writer(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            image[5678] = static_cast<int16_t>(500 + i);   // per-image tag: which source frame is this?

            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            REQUIRE_NOTHROW(writer.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    // start 1, 3 images, stride 3 -> source images 1, 4, 7. Two images per data file, so those sit in
    // data_000001 (holds 0,1), data_000003 (holds 4,5) and data_000004 (holds 6,7).
    std::vector<HDF5DataSourceMessage> source_data;
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("proc_stride_src_master.h5"));
        source_data = reader.GetHDF5DataSource(1, 3, 3);

        // Non-adjacent source images cannot be merged into one run, so one mapping per image.
        REQUIRE(source_data.size() == 3);

        CHECK(source_data[0].filename == "proc_stride_src_data_000001.h5");
        CHECK(source_data[0].source_first_image == 1);
        CHECK(source_data[0].virtual_first_image == 0);
        CHECK(source_data[0].image_count == 1);

        CHECK(source_data[1].filename == "proc_stride_src_data_000003.h5");
        CHECK(source_data[1].source_first_image == 0);
        CHECK(source_data[1].virtual_first_image == 1);
        CHECK(source_data[1].image_count == 1);

        CHECK(source_data[2].filename == "proc_stride_src_data_000004.h5");
        CHECK(source_data[2].source_first_image == 1);
        CHECK(source_data[2].virtual_first_image == 2);
        CHECK(source_data[2].image_count == 1);
    }

    {
        DiffractionExperiment proc_x = x;
        proc_x.FilePrefix("proc_from_stride")
              .ImagesPerTrigger(3)
              .SetFileWriterFormat(FileWriterFormat::NXmxIntegrated)
              .OverwriteExistingFiles(true);

        StartMessage start_message;
        proc_x.FillMessage(start_message);
        start_message.number_of_images = 3;
        start_message.images_per_file = 3;
        start_message.write_images = false;
        start_message.write_master_file = true;
        start_message.hdf5_source_data = source_data;

        FileWriter writer(start_message);

        for (int i = 0; i < 3; i++) {
            DataMessage message{};
            message.number = i;
            message.original_number = 1 + i * 3;
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.spot_count = 200 + i;
            REQUIRE_NOTHROW(writer.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = 3;
        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("proc_from_stride_master.h5"));

        // The whole point: frame i of the process file carries source frame 1 + 3i, not 1 + i.
        auto img0 = reader.LoadImage(0);
        REQUIRE(img0);
        CHECK(img0->Image()[5678] == 501);

        auto img1 = reader.LoadImage(1);
        REQUIRE(img1);
        CHECK(img1->Image()[5678] == 504);

        auto img2 = reader.LoadImage(2);
        REQUIRE(img2);
        CHECK(img2->Image()[5678] == 507);
    }

    remove("proc_stride_src_master.h5");
    for (int i = 1; i <= 5; i++)
        remove(("proc_stride_src_data_00000" + std::to_string(i) + ".h5").c_str());
    remove("proc_from_stride_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// One reflection with a distinct value in EVERY field that is meant to survive a write/read cycle,
// keyed on the image and the reflection index so no two are alike and a field read back from the
// wrong place shows up. Fractional image_number on purpose: a 3D-integrated reflection has one, and
// it is the field the offline --scale path silently lost when it was not read back.
static Reflection MakeTestReflection(int i, int j) {
    const auto f = static_cast<float>(i * 10 + j);
    return Reflection{
        .h = static_cast<int16_t>(10 + i + 30 * j),
        .k = static_cast<int16_t>(20 + j),
        .l = static_cast<int16_t>(30 + j),
        .observed = j == 0,
        .clipped = j == 1,
        .overloaded = i == 3,
        .image_number = static_cast<float>(i) + 0.25f * static_cast<float>(j + 1),
        .delta_phi_deg = 0.1f + 0.01f * f,
        .predicted_x = 100.0f + f,
        .predicted_y = 200.0f + f,
        .observed_x = 100.5f + f,
        .observed_y = 200.5f + f,
        .d = 1.5f + 0.1f * f,
        .I = 1000.0f + f,
        .bkg = 10.0f + f,
        .sigma = 2.0f + 0.5f * f,
        .dist_ewald = -1.5e-3f + 1e-4f * f,
        .prescaling_corr = 1.0f + 0.125f * f,
        .qe_corr = 1.0f / (1.0f + 0.01f * f),   // always in (0, 1], as the correction itself is
        .flight_corr = 1.0f + 0.02f * f,           // always >= 1, as the correction itself is
        .partiality = 0.5f + 0.01f * f,
        .zeta = 0.01f + 0.001f * f,
        .image_scale_corr = 1.0f + 0.25f * f,
    };
}

// Every field of the round trip, against the reflection that was written, bit for bit: --mode scale merges
// what is read back, and reproduces the merge of the run that wrote it only if every field comes back as it
// was. Deliberately NOT checked: on_ice_ring, recomputed from the resolution by whoever scales (see the
// ice-ring handling in Rugnux and in the --scale path).
static void CheckReflectionRoundTrip(const Reflection &got, int i, int j) {
    INFO("image " << i << " reflection " << j);
    const Reflection want = MakeTestReflection(i, j);
    CHECK(got.h == want.h);
    CHECK(got.k == want.k);
    CHECK(got.l == want.l);
    CHECK(got.image_number == want.image_number);
    CHECK(got.delta_phi_deg == want.delta_phi_deg);
    CHECK(got.predicted_x == want.predicted_x);
    CHECK(got.predicted_y == want.predicted_y);
    CHECK(got.observed_x == want.observed_x);
    CHECK(got.observed_y == want.observed_y);
    CHECK(got.d == want.d);
    CHECK(got.I == want.I);
    CHECK(got.bkg == want.bkg);
    CHECK(got.sigma == want.sigma);
    CHECK(got.dist_ewald == want.dist_ewald);
    CHECK(got.prescaling_corr == want.prescaling_corr);   // stored as 1/prescaling_corr, inverted again on read
    CHECK(got.qe_corr == want.qe_corr);                   // likewise stored as its reciprocal
    CHECK(got.flight_corr == want.flight_corr);           // likewise
    CHECK(got.partiality == want.partiality);
    CHECK(got.zeta == want.zeta);
    CHECK(got.image_scale_corr == want.image_scale_corr);
    CHECK(got.observed == want.observed);
    CHECK(got.clipped == want.clipped);
    CHECK(got.overloaded == want.overloaded);
}

TEST_CASE("JFJochReader_ReadReflections_VDS", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("read_reflections_vds")
     .ImagesPerTrigger(4)
     .ImagesPerFile(1)
     .OverwriteExistingFiles(true)
     .BitDepthImage(16)
     .PixelSigned(true)
     .SetFileWriterFormat(FileWriterFormat::NXmxVDS)
     .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW)
     .Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 0);

    RegisterHDF5Filter();

    {
        StartMessage start_message;
        x.FillMessage(start_message);

        FileWriter writer(start_message);
        ScanResultGenerator scan_result(x);

        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;

            if (i == 1 || i == 3) {
                message.integrated_reflections = 2;
                message.reflections = {MakeTestReflection(i, 0), MakeTestReflection(i, 1)};

                message.mosaicity_deg = i*0.15f;
                message.indexing_lattice = CrystalLattice({100,0,0}, {0,50,0}, {0,0,30});
            }

            REQUIRE_NOTHROW(writer.WriteHDF5(message));
            scan_result.Add(message);
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        scan_result.FillEndMessage(end_message);

        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_reflections_vds_master.h5"));

        auto reflections = reader.ReadReflections();

        REQUIRE(reflections.size() == 4);

        CHECK(reflections[0].reflections.empty());

        REQUIRE(reflections[1].reflections.size() == 2);
        CheckReflectionRoundTrip(reflections[1].reflections[0], 1, 0);
        CheckReflectionRoundTrip(reflections[1].reflections[1], 1, 1);
        CHECK(reflections[1].mosaicity_deg == Catch::Approx(0.15f));
        CHECK(reflections[1].latt.CalcVolume() == Catch::Approx(100*50*30));

        CHECK(reflections[2].reflections.empty());

        REQUIRE(reflections[3].reflections.size() == 2);
        CheckReflectionRoundTrip(reflections[3].reflections[0], 3, 0);
        CheckReflectionRoundTrip(reflections[3].reflections[1], 3, 1);
        CHECK(reflections[3].mosaicity_deg == Catch::Approx(0.45f));
        CHECK(reflections[3].latt.Vec0().x == Catch::Approx(100.0f));
        CHECK(reflections[3].latt.Vec1().y == Catch::Approx(50.0f));
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_reflections_vds_master.h5"));

        auto reflections = reader.ReadReflections(1, 3);

        REQUIRE(reflections.size() == 3);

        REQUIRE(reflections[0].reflections.size() == 2); // original image 1
        CheckReflectionRoundTrip(reflections[0].reflections[0], 1, 0);

        CHECK(reflections[1].reflections.empty());       // original image 2

        REQUIRE(reflections[2].reflections.size() == 2); // original image 3
        CheckReflectionRoundTrip(reflections[2].reflections[0], 3, 0);
    }

    remove("read_reflections_vds_master.h5");
    remove("read_reflections_vds_data_000001.h5");
    remove("read_reflections_vds_data_000002.h5");
    remove("read_reflections_vds_data_000003.h5");
    remove("read_reflections_vds_data_000004.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A self-contained file keeps its reflections as one table (docs/HDF5.md); the images are written out of order
// here, so an image's rows are found through the index, not by position. Read whole, read as a still's store,
// read for a range and read per image (the viewer's path), every field comes back as it was written.
TEST_CASE("JFJochReader_ReadReflections_Table", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("read_reflections_table")
     .ImagesPerTrigger(5)
     .OverwriteExistingFiles(true)
     .BitDepthImage(16)
     .PixelSigned(true)
     .SetFileWriterFormat(FileWriterFormat::NXmxIntegrated)
     .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW)
     .Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 0);

    RegisterHDF5Filter();

    {
        StartMessage start_message;
        x.FillMessage(start_message);

        FileWriter writer(start_message);
        ScanResultGenerator scan_result(x);

        for (int i : {0, 3, 2, 1, 4}) {
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;

            if (i == 1 || i == 3) {
                message.integrated_reflections = 2;
                message.reflections = {MakeTestReflection(i, 0), MakeTestReflection(i, 1)};
                message.mosaicity_deg = i * 0.15f;
                message.indexing_lattice = CrystalLattice({100,0,0}, {0,50,0}, {0,0,30});
            }
            // Image 3 refined a beam centre of its own.
            if (i == 3) {
                message.beam_corr_x = 0.5f;
                message.beam_corr_y = -0.25f;
            }

            REQUIRE_NOTHROW(writer.WriteHDF5(message));
            scan_result.Add(message);
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        scan_result.FillEndMessage(end_message);

        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_reflections_table_master.h5"));

        auto reflections = reader.ReadReflections();
        REQUIRE(reflections.size() == 5);
        for (int i : {0, 2, 4})
            CHECK(reflections[i].Empty());
        for (int i : {1, 3}) {
            REQUIRE(reflections[i].reflections.size() == 2);
            CHECK(reflections[i].stills.empty());
            CheckReflectionRoundTrip(reflections[i].reflections[0], i, 0);
            CheckReflectionRoundTrip(reflections[i].reflections[1], i, 1);
            CHECK(reflections[i].mosaicity_deg == Catch::Approx(i * 0.15f));
            CHECK(reflections[i].latt.CalcVolume() == Catch::Approx(100 * 50 * 30));
        }
        // Each image at the beam centre it was integrated at: the run's, less the image's own correction.
        CHECK(reflections[1].geom.GetBeamX_pxl() == x.GetBeamX_pxl());
        CHECK(reflections[1].geom.GetBeamY_pxl() == x.GetBeamY_pxl());
        CHECK(reflections[3].geom.GetBeamX_pxl() == x.GetBeamX_pxl() - 0.5f);
        CHECK(reflections[3].geom.GetBeamY_pxl() == x.GetBeamY_pxl() + 0.25f);

        // A still's store is what packing the full reflections gives.
        auto stills = reader.ReadReflections(0, {}, true);
        REQUIRE(stills.size() == 5);
        for (int i : {1, 3}) {
            CHECK(stills[i].reflections.empty());
            REQUIRE(stills[i].stills.size() == 2);
            for (int j : {0, 1}) {
                const StillReflection want = Pack(MakeTestReflection(i, j));
                const StillReflection &got = stills[i].stills[j];
                CHECK(got.h == want.h);
                CHECK(got.k == want.k);
                CHECK(got.l == want.l);
                CHECK(got.overloaded == want.overloaded);
                CHECK(got.image_number == want.image_number);
                CHECK(got.d == want.d);
                CHECK(got.I == want.I);
                CHECK(got.sigma == want.sigma);
                CHECK(got.var_bkg == want.var_bkg);
                CHECK(got.dist_ewald == want.dist_ewald);
                CHECK(got.corr == want.corr);
                CHECK(got.partiality == want.partiality);
                CHECK(got.image_scale_corr == want.image_scale_corr);
            }
        }

        auto range = reader.ReadReflections(2, 3);
        REQUIRE(range.size() == 2);
        CHECK(range[0].Empty());
        REQUIRE(range[1].reflections.size() == 2);
        CheckReflectionRoundTrip(range[1].reflections[1], 3, 1);

        auto reader_image = reader.LoadImage(3);
        REQUIRE(reader_image);
        REQUIRE(reader_image->ImageData().reflections.size() == 2);
        CheckReflectionRoundTrip(reader_image->ImageData().reflections[0], 3, 0);
        CheckReflectionRoundTrip(reader_image->ImageData().reflections[1], 3, 1);
        reader_image = reader.LoadImage(2);
        REQUIRE(reader_image);
        CHECK(reader_image->ImageData().reflections.empty());
    }

    remove("read_reflections_table_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// The reflections of image i in the multi-file tests below: (i % 3) + 1 of them on the images that have any.
static int MultiFileReflectionCount(int i) {
    return (i == 0 || i == 3) ? 0 : (i % 3) + 1;
}

// A multi-file run (images_per_file 3, 7 images, 3 data files), the images arriving out of order.
static void WriteMultiFileReflections(const std::string &prefix, FileWriterFormat format) {
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix(prefix)
     .ImagesPerTrigger(7)
     .ImagesPerFile(3)
     .OverwriteExistingFiles(true)
     .BitDepthImage(16)
     .PixelSigned(true)
     .SetFileWriterFormat(format)
     .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW)
     .Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 0);
    StartMessage start_message;
    x.FillMessage(start_message);

    FileWriter writer(start_message);
    ScanResultGenerator scan_result(x);

    for (int i : {2, 0, 5, 1, 6, 4, 3}) {
        DataMessage message{};
        message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = i;
        const int n = MultiFileReflectionCount(i);
        if (n > 0) {
            message.integrated_reflections = n;
            for (int j = 0; j < n; j++)
                message.reflections.push_back(MakeTestReflection(i, j));
            message.mosaicity_deg = i * 0.15f;
            message.indexing_lattice = CrystalLattice({100,0,0}, {0,50,0}, {0,0,30});
        }
        REQUIRE_NOTHROW(writer.WriteHDF5(message));
        scan_result.Add(message);
    }

    EndMessage end_message;
    end_message.max_image_number = x.GetImageNum();
    scan_result.FillEndMessage(end_message);
    writer.WriteHDF5(end_message);
    writer.Finalize();
}

static void RemoveMultiFileReflections(const std::string &prefix) {
    remove((prefix + "_master.h5").c_str());
    for (int f = 1; f <= 3; f++)
        remove(fmt::format("{}_data_{:06d}.h5", prefix, f).c_str());
}

// Every image's reflections, read as rugnux and the viewer read them, against what was written.
static void CheckMultiFileReflections(const std::string &master) {
    JFJochHDF5Reader reader;
    REQUIRE_NOTHROW(reader.ReadFile(master));

    auto reflections = reader.ReadReflections();
    REQUIRE(reflections.size() == 7);
    for (int i = 0; i < 7; i++) {
        REQUIRE(reflections[i].reflections.size() == MultiFileReflectionCount(i));
        for (int j = 0; j < MultiFileReflectionCount(i); j++)
            CheckReflectionRoundTrip(reflections[i].reflections[j], i, j);
        if (MultiFileReflectionCount(i) > 0)
            CHECK(reflections[i].mosaicity_deg == Catch::Approx(i * 0.15f));
    }

    auto stills = reader.ReadReflections(0, {}, true);
    REQUIRE(stills.size() == 7);
    for (int i = 0; i < 7; i++) {
        REQUIRE(stills[i].stills.size() == MultiFileReflectionCount(i));
        for (int j = 0; j < MultiFileReflectionCount(i); j++) {
            CHECK(stills[i].stills[j].h == Pack(MakeTestReflection(i, j)).h);
            CHECK(stills[i].stills[j].I == Pack(MakeTestReflection(i, j)).I);
        }
    }

    auto range = reader.ReadReflections(2, 5);
    REQUIRE(range.size() == 4);
    for (int i = 2; i <= 5; i++) {
        REQUIRE(range[i - 2].reflections.size() == MultiFileReflectionCount(i));
        for (int j = 0; j < MultiFileReflectionCount(i); j++)
            CheckReflectionRoundTrip(range[i - 2].reflections[j], i, j);
    }

    for (int i : {4, 3}) {
        auto reader_image = reader.LoadImage(i);
        REQUIRE(reader_image);
        REQUIRE(reader_image->ImageData().reflections.size() == MultiFileReflectionCount(i));
        for (int j = 0; j < MultiFileReflectionCount(i); j++)
            CheckReflectionRoundTrip(reader_image->ImageData().reflections[j], i, j);
    }
}

// The data files of a multi-file run keep their reflections as one table, indexed by the image's number in
// the file, and a view of it as the per-image groups of the older layout (virtual datasets over the table in
// the same file), which the master of NXmxVDS links to. Read three ways: by the reader (the tables), the
// per-image groups in the data file, and the same groups through the master's external links.
TEST_CASE("JFJochReader_ReadReflections_DataFileTable", "[HDF5][Full]") {
    const auto format = GENERATE(FileWriterFormat::NXmxVDS, FileWriterFormat::NXmxLegacy);
    const std::string prefix = "read_reflections_datafile_table";
    RegisterHDF5Filter();

    WriteMultiFileReflections(prefix, format);
    CheckMultiFileReflections(prefix + "_master.h5");

    {
        // Data file 2 holds images 3, 4, 5: as its images 0, 1, 2.
        HDF5ReadOnlyFile data_file(prefix + "_data_000002.h5");
        REQUIRE(data_file.Exists("/entry/reflections/image_reflection_count"));
        const auto count = data_file.ReadVector<uint32_t>("/entry/reflections/image_reflection_count");
        const auto offset = data_file.ReadVector<uint64_t>("/entry/reflections/image_reflection_offset");
        REQUIRE(count.size() == 3);
        CHECK(count[0] == 0);
        CHECK(count[1] == MultiFileReflectionCount(4));
        CHECK(count[2] == MultiFileReflectionCount(5));
        // Image 5 arrived before image 4, so its rows come first.
        CHECK(offset[2] == 0);
        CHECK(offset[1] == count[2]);
        CHECK(!data_file.Exists("/entry/reflections/image_000000"));

        std::unique_ptr<HDF5ReadOnlyFile> master;
        if (format == FileWriterFormat::NXmxVDS)
            master = std::make_unique<HDF5ReadOnlyFile>(prefix + "_master.h5");

        for (int local : {1, 2}) {
            const auto group = fmt::format("/entry/reflections/image_{:06d}", local);
            const auto master_group = fmt::format("/entry/reflections/image_{:06d}", 3 + local);
            ReflectionColumns columns;
            columns.ForEach([&](const std::string &name, auto &v) {
                using T = typename std::decay_t<decltype(v)>::value_type;
                INFO(name << " of image " << 3 + local);
                const auto table = data_file.ReadVector<T>("/entry/reflections/" + name, {offset[local]}, {count[local]});
                CHECK(data_file.ReadVector<T>(group + "/" + name) == table);
                if (master)
                    CHECK(master->ReadVector<T>(master_group + "/" + name) == table);
            });
            CHECK(data_file.ReadVector<int32_t>(group + "/h").at(0) == MakeTestReflection(3 + local, 0).h);
        }
    }

    RemoveMultiFileReflections(prefix);
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// Turns /entry/reflections of a data file into the layout written before the table: real per-image datasets,
// no table and no index.
static void ToPerImageLayout(const std::string &path) {
    std::vector<uint32_t> count;
    {
        HDF5ReadOnlyFile f(path);
        count = f.ReadVector<uint32_t>("/entry/reflections/image_reflection_count");
    }
    const hid_t file = H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
    REQUIRE(file >= 0);
    for (size_t image = 0; image < count.size(); image++) {
        if (count[image] == 0)
            continue;
        const std::string group = fmt::format("/entry/reflections/image_{:06d}", image);
        ReflectionColumns columns;
        columns.ForEach([&](const std::string &column, auto &) {
            const std::string dataset_name = group + "/" + column;
            const hid_t dataset = H5Dopen2(file, dataset_name.c_str(), H5P_DEFAULT);
            const hid_t type = H5Dget_type(dataset);
            const hid_t space = H5Dget_space(dataset);
            std::vector<uint8_t> buffer(H5Sget_simple_extent_npoints(space) * H5Tget_size(type));
            REQUIRE(H5Dread(dataset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, buffer.data()) >= 0);
            H5Dclose(dataset);
            REQUIRE(H5Ldelete(file, dataset_name.c_str(), H5P_DEFAULT) >= 0);
            const hid_t copy = H5Dcreate2(file, dataset_name.c_str(), type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            REQUIRE(H5Dwrite(copy, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, buffer.data()) >= 0);
            H5Dclose(copy);
            H5Sclose(space);
            H5Tclose(type);
        });
    }
    ReflectionColumns columns;
    columns.ForEach([&](const std::string &column, auto &) {
        REQUIRE(H5Ldelete(file, ("/entry/reflections/" + column).c_str(), H5P_DEFAULT) >= 0);
    });
    for (const char *index : {"/entry/reflections/image_reflection_offset", "/entry/reflections/image_reflection_count"})
        REQUIRE(H5Ldelete(file, index, H5P_DEFAULT) >= 0);
    H5Fclose(file);
}

// A multi-file run written before the data files kept a table - per-image groups only - still reads.
TEST_CASE("JFJochReader_ReadReflections_DataFilePerImageGroups", "[HDF5][Full]") {
    const auto format = GENERATE(FileWriterFormat::NXmxVDS, FileWriterFormat::NXmxLegacy);
    const std::string prefix = "read_reflections_datafile_groups";
    RegisterHDF5Filter();

    WriteMultiFileReflections(prefix, format);
    for (int f = 1; f <= 3; f++)
        ToPerImageLayout(fmt::format("{}_data_{:06d}.h5", prefix, f));
    {
        HDF5ReadOnlyFile data_file(prefix + "_data_000002.h5");
        REQUIRE(!data_file.Exists("/entry/reflections/image_reflection_count"));
        REQUIRE(!data_file.Exists("/entry/reflections/h"));
        REQUIRE(data_file.Exists("/entry/reflections/image_000002/h"));
    }
    CheckMultiFileReflections(prefix + "_master.h5");

    RemoveMultiFileReflections(prefix);
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// The per-image reflections and lattices are written in the setting the images were indexed in, but
// the space group - and with it the conventional setting the cell beside them is in - is only settled
// after the merge, so the two can differ by an integral change of basis. /entry/MX/reindexMatrix
// carries it, and the reader applies it, so what comes out is in the cell's setting. A file without
// the dataset (every file written before it existed) is read as the identity, which is what the
// round-trip tests above check.
TEST_CASE("JFJochReader_ReadReflections_Reindex", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("read_reflections_reindex")
     .ImagesPerTrigger(2)
     .ImagesPerFile(1)
     .OverwriteExistingFiles(true)
     .BitDepthImage(16)
     .PixelSigned(true)
     .SetFileWriterFormat(FileWriterFormat::NXmxVDS)
     .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW)
     .Compression(CompressionAlgorithm::NO_COMPRESSION);

    // hkl_cell = M . hkl_written, det 2 - the size of step a primitive-to-centred re-seat takes.
    const std::array<int32_t, 9> M = {1, 1, 0,
                                      0, 1, 1,
                                      1, 0, 1};

    std::vector<int16_t> image(x.GetPixelsNum(), 0);

    RegisterHDF5Filter();

    {
        StartMessage start_message;
        x.FillMessage(start_message);

        FileWriter writer(start_message);
        ScanResultGenerator scan_result(x);

        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;

            if (i == 1) {
                message.integrated_reflections = 2;
                message.reflections = {MakeTestReflection(i, 0), MakeTestReflection(i, 1)};
                message.indexing_result = true;
                message.indexing_lattice = CrystalLattice({100,0,0}, {0,50,0}, {0,0,30});
            }

            REQUIRE_NOTHROW(writer.WriteHDF5(message));
            scan_result.Add(message);
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        end_message.reindex_matrix = M;
        scan_result.FillEndMessage(end_message);

        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    // hkl and the lattice come back in the cell's setting; every other field is untouched.
    const auto check = [&](const Reflection &got, int j) {
        const Reflection want = MakeTestReflection(1, j);
        INFO("reflection " << j);
        CHECK(got.h == M[0] * want.h + M[1] * want.k + M[2] * want.l);
        CHECK(got.k == M[3] * want.h + M[4] * want.k + M[5] * want.l);
        CHECK(got.l == M[6] * want.h + M[7] * want.k + M[8] * want.l);
        CHECK(got.I == Catch::Approx(want.I));
        CHECK(got.d == Catch::Approx(want.d));
        CHECK(got.image_number == Catch::Approx(want.image_number));
    };

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_reflections_reindex_master.h5"));

        REQUIRE(reader.GetDataset()->reindex_matrix.has_value());
        CHECK(reader.GetDataset()->reindex_matrix.value() == M);

        auto reflections = reader.ReadReflections();
        REQUIRE(reflections.size() == 2);
        REQUIRE(reflections[1].reflections.size() == 2);
        check(reflections[1].reflections[0], 0);
        check(reflections[1].reflections[1], 1);

        // latt = M . latt_written, row by row: (100,0,0)+(0,50,0), (0,50,0)+(0,0,30), (100,0,0)+(0,0,30).
        CHECK(reflections[1].latt.Vec0().x == Catch::Approx(100.0f));
        CHECK(reflections[1].latt.Vec0().y == Catch::Approx(50.0f));
        CHECK(reflections[1].latt.Vec1().y == Catch::Approx(50.0f));
        CHECK(reflections[1].latt.Vec1().z == Catch::Approx(30.0f));
        CHECK(reflections[1].latt.Vec2().x == Catch::Approx(100.0f));
        CHECK(reflections[1].latt.Vec2().z == Catch::Approx(30.0f));
        CHECK(reflections[1].latt.CalcVolume() == Catch::Approx(2.0 * 100 * 50 * 30));

        // The per-image message path (the viewer's) is re-seated the same way.
        auto reader_image = reader.LoadImage(1);
        REQUIRE(reader_image);
        REQUIRE(reader_image->ImageData().reflections.size() == 2);
        check(reader_image->ImageData().reflections[0], 0);
        REQUIRE(reader_image->ImageData().indexing_lattice);
        CHECK(reader_image->ImageData().indexing_lattice->CalcVolume()
              == Catch::Approx(2.0 * 100 * 50 * 30));

        // As written (--mode scale on a rotation sweep): the setting the images were integrated in.
        auto written = reader.ReadReflections(0, {}, false, nullptr, true);
        REQUIRE(written[1].reflections.size() == 2);
        CHECK(written[1].reflections[1].h == MakeTestReflection(1, 1).h);
        CHECK(written[1].reflections[1].k == MakeTestReflection(1, 1).k);
        CHECK(written[1].reflections[1].l == MakeTestReflection(1, 1).l);
        CHECK(written[1].latt.CalcVolume() == Catch::Approx(100.0 * 50 * 30));
    }

    remove("read_reflections_reindex_master.h5");
    remove("read_reflections_reindex_data_000001.h5");
    remove("read_reflections_reindex_data_000002.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A stills run's rocking curve (the one its partialities were computed from) goes to the master file and
// comes back whole, so --mode scale merges with it instead of measuring another; a file without it reads
// back without one.
TEST_CASE("JFJochReader_StillsRunWidth", "[HDF5][Full]") {
    for (const bool with_width: {true, false}) {
        DiffractionExperiment x(DetJF(1));
        x.FilePrefix("read_stills_run_width")
         .ImagesPerTrigger(1)
         .ImagesPerFile(1)
         .OverwriteExistingFiles(true)
         .BitDepthImage(16)
         .PixelSigned(true)
         .SetFileWriterFormat(FileWriterFormat::NXmxVDS)
         .Compression(CompressionAlgorithm::NO_COMPRESSION);

        const StillsRunWidth w{.gamma0 = 1.25e-4, .gamma_e = 6.1e-4, .bandwidth_sigma = 1.7e-3,
                               .radial_scale = 1.0 + 3.3e-4,
                               .table_dstar = {0.1, 0.25, 0.4}, .table_s = {1.1e-4, 1.4e-4, 2.2e-4}};
        RegisterHDF5Filter();
        {
            StartMessage start_message;
            x.FillMessage(start_message);
            FileWriter writer(start_message);
            std::vector<int16_t> image(x.GetPixelsNum(), 0);
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = 0;
            REQUIRE_NOTHROW(writer.WriteHDF5(message));
            EndMessage end_message;
            end_message.max_image_number = 1;
            if (with_width) {
                end_message.stills_run_width = w;
                end_message.stills_given_cell = UnitCell{.a = 79.1f, .b = 79.1f, .c = 38.1f,
                                                         .alpha = 90.0f, .beta = 90.0f, .gamma = 90.0f};
            }
            writer.WriteHDF5(end_message);
            writer.Finalize();
        }
        {
            JFJochHDF5Reader reader;
            REQUIRE_NOTHROW(reader.ReadFile("read_stills_run_width_master.h5"));
            const auto &got = reader.GetDataset()->stills_run_width;
            REQUIRE(got.has_value() == with_width);
            if (with_width) {
                CHECK(got->gamma0 == w.gamma0);
                CHECK(got->gamma_e == w.gamma_e);
                CHECK(got->bandwidth_sigma == w.bandwidth_sigma);
                CHECK(got->radial_scale == w.radial_scale);
                CHECK(got->table_dstar == w.table_dstar);
                CHECK(got->table_s == w.table_s);
                REQUIRE(reader.GetDataset()->stills_given_cell.has_value());
                CHECK(reader.GetDataset()->stills_given_cell->c == 38.1f);
            } else
                CHECK_FALSE(reader.GetDataset()->stills_given_cell.has_value());
        }
        remove("read_stills_run_width_master.h5");
        remove("read_stills_run_width_data_000001.h5");
    }
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A rotation run's lattice goes to the master file and comes back (the spindle analysis of --mode scale reads it)
TEST_CASE("JFJochReader_RotationLattice", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("read_rotation_lattice")
     .ImagesPerTrigger(1)
     .ImagesPerFile(1)
     .OverwriteExistingFiles(true)
     .BitDepthImage(16)
     .PixelSigned(true)
     .SetFileWriterFormat(FileWriterFormat::NXmxVDS)
     .Compression(CompressionAlgorithm::NO_COMPRESSION);
    const std::vector<float> lattice = {40.0f, 1.0f, 0.0f, -2.0f, 50.0f, 0.5f, 0.0f, 3.0f, 60.0f};
    const std::vector<float> integrated = {60.0f, 3.0f, 0.0f, 40.0f, 1.0f, 0.0f, -2.0f, 50.0f, 0.5f};
    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter writer(start_message);
        std::vector<int16_t> image(x.GetPixelsNum(), 0);
        DataMessage message{};
        message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 0;
        REQUIRE_NOTHROW(writer.WriteHDF5(message));
        EndMessage end_message;
        end_message.max_image_number = 1;
        end_message.rotation_lattice = CrystalLattice(lattice);
        end_message.integration_lattice = CrystalLattice(integrated);
        end_message.integration_lattice_type = LatticeMessage{.centering = 'C', .niggli_class = 10,
                                                              .crystal_system = gemmi::CrystalSystem::Monoclinic};
        writer.WriteHDF5(end_message);
        writer.Finalize();
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_rotation_lattice_master.h5"));
        REQUIRE(reader.GetDataset()->rotation_lattice.has_value());
        CHECK(reader.GetDataset()->rotation_lattice->GetVector() == lattice);
        REQUIRE(reader.GetDataset()->integration_lattice.has_value());
        CHECK(reader.GetDataset()->integration_lattice->GetVector() == integrated);
        REQUIRE(reader.GetDataset()->integration_lattice_type.has_value());
        CHECK(reader.GetDataset()->integration_lattice_type->centering == 'C');
        CHECK(reader.GetDataset()->integration_lattice_type->crystal_system == gemmi::CrystalSystem::Monoclinic);
    }
    remove("read_rotation_lattice_master.h5");
    remove("read_rotation_lattice_data_000001.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_SampleTemperatureUnits", "[HDF5][Full]") {
    // The writer states K; a file stating Celsius is converted, one in an unknown unit is not read.
    for (const auto &[units, expected] : std::vector<std::pair<std::string, std::optional<float>>>{
             {"K", 100.0f}, {"degC", 373.15f}, {"F", std::nullopt}}) {
        INFO(units);
        DiffractionExperiment x(DetJF(1));
        x.FilePrefix("read_sample_temperature")
         .ImagesPerTrigger(1)
         .ImagesPerFile(1)
         .OverwriteExistingFiles(true)
         .BitDepthImage(16)
         .PixelSigned(true)
         .SetFileWriterFormat(FileWriterFormat::NXmxVDS)
         .Compression(CompressionAlgorithm::NO_COMPRESSION);
        x.SampleTemperature_K(100.0f);
        RegisterHDF5Filter();
        {
            StartMessage start_message;
            x.FillMessage(start_message);
            FileWriter writer(start_message);
            std::vector<int16_t> image(x.GetPixelsNum(), 0);
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = 0;
            REQUIRE_NOTHROW(writer.WriteHDF5(message));
            EndMessage end_message;
            end_message.max_image_number = 1;
            writer.WriteHDF5(end_message);
            writer.Finalize();
        }
        {
            hid_t file = H5Fopen("read_sample_temperature_master.h5", H5F_ACC_RDWR, H5P_DEFAULT);
            REQUIRE(file >= 0);
            hid_t t = H5Dopen2(file, "/entry/sample/temperature", H5P_DEFAULT);
            REQUIRE(t >= 0);
            H5Adelete(t, "units");
            hid_t str_type = H5Tcopy(H5T_C_S1);
            H5Tset_size(str_type, units.size());
            hid_t scalar = H5Screate(H5S_SCALAR);
            hid_t attr = H5Acreate2(t, "units", str_type, scalar, H5P_DEFAULT, H5P_DEFAULT);
            REQUIRE(H5Awrite(attr, str_type, units.c_str()) >= 0);
            H5Aclose(attr);
            H5Sclose(scalar);
            H5Tclose(str_type);
            H5Dclose(t);
            H5Fclose(file);
        }
        {
            JFJochHDF5Reader reader;
            REQUIRE_NOTHROW(reader.ReadFile("read_sample_temperature_master.h5"));
            const auto t = reader.GetDataset()->experiment.GetSampleTemperature_K();
            REQUIRE(t.has_value() == expected.has_value());
            if (expected)
                CHECK(*t == Catch::Approx(*expected));
        }
        remove("read_sample_temperature_master.h5");
        remove("read_sample_temperature_data_000001.h5");
    }
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_UnitCellEsd", "[HDF5][Full]") {
    for (const bool with_esd: {true, false}) {
        DiffractionExperiment x(DetJF(1));
        x.FilePrefix("read_unit_cell_esd")
         .ImagesPerTrigger(1)
         .ImagesPerFile(1)
         .OverwriteExistingFiles(true)
         .BitDepthImage(16)
         .PixelSigned(true)
         .SetFileWriterFormat(FileWriterFormat::NXmxVDS)
         .Compression(CompressionAlgorithm::NO_COMPRESSION);

        const UnitCell cell{.a = 61.2f, .b = 61.2f, .c = 97.5f, .alpha = 90, .beta = 90, .gamma = 120};
        const UnitCell esd{.a = 0.0031f, .b = 0.0031f, .c = 0.0074f, .alpha = 0, .beta = 0, .gamma = 0};
        RegisterHDF5Filter();
        {
            StartMessage start_message;
            x.FillMessage(start_message);
            FileWriter writer(start_message);
            std::vector<int16_t> image(x.GetPixelsNum(), 0);
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = 0;
            REQUIRE_NOTHROW(writer.WriteHDF5(message));
            EndMessage end_message;
            end_message.max_image_number = 1;
            end_message.unit_cell = cell;
            if (with_esd)
                end_message.unit_cell_esd = esd;
            writer.WriteHDF5(end_message);
            writer.Finalize();
        }
        {
            JFJochHDF5Reader reader;
            REQUIRE_NOTHROW(reader.ReadFile("read_unit_cell_esd_master.h5"));
            const auto dataset = reader.GetDataset();
            REQUIRE(dataset->experiment.GetUnitCell().has_value());
            CHECK(dataset->experiment.GetUnitCell()->c == cell.c);
            REQUIRE(dataset->unit_cell_esd.has_value() == with_esd);
            if (with_esd)
                CHECK(*dataset->unit_cell_esd == esd);
        }
        remove("read_unit_cell_esd_master.h5");
        remove("read_unit_cell_esd_data_000001.h5");
    }
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

static std::vector<SpotToSave> MakeTestSpots(int i) {
    return {
        SpotToSave{
            .x = 1, .y = 2, .intensity = 376,
            .h = 11, .k = -3, .l = -5,
            .dist_ewald_sphere = 0.1234f,
            .ice_ring = true,
            .indexed = true
        },
        SpotToSave{
            .x = 7, .y = static_cast<float>(-3 - i), .intensity = 0.156f,
            .ice_ring = false,
            .indexed = false,
        }
    };
}

// Assert the full field set on spots[0] and the per-image variation on
// spots[1].y, which is the only field that differs across images.
static void CheckSpotFields(const SpotToSave &s0, const SpotToSave &s1, int i) {
    CHECK(s0.x == 1);
    CHECK(s0.y == 2);
    CHECK(s0.intensity == Catch::Approx(376));
    CHECK(s0.ice_ring == true);
    CHECK(s0.indexed == true);
    CHECK(s0.h == 11);
    CHECK(s0.k == -3);
    CHECK(s0.l == -5);
    CHECK(s0.dist_ewald_sphere == Catch::Approx(0.1234f));
    CHECK(s0.image == i);

    CHECK(s1.x == Catch::Approx(7));
    CHECK(s1.y == Catch::Approx(static_cast<float>(-3 - i)));
    CHECK(s1.intensity == Catch::Approx(0.156f));
    CHECK(s1.ice_ring == false);
    CHECK(s1.indexed == false);
    CHECK(s1.image == i);
}

TEST_CASE("JFJochReader_ReadSpots_Legacy", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("read_spots_legacy")
     .ImagesPerTrigger(4)
     .ImagesPerFile(1)
     .OverwriteExistingFiles(true)
     .BitDepthImage(16)
     .PixelSigned(true)
     .SetFileWriterFormat(FileWriterFormat::NXmxLegacy)
     .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW)
     .Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 0);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            message.spots = MakeTestSpots(i);
            message.spot_count = 72 + i;
            message.spot_count_ice_rings = 45 + 2 * i;
            message.spot_count_low_res = 12 + 3 * i;
            message.spot_count_indexed = 15 + 4 * i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }

    // All images, one at a time
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_spots_legacy_master.h5"));

        for (int i = 0; i < 4; i++) {
            std::vector<SpotToSave> spots;
            REQUIRE_NOTHROW(spots = reader.ReadSpots(i));
            REQUIRE(spots.size() == 2);
            CheckSpotFields(spots[0], spots[1], i);
        }
    }

    // Out-of-range must throw
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_spots_legacy_master.h5"));
        REQUIRE_THROWS(reader.ReadSpots(4));
    }

    remove("read_spots_legacy_master.h5");
    remove("read_spots_legacy_data_000001.h5");
    remove("read_spots_legacy_data_000002.h5");
    remove("read_spots_legacy_data_000003.h5");
    remove("read_spots_legacy_data_000004.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_ReadSpots_VDS", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("read_spots_vds")
     .ImagesPerTrigger(4)
     .ImagesPerFile(1)
     .OverwriteExistingFiles(true)
     .BitDepthImage(16)
     .PixelSigned(true)
     .SetFileWriterFormat(FileWriterFormat::NXmxVDS)
     .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW)
     .Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 0);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            message.spots = MakeTestSpots(i);
            message.spot_count = 72 + i;
            message.spot_count_ice_rings = 45 + 2 * i;
            message.spot_count_low_res = 12 + 3 * i;
            message.spot_count_indexed = 15 + 4 * i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }

    // All images, one at a time — also verifies that .image carries the
    // correct global index across the virtual-to-source remapping.
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_spots_vds_master.h5"));

        for (int i = 0; i < 4; i++) {
            std::vector<SpotToSave> spots;
            REQUIRE_NOTHROW(spots = reader.ReadSpots(i));
            REQUIRE(spots.size() == 2);
            CheckSpotFields(spots[0], spots[1], i);
        }
    }

    // Out-of-range must throw
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_spots_vds_master.h5"));
        REQUIRE_THROWS(reader.ReadSpots(4));
    }

    // Image with no spots returns an empty vector
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_spots_vds_master.h5"));

        // Write a separate 2-image VDS file where only image 0 has spots.
        DiffractionExperiment y(DetJF(1));
        y.FilePrefix("read_spots_vds_sparse")
         .ImagesPerTrigger(2)
         .ImagesPerFile(1)
         .OverwriteExistingFiles(true)
         .BitDepthImage(16)
         .PixelSigned(true)
         .SetFileWriterFormat(FileWriterFormat::NXmxVDS)
         .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW)
         .Compression(CompressionAlgorithm::NO_COMPRESSION);

        {
            StartMessage start_message;
            y.FillMessage(start_message);
            FileWriter file_set(start_message);

            for (int i = 0; i < 2; i++) {
                DataMessage message{};
                message.image = CompressedImage(image, y.GetXPixelsNum(), y.GetYPixelsNum());
                message.number = i;
                if (i == 0)
                    message.spots = MakeTestSpots(i);
                REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            }

            EndMessage end_message;
            end_message.max_image_number = 2;
            file_set.WriteHDF5(end_message);
            file_set.Finalize();
        }

        JFJochHDF5Reader sparse_reader;
        REQUIRE_NOTHROW(sparse_reader.ReadFile("read_spots_vds_sparse_master.h5"));

        std::vector<SpotToSave> spots_0, spots_1;
        REQUIRE_NOTHROW(spots_0 = sparse_reader.ReadSpots(0));
        REQUIRE_NOTHROW(spots_1 = sparse_reader.ReadSpots(1));

        REQUIRE(spots_0.size() == 2);
        CHECK(spots_0[0].image == 0);
        CHECK(spots_1.empty());

        remove("read_spots_vds_sparse_master.h5");
        remove("read_spots_vds_sparse_data_000001.h5");
        remove("read_spots_vds_sparse_data_000002.h5");
    }

    remove("read_spots_vds_master.h5");
    remove("read_spots_vds_data_000001.h5");
    remove("read_spots_vds_data_000002.h5");
    remove("read_spots_vds_data_000003.h5");
    remove("read_spots_vds_data_000004.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_ReadAllSpots_VDS", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("read_spots_vds")
     .ImagesPerTrigger(20)
     .ImagesPerFile(3)
     .OverwriteExistingFiles(true)
     .BitDepthImage(16)
     .PixelSigned(true)
     .SetFileWriterFormat(FileWriterFormat::NXmxVDS)
     .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW)
     .Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 0);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            message.spots = MakeTestSpots(i);
            message.spot_count = 72 + i;
            message.spot_count_ice_rings = 45 + 2 * i;
            message.spot_count_low_res = 12 + 3 * i;
            message.spot_count_indexed = 15 + 4 * i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_spots_vds_master.h5"));

        std::shared_ptr<JFJochReaderSpots> ret;
        REQUIRE_NOTHROW(ret = reader.ReadAllSpots(1, 15, 2));

        // 1,3,5,7,9,11,13,15
        REQUIRE(ret);
        REQUIRE(ret->start_image == 1);
        REQUIRE(ret->stride == 2);
        REQUIRE(ret->spots.size() == 8);

        for (int i = 0; i < ret->spots.size(); i++) {
            REQUIRE(ret->spots[i].size() == 2);
            CheckSpotFields(ret->spots[i][0], ret->spots[i][1], 2 * i + 1);
        }
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_spots_vds_master.h5"));
        REQUIRE_THROWS(reader.ReadAllSpots(-5,0));
        REQUIRE_THROWS(reader.ReadAllSpots(5,0));
    }

    remove("read_spots_vds_master.h5");
    remove("read_spots_vds_data_000001.h5");
    remove("read_spots_vds_data_000002.h5");
    remove("read_spots_vds_data_000003.h5");
    remove("read_spots_vds_data_000004.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}



TEST_CASE("JFJochReader_ReadSpots_Integrated", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));

    x.FilePrefix("read_spots_integrated")
     .ImagesPerTrigger(4)
     .OverwriteExistingFiles(true)
     .BitDepthImage(16)
     .PixelSigned(true)
     .SetFileWriterFormat(FileWriterFormat::NXmxIntegrated)
     .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW)
     .Compression(CompressionAlgorithm::NO_COMPRESSION);

    std::vector<int16_t> image(x.GetPixelsNum(), 0);

    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);

        for (int i = 0; i < x.GetImageNum(); i++) {
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            message.spots = MakeTestSpots(i);
            message.spot_count = 72 + i;
            message.spot_count_ice_rings = 45 + 2 * i;
            message.spot_count_low_res = 12 + 3 * i;
            message.spot_count_indexed = 15 + 4 * i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = x.GetImageNum();
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }

    // All images, one at a time
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_spots_integrated_master.h5"));

        for (int i = 0; i < 4; i++) {
            std::vector<SpotToSave> spots;
            REQUIRE_NOTHROW(spots = reader.ReadSpots(i));
            REQUIRE(spots.size() == 2);
            CheckSpotFields(spots[0], spots[1], i);
        }
    }

    // Out-of-range must throw
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_spots_integrated_master.h5"));
        REQUIRE_THROWS(reader.ReadSpots(4));
    }

    // Image with no spots returns an empty vector
    {
        DiffractionExperiment y(DetJF(1));
        y.FilePrefix("read_spots_integrated_sparse")
         .ImagesPerTrigger(3)
         .OverwriteExistingFiles(true)
         .BitDepthImage(16)
         .PixelSigned(true)
         .SetFileWriterFormat(FileWriterFormat::NXmxIntegrated)
         .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW)
         .Compression(CompressionAlgorithm::NO_COMPRESSION);

        {
            StartMessage start_message;
            y.FillMessage(start_message);
            FileWriter file_set(start_message);

            for (int i = 0; i < 3; i++) {
                DataMessage message{};
                message.image = CompressedImage(image, y.GetXPixelsNum(), y.GetYPixelsNum());
                message.number = i;
                if (i == 1)
                    message.spots = MakeTestSpots(i);
                REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            }

            EndMessage end_message;
            end_message.max_image_number = 3;
            file_set.WriteHDF5(end_message);
            file_set.Finalize();
        }

        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("read_spots_integrated_sparse_master.h5"));

        CHECK(reader.ReadSpots(0).empty());
        REQUIRE(reader.ReadSpots(1).size() == 2);
        CheckSpotFields(reader.ReadSpots(1)[0], reader.ReadSpots(1)[1], 1);
        CHECK(reader.ReadSpots(2).empty());

        remove("read_spots_integrated_sparse_master.h5");
    }

    remove("read_spots_integrated_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_Snapshots", "[HDF5][Full]") {
    RegisterHDF5Filter();

    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test_snap").ImagesPerTrigger(4).OverwriteExistingFiles(true);
    x.BitDepthImage(16).ImagesPerFile(1).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true);
    x.Compression(CompressionAlgorithm::NO_COMPRESSION);

    // 1. Original dataset: distinct pixels + "original" MX metadata (not indexed, bkg = 10 + i).
    std::vector<int16_t> image(x.GetPixelsNum());
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);
        ScanResultGenerator generator(x);
        for (int i = 0; i < 4; i++) {
            image[5678] = 100 + i;
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            message.indexing_result = false;
            message.bkg_estimate = 10.0 + i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            generator.Add(message);
        }
        EndMessage end_message;
        end_message.max_image_number = 4;
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }

    // 2. A reprocessing result over the same 4 images: integrated master, "reprocessed" MX
    //    metadata (all indexed, bkg = 99 + i) and deliberately wrong pixels that must NOT surface
    //    (snapshot pixels still come from the original image source).
    {
        DiffractionExperiment px(x);
        px.FilePrefix("test_snap_proc").SetFileWriterFormat(FileWriterFormat::NXmxIntegrated);
        StartMessage start_message;
        px.FillMessage(start_message);
        FileWriter file_set(start_message);
        ScanResultGenerator generator(px);
        std::vector<int16_t> proc_image(x.GetPixelsNum(), 7);
        for (int i = 0; i < 4; i++) {
            DataMessage message{};
            message.image = CompressedImage(proc_image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = i;
            message.indexing_result = true;
            message.bkg_estimate = 99.0 + i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            generator.Add(message);
        }
        EndMessage end_message;
        end_message.max_image_number = 4;
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_snap_master.h5"));
        REQUIRE(reader.GetNumberOfImages() == 4);
        CHECK(reader.ActiveSnapshot() == "Original");
        CHECK(reader.SnapshotNames() == std::vector<std::string>{"Original"});

        // Dataset-level plot arrays come from the active (original) metadata source.
        REQUIRE(reader.GetDataset()->bkg_estimate.size() == 4);
        CHECK(reader.GetDataset()->bkg_estimate[2] == Catch::Approx(12.0));

        auto orig0 = reader.LoadImage(0);
        REQUIRE(orig0);
        CHECK(orig0->Image()[5678] == 100);
        REQUIRE(orig0->ImageData().indexing_result.has_value());
        CHECK(orig0->ImageData().indexing_result.value() == false);
        CHECK(orig0->ImageData().bkg_estimate.value() == Catch::Approx(10.0));

        // Register the reprocessing result as a second metadata source over the same images.
        REQUIRE_NOTHROW(reader.RegisterSnapshot("Reprocess", "test_snap_proc_master.h5"));
        {
            auto names = reader.SnapshotNames();
            CHECK(std::find(names.begin(), names.end(), "Original") != names.end());
            CHECK(std::find(names.begin(), names.end(), "Reprocess") != names.end());
        }

        REQUIRE_NOTHROW(reader.SetActiveSnapshot("Reprocess"));
        CHECK(reader.ActiveSnapshot() == "Reprocess");
        // Plots now come from the reprocessing master.
        CHECK(reader.GetDataset()->bkg_estimate[2] == Catch::Approx(101.0));

        auto repro0 = reader.LoadImage(0);
        REQUIRE(repro0);
        // Pixels still from the original image source, not the 7's stored in the process file.
        CHECK(repro0->Image()[5678] == 100);
        // Metadata from the reprocessing snapshot.
        CHECK(repro0->ImageData().indexing_result.value() == true);
        CHECK(repro0->ImageData().bkg_estimate.value() == Catch::Approx(99.0));

        // Switch back to the original metadata.
        REQUIRE_NOTHROW(reader.SetActiveSnapshot("Original"));
        auto orig0b = reader.LoadImage(0);
        REQUIRE(orig0b);
        CHECK(orig0b->Image()[5678] == 100);
        CHECK(orig0b->ImageData().indexing_result.value() == false);

        REQUIRE_THROWS(reader.SetActiveSnapshot("Nonexistent"));
    }

    remove("test_snap_master.h5");
    remove("test_snap_data_000001.h5");
    remove("test_snap_data_000002.h5");
    remove("test_snap_data_000003.h5");
    remove("test_snap_data_000004.h5");
    remove("test_snap_proc_master.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}
// The chain may be sent in the END message or left to the writer to build. Both must produce the
// same file - the sent one is written verbatim, which is what will later allow measured positions to
// be reported, and the built one is what a producer that does not send it gets.
TEST_CASE("JFJochReader_TransformationChain_SentAndBuilt", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));
    x.ImagesPerTrigger(5).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    x.Goniometer(GoniometerAxis("omega", 95, 0.1f, Coord(0,-1,0), {}));
    x.Smargon(SmargonPosition{.phi_deg = -7.25f, .chi_deg = 12.5f});

    RegisterHDF5Filter();
    std::vector<uint16_t> image(x.GetPixelsNum(), 0);

    const auto write = [&](const std::string &prefix, bool send_chain) {
        DiffractionExperiment local = x;
        local.FilePrefix(prefix);
        StartMessage start_message;
        local.FillMessage(start_message);

        FileWriter file_set(start_message);
        DataMessage message{};
        for (int i = 0; i < local.GetImageNum(); i++) {
            message.image = CompressedImage(image, local.GetXPixelsNum(), local.GetYPixelsNum());
            message.number = i;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = local.GetImageNum();
        if (send_chain)
            end_message.transformations = local.BuildTransformationChain(local.GetImageNum());
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    };

    write("test_chain_built", false);
    write("test_chain_sent", true);

    const auto read = [](const std::string &prefix) {
        JFJochHDF5Reader reader;
        reader.ReadFile(prefix + "_master.h5");
        return reader.GetDataset()->experiment;
    };

    const auto built = read("test_chain_built");
    const auto sent = read("test_chain_sent");

    REQUIRE(built.GetGoniometer().has_value());
    REQUIRE(sent.GetGoniometer().has_value());
    CHECK(sent.GetGoniometer()->GetName() == built.GetGoniometer()->GetName());
    CHECK(sent.GetGoniometer()->GetStart_deg()
          == Catch::Approx(built.GetGoniometer()->GetStart_deg()).margin(1e-3));
    CHECK(sent.GetGoniometer()->GetIncrement_deg()
          == Catch::Approx(built.GetGoniometer()->GetIncrement_deg()).margin(1e-4));

    // chi/phi survive both routes, which they did not before they became ordinary axes.
    REQUIRE(built.GetDatasetSettings().GetSmargonPosition().has_value());
    REQUIRE(sent.GetDatasetSettings().GetSmargonPosition().has_value());
    CHECK(sent.GetDatasetSettings().GetSmargonPosition()->chi_deg
          == Catch::Approx(12.5f).margin(1e-3));
    CHECK(sent.GetDatasetSettings().GetSmargonPosition()->phi_deg
          == Catch::Approx(-7.25f).margin(1e-3));

    // Compared on the files, not through the reader: the reader reads neither AXISNAME_end nor the
    // rotation width, so it cannot see the two routes diverge - and it did, until the writer started
    // deriving them for a chain it was handed.
    {
        HDF5ReadOnlyFile built_file("test_chain_built_master.h5");
        HDF5ReadOnlyFile sent_file("test_chain_sent_master.h5");
        CHECK(built_file.FindLeafs("/entry/sample/transformations")
              == sent_file.FindLeafs("/entry/sample/transformations"));
        CHECK(sent_file.ReadVector<double>("/entry/sample/transformations/omega_end").size()
              == static_cast<size_t>(x.GetImageNum()));
        CHECK(sent_file.ReadVector<double>("/entry/sample/transformations/omega_range_average").at(0)
              == Catch::Approx(0.1).margin(1e-4));
    }

    remove("test_chain_built_master.h5");
    remove("test_chain_sent_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// Recovering the sample axes from a written file, across the configurations the writer produces.
// The reader searches every leaf of /entry/sample/transformations, so on the way it meets the
// writer's own AXISNAME_end and rotation-width datasets, which are not axes and carry no
// transformation_type. It used to throw on them: a master whose axis did not turn never stopped the
// search early, walked into omega_end and could not be opened at all - which took out rugnux's own
// output for a grid scan.
TEST_CASE("JFJochReader_AxisRecovery", "[HDF5][Full]") {
    RegisterHDF5Filter();

    const auto round_trip = [](DiffractionExperiment x, const std::string &prefix) {
        x.FilePrefix(prefix).OverwriteExistingFiles(true)
                .BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
                .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
                .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
        std::vector<uint16_t> image(x.GetPixelsNum(), 0);
        StartMessage start_message;
        x.FillMessage(start_message);
        {
            FileWriter file_set(start_message);
            DataMessage message{};
            for (int i = 0; i < x.GetImageNum(); i++) {
                message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
                message.number = i;
                REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            }
            EndMessage end_message;
            end_message.max_image_number = x.GetImageNum();
            file_set.WriteHDF5(end_message);
            file_set.Finalize();
        }
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile(prefix + "_master.h5"));
        return reader.GetDataset()->experiment;
    };
    const auto cleanup = [](const std::string &prefix) {
        remove((prefix + "_master.h5").c_str());
        remove((prefix + "_data_000001.h5").c_str());
    };

    SECTION("a sweep") {
        DiffractionExperiment x(DetJF(1));
        x.ImagesPerTrigger(5).Goniometer(GoniometerAxis("omega", 95, 0.1f, Coord(0,-1,0), {}));
        const auto out = round_trip(x, "test_ax_sweep");
        REQUIRE(out.GetGoniometer().has_value());
        CHECK(out.GetGoniometer()->GetName() == "omega");
        CHECK(out.GetGoniometer()->IsScanning());
        CHECK(out.GetGoniometer()->GetStart_deg() == Catch::Approx(95).margin(1e-3));
        CHECK(out.GetGoniometer()->GetIncrement_deg() == Catch::Approx(0.1).margin(1e-4));
        CHECK(out.GetGoniometer()->GetAxis() == Coord(0,-1,0));
        cleanup("test_ax_sweep");
    }

    SECTION("a sweep about an axis that is not called omega") {
        DiffractionExperiment x(DetJF(1));
        x.ImagesPerTrigger(5).Goniometer(GoniometerAxis("kappa", 10, 0.5f, Coord(0,-1,0), {}));
        const auto out = round_trip(x, "test_ax_kappa");
        REQUIRE(out.GetGoniometer().has_value());
        CHECK(out.GetGoniometer()->GetName() == "kappa");
        CHECK(out.GetGoniometer()->IsScanning());
        CHECK(out.GetGoniometer()->GetIncrement_deg() == Catch::Approx(0.5).margin(1e-4));
        cleanup("test_ax_kappa");
    }

    SECTION("a spindle that does not turn") {
        DiffractionExperiment x(DetJF(1));
        x.ImagesPerTrigger(5).Goniometer(GoniometerAxis("omega", 12.5f, 0.0f, Coord(0,-1,0), {}));
        const auto out = round_trip(x, "test_ax_still");
        REQUIRE(out.GetGoniometer().has_value());
        CHECK(out.GetGoniometer()->GetName() == "omega");
        CHECK(!out.GetGoniometer()->IsScanning());
        CHECK(out.GetGoniometer()->GetStart_deg() == Catch::Approx(12.5).margin(1e-3));
        cleanup("test_ax_still");
    }

    SECTION("a grid scan, which sits on a spindle that does not turn") {
        DiffractionExperiment x(DetJF(1));
        x.ImagesPerTrigger(6).GridScan(GridScanSettings(3, 10.0f, 20.0f, false, false).ImageNum(6));
        const auto out = round_trip(x, "test_ax_grid");
        REQUIRE(out.GetGridScan().has_value());
        CHECK(out.GetGridScan()->GetNFast() == 3);
        CHECK(out.GetGridScan()->GetGridStepX_um() == Catch::Approx(10.0).margin(1e-3));
        CHECK(out.GetGridScan()->GetGridStepY_um() == Catch::Approx(20.0).margin(1e-3));
        // NXmx cannot say "no rotation", so the writer records the spindle standing still.
        REQUIRE(out.GetGoniometer().has_value());
        CHECK(!out.GetGoniometer()->IsScanning());
        cleanup("test_ax_grid");
    }

    // A grid scan is taken at a stationary spindle, and the angle it stood at is what relates one
    // grid to another taken elsewhere on the circle. It is stated by sending the axis with step 0;
    // send nothing and the spindle is recorded at 0, which says only that nobody told us.
    SECTION("a grid scan at a stationary head position") {
        DiffractionExperiment x(DetJF(1));
        x.ImagesPerTrigger(6).GridScan(GridScanSettings(3, 10.0f, 20.0f, false, false).ImageNum(6))
                .Goniometer(GoniometerAxis("omega", 90.0f, 0.0f, Coord(-1,0,0), {}));
        const auto out = round_trip(x, "test_ax_gridstill");
        REQUIRE(out.GetGridScan().has_value());
        CHECK(out.GetGridScan()->GetNFast() == 3);
        REQUIRE(out.GetGoniometer().has_value());
        CHECK(out.GetGoniometer()->GetName() == "omega");
        CHECK(!out.GetGoniometer()->IsScanning());
        CHECK(out.GetGoniometer()->GetStart_deg() == Catch::Approx(90).margin(1e-3));
        CHECK(out.GetGoniometer()->GetAxis() == Coord(-1,0,0));
        cleanup("test_ax_gridstill");
    }

    SECTION("a grid scan under a turning spindle") {
        DiffractionExperiment x(DetJF(1));
        x.ImagesPerTrigger(6).GridScan(GridScanSettings(3, 10.0f, 20.0f, false, false).ImageNum(6))
                .Goniometer(GoniometerAxis("omega", 0, 0.2f, Coord(0,-1,0), {}));
        const auto out = round_trip(x, "test_ax_gridsweep");
        REQUIRE(out.GetGridScan().has_value());
        CHECK(out.GetGridScan()->GetNFast() == 3);
        REQUIRE(out.GetGoniometer().has_value());
        CHECK(out.GetGoniometer()->IsScanning());
        CHECK(out.GetGoniometer()->GetIncrement_deg() == Catch::Approx(0.2).margin(1e-4));
        cleanup("test_ax_gridsweep");
    }

    SECTION("a sweep with the head at a Smargon position") {
        DiffractionExperiment x(DetJF(1));
        x.ImagesPerTrigger(5).Goniometer(GoniometerAxis("omega", 95, 0.1f, Coord(0,-1,0), {}))
                .Smargon(SmargonPosition{.phi_deg = -7.25f, .chi_deg = 12.5f});
        const auto out = round_trip(x, "test_ax_smargon");
        REQUIRE(out.GetGoniometer().has_value());
        CHECK(out.GetGoniometer()->GetName() == "omega");
        CHECK(out.GetGoniometer()->IsScanning());
        REQUIRE(out.GetDatasetSettings().GetSmargonPosition().has_value());
        CHECK(out.GetDatasetSettings().GetSmargonPosition()->chi_deg == Catch::Approx(12.5).margin(1e-3));
        CHECK(out.GetDatasetSettings().GetSmargonPosition()->phi_deg == Catch::Approx(-7.25).margin(1e-3));
        cleanup("test_ax_smargon");
    }

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// saturation_value is written inclusive and used exclusive, so a read has to add the count back. It
// did not, and the value fell by one on every write-read-write cycle - unbounded, and compounding
// whenever a _process.h5 was reprocessed. Nothing caught it: no test asserted the read-back limit.
TEST_CASE("JFJochReader_SaturationSurvivesRoundTrip", "[HDF5][Full][portable]") {
    DiffractionExperiment x(DetJF(1));
    x.ImagesPerTrigger(2).OverwriteExistingFiles(true).FilePrefix("test_satrt");
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));

    const int64_t original_limit = x.GetSaturationLimit();
    RegisterHDF5Filter();
    std::vector<uint16_t> image(x.GetPixelsNum(), 0);

    // The second pass writes metadata only: reading pins the experiment to signed 32-bit, the
    // container images are handed out in, so feeding it the uint16 frames again would - rightly -
    // be refused by the writer's pixel-format check.
    const auto write = [&](const DiffractionExperiment &src, const std::string &prefix,
                           bool with_images) {
        DiffractionExperiment local = src;
        local.FilePrefix(prefix).OverwriteExistingFiles(true);
        StartMessage start_message;
        local.FillMessage(start_message);
        FileWriter file_set(start_message);
        DataMessage message{};
        if (with_images) {
            for (int i = 0; i < 2; i++) {
                message.image = CompressedImage(image, local.GetXPixelsNum(), local.GetYPixelsNum());
                message.number = i;
                REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            }
        }
        EndMessage end_message;
        end_message.max_image_number = 2;
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
        return start_message.saturation_value;
    };
    const auto read = [](const std::string &prefix) {
        JFJochHDF5Reader reader;
        reader.ReadFile(prefix + "_master.h5");
        return reader.GetDataset()->experiment;
    };

    const int64_t declared_once = write(x, "test_satrt", true);
    CHECK(declared_once == SaturationValueFromLimit(original_limit));

    const auto once = read("test_satrt");
    CHECK(once.GetSaturationLimit() == original_limit);

    // The cycle that used to lose a count: read a file, write what was read, read it again.
    const int64_t declared_twice = write(once, "test_satrt2", false);
    CHECK(declared_twice == declared_once);
    CHECK(read("test_satrt2").GetSaturationLimit() == original_limit);

    remove("test_satrt_master.h5");
    remove("test_satrt_data_000001.h5");
    remove("test_satrt2_master.h5");
    remove("test_satrt2_data_000001.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A head position is not a sweep, and it is not the spindle either. Both properties are carried by
// the file itself - the axis length says how many images there are, the equipment_component tag says
// what the axis is - so both are checked here on the file, not through the reader: the reader alone
// cannot see a shape or an attribute it never looks at.
TEST_CASE("JFJochReader_Smargon_StillIsNotOneImage", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));
    x.ImagesPerTrigger(5).OverwriteExistingFiles(true).FilePrefix("test_smargon");
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    x.Smargon(SmargonPosition{.phi_deg = -7.25f, .chi_deg = 12.5f});
    REQUIRE(!x.GetGoniometer().has_value());

    RegisterHDF5Filter();
    std::vector<uint16_t> image(x.GetPixelsNum(), 0);

    StartMessage start_message;
    x.FillMessage(start_message);
    FileWriter file_set(start_message);
    DataMessage message{};
    for (int i = 0; i < x.GetImageNum(); i++) {
        message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = i;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
    }
    EndMessage end_message;
    end_message.max_image_number = x.GetImageNum();
    file_set.WriteHDF5(end_message);
    file_set.Finalize();

    {
        HDF5ReadOnlyFile master("test_smargon_master.h5");

        // One entry per image. A reader takes the image count from the innermost axis of the sample
        // chain when no axis varies; as scalars these read back as a single image.
        CHECK(master.GetDimension("/entry/sample/transformations/chi")
              == std::vector<hsize_t>{static_cast<hsize_t>(x.GetImageNum())});
        CHECK(master.GetDimension("/entry/sample/transformations/phi")
              == std::vector<hsize_t>{static_cast<hsize_t>(x.GetImageNum())});
        CHECK(master.ReadVector<double>("/entry/sample/transformations/phi")
              == std::vector<double>(x.GetImageNum(), -7.25));

        // Tagged, so neither is mistaken for the spindle - and so a phi from anywhere else is not
        // mistaken for a head position.
        HDF5DataSet chi(master, "/entry/sample/transformations/chi");
        HDF5DataSet phi(master, "/entry/sample/transformations/phi");
        REQUIRE(chi.AttrExists("equipment_component"));
        REQUIRE(phi.AttrExists("equipment_component"));
        CHECK(chi.ReadAttrStr("equipment_component") == "smargon");
        CHECK(phi.ReadAttrStr("equipment_component") == "smargon");
    }

    const auto read = [](const std::string &prefix) {
        JFJochHDF5Reader reader;
        reader.ReadFile(prefix + "_master.h5");
        return reader.GetDataset()->experiment;
    };
    const auto read_back = read("test_smargon");

    // chi is the alphabetically first stationary axis in the file; it must not become the spindle.
    CHECK(!read_back.GetGoniometer().has_value());
    REQUIRE(read_back.GetDatasetSettings().GetSmargonPosition().has_value());
    CHECK(read_back.GetDatasetSettings().GetSmargonPosition()->chi_deg == Catch::Approx(12.5f).margin(1e-3));
    CHECK(read_back.GetDatasetSettings().GetSmargonPosition()->phi_deg == Catch::Approx(-7.25f).margin(1e-3));

    remove("test_smargon_master.h5");
    remove("test_smargon_data_000001.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// phi is an ordinary spindle name in MX. A file whose rotation axis is called phi carries no
// equipment_component, so it stays the spindle and no head position is invented from it - which also
// means the file can be written back out, instead of colliding on a second dataset called phi.
TEST_CASE("JFJochReader_Goniometer_NamedPhiIsNotSmargon", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));
    x.ImagesPerTrigger(5).OverwriteExistingFiles(true).FilePrefix("test_phispindle");
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    x.Goniometer(GoniometerAxis("phi", 30, 0.2f, Coord(0,-1,0), {}));

    RegisterHDF5Filter();
    std::vector<uint16_t> image(x.GetPixelsNum(), 0);

    StartMessage start_message;
    x.FillMessage(start_message);
    FileWriter file_set(start_message);
    DataMessage message{};
    for (int i = 0; i < x.GetImageNum(); i++) {
        message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = i;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
    }
    EndMessage end_message;
    end_message.max_image_number = x.GetImageNum();
    file_set.WriteHDF5(end_message);
    file_set.Finalize();

    const auto read = [](const std::string &prefix) {
        JFJochHDF5Reader reader;
        reader.ReadFile(prefix + "_master.h5");
        return reader.GetDataset()->experiment;
    };
    const auto read_back = read("test_phispindle");

    REQUIRE(read_back.GetGoniometer().has_value());
    CHECK(read_back.GetGoniometer()->GetName() == "phi");
    CHECK(read_back.GetGoniometer()->GetStart_deg() == Catch::Approx(30).margin(1e-3));
    CHECK(!read_back.GetDatasetSettings().GetSmargonPosition().has_value());

    // Writing what was read must not try to create phi a second time.
    DiffractionExperiment rewrite = read_back;
    rewrite.FilePrefix("test_phispindle_out").OverwriteExistingFiles(true);
    StartMessage out_start;
    rewrite.FillMessage(out_start);
    FileWriter out(out_start);
    EndMessage out_end;
    out_end.max_image_number = rewrite.GetImageNum();
    REQUIRE_NOTHROW(out.WriteHDF5(out_end));
    REQUIRE_NOTHROW(out.Finalize());

    remove("test_phispindle_master.h5");
    remove("test_phispindle_data_000001.h5");
    remove("test_phispindle_out_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A valid NXmx master written outside the DECTRIS toolchain, in the shape a Diamond-written one
// takes: lengths in millimetres, no detectorSpecific, the distance one level up in NXinstrument, a
// pixel_mask that is an external link into a file not holding it, and per-file links naming a plain
// /data rather than /entry/data/data. Every one of those was enough on its own to stop the file
// opening, and the last one did it without an error - the run reported no images and succeeded.
namespace {
    void WriteThirdPartyDataFile(const std::string &filename, const std::vector<uint16_t> &image,
                                 hsize_t nimages, hsize_t ny, hsize_t nx) {
        std::vector<uint16_t> block;
        for (hsize_t i = 0; i < nimages; i++)
            block.insert(block.end(), image.begin(), image.end());
        HDF5File file(filename);
        file.SaveVector("/data", block, {nimages, ny, nx});
    }
}

TEST_CASE("JFJochReader_ThirdPartyNXmxMaster", "[HDF5][Full]") {
    const hsize_t nx = 8, ny = 6, per_file = 2;
    std::vector<uint16_t> image(nx * ny);
    for (size_t i = 0; i < image.size(); i++)
        image[i] = static_cast<uint16_t>(i * 3 + 1);

    WriteThirdPartyDataFile("third_party_000001.h5", image, per_file, ny, nx);
    WriteThirdPartyDataFile("third_party_000002.h5", image, per_file, ny, nx);

    {
        HDF5File master("third_party_master.h5");
        HDF5Group entry(master, "entry");
        entry.SaveScalar("definition", "NXmx");
        HDF5Group instrument(entry, "instrument");
        // The distance NXdetector does not carry, in millimetres
        instrument.SaveScalar("detector_distance", 287.5)->Units("mm");
        HDF5Group beam(instrument, "beam");
        beam.SaveScalar("incident_wavelength", 0.9794)->Units("angstrom");
        HDF5Group detector(instrument, "detector");
        detector.SaveScalar("description", "Eiger 16M");
        detector.SaveScalar("beam_center_x", 4.0)->Units("pixels");
        detector.SaveScalar("beam_center_y", 3.0)->Units("pixels");
        detector.SaveScalar("count_time", 0.01);
        detector.SaveScalar("saturation_value", static_cast<int64_t>(65535));
        detector.SaveScalar("x_pixel_size", 0.075)->Units("mm");
        detector.SaveScalar("y_pixel_size", 0.075)->Units("mm");
        detector.SaveScalar("sensor_thickness", 0.45)->Units("mm");
        // Links into a file that does not exist at all, so neither can be dereferenced
        detector.ExternalLink("third_party_no_such_meta.h5", "/mask", "pixel_mask");
        HDF5Group data(entry, "data");
        data.ExternalLink("third_party_000001.h5", "/data", "data_000001");
        data.ExternalLink("third_party_000002.h5", "/data", "data_000002");
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("third_party_master.h5"));
        auto dataset = reader.GetDataset();
        // Images found through the link's own target path, and sized from the array itself
        CHECK(dataset->experiment.GetImageNum() == 2 * per_file);
        CHECK(dataset->experiment.GetXPixelsNum() == nx);
        CHECK(dataset->experiment.GetYPixelsNum() == ny);
        // Millimetres read as millimetres
        CHECK(dataset->experiment.GetDetectorDistance_mm() == Catch::Approx(287.5));
        CHECK(dataset->experiment.GetDetectorSetup().GetPixelSize_mm() == Catch::Approx(0.075));
        CHECK(dataset->experiment.GetDetectorSetup().GetSensorThickness_um() == Catch::Approx(450.0));
        // Both mask links dangle; the reader must fall back to an empty mask, not throw
        REQUIRE(dataset->pixel_mask);

        std::shared_ptr<JFJochReaderRawImage> reader_image;
        for (int i = 0; i < 2 * static_cast<int>(per_file); i++) {
            REQUIRE_NOTHROW(reader_image = reader.GetRawImage(i));
            CHECK(reader_image->image.GetWidth() == nx);
            CHECK(reader_image->image.GetHeight() == ny);
        }
    }

    // A master that names data files nothing can be read from is an error, not an empty data set
    remove("third_party_000001.h5");
    remove("third_party_000002.h5");
    {
        JFJochHDF5Reader reader;
        REQUIRE_THROWS(reader.ReadFile("third_party_master.h5"));
    }

    remove("third_party_master.h5");
    // No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// One chunk per image is read as stored and decoded here - where the chunk is stored as this code decodes it.
// A deflated chunk of that shape (h5py's gzip, with or without its byte shuffle) is HDF5's to decode, as a chunk
// of any other shape is: taken as stored, no image of such a file could be read.
TEST_CASE("JFJochReader_DeflatedChunkPerImage", "[HDF5][Full]") {
    const hsize_t nx = 8, ny = 6, nimages = 3;
    std::vector<uint16_t> data(nimages * ny * nx);
    for (size_t i = 0; i < data.size(); i++)
        data[i] = static_cast<uint16_t>(i * 7 + 1);

    for (bool shuffle: {false, true}) {
        {
            const hsize_t dims[3] = {nimages, ny, nx};
            const hsize_t chunk[3] = {1, ny, nx};
            hid_t file = H5Fcreate("deflated_000001.h5", H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
            hid_t space = H5Screate_simple(3, dims, nullptr);
            hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
            H5Pset_chunk(dcpl, 3, chunk);
            if (shuffle)
                H5Pset_shuffle(dcpl);
            REQUIRE(H5Pset_deflate(dcpl, 4) >= 0);
            hid_t dset = H5Dcreate2(file, "/data", H5T_STD_U16LE, space, H5P_DEFAULT, dcpl, H5P_DEFAULT);
            REQUIRE(H5Dwrite(dset, H5T_NATIVE_UINT16, H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data()) >= 0);
            H5Dclose(dset);
            H5Pclose(dcpl);
            H5Sclose(space);
            H5Fclose(file);
        }
        {
            HDF5File master("deflated_master.h5");
            HDF5Group entry(master, "entry");
            entry.SaveScalar("definition", "NXmx");
            HDF5Group instrument(entry, "instrument");
            HDF5Group beam(instrument, "beam");
            beam.SaveScalar("incident_wavelength", 1.0)->Units("angstrom");
            HDF5Group detector(instrument, "detector");
            detector.SaveScalar("description", "Eiger 16M");
            detector.SaveScalar("beam_center_x", 4.0)->Units("pixels");
            detector.SaveScalar("beam_center_y", 3.0)->Units("pixels");
            detector.SaveScalar("distance", 0.1)->Units("m");
            detector.SaveScalar("count_time", 0.01);
            detector.SaveScalar("saturation_value", static_cast<int64_t>(65535));
            detector.SaveScalar("x_pixel_size", 75e-6)->Units("m");
            detector.SaveScalar("y_pixel_size", 75e-6)->Units("m");
            detector.SaveScalar("sensor_thickness", 450e-6)->Units("m");
            HDF5Group data_group(entry, "data");
            data_group.ExternalLink("deflated_000001.h5", "/data", "data_000001");
        }
        {
            JFJochHDF5Reader reader;
            REQUIRE_NOTHROW(reader.ReadFile("deflated_master.h5"));
            CHECK(reader.GetDataset()->experiment.GetImageNum() == nimages);
            std::shared_ptr<JFJochReaderRawImage> reader_image;
            for (hsize_t i = 0; i < nimages; i++) {
                REQUIRE_NOTHROW(reader_image = reader.GetRawImage(i));
                CHECK(reader_image->image.GetCompressionAlgorithm() == CompressionAlgorithm::NO_COMPRESSION);
                REQUIRE(reader_image->image_buffer.size() == ny * nx * sizeof(uint16_t));
                CHECK(memcmp(reader_image->image_buffer.data(), data.data() + i * ny * nx,
                             ny * nx * sizeof(uint16_t)) == 0);
            }
        }
        remove("deflated_master.h5");
        remove("deflated_000001.h5");
    }
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A detector swung out on a 2theta arm. NXmx has no field for it: the swing is one rotation in the
// depends_on chain the detector's position is stated as, and "two_theta" is only one beamline's name
// for that dataset. So the chain is what the reader follows, and the chain here carries two rotations
// about different axes, outboard of the translation that sets the distance - a file that stated only
// the innermost one, or composed them the other way round, gives a different plane.
//
// Both axes are stated in McStas, which is the internal frame turned half a turn about z: a reader
// that takes the vector as it stands swings the detector the wrong way, which is twice the error of
// not reading it at all.
TEST_CASE("JFJochReader_DetectorTwoThetaArm", "[HDF5][Full]") {
    const hsize_t nx = 8, ny = 6;
    const double two_theta_deg = 20.0, tilt_deg = 7.0;
    std::vector<uint16_t> image(nx * ny, 5);
    WriteThirdPartyDataFile("two_theta_000001.h5", image, 2, ny, nx);

    {
        HDF5File master("two_theta_master.h5");
        HDF5Group entry(master, "entry");
        entry.SaveScalar("definition", "NXmx");
        HDF5Group instrument(entry, "instrument");
        HDF5Group beam(instrument, "beam");
        beam.SaveScalar("incident_wavelength", 0.6889)->Units("angstrom");
        HDF5Group transformations(instrument, "transformations");
        // Outermost first in the file, innermost first along the chain: det_z -> two_theta -> tilt
        transformations.SaveVector("tilt", std::vector<double>{tilt_deg})
                ->Transformation("deg", ".", "detector", "", "rotation", {0, 1, 0});
        transformations.SaveVector("two_theta", std::vector<double>{two_theta_deg})
                ->Transformation("deg", "/entry/instrument/transformations/tilt",
                                 "detector", "", "rotation", {-1, 0, 0});
        transformations.SaveVector("det_z", std::vector<double>{160.0})
                ->Transformation("mm", "/entry/instrument/transformations/two_theta",
                                 "detector", "", "translation", {0, 0, 1});
        HDF5Group detector(instrument, "detector");
        detector.SaveScalar("depends_on", "/entry/instrument/transformations/det_z");
        detector.SaveScalar("description", "PILATUS 2M");
        detector.SaveScalar("beam_center_x", 4.0)->Units("pixels");
        detector.SaveScalar("beam_center_y", 3.0)->Units("pixels");
        detector.SaveScalar("distance", 0.160)->Units("m");
        detector.SaveScalar("x_pixel_size", 0.172)->Units("mm");
        detector.SaveScalar("y_pixel_size", 0.172)->Units("mm");
        detector.SaveScalar("sensor_thickness", 0.32)->Units("mm");
        detector.SaveScalar("count_time", 0.2);
        detector.SaveScalar("saturation_value", static_cast<int64_t>(65535));
        HDF5Group data(entry, "data");
        data.ExternalLink("two_theta_000001.h5", "/data", "data_000001");
    }

    DiffractionGeometry geom;
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("two_theta_master.h5"));
        geom = reader.GetDataset()->experiment.GetDiffractionGeometry();
    }

    // The chain as it stands in the internal frame: McStas (-1,0,0) is internal (1,0,0) and McStas
    // (0,1,0) is internal (0,-1,0), and the outer rotation multiplies on the left.
    const auto to_rad = [](double deg) { return static_cast<float>(deg * PI / 180.0); };
    const RotMatrix expected = RotMatrix(to_rad(tilt_deg), {0, -1, 0})
                             * RotMatrix(to_rad(two_theta_deg), {1, 0, 0});
    for (int64_t column = 0; column < 3; column++)
        CHECK((geom.GetDetectorMatrix().Column(column) - expected.Column(column)).Length() < 1e-5f);

    // Distance and beam centre are the ones the file states: the arm turns the detector about the
    // sample and moves neither.
    CHECK(geom.GetDetectorDistance_mm() == Catch::Approx(160.0));
    CHECK(geom.GetBeamX_pxl() == Catch::Approx(4.0));
    CHECK(geom.GetBeamY_pxl() == Catch::Approx(3.0));
    // And the beam centre pixel is now that far from the beam - the whole point of a 2theta arm.
    CHECK(geom.TwoTheta_rad(4.0f, 3.0f) * 180.0f / PI
              == Catch::Approx(angle_deg(expected * Coord(0, 0, 1), Coord(0, 0, 1))));
    CHECK(geom.TwoTheta_rad(4.0f, 3.0f) * 180.0f / PI > two_theta_deg);

    remove("two_theta_000001.h5");
    remove("two_theta_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// The pre-NXmx DECTRIS layout states the arm only as an angle under the detector's goniometer group, with no
// chain and no direction. It is taken about the direction that layout's spindle is assumed to turn about, as the
// CBF/SMV/MarCCD readers take a header's two-theta, rather than dropped.
TEST_CASE("JFJochReader_DetectorTwoThetaLegacyLayout", "[HDF5][Full]") {
    const hsize_t nx = 8, ny = 6;
    const double two_theta_deg = 20.0;
    std::vector<uint16_t> image(nx * ny, 5);
    WriteThirdPartyDataFile("two_theta_legacy_000001.h5", image, 2, ny, nx);
    {
        HDF5File master("two_theta_legacy_master.h5");
        HDF5Group entry(master, "entry");
        entry.SaveScalar("definition", "NXmx");
        HDF5Group instrument(entry, "instrument");
        HDF5Group beam(instrument, "beam");
        beam.SaveScalar("incident_wavelength", 0.6889)->Units("angstrom");
        HDF5Group detector(instrument, "detector");
        HDF5Group goniometer(detector, "goniometer");
        goniometer.SaveScalar("two_theta_start", two_theta_deg);
        goniometer.SaveScalar("two_theta_increment", 0.0);
        detector.SaveScalar("description", "EIGER 4M");
        detector.SaveScalar("beam_center_x", 4.0)->Units("pixels");
        detector.SaveScalar("beam_center_y", 3.0)->Units("pixels");
        detector.SaveScalar("detector_distance", 0.160)->Units("m");
        detector.SaveScalar("x_pixel_size", 0.075)->Units("mm");
        detector.SaveScalar("y_pixel_size", 0.075)->Units("mm");
        detector.SaveScalar("sensor_thickness", 0.45)->Units("mm");
        detector.SaveScalar("count_time", 0.2);
        detector.SaveScalar("saturation_value", static_cast<int64_t>(65535));
        HDF5Group data(entry, "data");
        data.ExternalLink("two_theta_legacy_000001.h5", "/data", "data_000001");
    }
    DiffractionGeometry geom;
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("two_theta_legacy_master.h5"));
        geom = reader.GetDataset()->experiment.GetDiffractionGeometry();
    }
    const RotMatrix expected(static_cast<float>(two_theta_deg * PI / 180.0), Coord(-1, 0, 0));
    for (int64_t column = 0; column < 3; column++)
        CHECK((geom.GetDetectorMatrix().Column(column) - expected.Column(column)).Length() < 1e-5f);
    CHECK(geom.TwoTheta_rad(4.0f, 3.0f) * 180.0f / PI == Catch::Approx(two_theta_deg).margin(1e-3));
    remove("two_theta_legacy_000001.h5");
    remove("two_theta_legacy_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// The pre-NXmx sample goniometer: every axis a per-frame array with its five companions, nothing tagged, so
// nothing says which axis is the scan. One beamline's software filled the axes that did not move with ramps
// of their own, or records a parked axis's jitter or drift; no header rule tells these from the scan, so the
// reader keeps every credible turning axis for the rotation first pass to decide on (other_turning_axes).
namespace {
    struct LegacyAxis {
        std::string name;
        double start, step;
        std::optional<double> wedge;   // the rotation within an image, where it differs from the step
    };

    // The goniometer the run starts from, and the names of the other axes kept as hypotheses
    std::optional<GoniometerAxis> ReadLegacyGoniometer(const std::vector<LegacyAxis> &axes,
                                                       std::vector<std::string> *others = nullptr) {
        const hsize_t nx = 8, ny = 6, nimages = 4;
        std::vector<uint16_t> image(nx * ny, 5);
        WriteThirdPartyDataFile("legacy_axes_000001.h5", image, nimages, ny, nx);
        {
            HDF5File master("legacy_axes_master.h5");
            HDF5Group entry(master, "entry");
            entry.SaveScalar("definition", "NXmx");
            HDF5Group instrument(entry, "instrument");
            HDF5Group beam(instrument, "beam");
            beam.SaveScalar("incident_wavelength", 1.0)->Units("angstrom");
            HDF5Group detector(instrument, "detector");
            detector.SaveScalar("description", "EIGER 4M");
            detector.SaveScalar("beam_center_x", 4.0)->Units("pixels");
            detector.SaveScalar("beam_center_y", 3.0)->Units("pixels");
            detector.SaveScalar("detector_distance", 0.150)->Units("m");
            detector.SaveScalar("x_pixel_size", 0.075)->Units("mm");
            detector.SaveScalar("y_pixel_size", 0.075)->Units("mm");
            detector.SaveScalar("sensor_thickness", 0.45)->Units("mm");
            detector.SaveScalar("count_time", 0.01);
            detector.SaveScalar("saturation_value", static_cast<int64_t>(65535));
            HDF5Group sample(entry, "sample");
            HDF5Group goniometer(sample, "goniometer");
            for (const auto &a: axes) {
                const double wedge = a.wedge.value_or(a.step);
                std::vector<double> angle, end;
                for (hsize_t i = 0; i < nimages; i++) {
                    angle.push_back(a.start + a.step * static_cast<double>(i));
                    end.push_back(angle.back() + wedge);
                }
                goniometer.SaveVector(a.name, angle)->Units("degree");
                goniometer.SaveVector(a.name + "_end", end)->Units("degree");
                goniometer.SaveScalar(a.name + "_start", a.start)->Units("degree");
                goniometer.SaveScalar(a.name + "_increment", a.step)->Units("degree");
                goniometer.SaveScalar(a.name + "_range_average", wedge)->Units("degree");
                goniometer.SaveScalar(a.name + "_range_total", wedge * nimages)->Units("degree");
            }
            HDF5Group data(entry, "data");
            data.ExternalLink("legacy_axes_000001.h5", "/data", "data_000001");
        }
        std::optional<GoniometerAxis> ret;
        {
            JFJochHDF5Reader reader;
            REQUIRE_NOTHROW(reader.ReadFile("legacy_axes_master.h5"));
            ret = reader.GetDataset()->experiment.GetGoniometer();
            if (others) {
                others->clear();
                for (const auto &a: reader.GetDataset()->other_turning_axes)
                    others->push_back(a.GetName());
            }
        }
        remove("legacy_axes_000001.h5");
        remove("legacy_axes_master.h5");
        REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
        return ret;
    }
}

TEST_CASE("JFJochReader_LegacyGoniometer_ScanAxis", "[HDF5][Full]") {
    SECTION("one axis turning") {
        const auto g = ReadLegacyGoniometer({{"chi", 0, 0}, {"kappa", 0, 0}, {"omega", 10, 0.1}, {"phi", 0, 0}});
        REQUIRE(g.has_value());
        CHECK(g->GetName() == "omega");
        CHECK(g->GetIncrement_deg() == Catch::Approx(0.1));
        CHECK(g->GetStart_deg() == Catch::Approx(10));
    }
    SECTION("a phi scan, omega parked at a setting") {
        const auto g = ReadLegacyGoniometer({{"chi", 0, 0}, {"kappa", 30, 0}, {"omega", 90, 0}, {"phi", 0, 0.2}});
        REQUIRE(g.has_value());
        CHECK(g->GetName() == "phi");
        CHECK(g->GetIncrement_deg() == Catch::Approx(0.2));
    }
    SECTION("every axis ramping: the run starts about the first credible axis, the others are hypotheses") {
        std::vector<std::string> others;
        const auto g = ReadLegacyGoniometer({{"chi", 0, 1584.0601}, {"kappa", 0, 0.19996},
                                             {"omega", 0, 0.1}, {"phi", 0, 30}}, &others);
        REQUIRE(g.has_value());
        CHECK(g->GetName() == "kappa");
        CHECK(others == std::vector<std::string>{"omega", "phi"});
    }
    SECTION("a scan beside a parked axis's read-back jitter or drift: both kept, the scan first") {
        for (const double parked_step: {5e-5, 0.001}) {
            std::vector<std::string> others;
            const auto g = ReadLegacyGoniometer({{"omega", 0, 0.2}, {"phi", 0, parked_step}}, &others);
            REQUIRE(g.has_value());
            CHECK(g->GetName() == "omega");
            CHECK(others == std::vector<std::string>{"phi"});
            // the jitter sorting first: the run starts about it, and the scan is the hypothesis
            const auto j = ReadLegacyGoniometer({{"chi", 0, parked_step}, {"omega", 0, 0.2}}, &others);
            REQUIRE(j.has_value());
            CHECK(j->GetName() == "chi");
            CHECK(others == std::vector<std::string>{"omega"});
        }
    }
    SECTION("an axis stating no rotation within an image is not a scan") {
        std::vector<std::string> others;
        const auto g = ReadLegacyGoniometer({{"omega", 0, 0.1}, {"phi", 0, 0.001, 0.0}}, &others);
        REQUIRE(g.has_value());
        CHECK(g->GetName() == "omega");
        CHECK(others.empty());
    }
    SECTION("two axes at the same step: the first in the file, the other a hypothesis") {
        std::vector<std::string> others;
        const auto g = ReadLegacyGoniometer({{"omega", 0, 0.2}, {"phi", 0, 0.2}}, &others);
        REQUIRE(g.has_value());
        CHECK(g->GetName() == "omega");
        CHECK(others == std::vector<std::string>{"phi"});
    }
    SECTION("screening: wide spacing, a fine rotation within each image") {
        const auto g = ReadLegacyGoniometer({{"chi", 0, 0}, {"omega", 0, 90, 0.1}});
        REQUIRE(g.has_value());
        CHECK(g->GetName() == "omega");
        CHECK(g->GetIncrement_deg() == Catch::Approx(90));
        CHECK(g->GetWedge_deg() == Catch::Approx(0.1));
    }
    SECTION("one axis turning keeps no hypotheses") {
        std::vector<std::string> others;
        const auto g = ReadLegacyGoniometer({{"chi", 0, 0}, {"omega", 10, 0.1}}, &others);
        REQUIRE(g.has_value());
        CHECK(others.empty());
    }
    SECTION("the only ramp beside a parked axis turns more than half a turn per image: not a scan") {
        const auto g = ReadLegacyGoniometer({{"chi", 0, 1584.0601}, {"omega", 45, 0}});
        REQUIRE(g.has_value());
        CHECK(g->GetName() == "omega");
        CHECK(!g->IsScanning());
    }
}

// The same file with the arm parked at zero: the chain is there, nothing in it turns, and the
// geometry must be exactly the square-on one. This is nearly every file, so it has to cost nothing.
TEST_CASE("JFJochReader_DetectorTwoThetaZeroIsSquareOn", "[HDF5][Full]") {
    const hsize_t nx = 8, ny = 6;
    std::vector<uint16_t> image(nx * ny, 5);
    WriteThirdPartyDataFile("two_theta_zero_000001.h5", image, 2, ny, nx);

    {
        HDF5File master("two_theta_zero_master.h5");
        HDF5Group entry(master, "entry");
        entry.SaveScalar("definition", "NXmx");
        HDF5Group instrument(entry, "instrument");
        HDF5Group beam(instrument, "beam");
        beam.SaveScalar("incident_wavelength", 0.6889)->Units("angstrom");
        HDF5Group transformations(instrument, "transformations");
        transformations.SaveVector("two_theta", std::vector<double>{0.0})
                ->Transformation("deg", ".", "detector", "", "rotation", {-1, 0, 0});
        transformations.SaveVector("det_z", std::vector<double>{160.0})
                ->Transformation("mm", "/entry/instrument/transformations/two_theta",
                                 "detector", "", "translation", {0, 0, 1});
        HDF5Group detector(instrument, "detector");
        detector.SaveScalar("depends_on", "/entry/instrument/transformations/det_z");
        detector.SaveScalar("description", "PILATUS 2M");
        detector.SaveScalar("beam_center_x", 4.0)->Units("pixels");
        detector.SaveScalar("beam_center_y", 3.0)->Units("pixels");
        detector.SaveScalar("distance", 0.160)->Units("m");
        detector.SaveScalar("x_pixel_size", 0.172)->Units("mm");
        detector.SaveScalar("y_pixel_size", 0.172)->Units("mm");
        detector.SaveScalar("sensor_thickness", 0.32)->Units("mm");
        detector.SaveScalar("count_time", 0.2);
        detector.SaveScalar("saturation_value", static_cast<int64_t>(65535));
        HDF5Group data(entry, "data");
        data.ExternalLink("two_theta_zero_000001.h5", "/data", "data_000001");
    }

    DiffractionGeometry geom;
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("two_theta_zero_master.h5"));
        geom = reader.GetDataset()->experiment.GetDiffractionGeometry();
    }

    CHECK(geom.GetPoniRot1_rad() == 0.0f);
    CHECK(geom.GetPoniRot2_rad() == 0.0f);
    CHECK(geom.GetPoniRot3_rad() == 0.0f);
    CHECK(geom.TwoTheta_rad(4.0f, 3.0f) == 0.0f);

    remove("two_theta_zero_000001.h5");
    remove("two_theta_zero_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochReader_NXmxLengthUnits", "[HDF5]") {
    CHECK(NXmxLengthUnit_m("", "x") == 1.0);
    CHECK(NXmxLengthUnit_m("m", "x") == 1.0);
    CHECK(NXmxLengthUnit_m("mm", "x") == 1e-3);
    CHECK(NXmxLengthUnit_m("um", "x") == 1e-6);
    CHECK(NXmxLengthUnit_m("\xc2\xb5m", "x") == 1e-6);
    CHECK(NXmxLengthUnit_m("micron", "x") == 1e-6);
    CHECK(NXmxLengthUnit_m("microns", "x") == 1e-6);
    CHECK_THROWS(NXmxLengthUnit_m("furlong", "x"));
}

// NXmx makes beam_center_x/y, distance and x_pixel_size optional, the detector module being what places
// the detector. A file as DIALS dxtbx.any2nexus writes it states none of the four: the module, under a
// name of its own, has pixel directions in mm whose offset puts pixel (0, 0), and they depend on a chain
// of a zero rotation and the distance translation. Its sensor thickness is in "microns".
TEST_CASE("JFJochReader_NXmxGeometryFromModule", "[HDF5][Full]") {
    const hsize_t nx = 8, ny = 6;
    std::vector<uint16_t> image(nx * ny, 5);
    WriteThirdPartyDataFile("module_geom_000001.h5", image, 2, ny, nx);

    {
        HDF5File master("module_geom_master.h5");
        HDF5Group entry(master, "entry");
        entry.SaveScalar("definition", "NXmx");
        HDF5Group instrument(entry, "instrument");
        HDF5Group beam(instrument, "beam");
        beam.SaveScalar("incident_wavelength", 1.0)->Units("angstrom");
        HDF5Group detector(instrument, "detector");
        detector.SaveScalar("description", "synthetic");
        detector.SaveScalar("sensor_material", "Si");
        detector.SaveScalar("sensor_thickness", 450.0)->Units("microns");
        detector.SaveScalar("count_time", 0.1);
        detector.SaveScalar("saturation_value", static_cast<int64_t>(65535));
        HDF5Group transformations(detector, "transformations");
        transformations.SaveVector("det_z", std::vector<double>{120.0})
                ->Transformation("mm", ".", "detector", "", "translation", {0, 0, 1});
        transformations.SaveVector("axis", std::vector<double>{0.0})
                ->Transformation("deg", "/entry/instrument/detector/transformations/det_z",
                                 "detector", "", "rotation", {0, 0, -1});
        HDF5Group module(detector, "panel_a");
        module.SaveVector("data_origin", std::vector<int32_t>{0, 0});
        module.SaveVector("data_size", std::vector<int32_t>{static_cast<int32_t>(ny), static_cast<int32_t>(nx)});
        // McStas: fast -x and slow -y are the identity orientation; pixel (0, 0) at (+0.35, +0.25) mm puts
        // the beam 3.5 pixels along fast and 2.5 along slow from it.
        module.SaveVector("fast_pixel_direction", std::vector<double>{0.1})
                ->Transformation("mm", "/entry/instrument/detector/transformations/axis",
                                 "", "", "translation", {-1, 0, 0}, {0.35, 0.25, 0.0}, "mm");
        module.SaveVector("slow_pixel_direction", std::vector<double>{0.1})
                ->Transformation("mm", "/entry/instrument/detector/transformations/axis",
                                 "", "", "translation", {0, -1, 0}, {0.35, 0.25, 0.0}, "mm");
        HDF5Group data(entry, "data");
        data.ExternalLink("module_geom_000001.h5", "/data", "data_000001");
    }

    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("module_geom_master.h5"));
        const auto &x = reader.GetDataset()->experiment;
        CHECK(x.GetBeamX_pxl() == Catch::Approx(3.5));
        CHECK(x.GetBeamY_pxl() == Catch::Approx(2.5));
        CHECK(x.GetDetectorDistance_mm() == Catch::Approx(120.0));
        CHECK(x.GetDetectorSetup().GetPixelSize_mm() == Catch::Approx(0.1));
        CHECK(x.GetDetectorSetup().GetSensorThickness_um() == Catch::Approx(450.0));
    }

    remove("module_geom_000001.h5");
    remove("module_geom_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A master written elsewhere with two modules, their frames stored side by side without the gap between
// them: the modules' transformation chains state the gap, and the reader places the second module by it.
// The beam centre, derived here from the first module, is in that module's pixels. A module stated outside
// the frames does not describe them: no modules then, the image is one panel.
TEST_CASE("JFJochReader_NXmxModulesFromChains", "[HDF5][Full]") {
    const hsize_t nx = 8, ny = 6;
    std::vector<uint16_t> image(nx * ny, 5);
    WriteThirdPartyDataFile("module_chain_000001.h5", image, 2, ny, nx);

    // b_column: the image column the file says module b starts at
    auto write_master = [&](int32_t b_column) {
        HDF5File master("module_chain_master.h5");
        HDF5Group entry(master, "entry");
        entry.SaveScalar("definition", "NXmx");
        HDF5Group instrument(entry, "instrument");
        HDF5Group beam(instrument, "beam");
        beam.SaveScalar("incident_wavelength", 1.0)->Units("angstrom");
        HDF5Group detector(instrument, "detector");
        detector.SaveScalar("description", "synthetic");
        detector.SaveScalar("sensor_material", "Si");
        detector.SaveScalar("sensor_thickness", 450.0)->Units("microns");
        detector.SaveScalar("count_time", 0.1);
        detector.SaveScalar("saturation_value", static_cast<int64_t>(65535));
        HDF5Group transformations(detector, "transformations");
        transformations.SaveVector("det_z", std::vector<double>{120.0})
                ->Transformation("mm", ".", "detector", "", "translation", {0, 0, 1});
        // McStas: fast -x and slow -y are the identity orientation. Module a has its pixel (0, 0) at
        // (+0.35, +0.25) mm; module b, four pixels wide like a, starts six pixels further along fast.
        transformations.SaveVector("module_a", std::vector<double>{0.0})
                ->Transformation("mm", "det_z", "detector", "", "translation", {0, 0, 1}, {0.35, 0.25, 0.0}, "mm");
        transformations.SaveVector("module_b", std::vector<double>{0.0})
                ->Transformation("mm", "det_z", "detector", "", "translation", {0, 0, 1}, {-0.25, 0.25, 0.0}, "mm");
        for (const std::string name: {"a", "b"}) {
            HDF5Group module(detector, "panel_" + name);
            module.SaveVector("data_origin", std::vector<int32_t>{0, name == "a" ? 0 : b_column});
            module.SaveVector("data_size", std::vector<int32_t>{static_cast<int32_t>(ny), 4});
            module.SaveVector("fast_pixel_direction", std::vector<double>{0.1})
                    ->Transformation("mm", "/entry/instrument/detector/transformations/module_" + name,
                                     "", "", "translation", {-1, 0, 0});
            module.SaveVector("slow_pixel_direction", std::vector<double>{0.1})
                    ->Transformation("mm", "/entry/instrument/detector/transformations/module_" + name,
                                     "", "", "translation", {0, -1, 0});
        }
        HDF5Group data(entry, "data");
        data.ExternalLink("module_chain_000001.h5", "/data", "data_000001");
    };

    write_master(4);
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("module_chain_master.h5"));
        const auto &x = reader.GetDataset()->experiment;
        CHECK(x.GetBeamX_pxl() == Catch::Approx(3.5));
        CHECK(x.GetBeamY_pxl() == Catch::Approx(2.5));
        CHECK(x.GetDetectorDistance_mm() == Catch::Approx(120.0));
        const DetectorModules &modules = x.GetModules();
        REQUIRE(modules.size() == 2);
        CHECK(modules[0].ox == Catch::Approx(0.0).margin(1e-6));
        CHECK(modules[1].x0 == 4);
        CHECK(modules[1].ox == Catch::Approx(6.0).margin(1e-6));
        CHECK(modules[1].oy == Catch::Approx(0.0).margin(1e-6));
        CHECK(modules[1].fx == Catch::Approx(1.0).margin(1e-6));
        CHECK(modules.Moved());
    }

    write_master(7);
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("module_chain_master.h5"));
        CHECK(reader.GetDataset()->experiment.GetModules().empty());
    }

    remove("module_chain_000001.h5");
    remove("module_chain_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// The same derivation on a master this system wrote, with the four fields taken out: the module geometry
// the writer puts in must give back the beam centre, distance and pixel size it was written from - also
// with the detector tilted, whose rotations are read separately.
TEST_CASE("JFJochReader_NXmxGeometryFromModule_RoundTrip", "[HDF5][Full]") {
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("module_geom_rt").ImagesPerTrigger(1).OverwriteExistingFiles(true);
    x.BeamX_pxl(100.25).BeamY_pxl(200.75).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV)
            .PoniRot1_rad(0.05).PoniRot2_rad(-0.02);
    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        EndMessage end_message;
        end_message.max_image_number = 0;
        std::unique_ptr<NXmx> master = std::make_unique<NXmx>(start_message);
        master->Finalize(end_message);
        master.reset();
    }
    {
        hid_t file = H5Fopen("module_geom_rt_master.h5", H5F_ACC_RDWR, H5P_DEFAULT);
        REQUIRE(file >= 0);
        for (const char *name: {"beam_center_x", "beam_center_y", "distance", "x_pixel_size"})
            REQUIRE(H5Ldelete(file, (std::string("/entry/instrument/detector/") + name).c_str(), H5P_DEFAULT) >= 0);
        H5Fclose(file);
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("module_geom_rt_master.h5"));
        const auto &y = reader.GetDataset()->experiment;
        CHECK(y.GetBeamX_pxl() == Catch::Approx(x.GetBeamX_pxl()).margin(1e-3));
        CHECK(y.GetBeamY_pxl() == Catch::Approx(x.GetBeamY_pxl()).margin(1e-3));
        CHECK(y.GetDetectorDistance_mm() == Catch::Approx(x.GetDetectorDistance_mm()));
        CHECK(y.GetDetectorSetup().GetPixelSize_mm() == Catch::Approx(x.GetDetectorSetup().GetPixelSize_mm()));
        CHECK(y.GetPoniRot1_rad() == Catch::Approx(0.05).margin(1e-6));
    }
    remove("module_geom_rt_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// NXmx requires neither count_time nor frame_time: a master carrying only one of them, or neither, opens,
// the one stated standing in for the other.
TEST_CASE("JFJochReader_NXmxWithoutCountTime", "[HDF5][Full]") {
    const bool drop_frame_time = GENERATE(false, true);
    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("no_count_time").ImagesPerTrigger(1).OverwriteExistingFiles(true);
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150).IncidentEnergy_keV(WVL_1A_IN_KEV)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        EndMessage end_message;
        end_message.max_image_number = 0;
        std::unique_ptr<NXmx> master = std::make_unique<NXmx>(start_message);
        master->Finalize(end_message);
        master.reset();
    }
    {
        hid_t file = H5Fopen("no_count_time_master.h5", H5F_ACC_RDWR, H5P_DEFAULT);
        REQUIRE(file >= 0);
        REQUIRE(H5Ldelete(file, "/entry/instrument/detector/count_time", H5P_DEFAULT) >= 0);
        if (drop_frame_time)
            REQUIRE(H5Ldelete(file, "/entry/instrument/detector/frame_time", H5P_DEFAULT) >= 0);
        H5Fclose(file);
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("no_count_time_master.h5"));
        if (!drop_frame_time)
            CHECK(reader.GetDataset()->experiment.GetFrameTime() == std::chrono::microseconds(500));
    }
    remove("no_count_time_master.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A file this system wrote states its own PONI angles twice: as the three scalars the reader takes
// them from, and as three rotations in the detector's depends_on chain. Following the chain must
// therefore skip them - applied on top of the scalars they would tilt the detector twice, which is
// how a correct 2theta reader breaks every tilted file this system has ever written. A test that only
// wrote an untilted detector could not see it.
TEST_CASE("JFJochReader_DetectorChainDoesNotDoubleTheTilt", "[HDF5][Full]") {
    const float rot1 = 0.031f, rot2 = -0.047f, rot3 = 0.019f;

    DiffractionExperiment x(DetJF(1));
    x.ImagesPerTrigger(2).OverwriteExistingFiles(true).FilePrefix("test_ponichain");
    x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16)
            .FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    x.PoniRot1_rad(rot1).PoniRot2_rad(rot2).PoniRot3_rad(rot3);

    RegisterHDF5Filter();
    std::vector<uint16_t> image(x.GetPixelsNum(), 0);

    StartMessage start_message;
    x.FillMessage(start_message);
    FileWriter file_set(start_message);
    DataMessage message{};
    for (int i = 0; i < x.GetImageNum(); i++) {
        message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = i;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
    }
    EndMessage end_message;
    end_message.max_image_number = x.GetImageNum();
    file_set.WriteHDF5(end_message);
    file_set.Finalize();

    DiffractionGeometry geom;
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_ponichain_master.h5"));
        geom = reader.GetDataset()->experiment.GetDiffractionGeometry();
    }
    CHECK(geom.GetPoniRot1_rad() == Catch::Approx(rot1).margin(1e-6));
    CHECK(geom.GetPoniRot2_rad() == Catch::Approx(rot2).margin(1e-6));
    CHECK(geom.GetPoniRot3_rad() == Catch::Approx(rot3).margin(1e-6));
    for (int64_t column = 0; column < 3; column++)
        CHECK((geom.GetDetectorMatrix().Column(column)
                   - PoniRotMatrix(rot1, rot2, rot3).Column(column)).Length() < 1e-5f);

    remove("test_ponichain_master.h5");
    remove("test_ponichain_data_000001.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A miniCBF header states more about the instrument than the "# " lines do: the CBF template block
// some beamlines write carries a full imgCIF axis table, saying which laboratory direction the image's
// columns and rows run along and which the spindle turns about. The reader assumed all three, and two
// instruments in the corpus are not what it assumed - one stores its image a quarter turn round, the
// other turns about the VERTICAL. Either way the spindle ends up 90 degrees from the image, which is
// not a sign and so is beyond the axis-sign rescue; both indexed nothing at all.
namespace {
    // Two frames of a sweep whose pixels are all zero. Every delta of a zero image is zero, so the
    // byte-offset stream is one 0x00 per pixel - which is a valid stream and enough to open a sweep.
    void WriteMiniCBFSweep(const std::string &prefix, const std::string &header_body,
                           int64_t nx, int64_t ny, const std::vector<double> &angles = {0.0, 0.1}) {
        for (int frame = 1; frame <= static_cast<int>(angles.size()); frame++) {
            std::ostringstream head;
            head << "###CBF: VERSION 1.5\n_array_data.header_convention \"PILATUS_1.2\"\n"
                 << "_array_data.header_contents\n"
                 << "# Detector: PILATUS3 6M, S/N 60-0119\n"
                 << "# Pixel_size 172e-6 m x 172e-6 m\n"
                 << "# Silicon sensor, thickness 0.000450 m\n"
                 << "# Exposure_time 0.1 s\n# Exposure_period 0.1 s\n# Count_cutoff 768595 counts\n"
                 << "# Wavelength 0.96864 A\n# Detector_distance 0.33161 m\n"
                 << "# Beam_xy (12.00, 8.00) pixels\n"
                 << "# Start_angle " << angles[frame - 1] << " deg.\n# Angle_increment 0.1000 deg.\n"
                 << "# Omega " << angles[frame - 1] << " deg.\n# Omega_increment 0.1000 deg.\n"
                 << "# Phi 0.0000 deg.\n# Phi_increment 0.0000 deg.\n"
                 << "# Chi 0.0000 deg.\n# Chi_increment 0.0000 deg.\n"
                 << header_body
                 << "_array_data.data\n--CIF-BINARY-FORMAT-SECTION--\n"
                 << "Content-Type: application/octet-stream;\n"
                 << "     conversions=\"x-CBF_BYTE_OFFSET\"\n"
                 << "Content-Transfer-Encoding: BINARY\n"
                 << "X-Binary-Size: " << nx * ny << "\n"
                 << "X-Binary-Element-Type: \"signed 32-bit integer\"\n"
                 << "X-Binary-Number-of-Elements: " << nx * ny << "\n"
                 << "X-Binary-Size-Fastest-Dimension: " << nx << "\n"
                 << "X-Binary-Size-Second-Dimension: " << ny << "\n\n";

            std::ostringstream name;
            name << prefix << "_" << std::setfill('0') << std::setw(4) << frame << ".cbf";
            std::ofstream f(name.str(), std::ios::binary);
            const std::string text = head.str();
            f.write(text.data(), static_cast<std::streamsize>(text.size()));
            f.write(reinterpret_cast<const char *>(minicbf::BINARY_SEPARATOR),
                    sizeof(minicbf::BINARY_SEPARATOR));
            const std::vector<char> zeros(static_cast<size_t>(nx * ny), 0);
            f.write(zeros.data(), static_cast<std::streamsize>(zeros.size()));
        }
    }

    void RemoveMiniCBFSweep(const std::string &prefix, int frames = 2) {
        for (int frame = 1; frame <= frames; frame++) {
            std::ostringstream name;
            name << prefix << "_" << std::setfill('0') << std::setw(4) << frame << ".cbf";
            remove(name.str().c_str());
        }
    }

    // The axis table in the form these headers write it, several tags to a line.
    std::string AxisTable(const std::string &rows, int64_t nx, int64_t ny) {
        return "loop_\n_axis.id\n_axis.type\n_axis.equipment\n_axis.depends_on\n"
               "_axis.vector[1] _axis.vector[2] _axis.vector[3]\n"
               "_axis.offset[1] _axis.offset[2] _axis.offset[3]\n"
             + rows +
               "loop_\n_array_structure_list.array_id\n_array_structure_list.index\n"
               "_array_structure_list.dimension\n_array_structure_list.precedence\n"
               "_array_structure_list.direction\n_array_structure_list.axis_set_id\n"
               "ARRAY1 1 " + std::to_string(nx) + " 1 increasing ELEMENT_X\n"
               "ARRAY1 2 " + std::to_string(ny) + " 2 increasing ELEMENT_Y\n"
               "loop_\n_array_structure_list_axis.axis_set_id\n_array_structure_list_axis.axis_id\n"
               "_array_structure_list_axis.displacement\n_array_structure_list_axis.displacement_increment\n"
               "ELEMENT_X ELEMENT_X 0.0 0.1720\nELEMENT_Y ELEMENT_Y 0.0 0.1720\n";
    }
}

// --force-still: several sweeps of frame files are one stills run, each read in file order whatever
// angles its headers state - a series written under one name whose angle goes back too.
TEST_CASE("JFJochCBFReader_SweepsAsOneStillsRun", "[HDF5][Full][portable]") {
    const int64_t nx = 24, ny = 16;
    WriteMiniCBFSweep("cbfstill_a", "", nx, ny);
    WriteMiniCBFSweep("cbfstill_b", "", nx, ny, {0.0, 0.1, 0.0, 0.1});

    // As a rotation sweep, the series that goes back is two sweeps and is refused.
    JFJochCBFReader rotation;
    CHECK_THROWS_AS(rotation.ReadFiles("cbfstill_b_0001.cbf"), JFJochException);

    std::vector<std::unique_ptr<JFJochReader>> inputs;
    for (const std::string f: {"cbfstill_a_0002.cbf", "cbfstill_b_0001.cbf"}) {
        auto r = std::make_unique<JFJochCBFReader>();
        REQUIRE_NOTHROW(r->ReadFiles(f, true));
        inputs.push_back(std::move(r));
    }
    CHECK(inputs[0]->GetNumberOfImages() == 2);
    CHECK(inputs[1]->GetNumberOfImages() == 4);
    JFJochMultiReader reader(std::move(inputs), true);
    CHECK(reader.GetNumberOfImages() == 6);
    CHECK(reader.FirstImage(1) == 2);
    CHECK(!reader.GetDataset()->experiment.GetGoniometer().has_value());
    JFJochReaderRawImage image;
    CHECK(reader.ReadRawImage(5, image));

    RemoveMiniCBFSweep("cbfstill_a");
    RemoveMiniCBFSweep("cbfstill_b", 4);
}

// A frame missing from a numbered series: every frame that is there is read. On the spindle the hole is a
// gap, so the frames after it keep their angles; read as stills, the frames are simply the ones there are.
TEST_CASE("JFJochCBFReader_SeriesWithAHole", "[HDF5][Full][portable]") {
    const int64_t nx = 24, ny = 16;
    WriteMiniCBFSweep("cbfhole", "", nx, ny, {0.0, 0.1, 0.2, 0.3});
    remove("cbfhole_0002.cbf");

    JFJochCBFReader rotation;
    REQUIRE_NOTHROW(rotation.ReadFiles("cbfhole_0001.cbf"));
    REQUIRE(rotation.GetNumberOfImages() == 4);
    CHECK(rotation.HasImage(0));
    CHECK(!rotation.HasImage(1));
    CHECK(rotation.HasImage(3));
    const auto g = rotation.GetDataset()->experiment.GetGoniometer();
    REQUIRE(g.has_value());
    CHECK(g->GetStart_deg() + 3 * g->GetIncrement_deg() == Catch::Approx(0.3));
    JFJochReaderRawImage image;
    CHECK(!rotation.ReadRawImage(1, image));
    CHECK(rotation.ReadRawImage(3, image));

    // Read as stills, the frames sit at their numbers too, so the hole is a gap the run counts.
    JFJochCBFReader stills;
    REQUIRE_NOTHROW(stills.ReadFiles("cbfhole_0001.cbf", true));
    CHECK(stills.GetNumberOfImages() == 4);
    CHECK(!stills.HasImage(1));
    CHECK(stills.ReadRawImage(2, image));

    RemoveMiniCBFSweep("cbfhole", 4);
}

// A frame that is there but truncated - its pixels cut short - is refused on reading, and only it: the
// frames around it read. The run skips it and counts it (IMAGES_UNREADABLE).
TEST_CASE("JFJochCBFReader_TruncatedFrame", "[HDF5][Full][portable]") {
    const int64_t nx = 24, ny = 16;
    WriteMiniCBFSweep("cbftrunc", "", nx, ny, {0.0, 0.1, 0.2});
    std::filesystem::resize_file("cbftrunc_0002.cbf", std::filesystem::file_size("cbftrunc_0002.cbf") - 200);

    JFJochCBFReader reader;
    REQUIRE_NOTHROW(reader.ReadFiles("cbftrunc_0001.cbf"));
    REQUIRE(reader.GetNumberOfImages() == 3);
    JFJochReaderRawImage image;
    CHECK(reader.ReadRawImage(0, image));
    CHECK_THROWS(reader.ReadRawImage(1, image));
    CHECK(reader.ReadRawImage(2, image));

    RemoveMiniCBFSweep("cbftrunc", 3);
}

TEST_CASE("JFJochCBFReader_Polarization", "[HDF5][Full][portable]") {
    const int64_t nx = 24, ny = 16;
    // The line states the fraction polarized in the horizontal plane; the correction wants the degree.
    WriteMiniCBFSweep("cbfpol", "# Polarization 0.990\n", nx, ny);
    JFJochCBFReader reader;
    REQUIRE_NOTHROW(reader.ReadFiles("cbfpol_0001.cbf"));
    REQUIRE(reader.GetDataset()->experiment.GetPolarizationFactor().has_value());
    CHECK(reader.GetDataset()->experiment.GetPolarizationFactor().value() == Catch::Approx(0.98));
    reader.Close();
    RemoveMiniCBFSweep("cbfpol");

    WriteMiniCBFSweep("cbfunpol", "# Polarization   0.500000\n", nx, ny);   // a laboratory tube
    JFJochCBFReader lab;
    REQUIRE_NOTHROW(lab.ReadFiles("cbfunpol_0001.cbf"));
    REQUIRE(lab.GetDataset()->experiment.GetPolarizationFactor().has_value());
    CHECK(lab.GetDataset()->experiment.GetPolarizationFactor().value() == Catch::Approx(0.0).margin(1e-6));
    lab.Close();
    RemoveMiniCBFSweep("cbfunpol");

    WriteMiniCBFSweep("cbfnopol", "# Polarization None\n", nx, ny);
    JFJochCBFReader none;
    REQUIRE_NOTHROW(none.ReadFiles("cbfnopol_0001.cbf"));
    CHECK_FALSE(none.GetDataset()->experiment.GetPolarizationFactor().has_value());
    none.Close();
    RemoveMiniCBFSweep("cbfnopol");
}

// A PILATUS header that also carries the imgCIF axis and scan tables (Diamond writes them) is still read
// as the PILATUS header it is: the "# Pixel_size" line decides, and the detector keeps its name.
TEST_CASE("JFJochCBFReader_PilatusHeaderWithScanTable", "[HDF5][Full][portable]") {
    const int64_t nx = 24, ny = 16;
    WriteMiniCBFSweep("cbfscan", "# Detector_2theta 0.0000 deg.\n# Oscillation_axis OMEGA\n"
                      + AxisTable("GON_OMEGA rotation goniometer . 1 0 0 . . .\n"
                                  "DET_Z translation detector . 0 0 -1 0 0 0\n"
                                  "ELEMENT_X translation detector DET_Z 1 0 0 -1 1 0\n"
                                  "ELEMENT_Y translation detector ELEMENT_X 0 -1 0 0 0 0\n", nx, ny)
                      + "loop_\n_diffrn_scan_axis.axis_id\n_diffrn_scan_axis.angle_start\n"
                        "_diffrn_scan_axis.angle_range\n_diffrn_scan_axis.angle_increment\n"
                        "GON_OMEGA 0.0 0.1 0.1\n",
                      nx, ny);
    JFJochCBFReader reader;
    REQUIRE_NOTHROW(reader.ReadFiles("cbfscan_0001.cbf"));
    CHECK(reader.GetDataset()->experiment.GetDetectorDescription().find("PILATUS3 6M") != std::string::npos);
    reader.Close();
    RemoveMiniCBFSweep("cbfscan");
}

TEST_CASE("JFJochCBFReader_AxisTableStatesTheMounting", "[HDF5][Full][portable]") {
    const int64_t nx = 24, ny = 16;

    SECTION("a pixel at Count_cutoff is saturated") {
        // The count-rate correction clips an over-range pixel to the cutoff, so the cutoff is a
        // value a pixel can hold and the limit is the cutoff itself, not one above it.
        WriteMiniCBFSweep("cbfsat", "# Detector_2theta 0.0000 deg.\n# Oscillation_axis OMEGA\n",
                          nx, ny);
        JFJochCBFReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("cbfsat_0001.cbf"));
        CHECK(reader.GetDataset()->experiment.GetSaturationLimit() == 768595);
        reader.Close();
    }

    // A header that states nothing: the assumption, and the behaviour of nearly every file there is.
    SECTION("no table, no hint - the assumption stands") {
        WriteMiniCBFSweep("cbfaxis_plain", "# Detector_2theta 0.0000 deg.\n# Oscillation_axis OMEGA\n",
                          nx, ny);
        JFJochCBFReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("cbfaxis_plain_0001.cbf"));
        const auto x = reader.GetDataset()->experiment;
        REQUIRE(x.GetGoniometer().has_value());
        CHECK((x.GetGoniometer()->GetAxis() - Coord(-1, 0, 0)).Length() < 1e-6f);
        CHECK(x.GetDetectorSetup().GetImageOrientation().IsIdentity());
        CHECK(x.GetDiffractionGeometry().GetPoniRot2_rad() == 0.0f);
        reader.Close();
        RemoveMiniCBFSweep("cbfaxis_plain");
    }

    // A spindle that turns about the VERTICAL, with the image mounted the usual way round. imgCIF Y is
    // up and the internal frame's y is down, so the stated (0,1,0) is internal (0,-1,0) - and NOT the
    // (-1,0,0) that was assumed, which is 90 degrees away and indexes nothing.
    SECTION("vertical spindle, standard image") {
        WriteMiniCBFSweep("cbfaxis_vert",
                          "# Detector_2theta 0.0000 deg.\n# Oscillation_axis X.CW +SLOW\n"
                          + AxisTable("GON_OMEGA rotation goniometer . 0 1 0 . . .\n"
                                      "DET_Z translation detector . 0 0 -1 0 0 0\n"
                                      "ELEMENT_X translation detector DET_Z 1 0 0 -1 1 0\n"
                                      "ELEMENT_Y translation detector ELEMENT_X 0 -1 0 0 0 0\n", nx, ny),
                          nx, ny);
        JFJochCBFReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("cbfaxis_vert_0001.cbf"));
        const auto x = reader.GetDataset()->experiment;
        REQUIRE(x.GetGoniometer().has_value());
        CHECK((x.GetGoniometer()->GetAxis() - Coord(0, -1, 0)).Length() < 1e-6f);
        // The image itself is standard, so nothing about it is turned - the axis was the whole error.
        CHECK(x.GetDetectorSetup().GetImageOrientation().IsIdentity());
        reader.Close();
        RemoveMiniCBFSweep("cbfaxis_vert");
    }

    // The same vertical spindle, stated only by the "+SLOW" token, which is all a header with no axis
    // table says. Two datasets from that instrument are in this state.
    SECTION("vertical spindle from the +SLOW token alone") {
        WriteMiniCBFSweep("cbfaxis_slow", "# Detector_2theta 0.0000 deg.\n# Oscillation_axis X.CW +SLOW\n",
                          nx, ny);
        JFJochCBFReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("cbfaxis_slow_0001.cbf"));
        const auto x = reader.GetDataset()->experiment;
        REQUIRE(x.GetGoniometer().has_value());
        CHECK((x.GetGoniometer()->GetAxis() - Coord(0, -1, 0)).Length() < 1e-6f);
        reader.Close();
        RemoveMiniCBFSweep("cbfaxis_slow");
    }

    // An image stored a quarter turn round, on a detector swung out to 30 degrees. The two are read
    // together or not at all: the arm turns about a laboratory axis, and which way that runs across
    // the stored image is exactly what the mounting says.
    SECTION("quarter-turned image on a swung arm") {
        WriteMiniCBFSweep("cbfaxis_turn",
                          "# Detector_2theta 30.0000 deg.\n# Oscillation_axis OMEGA\n"
                          + AxisTable("GON_OMEGA rotation goniometer . 1 0 0 . . .\n"
                                      "DET_2THETA rotation detector . 1 0 0 . . .\n"
                                      "DET_Z translation detector DET_2THETA 0 0 -1 0 0 0\n"
                                      "ELEMENT_X translation detector DET_Z 0 1 0 -1 1 0\n"
                                      "ELEMENT_Y translation detector ELEMENT_X 1 0 0 0 0 0\n", nx, ny),
                          nx, ny);
        JFJochCBFReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("cbfaxis_turn_0001.cbf"));
        const auto x = reader.GetDataset()->experiment;
        REQUIRE(x.GetGoniometer().has_value());
        CHECK((x.GetGoniometer()->GetAxis() - Coord(1, 0, 0)).Length() < 1e-6f);
        // fast = imgCIF (0,1,0) = internal (0,-1,0), slow = imgCIF (1,0,0) = internal (1,0,0)
        CHECK(x.GetDetectorSetup().GetImageOrientation() == DetectorOrientation(false, 3));
        // and the arm turns about its own stated axis, internal +x, by the stated 30 degrees
        const auto geom = x.GetDiffractionGeometry();
        const RotMatrix expected = RotMatrix(static_cast<float>(30.0 * PI / 180.0), {1, 0, 0})
                                 * DetectorOrientation(false, 3).Matrix();
        for (int64_t column = 0; column < 3; column++)
            CHECK((geom.GetDetectorMatrix().Column(column) - expected.Column(column)).Length() < 1e-5f);
        reader.Close();
        RemoveMiniCBFSweep("cbfaxis_turn");
    }
}

namespace {
    // A byte-offset CBF whose header lines the caller chooses, so a header that is MISSING something
    // can be built. WriteMiniCBFSweep above always writes a complete PILATUS head.
    void WriteRawMiniCBF(const std::string &name, const std::string &head_lines,
                         int64_t nx, int64_t ny) {
        std::ostringstream head;
        head << "###CBF: VERSION 1.5\n_array_data.header_contents\n" << head_lines
             << "_array_data.data\n--CIF-BINARY-FORMAT-SECTION--\n"
             << "Content-Type: application/octet-stream;\n"
             << "     conversions=\"x-CBF_BYTE_OFFSET\"\n"
             << "Content-Transfer-Encoding: BINARY\n"
             << "X-Binary-Size: " << nx * ny << "\n"
             << "X-Binary-Element-Type: \"signed 32-bit integer\"\n"
             << "X-Binary-Number-of-Elements: " << nx * ny << "\n"
             << "X-Binary-Size-Fastest-Dimension: " << nx << "\n"
             << "X-Binary-Size-Second-Dimension: " << ny << "\n\n";
        std::ofstream f(name, std::ios::binary);
        const std::string text = head.str();
        f.write(text.data(), static_cast<std::streamsize>(text.size()));
        f.write(reinterpret_cast<const char *>(minicbf::BINARY_SEPARATOR),
                sizeof(minicbf::BINARY_SEPARATOR));
        const std::vector<char> zeros(static_cast<size_t>(nx * ny), 0);
        f.write(zeros.data(), static_cast<std::streamsize>(zeros.size()));
    }
}

// Three ways a CBF that is not a detector image, or is one with a hole in its head, used to be
// opened anyway - each of them silently, which is the failure this project cares most about.
TEST_CASE("JFJochCBFReader_incomplete_header_is_refused_not_misread", "[HDF5][Full][portable]") {
    const int64_t nx = 24, ny = 16;

    SECTION("a byte-offset CBF with no PILATUS header is not ours to read") {
        // XDS writes its correction files in exactly this shape: a real byte-offset binary section
        // and not one '#' line. Claiming it opened it with a pixel size of zero, which collapses
        // every resolution and scattering vector the run computes.
        WriteRawMiniCBF("cbfbare_0001.cbf", "", nx, ny);
        CHECK_FALSE(JFJochCBFReader::CanRead("cbfbare_0001.cbf"));
        JFJochCBFReader reader;
        CHECK_THROWS_AS(reader.ReadFiles("cbfbare_0001.cbf"), JFJochException);
        remove("cbfbare_0001.cbf");
    }

    SECTION("a header number that does not parse is a malformed header, not a raw std throw") {
        // The captures are character classes, not number grammars: "[\\d.eE+-]+" matches a bare ".".
        // std::stod answers that with std::invalid_argument, which CanRead does not catch - so merely
        // LOOKING at the file threw out of the format probe.
        WriteRawMiniCBF("cbfbadnum_0001.cbf",
                        "# Pixel_size 172e-6 m x 172e-6 m\n# Wavelength . A\n"
                        "# Detector_distance 0.3 m\n# Count_cutoff 1000 counts\n", nx, ny);
        CHECK_NOTHROW(JFJochCBFReader::CanRead("cbfbadnum_0001.cbf"));
        CHECK_FALSE(JFJochCBFReader::CanRead("cbfbadnum_0001.cbf"));
        remove("cbfbadnum_0001.cbf");
    }

    SECTION("no Count_cutoff does not mean every pixel is saturated") {
        // SaturationLimitFromValue(0) is 1, so an absent line marked every pixel at or above one
        // count as an overload and the integration accept gate then dropped the whole reflection.
        WriteMiniCBFSweep("cbfnocut", "# Oscillation_axis OMEGA\n", nx, ny);
        // ...rewrite frame 1 without the Count_cutoff line, keeping everything else.
        WriteRawMiniCBF("cbfnocut_0001.cbf",
                        "# Detector: PILATUS3 6M, S/N 60-0119\n"
                        "# Pixel_size 172e-6 m x 172e-6 m\n"
                        "# Silicon sensor, thickness 0.000450 m\n"
                        "# Wavelength 0.96864 A\n# Detector_distance 0.33161 m\n"
                        "# Beam_xy (12.00, 8.00) pixels\n"
                        "# Start_angle 0 deg.\n# Angle_increment 0.1000 deg.\n", nx, ny);
        JFJochCBFReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("cbfnocut_0001.cbf"));
        const auto x = reader.GetDataset()->experiment;
        CHECK(x.GetSaturationLimit() > 1);
        reader.Close();
        RemoveMiniCBFSweep("cbfnocut");
    }
}

// A phi scan on a kappa head turns about an axis that depends on where the kappa arm stands, and a
// miniCBF header states the kappa angle but not the arm. Reading it about the uninclined phi axis is
// a silent misread, so it is refused; an omega scan is not affected by kappa at all.
TEST_CASE("JFJochCBFReader_phi_scan_at_kappa_is_refused", "[HDF5][Full][portable]") {
    const int64_t nx = 24, ny = 16;
    const auto write = [&](const std::string &prefix, const std::string &scan_lines) {
        for (int frame = 1; frame <= 2; frame++) {
            std::ostringstream name;
            name << prefix << "_" << std::setfill('0') << std::setw(4) << frame << ".cbf";
            WriteRawMiniCBF(name.str(),
                            "# Pixel_size 172e-6 m x 172e-6 m\n# Wavelength 0.96864 A\n"
                            "# Detector_distance 0.33161 m\n# Count_cutoff 1000 counts\n"
                            "# Beam_xy (12.00, 8.00) pixels\n# Start_angle " + std::to_string(0.1 * frame)
                            + " deg.\n# Angle_increment 0.1000 deg.\n# Kappa 30.0000 deg.\n" + scan_lines,
                            nx, ny);
        }
    };
    write("cbfkappa_phi", "# Phi_increment 0.1000 deg.\n# Omega_increment 0.0000 deg.\n");
    write("cbfkappa_omega", "# Phi_increment 0.0000 deg.\n# Omega_increment 0.1000 deg.\n");
    {
        JFJochCBFReader reader;
        CHECK_THROWS_AS(reader.ReadFiles("cbfkappa_phi_0001.cbf"), JFJochException);
    }
    {
        JFJochCBFReader reader;
        CHECK_NOTHROW(reader.ReadFiles("cbfkappa_omega_0001.cbf"));
    }
    for (const char *f: {"cbfkappa_phi_0001.cbf", "cbfkappa_phi_0002.cbf",
                         "cbfkappa_omega_0001.cbf", "cbfkappa_omega_0002.cbf"})
        remove(f);
}

TEST_CASE("MiniCBF_header_longer_than_the_first_probe", "[HDF5][Full][portable]") {
    // The header is read with a small first probe, and again with the large one when it does not end
    // inside it; what stands past the first 16 kB must come out exactly as before.
    std::string filler;
    for (int i = 0; i < 1000; i++)
        filler += "# Comment line padding the header out past the first probe\n";
    WriteRawMiniCBF("cbflong_0001.cbf", "# Pixel_size 172e-6 m x 172e-6 m\n" + filler
                    + "# Wavelength 0.96864 A\n# Detector_distance 0.33161 m\n", 24, 16);
    const auto h = minicbf::ReadHeader("cbflong_0001.cbf");
    CHECK(h.pixel_x_m == Catch::Approx(172e-6));
    CHECK(h.wavelength_A == Catch::Approx(0.96864));
    CHECK(h.distance_m == Catch::Approx(0.33161));
    remove("cbflong_0001.cbf");
}

// marCCD: a TIFF whose instrument header sits in the gap between the TIFF header and the pixels.
// The fixtures below are written byte for byte rather than through libtiff, because the layout IS
// what the reader has to cope with - the private tag that states where the instrument header
// begins, and pixels that start well past the end of the IFD.
namespace {
    constexpr size_t MARCCD_HEADER_OFF = 1024;
    constexpr size_t MARCCD_DATA_OFF = 4096;

    void PutU16(std::vector<uint8_t> &b, size_t off, uint16_t v) {
        b[off] = v & 0xff; b[off + 1] = (v >> 8) & 0xff;
    }
    void PutU32(std::vector<uint8_t> &b, size_t off, uint32_t v) {
        for (int i = 0; i < 4; i++) b[off + i] = (v >> (8 * i)) & 0xff;
    }
    void PutI32(std::vector<uint8_t> &b, size_t off, int32_t v) {
        PutU32(b, off, static_cast<uint32_t>(v));
    }

    struct MarCCDFields {
        int32_t start_phi_mdeg = 0;
        int32_t end_phi_mdeg = 200;
        int32_t rotation_range_mdeg = 200;
        int32_t two_theta_mdeg = 0;
        int32_t distance_um = 300000;
        int32_t beam_x_mpx = 12000;       // thousandths of a pixel
        int32_t beam_y_mpx = 8000;
        int32_t pixel_nm = 73242;
        int32_t wavelength_e5A = 97872;
        int32_t saturated = 65535;
        int32_t depth = 2;
        int32_t rotation_axis = 4;        // the circle that turned, as the header's own index (phi)
        bool zero_end_block = false;      // a writer that fills the start angles and nothing else
        uint32_t header_offset_tag = MARCCD_HEADER_OFF;   // what tag 34710 claims, true or not
        bool write_instrument_header = true;
    };

    // One frame. The image is all zeros: the reader is being asked about geometry, and a pixel
    // pattern would say nothing extra about that.
    void WriteMarCCDFrame(const std::string &name, int64_t nx, int64_t ny, const MarCCDFields &f) {
        const size_t npixel = static_cast<size_t>(nx) * static_cast<size_t>(ny);
        std::vector<uint8_t> file(MARCCD_DATA_OFF + npixel * 2, 0);

        // TIFF header: little-endian, IFD at byte 8.
        file[0] = 'I'; file[1] = 'I'; PutU16(file, 2, 42); PutU32(file, 4, 8);
        struct Entry { uint16_t tag; uint16_t type; uint32_t count; uint32_t value; };
        const std::vector<Entry> ifd = {
            {256, 4, 1, static_cast<uint32_t>(nx)},          // ImageWidth
            {257, 4, 1, static_cast<uint32_t>(ny)},          // ImageLength
            {258, 3, 1, 16},                                 // BitsPerSample
            {259, 3, 1, 1},                                  // Compression: none
            {262, 3, 1, 1},                                  // Photometric: min-is-black
            {273, 4, 1, MARCCD_DATA_OFF},                    // StripOffsets
            {277, 3, 1, 1},                                  // SamplesPerPixel
            {278, 4, 1, static_cast<uint32_t>(ny)},          // RowsPerStrip: one strip
            {279, 4, 1, static_cast<uint32_t>(npixel * 2)},  // StripByteCounts
            {34710, 4, 1, f.header_offset_tag},              // where the instrument header begins
        };
        PutU16(file, 8, static_cast<uint16_t>(ifd.size()));
        size_t e = 10;
        for (const auto &t : ifd) {
            PutU16(file, e, t.tag); PutU16(file, e + 2, t.type); PutU32(file, e + 4, t.count);
            // A SHORT value sits in the first two bytes of the value field, a LONG fills it.
            if (t.type == 3) PutU16(file, e + 8, static_cast<uint16_t>(t.value));
            else PutU32(file, e + 8, t.value);
            e += 12;
        }
        PutU32(file, e, 0);                                  // no next IFD

        if (f.write_instrument_header) {
            const size_t h = MARCCD_HEADER_OFF;
            std::memcpy(file.data() + h + 4, "MMX", 3);
            PutI32(file, h + 80, static_cast<int32_t>(nx));      // nfast
            PutI32(file, h + 84, static_cast<int32_t>(ny));      // nslow
            PutI32(file, h + 88, f.depth);
            PutI32(file, h + 104, f.saturated);
            PutI32(file, h + 640, f.distance_um);
            PutI32(file, h + 644, f.beam_x_mpx);
            PutI32(file, h + 648, f.beam_y_mpx);
            PutI32(file, h + 656, 1000);                         // exposure, ms
            PutI32(file, h + 668, f.two_theta_mdeg);             // start_twotheta
            PutI32(file, h + 684, f.start_phi_mdeg);             // start_phi
            if (!f.zero_end_block) {
                PutI32(file, h + 700, f.two_theta_mdeg);         // end_twotheta
                PutI32(file, h + 716, f.end_phi_mdeg);           // end_phi
            }
            PutI32(file, h + 732, f.rotation_axis);
            PutI32(file, h + 736, f.rotation_range_mdeg);
            PutI32(file, h + 772, f.pixel_nm);
            PutI32(file, h + 776, f.pixel_nm);
            PutI32(file, h + 908, f.wavelength_e5A);
        }

        std::ofstream out(name, std::ios::binary);
        out.write(reinterpret_cast<const char *>(file.data()),
                  static_cast<std::streamsize>(file.size()));
    }

    // Two frames 0.2 deg apart, under whatever naming scheme the caller asks for.
    void WriteMarCCDSweep(const std::string &prefix, const std::string &suffix,
                          int64_t nx, int64_t ny, MarCCDFields f = {}) {
        for (int frame = 1; frame <= 2; frame++) {
            f.start_phi_mdeg = (frame - 1) * 200;
            f.end_phi_mdeg = frame * 200;
            std::ostringstream name;
            name << prefix << std::setfill('0') << std::setw(3) << frame << suffix;
            WriteMarCCDFrame(name.str(), nx, ny, f);
        }
    }

    void RemoveMarCCDSweep(const std::string &prefix, const std::string &suffix) {
        for (int frame = 1; frame <= 2; frame++) {
            std::ostringstream name;
            name << prefix << std::setfill('0') << std::setw(3) << frame << suffix;
            remove(name.str().c_str());
        }
    }
}

TEST_CASE("JFJochMarCCDReader_Geometry", "[HDF5][Full][portable]") {
    const int64_t nx = 24, ny = 16;

    SECTION("the header's geometry reaches the experiment in the units the rest of the code uses") {
        WriteMarCCDSweep("marccd_", ".mccd", nx, ny);
        REQUIRE(JFJochMarCCDReader::CanRead("marccd_001.mccd"));
        JFJochMarCCDReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("marccd_001.mccd"));
        CHECK(reader.GetNumberOfImages() == 2);

        const auto x = reader.GetDataset()->experiment;
        CHECK(x.GetDetectorDistance_mm() == Catch::Approx(300.0));
        CHECK(x.GetBeamX_pxl() == Catch::Approx(12.0));
        CHECK(x.GetBeamY_pxl() == Catch::Approx(8.0));
        CHECK(x.GetPixelSize_mm() == Catch::Approx(0.073242).epsilon(1e-4));
        CHECK(x.GetWavelength_A() == Catch::Approx(0.97872).epsilon(1e-5));
        REQUIRE(x.GetGoniometer().has_value());
        // The circle that moved between start and end is the scanned one, and the step comes from
        // the two frames rather than from the header's nominal range.
        CHECK(x.GetGoniometer()->GetName() == "phi");
        CHECK(x.GetGoniometer()->GetIncrement_deg() == Catch::Approx(0.2));
        CHECK(x.GetGoniometer()->GetStart_deg() == Catch::Approx(0.0));
        reader.Close();
        RemoveMarCCDSweep("marccd_", ".mccd");
    }

    SECTION("a frame number as the file extension names a sweep just as well") {
        // What the mar software writes by default: D1.001, D1.002, ... The frame number is the last
        // number in the name either way, which is the one rule the sweep template uses.
        WriteMarCCDSweep("marccdnum.", "", nx, ny);
        REQUIRE(JFJochMarCCDReader::CanRead("marccdnum.001"));
        JFJochMarCCDReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("marccdnum.001"));
        CHECK(reader.GetNumberOfImages() == 2);
        reader.Close();
        RemoveMarCCDSweep("marccdnum.", "");
    }

    SECTION("the pixels come back as the int32 the rest of the code reads") {
        WriteMarCCDSweep("marccdpix_", ".mccd", nx, ny);
        JFJochMarCCDReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("marccdpix_001.mccd"));
        JFJochReaderRawImage image;
        REQUIRE(reader.ReadRawImage(0, image));
        CHECK(image.image.GetWidth() == nx);
        CHECK(image.image.GetHeight() == ny);
        CHECK(image.image.GetMode() == CompressedImageMode::Int32);
        reader.Close();
        RemoveMarCCDSweep("marccdpix_", ".mccd");
    }

    SECTION("a pixel at the header's saturated value is saturated") {
        // The field is the marker a saturated pixel carries, not the last valid count, so the limit
        // it sets has to be the value itself: raised by one, a 16-bit image's 65535 becomes
        // unreachable and a detector block stuck at the marker is integrated as signal.
        WriteMarCCDSweep("marccdsat_", ".mccd", nx, ny);
        JFJochMarCCDReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("marccdsat_001.mccd"));
        CHECK(reader.GetDataset()->experiment.GetSaturationLimit() == 65535);
        reader.Close();
        RemoveMarCCDSweep("marccdsat_", ".mccd");
    }

    SECTION("a swung-out 2-theta arm is not the circle the sweep turned") {
        // Some writers fill the start angles and leave the whole end block at zero. Reading the
        // scanned circle as the first start/end pair that differs then picks two_theta, which is the
        // first pair in the block, and a detector on a 2-theta arm was named as the spindle - with a
        // start angle that does not move from frame to frame.
        MarCCDFields f;
        f.two_theta_mdeg = 20000;      // the detector swung out by 20 deg
        f.zero_end_block = true;
        f.rotation_axis = 0;           // ... and the index never filled in either
        WriteMarCCDSweep("marccd2t_", ".mccd", nx, ny, f);
        JFJochMarCCDReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("marccd2t_001.mccd"));
        const auto x = reader.GetDataset()->experiment;
        REQUIRE(x.GetGoniometer().has_value());
        CHECK(x.GetGoniometer()->GetName() == "phi");
        CHECK(x.GetGoniometer()->GetStart_deg() == Catch::Approx(0.0));
        CHECK(x.GetGoniometer()->GetIncrement_deg() == Catch::Approx(0.2));
        reader.Close();
        RemoveMarCCDSweep("marccd2t_", ".mccd");
    }

    SECTION("a header offset the file cannot hold is refused, not allocated") {
        // The offset comes from TIFF tag 34710 and is read on every input the program is given, so a
        // foreign or corrupt TIFF can name gigabytes on a file nobody has said is marCCD.
        MarCCDFields f;
        f.header_offset_tag = 4000000000u;
        WriteMarCCDFrame("marccdfaroff_001.mccd", nx, ny, f);
        CHECK_FALSE(JFJochMarCCDReader::CanRead("marccdfaroff_001.mccd"));
        remove("marccdfaroff_001.mccd");
    }

    SECTION("a TIFF that is not marCCD is refused, not misread") {
        // The name rule alone matches any numbered TIFF in the directory, so a file with no
        // instrument header must not be opened with a pixel size and a distance of zero.
        MarCCDFields f;
        f.write_instrument_header = false;
        WriteMarCCDFrame("marccdplain_001.tif", nx, ny, f);
        CHECK_FALSE(JFJochMarCCDReader::CanRead("marccdplain_001.tif"));
        JFJochMarCCDReader reader;
        CHECK_THROWS(reader.ReadFiles("marccdplain_001.tif"));
        remove("marccdplain_001.tif");
    }
}

// SMV: an ASCII "KEY=value;" block between braces, then the pixels. The fixtures are written by
// hand here, as for marCCD, because the layout is what the reader has to cope with.
namespace {
    struct SMVFields {
        int nx = 24, ny = 16;
        double pixel_mm = 0.1;
        double distance_mm = 250.0;
        double osc_start = 5.0, osc_range = 0.2;
        double wavelength = 0.9998;
        double beam_x_mm = 1.2, beam_y_mm = 0.8;
        std::string byte_order = "little_endian";
        int saturation = 65535;           // CCD_IMAGE_SATURATION; 0 leaves the line out
        bool write_header = true;
        std::string extra;                // further header lines, written after the ADSC ones
        std::vector<uint16_t> pixels;     // empty: all zero
    };

    void WriteSMVFrame(const std::string &name, const SMVFields &f) {
        std::ostringstream h;
        h << "{\n";
        if (f.write_header) {
            h << "HEADER_BYTES=  512;\nDIM=2;\nBYTE_ORDER=" << f.byte_order << ";\n"
              << "TYPE=unsigned_short;\nSIZE1=" << f.nx << ";\nSIZE2=" << f.ny << ";\n"
              << "PIXEL_SIZE=" << f.pixel_mm << ";\nDISTANCE=" << f.distance_mm << ";\n"
              << "OSC_START=" << f.osc_start << ";\nOSC_RANGE=" << f.osc_range << ";\n"
              << "WAVELENGTH=" << f.wavelength << ";\n"
              << "BEAM_CENTER_X=" << f.beam_x_mm << ";\nBEAM_CENTER_Y=" << f.beam_y_mm << ";\n";
            if (f.saturation > 0)
                h << "CCD_IMAGE_SATURATION=" << f.saturation << ";\n";
            h << f.extra;
        } else {
            h << "SOMETHING_ELSE=1;\n";       // a brace block that is not an image header
        }
        h << "}\n";
        std::string head = h.str();
        head.resize(512, '\f');               // pad to HEADER_BYTES, as every writer does
        std::ofstream out(name, std::ios::binary);
        out.write(head.data(), static_cast<std::streamsize>(head.size()));
        std::vector<uint16_t> pixels = f.pixels;
        pixels.resize(static_cast<size_t>(f.nx) * f.ny, 0);
        out.write(reinterpret_cast<const char *>(pixels.data()), static_cast<std::streamsize>(pixels.size() * 2));
    }

    void WriteSMVSweep(const std::string &prefix, const std::string &suffix, SMVFields f = {}) {
        for (int frame = 1; frame <= 2; frame++) {
            f.osc_start = 5.0 + (frame - 1) * 0.2;
            std::ostringstream name;
            name << prefix << std::setfill('0') << std::setw(3) << frame << suffix;
            WriteSMVFrame(name.str(), f);
        }
    }

    void RemoveSMVSweep(const std::string &prefix, const std::string &suffix) {
        for (int frame = 1; frame <= 2; frame++) {
            std::ostringstream name;
            name << prefix << std::setfill('0') << std::setw(3) << frame << suffix;
            remove(name.str().c_str());
        }
    }
}

namespace {
// Frames 1, 3 and 6 of a six-frame sweep, one every step from 10 deg, are cut to no bytes. The sweep then starts at
// frame 2, frame 3 is a gap that moves nothing, and frame 6 is still counted.
template <class Reader>
void CheckEmptyFiles(Reader &reader, const std::vector<std::string> &names, double step) {
    for (const int i : {0, 2, 5})
        std::ofstream(names[i], std::ios::binary | std::ios::trunc).close();
    for (const auto &named : {names[0], names[3]}) {       // naming an empty file names its sweep too
        REQUIRE_NOTHROW(reader.ReadFiles(named));
        REQUIRE(reader.GetNumberOfImages() == 5);
        const auto g = reader.GetDataset()->experiment.GetGoniometer();
        REQUIRE(g.has_value());
        CHECK(g->GetStart_deg() == Catch::Approx(10.0 + step));
        CHECK(g->GetIncrement_deg() == Catch::Approx(step));
        CHECK(reader.LoadImage(0) != nullptr);
        CHECK(reader.LoadImage(1) == nullptr);
        CHECK(reader.LoadImage(2) != nullptr);
        CHECK(reader.LoadImage(3) != nullptr);
        CHECK(reader.LoadImage(4) == nullptr);
        reader.Close();
    }
    for (const auto &n : names)
        remove(n.c_str());
}
}  // namespace

TEST_CASE("JFJochSMVReader_EmptyFiles", "[HDF5][Full][portable]") {
    std::vector<std::string> names;
    for (int frame = 1; frame <= 6; frame++) {
        SMVFields f;
        f.osc_start = 10.0 + (frame - 1) * 0.2;
        names.push_back("smvempty_00" + std::to_string(frame) + ".img");
        WriteSMVFrame(names.back(), f);
    }
    JFJochSMVReader reader;
    CheckEmptyFiles(reader, names, 0.2);
}

TEST_CASE("JFJochMarCCDReader_EmptyFiles", "[HDF5][Full][portable]") {
    std::vector<std::string> names;
    for (int frame = 1; frame <= 6; frame++) {
        MarCCDFields f;
        f.start_phi_mdeg = 10000 + (frame - 1) * 200;
        f.end_phi_mdeg = 10000 + frame * 200;
        names.push_back("marccdempty_00" + std::to_string(frame) + ".mccd");
        WriteMarCCDFrame(names.back(), 24, 16, f);
    }
    JFJochMarCCDReader reader;
    CheckEmptyFiles(reader, names, 0.2);
}

TEST_CASE("JFJochSMVReader_Geometry", "[HDF5][Full][portable]") {
    SECTION("a pixel at CCD_IMAGE_SATURATION is saturated, stated or not") {
        // The pixels are handed out as 32-bit, so without an explicit limit the fallback would be
        // INT32_MAX and no 16-bit image could ever reach it.
        WriteSMVSweep("smvsat_", ".img");
        JFJochSMVReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("smvsat_001.img"));
        CHECK(reader.GetDataset()->experiment.GetSaturationLimit() == 65535);
        reader.Close();
        RemoveSMVSweep("smvsat_", ".img");

        SMVFields f;
        f.saturation = 0;                 // a writer that states none: the container decides
        WriteSMVSweep("smvnosat_", ".img", f);
        JFJochSMVReader plain;
        REQUIRE_NOTHROW(plain.ReadFiles("smvnosat_001.img"));
        CHECK(plain.GetDataset()->experiment.GetSaturationLimit() == 65535);
        plain.Close();
        RemoveSMVSweep("smvnosat_", ".img");
    }

    SECTION("the header's geometry reaches the experiment in the units the rest of the code uses") {
        WriteSMVSweep("smv_", ".img");
        REQUIRE(JFJochSMVReader::CanRead("smv_001.img"));
        JFJochSMVReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("smv_001.img"));
        CHECK(reader.GetNumberOfImages() == 2);
        const auto x = reader.GetDataset()->experiment;
        CHECK(x.GetDetectorDistance_mm() == Catch::Approx(250.0));
        CHECK(x.GetPixelSize_mm() == Catch::Approx(0.1));
        CHECK(x.GetWavelength_A() == Catch::Approx(0.9998).epsilon(1e-4));
        // The file states the beam centre in MILLIMETRES; the rest of the code wants pixels.
        CHECK(x.GetBeamX_pxl() == Catch::Approx(12.0));
        CHECK(x.GetBeamY_pxl() == Catch::Approx(8.0));
        REQUIRE(x.GetGoniometer().has_value());
        CHECK(x.GetGoniometer()->GetStart_deg() == Catch::Approx(5.0));
        CHECK(x.GetGoniometer()->GetIncrement_deg() == Catch::Approx(0.2));
        CHECK_FALSE(x.GetPolarizationFactor().has_value());   // an ADSC header states none
        reader.Close();
        RemoveSMVSweep("smv_", ".img");
    }

    SECTION("a pixel reading 0 at both ends is masked on a CCD, not on a photon-counting sweep") {
        // CCD: every measured pixel carries an offset; the first column is a tile seam written as 0.
        SMVFields f;
        f.pixels.assign(static_cast<size_t>(f.nx) * f.ny, 100);
        for (int y = 0; y < f.ny; y++)
            f.pixels[static_cast<size_t>(y) * f.nx] = 0;
        WriteSMVSweep("smvseam_", ".img", f);
        JFJochSMVReader ccd;
        REQUIRE_NOTHROW(ccd.ReadFiles("smvseam_001.img"));
        const auto &m = ccd.GetDataset()->pixel_mask->GetMask();
        CHECK(m[0] != 0);
        CHECK(m[static_cast<size_t>(f.ny - 1) * f.nx] != 0);
        CHECK(m[1] == 0);
        ccd.Close();
        RemoveSMVSweep("smvseam_", ".img");

        // Photon counting: 0 is a count. A quarter of the pixels read 0 at both ends, half at one end.
        SMVFields g;
        const size_t n = static_cast<size_t>(g.nx) * g.ny;
        for (int frame = 1; frame <= 2; frame++) {
            g.pixels.assign(n, 1);
            for (size_t i = 0; i < n; i++)
                if (i % 4 == 0 || i % 4 == static_cast<size_t>(frame))
                    g.pixels[i] = 0;
            g.osc_start = 5.0 + (frame - 1) * 0.2;
            WriteSMVFrame("smvpc_00" + std::to_string(frame) + ".img", g);
        }
        JFJochSMVReader pc;
        REQUIRE_NOTHROW(pc.ReadFiles("smvpc_001.img"));
        const auto &pm = pc.GetDataset()->pixel_mask->GetMask();
        CHECK(std::count(pm.begin(), pm.end(), 0u) == static_cast<long>(n));
        pc.Close();
        RemoveSMVSweep("smvpc_", ".img");
    }

    SECTION("an ADSC header with a d*TREK block appended is read as ADSC") {
        // Some ADSC Quantum beamlines append a d*TREK block (no Data_type=) to a complete ADSC header.
        // Its translation names are not ones the d*TREK path knows, and its vectors mirror the image;
        // the ADSC fields are what the file is read by.
        WriteSMVSweep("smvplain_", ".img");
        JFJochSMVReader plain;
        REQUIRE_NOTHROW(plain.ReadFiles("smvplain_001.img"));
        const auto p = plain.GetDataset()->experiment;

        SMVFields f;
        f.extra = "DETECTOR_NAMES=ADSC_;\nADSC_GONIO_NAMES=RotZ RotX/Swing RotY TransX TransY TransZ/Dist;\n"
                  "ROTATION_VECTOR=-1 0 0;\n";
        WriteSMVSweep("smvdtrek_", ".img", f);
        JFJochSMVReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("smvdtrek_001.img"));
        const auto x = reader.GetDataset()->experiment;
        CHECK(x.GetDetectorDistance_mm() == Catch::Approx(250.0));
        CHECK(x.GetBeamX_pxl() == Catch::Approx(12.0));
        CHECK(x.GetBeamY_pxl() == Catch::Approx(8.0));
        CHECK(x.GetDiffractionGeometry().GetOrientation().IsMirrorY()
              == p.GetDiffractionGeometry().GetOrientation().IsMirrorY());
        CHECK(x.GetDiffractionGeometry().GetOrientation().GetQuarterTurns()
              == p.GetDiffractionGeometry().GetOrientation().GetQuarterTurns());
        REQUIRE(x.GetGoniometer().has_value());
        CHECK((x.GetGoniometer()->GetAxis() - p.GetGoniometer()->GetAxis()).Length() < 1e-5f);
        CHECK(x.GetGoniometer()->GetStart_deg() == Catch::Approx(5.0));
        plain.Close();
        reader.Close();
        RemoveSMVSweep("smvplain_", ".img");
        RemoveSMVSweep("smvdtrek_", ".img");
    }

    SECTION("a d*TREK header: vectors, a swung arm, a counted wavelength and encoded overflows") {
        // The vocabulary Rigaku's CrystalClear writes for a Saturn: the detector as named circles with
        // their vectors in the imgCIF frame, the beam position in pixels, and the wavelength behind a
        // count of how many follow. The arm is swung 10 degrees about +x.
        const int nx = 24, ny = 16;
        std::ostringstream h;
        h << "{\nHEADER_BYTES= 1024;\nBYTE_ORDER=little_endian;\nDIM=2;\nSIZE1=" << nx << ";\nSIZE2=" << ny << ";\n"
          << "Data_type=unsigned short int;\nDETECTOR_NAMES=CCD_;\nCCD_DETECTOR_VECTORS=1 0 0 0 1 0;\n"
          << "CCD_SPATIAL_DISTORTION_VECTORS=0 -1 1 0;\n"
          << "CCD_SPATIAL_DISTORTION_INFO=523.6355  515.3276 0.0900 0.0900;\n"
          << "CCD_GONIO_NAMES=RotAboutBeam 2Theta RotY XShift YShift Distance;\nCCD_GONIO_NUM_VALUES=6;\n"
          << "CCD_GONIO_UNITS=deg deg deg mm mm mm;\nCCD_GONIO_VALUES=0.0000  10.0000 0.0000 0.0000 0.0000  50.0000;\n"
          << "CCD_GONIO_VECTORS=0 0 1  1 0 0  0 1 0  1 0 0  0 1 0  0 0 -1;\n"
          << "ROTATION=-13.500  -13.000 0.500  30.000 0.000 0.000 0.000  100.000 0.000 0.000;\n"
          << "ROTATION_AXIS_NAME=Omega;\nROTATION_VECTOR=1.000 0.000 0.000;\n"
          << "SOURCE_WAVELENGTH=1.000000  1.541780;\nSATURATED_VALUE=4194176;\nRAXIS_COMPRESSION_RATIO=128;\n"
          << "SOURCE_POLARZ=0.9000 1.0000 0.0000 0.0000;\n}\n";
        std::string head = h.str();
        head.resize(1024, ' ');
        std::vector<uint16_t> pixels(static_cast<size_t>(nx) * ny, 100);
        pixels[1] = 33024;                    // the smallest encoded value: (33024 - 32768) * 128 = 32768
        pixels[2] = 40000;
        {
            std::ofstream out("dtrek_0001.img", std::ios::binary);
            out.write(head.data(), static_cast<std::streamsize>(head.size()));
            out.write(reinterpret_cast<const char *>(pixels.data()),
                      static_cast<std::streamsize>(pixels.size() * sizeof(uint16_t)));
        }

        std::vector<int32_t> decoded;
        smv::Read("dtrek_0001.img", decoded);
        CHECK(decoded[0] == 100);
        CHECK(decoded[1] == 32768);
        CHECK(decoded[2] == (40000 - 32768) * 128);

        JFJochSMVReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("dtrek_0001.img"));
        const auto x = reader.GetDataset()->experiment;
        CHECK(x.GetWavelength_A() == Catch::Approx(1.54178).epsilon(1e-5));   // not the count, 1.0
        CHECK(x.GetPixelSize_mm() == Catch::Approx(0.09));
        CHECK(x.GetDetectorDistance_mm() == Catch::Approx(50.0));
        CHECK(x.GetSaturationLimit() == 4194176);
        const auto geom = x.GetDiffractionGeometry();
        // The distortion vectors turn the detector vectors a quarter, and fast x slow still points
        // at the source: a mirrored image, which only the orientation can say.
        CHECK(geom.GetOrientation().IsMirrorY());
        CHECK(geom.GetOrientation().GetQuarterTurns() == 1);
        // The spindle, +x in the file, runs along increasing row once the image is laid out, and the
        // arm turns about the same axis - so it moves the direct beam 50 tan(10) mm = 97.96 px off
        // the point of normal incidence ALONG THE ROW, to higher columns.
        const auto [beam_x, beam_y] = geom.GetDirectBeam_pxl();
        CHECK(beam_x == Catch::Approx(523.6355 + 97.96).margin(0.02));
        CHECK(beam_y == Catch::Approx(515.3276).margin(0.02));
        REQUIRE(x.GetGoniometer().has_value());
        CHECK(x.GetGoniometer()->GetStart_deg() == Catch::Approx(-13.5));
        CHECK(x.GetGoniometer()->GetIncrement_deg() == Catch::Approx(0.5));
        CHECK((x.GetGoniometer()->GetAxis() - Coord(1, 0, 0)).Length() < 1e-5f);
        // A fraction of 0.9 is a degree of 0.8; the plane's normal along x puts the plane on y, which
        // the correction spells as a negative degree.
        REQUIRE(x.GetPolarizationFactor().has_value());
        CHECK(x.GetPolarizationFactor().value() == Catch::Approx(-0.8));
        reader.Close();
        remove("dtrek_0001.img");
    }

    SECTION("a d*TREK header whose TYPE= is the experiment and whose distance is TransZ/Dist") {
        // The CMOS detector headers RDI's software writes: TYPE=mad names the kind of experiment, the
        // pixel type is in Data_type=, and the distance is the translation along the beam, under a
        // name of its own.
        const int nx = 24, ny = 16;
        std::ostringstream h;
        h << "{\nHEADER_BYTES= 1024;\nDIM=2;\nTYPE=mad;\nSIZE1=" << nx << ";\nSIZE2=" << ny << ";\n"
          << "BYTE_ORDER=little_endian;\nData_type=unsigned short int;\nDETECTOR_NAMES=RDI1_;\n"
          << "RDI1_DETECTOR_VECTORS= -1 0 0 0 -1 0;\n"
          << "RDI1_GONIO_NAMES=RotZ RotX/Swing RotY TransX TransY TransZ/Dist;\nRDI1_GONIO_NUM_VALUES=6;\n"
          << "RDI1_GONIO_UNITS=deg deg deg mm mm mm;\n"
          << "RDI1_GONIO_VECTORS=0 0 1  -1 0 0  0 1 0  1 0 0  0 1 0  0 0 -1;\n"
          << "RDI1_GONIO_VALUES=0.000 0.000 0.000 0.000 0.000 250;\n"
          << "RDI1_SPATIAL_DISTORTION_INFO=  10.0   7.0   0.1001     0.1001;\n"
          << "ROTATION=  0.00   0.10   0.10 1.000 1.000 1.000 1.000 1.000 1.000 250.00;\n"
          << "ROTATION_VECTOR= 1.000 0.000 0.000;\nSOURCE_WAVELENGTH=1.000 1.000;\nSATURATED_VALUE=14000;\n}\n";
        std::string head = h.str();
        head.resize(1024, ' ');
        const std::vector<uint16_t> pixels(static_cast<size_t>(nx) * ny, 100);
        {
            std::ofstream out("rdi_0001.img", std::ios::binary);
            out.write(head.data(), static_cast<std::streamsize>(head.size()));
            out.write(reinterpret_cast<const char *>(pixels.data()),
                      static_cast<std::streamsize>(pixels.size() * sizeof(uint16_t)));
        }
        JFJochSMVReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles("rdi_0001.img"));
        const auto x = reader.GetDataset()->experiment;
        CHECK(x.GetDetectorDistance_mm() == Catch::Approx(250.0));
        CHECK(x.GetPixelSize_mm() == Catch::Approx(0.1001));
        CHECK(x.GetWavelength_A() == Catch::Approx(1.0));
        reader.Close();
        remove("rdi_0001.img");
    }

    SECTION("a brace block that is not an image header is refused") {
        SMVFields f; f.write_header = false;
        WriteSMVFrame("smvbare_001.img", f);
        CHECK_FALSE(JFJochSMVReader::CanRead("smvbare_001.img"));
        remove("smvbare_001.img");
    }
}

TEST_CASE("RugnuxMeasureGain_ConstantPixels", "[portable]") {
    // A CCD's live pixel carries read noise and differs between frames; one outside the active area holds
    // a single value on every frame. Only the latter are listed, and only once all the frames were read.
    // The constant is not 0: a pixel reading 0 is masked by the reader as an unmeasured tile seam.
    SMVFields f;
    std::mt19937 rng(7);
    std::normal_distribution<float> noise(100.0f, 2.0f);
    const auto inactive = [&](int x, int y) { return x < 3 || (x == 10 && y == 5); };
    const int frames = static_cast<int>(background_gain::GAIN_MAX_FRAMES);
    for (int frame = 1; frame <= frames; frame++) {
        f.osc_start = 5.0 + (frame - 1) * 0.2;
        f.pixels.assign(static_cast<size_t>(f.nx) * f.ny, 0);
        for (int y = 0; y < f.ny; y++)
            for (int x = 0; x < f.nx; x++)
                f.pixels[y * f.nx + x] = inactive(x, y) ? 50 : static_cast<uint16_t>(std::lround(noise(rng)));
        std::ostringstream name;
        name << "smvconst_" << std::setfill('0') << std::setw(3) << frame << ".img";
        WriteSMVFrame(name.str(), f);
    }
    JFJochSMVReader reader;
    REQUIRE_NOTHROW(reader.ReadFiles("smvconst_001.img"));
    const RugnuxMeasuredGain g = RugnuxMeasureGain(reader, 4);
    REQUIRE(g.constant.size() == static_cast<size_t>(f.nx) * f.ny);
    size_t expected = 0;
    for (int y = 0; y < f.ny; y++)
        for (int x = 0; x < f.nx; x++) {
            CHECK((g.constant[y * f.nx + x] != 0) == inactive(x, y));
            expected += inactive(x, y);
        }
    CHECK(g.constant_pixels == expected);

    reader.AddDeadPixelMask(g.constant);
    const auto &mask = reader.GetDataset()->pixel_mask->GetMask();
    CHECK(mask[0] == (1u << PixelMask::InactivePixelBit));
    CHECK(mask[5 * f.nx + 10] == (1u << PixelMask::InactivePixelBit));
    CHECK(mask[5 * f.nx + 11] == 0);
    reader.Close();
    for (int frame = 1; frame <= frames; frame++) {
        std::ostringstream name;
        name << "smvconst_" << std::setfill('0') << std::setw(3) << frame << ".img";
        remove(name.str().c_str());
    }
}

TEST_CASE("RugnuxMeasureGain_ConstantPixels_ZeroIsAReading", "[portable]") {
    // Frames whose live pixels read zero often (counted photons on a weak background, a file cut at a
    // threshold): a pixel at zero on every frame may just have had nothing to record, so none is listed.
    SMVFields f;
    std::mt19937 rng(11);
    std::poisson_distribution<int> photons(0.3);
    const int frames = static_cast<int>(background_gain::GAIN_MAX_FRAMES);
    for (int frame = 1; frame <= frames; frame++) {
        f.osc_start = 5.0 + (frame - 1) * 0.2;
        f.pixels.assign(static_cast<size_t>(f.nx) * f.ny, 0);
        for (int y = 0; y < f.ny; y++)
            for (int x = 3; x < f.nx; x++)
                f.pixels[y * f.nx + x] = static_cast<uint16_t>(photons(rng));
        std::ostringstream name;
        name << "smvzero_" << std::setfill('0') << std::setw(3) << frame << ".img";
        WriteSMVFrame(name.str(), f);
    }
    JFJochSMVReader reader;
    REQUIRE_NOTHROW(reader.ReadFiles("smvzero_001.img"));
    const RugnuxMeasuredGain g = RugnuxMeasureGain(reader, 4);
    CHECK(g.constant.empty());
    CHECK(g.constant_pixels == 0);
    reader.Close();
    for (int frame = 1; frame <= frames; frame++) {
        std::ostringstream name;
        name << "smvzero_" << std::setfill('0') << std::setw(3) << frame << ".img";
        remove(name.str().c_str());
    }
}

TEST_CASE("JFJochCBFReader_GzippedSweep", "[HDF5][Full]") {
    // EMBL Hamburg writes .cbf.gz by default. The reader decompresses in place, so a gzipped sweep
    // opens exactly as a plain one does and needs no conversion step.
    const int64_t nx = 24, ny = 16;
    WriteMiniCBFSweep("cbfgz", "# Oscillation_axis OMEGA\n", nx, ny);
    for (int frame = 1; frame <= 2; frame++) {
        std::ostringstream name;
        name << "cbfgz_" << std::setfill('0') << std::setw(4) << frame << ".cbf";
        // gzip the frame in place, so the directory holds only the .cbf.gz form
        const std::string cmd = "gzip -f " + name.str();
        REQUIRE(std::system(cmd.c_str()) == 0);
    }
    REQUIRE(JFJochCBFReader::CanRead("cbfgz_0001.cbf.gz"));
    JFJochCBFReader reader;
    REQUIRE_NOTHROW(reader.ReadFiles("cbfgz_0001.cbf.gz"));
    CHECK(reader.GetNumberOfImages() == 2);
    const auto x = reader.GetDataset()->experiment;
    CHECK(x.GetDetectorDistance_mm() == Catch::Approx(331.61));
    CHECK(x.GetBeamX_pxl() == Catch::Approx(12.0));
    CHECK(x.GetWavelength_A() == Catch::Approx(0.96864).epsilon(1e-5));
    JFJochReaderRawImage image;
    REQUIRE(reader.ReadRawImage(0, image));
    CHECK(image.image.GetWidth() == nx);
    CHECK(image.image.GetHeight() == ny);
    reader.Close();
    for (int frame = 1; frame <= 2; frame++) {
        std::ostringstream name;
        name << "cbfgz_" << std::setfill('0') << std::setw(4) << frame << ".cbf.gz";
        remove(name.str().c_str());
    }
}

// The _process.h5 of a raw sweep holds the per-image analysis but not the images: there is nothing
// in a directory of CBFs for it to link to. Opened over the sweep's reader, it shows the sweep's
// pixels under its own analysis, image i being the sweep frame it records as /entry/detector/number[i].
TEST_CASE("JFJochHDF5Reader_ProcessFileOfRawSweep_PixelsFromSweep", "[HDF5][Full][portable]") {
    RegisterHDF5Filter();
    const int64_t nx = 24, ny = 16;
    WriteMiniCBFSweep("cbfproc", "# Oscillation_axis OMEGA\n", nx, ny);
    JFJochCBFReader sweep;
    REQUIRE_NOTHROW(sweep.ReadFiles("cbfproc_0001.cbf"));
    REQUIRE(sweep.GetNumberOfImages() == 2);

    // A run over the second frame only, as rugnux writes one for a non-HDF5 input: no images.
    {
        DiffractionExperiment x(sweep.GetDataset()->experiment);
        x.FilePrefix("cbfproc_run").ImagesPerTrigger(1).OverwriteExistingFiles(true)
                .SetFileWriterFormat(FileWriterFormat::NXmxIntegrated);
        StartMessage start_message;
        x.FillMessage(start_message);
        start_message.master_suffix = "process";
        start_message.write_images = false;
        FileWriter file_set(start_message);
        ScanResultGenerator generator(x);
        const std::vector<int32_t> unused(nx * ny, 0);
        DataMessage message{};
        message.image = CompressedImage(unused, nx, ny);
        message.number = 0;
        message.original_number = 1;
        message.indexing_result = true;
        message.bkg_estimate = 42.0;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        generator.Add(message);
        EndMessage end_message;
        end_message.max_image_number = 1;
        generator.FillEndMessage(end_message);
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }

    {
        JFJochHDF5Reader alone;
        REQUIRE_NOTHROW(alone.ReadFile("cbfproc_run_process.h5"));
        REQUIRE(alone.GetNumberOfImages() == 1);
        CHECK(!alone.LoadImage(0));   // no pixels of its own

        JFJochHDF5Reader run;
        REQUIRE_NOTHROW(run.ReadFile("cbfproc_run_process.h5", &sweep));
        REQUIRE(run.GetNumberOfImages() == 1);
        const auto image = run.LoadImage(0);
        REQUIRE(image);
        CHECK(image->Image().size() == static_cast<size_t>(nx * ny));
        CHECK(image->ImageData().number == 0);
        REQUIRE(image->ImageData().bkg_estimate.has_value());
        CHECK(image->ImageData().bkg_estimate.value() == Catch::Approx(42.0));
        REQUIRE(image->ImageData().indexing_result.has_value());
        CHECK(image->ImageData().indexing_result.value());
    }
    sweep.Close();
    RemoveMiniCBFSweep("cbfproc");
    remove("cbfproc_run_process.h5");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// The viewer lists a file when its name matches one of OPENABLE_FILE_PATTERNS (QDir wildcards,
// matched without regard to case, as QFileSystemModel does by default).
TEST_CASE("OpenableFilePatterns", "[portable]") {
    auto listed = [](const std::string &name) {
        for (const auto &p: OPENABLE_FILE_PATTERNS) {
            std::string re;
            for (char c: p)
                re += (c == '*') ? std::string(".*") : (c == '.') ? std::string("\\.") : std::string(1, c);
            if (std::regex_match(name, std::regex(re, std::regex::icase)))
                return true;
        }
        return false;
    };
    for (const char *name: {"run_master.h5", "run_process.h5", "run_0001.cbf", "run_0001.cbf.gz",
                            "formal.001", "frame.0001", "frame.00001", "x_001.img", "x_001.mccd",
                            "x_001.osc", "x_001.smv", "x_0001.sfrm", "X_0001.CBF", "r0001.xtc",
                            "run.cxi"})
        CHECK(listed(name));
    for (const char *name: {"run_data_000001.h5", "XDS.INP", "notes.txt", "run.mtz", "file.1"})
        CHECK_FALSE(listed(name));
}

// The DECTRIS "hdf5 nexus v2024.2 nxmx" format: /entry/data/data is 4D, [image, channel, y, x], a
// VDS over the data files, with the pixel mask kept per channel. Only the first channel is read.
TEST_CASE("JFJochReader_DECTRISMultichannel", "[HDF5][Full]") {
    const hsize_t nimages = 3, nchannels = 2, ny = 6, nx = 8;
    std::vector<uint16_t> data(nimages * nchannels * ny * nx);
    for (size_t i = 0; i < data.size(); i++)
        data[i] = static_cast<uint16_t>(i);

    {
        const hsize_t dims[4] = {nimages, nchannels, ny, nx};
        const hsize_t chunk[4] = {1, 1, ny, nx};
        hid_t file = H5Fcreate("dectris_fw2_data_000001.h5", H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        hid_t space = H5Screate_simple(4, dims, nullptr);
        hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
        H5Pset_chunk(dcpl, 4, chunk);
        hid_t lcpl = H5Pcreate(H5P_LINK_CREATE);
        H5Pset_create_intermediate_group(lcpl, 1);
        hid_t dset = H5Dcreate2(file, "/entry/data/data", H5T_STD_U16LE, space, lcpl, dcpl, H5P_DEFAULT);
        REQUIRE(H5Dwrite(dset, H5T_NATIVE_UINT16, H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data()) >= 0);
        H5Dclose(dset);
        H5Pclose(lcpl);
        H5Pclose(dcpl);
        H5Sclose(space);
        H5Fclose(file);
    }

    std::vector<uint32_t> mask_threshold_1(ny * nx, 0), mask_threshold_2(ny * nx, 0);
    mask_threshold_1[5] = 2;
    mask_threshold_2[7] = 2;

    {
        HDF5File master("dectris_fw2_master.h5");
        HDF5Group entry(master, "entry");
        entry.SaveScalar("definition", "NXmx");
        HDF5Group instrument(entry, "instrument");
        HDF5Group beam(instrument, "beam");
        beam.SaveScalar("incident_wavelength", 1.0)->Units("angstrom");
        HDF5Group detector(instrument, "detector");
        detector.SaveScalar("description", "Dectris EIGER2");
        detector.SaveScalar("beam_center_x", 4.0)->Units("pixels");
        detector.SaveScalar("beam_center_y", 3.0)->Units("pixels");
        detector.SaveScalar("distance", 0.1)->Units("m");
        detector.SaveScalar("count_time", 0.01);
        detector.SaveScalar("saturation_value", static_cast<int64_t>(65535));
        detector.SaveScalar("x_pixel_size", 75e-6)->Units("m");
        detector.SaveScalar("y_pixel_size", 75e-6)->Units("m");
        detector.SaveScalar("sensor_thickness", 450e-6)->Units("m");
        HDF5Group channel_1(detector, "threshold_1_channel");
        channel_1.SaveVector("pixel_mask", mask_threshold_1, {ny, nx});
        HDF5Group channel_2(detector, "threshold_2_channel");
        channel_2.SaveVector("pixel_mask", mask_threshold_2, {ny, nx});
        HDF5Group data_group(entry, "data");
        data_group.SaveVector("channel", std::vector<std::string>{"threshold_1", "threshold_2"});

        // One mapping per channel, the second channel's first, so a reader that takes the first
        // mapping covering an image reads the wrong threshold
        const hsize_t dims[4] = {nimages, nchannels, ny, nx};
        const hsize_t count[4] = {nimages, 1, ny, nx};
        hid_t vspace = H5Screate_simple(4, dims, nullptr);
        hid_t sspace = H5Screate_simple(4, dims, nullptr);
        hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
        for (hsize_t c: {hsize_t(1), hsize_t(0)}) {
            const hsize_t start[4] = {0, c, 0, 0};
            H5Sselect_hyperslab(vspace, H5S_SELECT_SET, start, nullptr, count, nullptr);
            H5Sselect_hyperslab(sspace, H5S_SELECT_SET, start, nullptr, count, nullptr);
            REQUIRE(H5Pset_virtual(dcpl, vspace, "dectris_fw2_data_000001.h5", "/entry/data/data", sspace) >= 0);
        }
        H5Sselect_all(vspace);
        hid_t dset = H5Dcreate2(data_group.GetID(), "data", H5T_STD_U16LE, vspace, H5P_DEFAULT, dcpl, H5P_DEFAULT);
        REQUIRE(dset >= 0);
        H5Dclose(dset);
        H5Pclose(dcpl);
        H5Sclose(sspace);
        H5Sclose(vspace);
    }

    std::vector<HDF5DataSourceMessage> source_data;
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("dectris_fw2_master.h5"));
        auto dataset = reader.GetDataset();
        CHECK(dataset->experiment.GetImageNum() == nimages);
        CHECK(dataset->experiment.GetXPixelsNum() == nx);
        CHECK(dataset->experiment.GetYPixelsNum() == ny);
        REQUIRE(dataset->pixel_mask);
        CHECK(dataset->pixel_mask->GetMask() == mask_threshold_1);

        std::shared_ptr<JFJochReaderRawImage> reader_image;
        for (hsize_t i = 0; i < nimages; i++) {
            REQUIRE_NOTHROW(reader_image = reader.GetRawImage(i));
            CHECK(reader_image->image.GetWidth() == nx);
            CHECK(reader_image->image.GetHeight() == ny);
            REQUIRE(reader_image->image_buffer.size() == ny * nx * sizeof(uint16_t));
            // Channel 0 of image i
            CHECK(memcmp(reader_image->image_buffer.data(), data.data() + i * nchannels * ny * nx,
                         ny * nx * sizeof(uint16_t)) == 0);
        }

        // A _process.h5 links its pictures to the source channel the reader used
        source_data = reader.GetHDF5DataSource(0, nimages);
        REQUIRE(source_data.size() == 1);
        CHECK(source_data[0].source_channel == 0);
    }

    {
        DiffractionExperiment x(DetDECTRIS(nx, ny, "Test", {}));
        x.FilePrefix("dectris_fw2_process").ImagesPerTrigger(nimages)
                .SetFileWriterFormat(FileWriterFormat::NXmxIntegrated).OverwriteExistingFiles(true);
        StartMessage start_message;
        x.FillMessage(start_message);
        start_message.bit_depth_image = 16;
        start_message.pixel_signed = false;
        start_message.write_images = false;
        start_message.write_master_file = true;
        start_message.hdf5_source_data = source_data;

        FileWriter writer(start_message);
        std::vector<uint16_t> image(ny * nx);
        for (hsize_t i = 0; i < nimages; i++) {
            DataMessage message{};
            message.number = i;
            message.image = CompressedImage(image, nx, ny);
            REQUIRE_NOTHROW(writer.WriteHDF5(message));
        }
        EndMessage end_message;
        end_message.max_image_number = nimages;
        writer.WriteHDF5(end_message);
        writer.Finalize();
    }

    {
        HDF5ReadOnlyFile file("dectris_fw2_process_master.h5");
        auto image_1 = file.ReadVector<uint16_t>("/entry/data/data", {1, 0, 0}, {1, ny, nx});
        CHECK(std::equal(image_1.begin(), image_1.end(), data.begin() + nchannels * ny * nx));
    }

    remove("dectris_fw2_process_master.h5");
    remove("dectris_fw2_master.h5");
    remove("dectris_fw2_data_000001.h5");
    // No leftover HDF5 objects
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// LCLS-I XTC: datagrams of a 40-byte header and a tree of Xtcs; a camera image is a Camera::FrameV1
// leaf. The fixture writes a Configure carrying a Rayonix configuration, and L1Accepts with the
// electron beam's photon energy. The first event carries a second, smaller camera beside the
// diffraction detector, which the reader must pass over; one event's image is damaged, and the stream
// ends inside a last event, as a partly downloaded file does.
namespace {
    void PutWords(std::string &s, std::initializer_list<uint32_t> words) {
        for (uint32_t w: words)
            s.append(reinterpret_cast<const char *>(&w), 4);
    }

    std::string XtcLeaf(uint32_t type, const std::string &payload, uint32_t source = 0, uint32_t damage = 0) {
        std::string s;
        PutWords(s, {damage, 0, source, type, static_cast<uint32_t>(20 + payload.size())});
        return s + payload;
    }

    std::string XtcFrame(uint32_t width, uint32_t height, uint16_t base, uint32_t source, uint32_t damage = 0) {
        std::string p;
        PutWords(p, {width, height, 16, 3});   // an offset of 3 counts, taken off when read
        for (uint32_t i = 0; i < width * height; i++) {
            const uint16_t v = base + i % 100;
            p.append(reinterpret_cast<const char *>(&v), 2);
        }
        return XtcLeaf(2 | (1u << 16), p, source, damage);
    }

    std::string XtcEBeam(double photon_energy_eV) {
        std::string p(4 + 20 * 8, '\0');
        std::memcpy(p.data() + 4 + 17 * 8, &photon_energy_eV, 8);
        return XtcLeaf(15 | (7u << 16), p);
    }

    std::string XtcRayonixConfig(const std::string &model, uint8_t binning) {
        std::string p(60, '\0');
        p[0] = static_cast<char>(binning);
        p[1] = static_cast<char>(binning);
        p.replace(20, model.size(), model);
        return XtcLeaf(73 | (2u << 16), p);
    }

    std::string XtcDatagram(uint32_t transition, const std::string &payload) {
        std::string s;
        PutWords(s, {0, 0, transition << 24, 0, 0});
        PutWords(s, {0, 0, 0, 1, static_cast<uint32_t>(20 + payload.size())});
        return s + payload;
    }
}

TEST_CASE("JFJochXTCReader", "[portable]") {
    // 1920 wide at 4x4 binning: a whole MX340-HS readout, so 340 mm / 1920 pixels.
    const uint32_t nx = 1920, ny = 4;
    std::filesystem::remove_all("xtc_test");
    std::filesystem::create_directories("xtc_test");
    {
        std::ofstream f("xtc_test/run-s00-c00.xtc", std::ios::binary);
        f << XtcDatagram(4, XtcLeaf(1, XtcRayonixConfig("MX340-HS:125", 4)));
        f << XtcDatagram(12, XtcLeaf(1, XtcLeaf(13, std::string(32, '\0')) + XtcFrame(4, 4, 7, 2) + XtcEBeam(9500))
                             + XtcLeaf(1, XtcFrame(nx, ny, 100, 1)));
        f << XtcDatagram(12, XtcLeaf(1, XtcFrame(nx, ny, 300, 1, 0x4000) + XtcEBeam(9520)));   // damaged
        f << XtcDatagram(12, XtcLeaf(1, XtcFrame(nx, ny, 200, 1) + XtcEBeam(9510)));
        const std::string cut = XtcDatagram(12, XtcLeaf(1, XtcFrame(nx, ny, 400, 1)));
        f << cut.substr(0, cut.size() / 2);
    }

    REQUIRE(JFJochXTCReader::CanRead("xtc_test/run-s00-c00.xtc"));
    CHECK_FALSE(JFJochXTCReader::CanRead("xtc_test"));   // a directory is not read

    {
        // The XTC's own beam records and Rayonix configuration.
        JFJochXTCReader reader;
        REQUIRE_NOTHROW(reader.ReadFiles({"xtc_test/run-s00-c00.xtc"}));
        CHECK(reader.GetNumberOfImages() == 2);
        CHECK(reader.HasWavelength());
        CHECK(reader.HasPixelSize());
        const auto x = reader.GetDataset()->experiment;
        CHECK(x.GetXPixelsNum() == nx);
        CHECK(x.GetPixelSize_mm() == Catch::Approx(340.0 / 1920.0));
        // The damaged image's beam record still counts: three records, 9500, 9520 and 9510 eV.
        CHECK(x.GetIncidentEnergy_keV() == Catch::Approx(9.510).epsilon(1e-5));
        CHECK(x.GetBeamX_pxl() == Catch::Approx(nx / 2.0));
        for (int i = 0; i < 2; i++) {
            auto raw = reader.GetRawImage(i);
            REQUIRE(raw);
            const auto *pixels = reinterpret_cast<const int32_t *>(raw->image_buffer.data());
            CHECK(pixels[0] == 100 * (i + 1) - 3);
            CHECK(pixels[99] == 100 * (i + 1) + 99 - 3);
        }
        reader.ApplyGain(2.0f);
        CHECK(reader.CountsInPhotons());
        auto raw = reader.GetRawImage(0);
        CHECK(reinterpret_cast<const int32_t *>(raw->image_buffer.data())[1] == 49);   // (100 + 1 - 3) / 2
    }

    std::filesystem::remove_all("xtc_test");
}

// The panel id of spots goes to /entry/MX/peakPanel only for a detector with a panel table; for a flat
// detector the dataset is not written, so such files are unchanged.
TEST_CASE("JFJochReader_PanelId", "[HDF5][PanelId]") {
    const auto format = GENERATE(FileWriterFormat::NXmxVDS, FileWriterFormat::NXmxLegacy,
                                 FileWriterFormat::NXmxIntegrated);
    const bool panels = GENERATE(true, false);
    INFO("format " << static_cast<int>(format) << " panels " << panels);

    DiffractionExperiment x(DetJF(1));
    x.FilePrefix("test_panel_id").ImagesPerTrigger(2).ImagesPerFile(10).OverwriteExistingFiles(true)
            .BitDepthImage(16).PixelSigned(true).SetFileWriterFormat(format)
            .IndexingAlgorithm(IndexingAlgorithmEnum::FFTW).Compression(CompressionAlgorithm::NO_COMPRESSION);
    if (panels)
        x.Modules(DetectorModules({DetectorModule::AsImaged(0, 0, x.GetXPixelsNum(), x.GetYPixelsNum() / 2),
                                   DetectorModule::AsImaged(0, x.GetYPixelsNum() / 2, x.GetXPixelsNum(),
                                                            x.GetYPixelsNum() / 2)}));
    const int16_t p0 = panels ? 0 : -1;
    const int16_t p1 = panels ? 1 : -1;

    std::vector<int16_t> image(x.GetPixelsNum());
    RegisterHDF5Filter();
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        CHECK(start_message.detector_modules.size() == (panels ? 2 : 0));
        FileWriter file_set(start_message);

        for (int i = 0; i < 2; i++) {
            DataMessage message{};
            message.number = i;
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.indexing_result = true;
            message.indexing_lattice = CrystalLattice(40, 50, 60, 90, 90, 90);
            message.spots = {SpotToSave{.x = 10, .y = 50, .intensity = 80, .panel = p0},
                             SpotToSave{.x = 20, .y = 400, .intensity = 90, .panel = p1}};
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        }

        EndMessage end_message;
        end_message.max_image_number = 2;
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    {
        HDF5ReadOnlyFile master("test_panel_id_master.h5");
        const bool separate_data = format != FileWriterFormat::NXmxIntegrated;
        // The master of a VDS set exposes it as a virtual dataset, the integrated file holds it itself
        CHECK(master.Exists("/entry/MX/peakPanel") == (panels && format != FileWriterFormat::NXmxLegacy));
        if (separate_data) {
            HDF5ReadOnlyFile data("test_panel_id_data_000001.h5");
            CHECK(data.Exists("/entry/MX/peakPanel") == panels);
        }
    }
    {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("test_panel_id_master.h5"));
        // The panel table comes back with the file.
        const auto &modules = reader.GetDataset()->experiment.GetModules();
        REQUIRE(modules.size() == (panels ? 2 : 0));
        if (panels) {
            CHECK(modules[1].y0 == x.GetYPixelsNum() / 2);
            CHECK(modules[1].height == x.GetYPixelsNum() / 2);
            CHECK(modules[1].oy == Catch::Approx(static_cast<double>(x.GetYPixelsNum() / 2)).margin(1e-3));
            CHECK(modules[1].fx == Catch::Approx(1.0).margin(1e-6));
            CHECK(modules[1].sy == Catch::Approx(1.0).margin(1e-6));
        }
        for (int i = 0; i < 2; i++) {
            std::shared_ptr<JFJochReaderImage> reader_image;
            REQUIRE_NOTHROW(reader_image = reader.LoadImage(i));
            REQUIRE(reader_image);
            const auto &spots = reader_image->ImageData().spots;
            REQUIRE(spots.size() == 2);
            CHECK(spots[0].panel == p0);
            CHECK(spots[1].panel == p1);
        }
    }
    remove("test_panel_id_master.h5");
    remove("test_panel_id_data_000001.h5");

    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A JUNGFRAU image assembled by the experiment is written with its modules one by one (module_0, ...),
// and the reader gives them back where the assembly put them; a DECTRIS detector is written without.
TEST_CASE("JFJochReader_JungfrauModules", "[HDF5][Full]") {
    RegisterHDF5Filter();
    for (const bool jungfrau: {true, false}) {
        DiffractionExperiment x(jungfrau ? DetJF(4) : DetDECTRIS(2068, 1064, "Detector", {}));
        x.FilePrefix("test_modules").ImagesPerTrigger(1).OverwriteExistingFiles(true);
        x.BeamX_pxl(100).BeamY_pxl(200).DetectorDistance_mm(150)
                .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16);
        if (jungfrau)
            x.FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
        const DetectorModules expected = jungfrau ? ModulesAsImaged(x.GetDetectorSetup().GetGeometry())
                                                  : DetectorModules();
        CHECK(expected.size() == (jungfrau ? 4 : 0));
        ScanResultGenerator generator(x);
        std::vector<uint16_t> image(x.GetPixelsNum(), 0);
        {
            StartMessage start_message;
            x.FillMessage(start_message);
            FileWriter file_set(start_message);
            DataMessage message{};
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = 0;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            REQUIRE_NOTHROW(generator.Add(message));
            EndMessage end_message;
            end_message.max_image_number = 1;
            generator.FillEndMessage(end_message);
            file_set.WriteHDF5(end_message);
            file_set.Finalize();
        }
        {
            JFJochHDF5Reader reader;
            reader.ReadFile("test_modules_master.h5");
            const DetectorModules &back = reader.GetDataset()->experiment.GetModules();
            REQUIRE(back.size() == expected.size());
            for (size_t i = 0; i < back.size(); i++) {
                CHECK(back[i].x0 == expected[i].x0);
                CHECK(back[i].y0 == expected[i].y0);
                CHECK(back[i].width == expected[i].width);
                CHECK(back[i].height == expected[i].height);
                CHECK(back[i].ox == Catch::Approx(expected[i].ox).margin(1e-3));
                CHECK(back[i].oy == Catch::Approx(expected[i].oy).margin(1e-3));
            }
            CHECK_FALSE(back.Moved());
        }
        remove("test_modules_master.h5");
    }
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A pixel of an NXmx module taken to the lab by following the file's own depends_on chain, independently
// of the reader: start at j fast + i slow pixel steps, then apply module_offset, the detector translation and
// the rotations, each in turn up to the root. McStas frame, metres.
static std::array<double, 3> NXmxPixelToLab(HDF5Object &file, const std::string &module, double j, double i) {
    auto vec = [&](const std::string &path) {
        HDF5DataSet ds(file, path);
        std::vector<double> value;
        ds.ReadVector(value);
        const auto v = ds.ReadAttrVec("vector");
        return std::array<double, 4>{v[0], v[1], v[2], value[0]};
    };
    const auto f = vec(module + "/fast_pixel_direction"), s = vec(module + "/slow_pixel_direction");
    std::array<double, 3> p{};
    for (int k = 0; k < 3; k++)
        p[k] = j * f[3] * f[k] + i * s[3] * s[k];
    std::string node = module + "/module_offset";
    while (node != ".") {
        HDF5DataSet ds(file, node);
        const auto t = vec(node);
        if (ds.ReadAttrStr("transformation_type") == "translation") {
            for (int k = 0; k < 3; k++)
                p[k] += t[3] * t[k];
        } else {
            // Rodrigues: p cos a + (u x p) sin a + u (u.p)(1 - cos a); angles in rad, as this writer states them
            REQUIRE(ds.ReadAttrStr("units") == "rad");
            const double c = std::cos(t[3]), sn = std::sin(t[3]);
            const double dot = t[0] * p[0] + t[1] * p[1] + t[2] * p[2];
            const std::array<double, 3> cross{t[1] * p[2] - t[2] * p[1], t[2] * p[0] - t[0] * p[2],
                                              t[0] * p[1] - t[1] * p[0]};
            for (int k = 0; k < 3; k++)
                p[k] = p[k] * c + cross[k] * sn + t[k] * dot * (1 - c);
        }
        node = ds.ReadAttrStr("depends_on");
    }
    return p;
}

// Modules turned a quarter (fast along +y, slow along -x) beside unturned ones, staggered, mirrored in Y, on
// a tilted detector: every corner pixel of every module, put where the receiver puts it in the image, lies in
// the file's module of the same index, and the file's chain takes it to the lab position DiffractionGeometry
// gives that image pixel.
TEST_CASE("JFJochReader_TurnedModules_LabCorners", "[HDF5][Full]") {
    RegisterHDF5Filter();
    using D = DetectorModuleGeometry::Direction;
    const std::vector<DetectorModuleGeometry> layout = {
        {600, 0, D::Xpos, D::Ypos}, {1640, 60, D::Xpos, D::Ypos},
        {600, 550, D::Xpos, D::Ypos}, {1640, 610, D::Xpos, D::Ypos},
        {580, 100, D::Ypos, D::Xneg}, {3200, 150, D::Ypos, D::Xneg}};
    for (const DetectorOrientation orientation: {DetectorOrientation(), DetectorOrientation(true, 1)}) {
        DiffractionExperiment x(DetJF(DetectorGeometryModular(layout, true)).ImageOrientation(orientation));
        x.FilePrefix("test_turned_modules").ImagesPerTrigger(1).OverwriteExistingFiles(true);
        x.BeamX_pxl(1500).BeamY_pxl(700).DetectorDistance_mm(120)
                .PoniRot1_rad(0.02f).PoniRot2_rad(-0.03f).PoniRot3_rad(0.01f)
                .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16);
        x.FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
        {
            StartMessage start_message;
            x.FillMessage(start_message);
            FileWriter file_set(start_message);
            DataMessage message{};
            std::vector<uint16_t> image(x.GetPixelsNum(), 0);
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = 0;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            EndMessage end_message;
            end_message.max_image_number = 1;
            file_set.WriteHDF5(end_message);
            file_set.Finalize();
        }
        {
            const auto &geom = x.GetDetectorSetup().GetGeometry();
            const DiffractionGeometry dg = x.GetDiffractionGeometry();
            HDF5ReadOnlyFile file("test_turned_modules_master.h5");
            REQUIRE(geom.GetModulesNum() == 6);
            for (int64_t m = 0; m < geom.GetModulesNum(); m++) {
                const std::string module = "/entry/instrument/detector/module_" + std::to_string(m);
                const auto origin = file.ReadVector<int32_t>(module + "/data_origin");
                const auto size = file.ReadVector<int32_t>(module + "/data_size");
                REQUIRE(origin.size() == 2);
                REQUIRE(size.size() == 2);
                // The readout axes beside the NXmx ones, as the geometry turns the module in the stored image.
                const Coord fd = geom.GetFastDirection(m), sd = geom.GetSlowDirection(m);
                CHECK(file.GetString(module + "/readout_fast_axis") == DirectionName(DirectionOfStep(fd.x, fd.y)));
                CHECK(file.GetString(module + "/readout_slow_axis") == DirectionName(DirectionOfStep(sd.x, sd.y)));
                for (const int64_t col: {int64_t(0), int64_t(CONVERTED_MODULE_COLS - 1)})
                    for (const int64_t line: {int64_t(0), int64_t(CONVERTED_MODULE_LINES - 1)}) {
                        const Coord f = geom.GetFastDirection(m), s = geom.GetSlowDirection(m);
                        const auto px = static_cast<float>(geom.GetX0(m) + col * f.x + line * s.x);
                        const auto py = static_cast<float>(geom.GetY0(m) + col * f.y + line * s.y);
                        // in this module's box of the image (data_origin and data_size are slow, fast)
                        const double j = px - origin[1], i = py - origin[0];
                        CHECK(j >= 0);
                        CHECK(j < size[1]);
                        CHECK(i >= 0);
                        CHECK(i < size[0]);
                        const auto lab = NXmxPixelToLab(file, module, j, i);
                        const Coord expected = dg.LabCoord(px, py);   // internal frame, mm
                        CHECK(lab[0] == Catch::Approx(-expected.x / 1000.0).margin(2e-6));
                        CHECK(lab[1] == Catch::Approx(-expected.y / 1000.0).margin(2e-6));
                        CHECK(lab[2] == Catch::Approx(expected.z / 1000.0).margin(2e-6));
                    }
            }
        }
        remove("test_turned_modules_master.h5");
        remove("test_turned_modules_data_000001.h5");
    }
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A detector with modules stacked vertically beside horizontal ones (the CrMX JUNGFRAU 8M layout, mirrored
// in Y): the master states the 16 modules as module_0..15 and no whole-image module, each its box of the
// image - a vertical module is a box 514 wide and 1030 high - named module_00 ... module_15, and they read
// back as written, with the image orientation, which no whole-image module carries any more.
TEST_CASE("JFJochReader_VerticalModules", "[HDF5][Full]") {
    RegisterHDF5Filter();
    using D = DetectorModuleGeometry::Direction;
    const std::vector<DetectorModuleGeometry> layout = {
        {606, 0, D::Xpos, D::Ypos}, {1645, 69, D::Xpos, D::Ypos},
        {606, 550, D::Xpos, D::Ypos}, {1645, 619, D::Xpos, D::Ypos},
        {606, 1100, D::Xpos, D::Ypos}, {1645, 1169, D::Xpos, D::Ypos},
        {537, 1650, D::Xpos, D::Ypos}, {1576, 1719, D::Xpos, D::Ypos},
        {537, 2200, D::Xpos, D::Ypos}, {1576, 2269, D::Xpos, D::Ypos},
        {537, 2750, D::Xpos, D::Ypos}, {1576, 2819, D::Xpos, D::Ypos},
        {582, 597, D::Ypos, D::Xneg}, {3211, 667, D::Ypos, D::Xneg},
        {513, 1636, D::Ypos, D::Xneg}, {3142, 1706, D::Ypos, D::Xneg}};
    for (const DetectorOrientation orientation: {DetectorOrientation(), DetectorOrientation(true, 1)}) {
        DiffractionExperiment x(DetJF(DetectorGeometryModular(layout, true)).ImageOrientation(orientation));
        x.FilePrefix("test_vertical_modules").ImagesPerTrigger(1).OverwriteExistingFiles(true);
        x.BeamX_pxl(1800).BeamY_pxl(1700).DetectorDistance_mm(150)
                .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16);
        x.FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
        const DetectorModules expected = ModulesAsImaged(x.GetDetectorSetup().GetGeometry());
        REQUIRE(expected.size() == 16);
        CHECK(expected[12].width == CONVERTED_MODULE_LINES);
        CHECK(expected[12].height == CONVERTED_MODULE_COLS);
        {
            StartMessage start_message;
            x.FillMessage(start_message);
            FileWriter file_set(start_message);
            DataMessage message{};
            std::vector<uint16_t> image(x.GetPixelsNum(), 0);
            message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
            message.number = 0;
            REQUIRE_NOTHROW(file_set.WriteHDF5(message));
            EndMessage end_message;
            end_message.max_image_number = 1;
            file_set.WriteHDF5(end_message);
            file_set.Finalize();
        }
        {
            HDF5ReadOnlyFile file("test_vertical_modules_master.h5");
            CHECK_FALSE(file.Exists("/entry/instrument/detector/module"));
            // zero-padded, so that the 16 groups sort by name in module order
            CHECK(file.Exists("/entry/instrument/detector/module_00/data_origin"));
            CHECK(file.Exists("/entry/instrument/detector/module_15/data_origin"));
            CHECK_FALSE(file.Exists("/entry/instrument/detector/module_0"));
            CHECK_FALSE(file.Exists("/entry/instrument/detector/module_16"));
        }
        {
            JFJochHDF5Reader reader;
            reader.ReadFile("test_vertical_modules_master.h5");
            CHECK(reader.GetDataset()->experiment.GetDetectorSetup().GetImageOrientation() == orientation);
            const DetectorModules &back = reader.GetDataset()->experiment.GetModules();
            REQUIRE(back.size() == expected.size());
            for (size_t i = 0; i < back.size(); i++) {
                CHECK(back[i].x0 == expected[i].x0);
                CHECK(back[i].y0 == expected[i].y0);
                CHECK(back[i].width == expected[i].width);
                CHECK(back[i].height == expected[i].height);
                CHECK(back[i].ox == Catch::Approx(expected[i].ox).margin(1e-3));
                CHECK(back[i].oy == Catch::Approx(expected[i].oy).margin(1e-3));
                CHECK(back[i].fx == Catch::Approx(1.0).margin(1e-6));
                CHECK(back[i].fy == Catch::Approx(0.0).margin(1e-6));
                CHECK(back[i].sx == Catch::Approx(0.0).margin(1e-6));
                CHECK(back[i].sy == Catch::Approx(1.0).margin(1e-6));
                // The readout axes read back too: the module's readout pixel 0 is the geometry's.
                CHECK(back[i].fast == expected[i].fast);
                CHECK(back[i].slow == expected[i].slow);
                CHECK(back[i].ReadoutX0() == x.GetDetectorSetup().GetGeometry().GetX0(i));
                CHECK(back[i].ReadoutY0() == x.GetDetectorSetup().GetGeometry().GetY0(i));
            }
            CHECK_FALSE(back.Moved());
        }
        remove("test_vertical_modules_master.h5");
        remove("test_vertical_modules_data_000001.h5");
    }
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// Turned and mirrored modules: a stored file names its modules in a module placement by readout pixel 0 and
// axes after mirror_y - for the Yp/Xn module of custom_geometry, y0 mirrored and Yp turned into Yn - and the
// placement rugnux writes from the file lands, entry by entry, on the broker's module of that name.
TEST_CASE("ModulePlacement_TurnedMirroredModules", "[HDF5]") {
    RegisterHDF5Filter();
    using D = DetectorModuleGeometry::Direction;
    const std::vector<DetectorModuleGeometry> layout = {
        {0, 0, D::Xpos, D::Ypos}, {0, 550, D::Xpos, D::Ypos}, {1600, 0, D::Ypos, D::Xneg}};
    DiffractionExperiment x(DetJF(DetectorGeometryModular(layout, true)));
    x.FilePrefix("test_placement_turned").ImagesPerTrigger(1).OverwriteExistingFiles(true);
    x.BeamX_pxl(800).BeamY_pxl(500).DetectorDistance_mm(100)
            .IncidentEnergy_keV(WVL_1A_IN_KEV).PixelSigned(false).BitDepthImage(16);
    x.FrameTime(std::chrono::microseconds(500), std::chrono::microseconds(10));
    const auto &geom = x.GetDetectorSetup().GetGeometry();
    const int64_t height = x.GetYPixelsNum();
    REQUIRE(height == 550 + CONVERTED_MODULE_LINES);
    // custom_geometry (1600, 0, Yp, Xn), stored after mirror_y: (1600, H - 1 - 0, Yn, Xn).
    CHECK(geom.GetX0(2) == 1600);
    CHECK(geom.GetY0(2) == height - 1);
    {
        StartMessage start_message;
        x.FillMessage(start_message);
        FileWriter file_set(start_message);
        DataMessage message{};
        std::vector<uint16_t> image(x.GetPixelsNum(), 0);
        message.image = CompressedImage(image, x.GetXPixelsNum(), x.GetYPixelsNum());
        message.number = 0;
        REQUIRE_NOTHROW(file_set.WriteHDF5(message));
        EndMessage end_message;
        end_message.max_image_number = 1;
        file_set.WriteHDF5(end_message);
        file_set.Finalize();
    }
    DetectorModules read;
    {
        JFJochHDF5Reader reader;
        reader.ReadFile("test_placement_turned_master.h5");
        read = reader.GetDataset()->experiment.GetModules();
    }
    remove("test_placement_turned_master.h5");
    remove("test_placement_turned_data_000001.h5");
    REQUIRE(read.size() == 3);

    const auto placement = ParseModulePlacement(ModulePlacementJson(read));
    REQUIRE(placement.size() == 3);
    CHECK(placement[2].x0 == 1600);
    CHECK(placement[2].y0 == height - 1);
    CHECK(placement[2].fast == D::Yneg);
    CHECK(placement[2].slow == D::Xneg);
    CHECK(placement[2].fast_step[1] == Catch::Approx(-1.0));
    CHECK(placement[2].slow_step[0] == Catch::Approx(-1.0));
    CHECK(placement[1].y0 == height - 1 - 550);
    CHECK(placement[1].slow == D::Yneg);

    // The turned module moved by (+2, -3) px on the plane, listed first: it, and only it, moves on the broker's
    // modules (ModulesAsImaged, as /start places them).
    std::vector<ModulePlacement> moved = {placement[2], placement[0], placement[1]};
    moved[0].x0_plane += 2;
    moved[0].y0_plane -= 3;
    const DetectorModules assembled = ModulesAsImaged(geom);
    const DetectorModules placed = ModulesPlaced(assembled, moved);
    for (size_t m = 0; m < 3; m++) {
        const auto [px, py] = placed[m].ImageToPlane(static_cast<double>(geom.GetX0(m)), static_cast<double>(geom.GetY0(m)));
        CHECK(px == Catch::Approx(static_cast<double>(geom.GetX0(m)) + (m == 2 ? 2.0 : 0.0)));
        CHECK(py == Catch::Approx(static_cast<double>(geom.GetY0(m)) - (m == 2 ? 3.0 : 0.0)));
    }
    // Pixel 0 named the wrong way round is no module of this detector.
    std::vector<ModulePlacement> wrong = placement;
    wrong[2].fast = D::Ypos;
    CHECK_THROWS(ModulesPlaced(assembled, wrong));
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

TEST_CASE("JFJochTIFFReader_PlainImage", "[portable]") {
    const size_t nx = 24, ny = 16;
    std::vector<uint32_t> pixels(nx * ny, 0);
    pixels[5] = 1;
    pixels[nx * 3 + 7] = 0x200;
    pixels[nx * ny - 1] = 0x80000000u;   // a mask word with bit 31 set
    WriteTIFFToFile("tiff_reader_plain.tiff", CompressedImage(pixels, nx, ny));

    REQUIRE(JFJochTIFFReader::CanRead("tiff_reader_plain.tiff"));
    JFJochTIFFReader reader;
    REQUIRE_NOTHROW(reader.ReadFile("tiff_reader_plain.tiff"));
    CHECK(reader.GetNumberOfImages() == 1);
    CHECK(reader.GetDataset()->experiment.GetXPixelsNum() == nx);
    CHECK(reader.GetDataset()->experiment.GetYPixelsNum() == ny);
    CHECK(!reader.GetDataset()->experiment.GetGoniometer().has_value());

    JFJochReaderRawImage raw;
    REQUIRE(reader.ReadRawImage(0, raw));
    CHECK(raw.image.GetMode() == CompressedImageMode::Uint32);
    CHECK(!reader.ReadRawImage(1, raw));

    auto image = reader.LoadImage(0);
    REQUIRE(image);
    CHECK(image->Image()[0] == 0);
    CHECK(image->Image()[5] == 1);
    CHECK(image->Image()[nx * 3 + 7] == 0x200);
    CHECK(image->Image()[nx * ny - 1] == SATURATED_PXL_VALUE);   // above INT32_MAX: shown saturated

    reader.Close();
    std::filesystem::remove("tiff_reader_plain.tiff");

    // Not a TIFF at all.
    std::ofstream("tiff_reader_not.tiff") << "not a tiff";
    CHECK(!JFJochTIFFReader::CanRead("tiff_reader_not.tiff"));
    std::filesystem::remove("tiff_reader_not.tiff");

    // A float TIFF is refused.
    WriteTIFFToFile("tiff_reader_float.tiff", CompressedImage(std::vector<float>(nx * ny, 1.0f), nx, ny));
    JFJochTIFFReader float_reader;
    CHECK_THROWS(float_reader.ReadFile("tiff_reader_float.tiff"));
    std::filesystem::remove("tiff_reader_float.tiff");
}

// A sample goniometer stated as an NXmx chain, omega <- kappa <- phi, with the per-frame arrays `axes` holds (one
// value: the axis held still). The frames are the first module of a synthetic detector, as in
// JFJochReader_NXmxGeometryFromModule.
namespace {
    struct SampleAxis {
        std::string name, depends_on;
        std::vector<double> vector, value;
    };

    void WriteGoniometerMaster(const std::string &prefix, size_t nimages, const std::vector<SampleAxis> &axes,
                               const std::string &sample_depends_on) {
        const hsize_t nx = 8, ny = 6;
        WriteThirdPartyDataFile(prefix + "_000001.h5", std::vector<uint16_t>(nx * ny, 5), nimages, ny, nx);
        HDF5File master(prefix + "_master.h5");
        HDF5Group entry(master, "entry");
        entry.SaveScalar("definition", "NXmx");
        HDF5Group instrument(entry, "instrument");
        HDF5Group beam(instrument, "beam");
        beam.SaveScalar("incident_wavelength", 1.0)->Units("angstrom");
        HDF5Group detector(instrument, "detector");
        detector.SaveScalar("description", "synthetic");
        detector.SaveScalar("sensor_material", "Si");
        detector.SaveScalar("sensor_thickness", 450.0)->Units("microns");
        detector.SaveScalar("count_time", 0.1);
        detector.SaveScalar("saturation_value", static_cast<int64_t>(65535));
        HDF5Group det_transformations(detector, "transformations");
        det_transformations.SaveVector("det_z", std::vector<double>{120.0})
                ->Transformation("mm", ".", "detector", "", "translation", {0, 0, 1});
        HDF5Group module(detector, "panel_a");
        module.SaveVector("data_origin", std::vector<int32_t>{0, 0});
        module.SaveVector("data_size", std::vector<int32_t>{static_cast<int32_t>(ny), static_cast<int32_t>(nx)});
        module.SaveVector("fast_pixel_direction", std::vector<double>{0.1})
                ->Transformation("mm", "/entry/instrument/detector/transformations/det_z",
                                 "", "", "translation", {-1, 0, 0}, {0.35, 0.25, 0.0}, "mm");
        module.SaveVector("slow_pixel_direction", std::vector<double>{0.1})
                ->Transformation("mm", "/entry/instrument/detector/transformations/det_z",
                                 "", "", "translation", {0, -1, 0}, {0.35, 0.25, 0.0}, "mm");
        HDF5Group sample(entry, "sample");
        sample.SaveScalar("depends_on", "/entry/sample/transformations/" + sample_depends_on);
        HDF5Group transformations(sample, "transformations");
        for (const auto &a: axes)
            transformations.SaveVector(a.name, a.value)
                    ->Transformation("deg", a.depends_on.empty() ? "." : "/entry/sample/transformations/" + a.depends_on,
                                     "goniometer", "", "rotation", a.vector);
        HDF5Group data(entry, "data");
        data.ExternalLink(prefix + "_000001.h5", "/data", "data_000001");
    }

    std::vector<double> Ramp(double start, double step, size_t n) {
        std::vector<double> v(n);
        for (size_t i = 0; i < n; i++)
            v[i] = start + step * static_cast<double>(i);
        return v;
    }

    void RemoveGoniometerMaster(const std::string &prefix) {
        remove((prefix + "_000001.h5").c_str());
        remove((prefix + "_master.h5").c_str());
    }
}

// A phi scan on a kappa head: NXmx states phi's vector in kappa's frame and kappa's in omega's, so the direction
// phi turns about is its vector carried by kappa and omega at their values. Here the chain is built so that the
// composed axis is (-1, 0, 0) whatever kappa is; the raw vector is off by up to twice the arm's inclination.
TEST_CASE("JFJochReader_ScanAxisComposedThroughChain", "[HDF5][Full]") {
    const double arm_deg = 24.0;
    const Coord z(0, 0, 1), x(-1, 0, 0);
    const Coord kappa_vec = RotMatrix(static_cast<float>(arm_deg * PI / 180.0), z) * x;
    for (const double kappa: {0.0, 30.0, 120.0, 180.0}) {
        const Coord phi_vec = RotMatrix(static_cast<float>(-kappa * PI / 180.0), kappa_vec) * x;
        WriteGoniometerMaster("gonio_kappa", 4, {
                {"omega", "", {-1, 0, 0}, {0.0}},
                {"kappa", "omega", {kappa_vec.x, kappa_vec.y, kappa_vec.z}, {kappa}},
                {"phi", "kappa", {phi_vec.x, phi_vec.y, phi_vec.z}, Ramp(10.0, 0.5, 4)}}, "phi");
        {
            JFJochHDF5Reader reader;
            REQUIRE_NOTHROW(reader.ReadFile("gonio_kappa_master.h5"));
            const auto &dataset = *reader.GetDataset();
            const auto g = dataset.experiment.GetGoniometer();
            REQUIRE(g.has_value());
            CHECK(g->GetName() == "phi");
            CHECK(g->GetStart_deg() == Catch::Approx(10.0));
            CHECK(g->GetIncrement_deg() == Catch::Approx(0.5));
            const Coord axis = g->GetAxis().Normalize();
            CHECK(axis.x == Catch::Approx(-1.0).margin(1e-5));
            CHECK(axis.y == Catch::Approx(0.0).margin(1e-5));
            CHECK(axis.z == Catch::Approx(0.0).margin(1e-5));
            CHECK(dataset.scans.empty());
        }
        RemoveGoniometerMaster("gonio_kappa");
    }
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// One master holding two omega scans over the same range, chi stepped between them: two scans, each with its own
// start, and the frames of the second at the angles they were taken at - not the first scan's ramp carried on.
// Chi stated as a child of omega, as a real head has it, does not move the omega axis.
TEST_CASE("JFJochReader_TwoScansInOneFile", "[HDF5][Full]") {
    const size_t n = 6;
    std::vector<double> omega = Ramp(90.0, 0.2, n), chi(n, 0.0);
    for (double v: Ramp(90.0, 0.2, n))
        omega.push_back(v);
    chi.insert(chi.end(), n, 20.0);

    SECTION("the scan axis turns back") {
        WriteGoniometerMaster("gonio_two", 2 * n, {{"omega", "", {-1, 0, 0}, omega},
                                                   {"chi", "omega", {0, 0, 1}, chi}}, "chi");
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("gonio_two_master.h5"));
        const auto &dataset = *reader.GetDataset();
        REQUIRE(dataset.scans.size() == 2);
        CHECK(dataset.scans[0].first_image == 0);
        CHECK(dataset.scans[0].images == n);
        CHECK(dataset.scans[1].first_image == n);
        CHECK(dataset.scans[1].images == n);
        CHECK(dataset.scans[0].parked_deg.at("chi") == Catch::Approx(0.0));
        CHECK(dataset.scans[1].parked_deg.at("chi") == Catch::Approx(20.0));
        for (const auto &scan: dataset.scans)
            for (int64_t i = 0; i < scan.images; i++)
                CHECK(scan.goniometer.GetAngle_deg(static_cast<float>(scan.first_image + i))
                      == Catch::Approx(omega[scan.first_image + i]).margin(1e-3));
        CHECK(dataset.scans[1].goniometer.GetIncrement_deg() == Catch::Approx(0.2));
        CHECK(dataset.scans[1].goniometer.GetAxis() == Coord(-1, 0, 0));
        // The file's goniometer is the first scan's
        CHECK(dataset.experiment.GetGoniometer()->GetStart_deg() == Catch::Approx(90.0));
    }

    SECTION("only a held axis steps") {
        // omega carries on as one ramp; chi steps part way: two scans, the second at chi 20
        const auto ramp = Ramp(0.0, 0.2, 2 * n);
        WriteGoniometerMaster("gonio_two", 2 * n, {{"omega", "", {-1, 0, 0}, ramp},
                                                   {"chi", "omega", {0, 0, 1}, chi}}, "chi");
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("gonio_two_master.h5"));
        const auto &dataset = *reader.GetDataset();
        REQUIRE(dataset.scans.size() == 2);
        CHECK(dataset.scans[1].first_image == n);
        CHECK(dataset.scans[1].goniometer.GetAngle_deg(n) == Catch::Approx(ramp[n]).margin(1e-3));
    }

    SECTION("a parked axis that composes the scan axis gives each scan its own direction") {
        // phi scans twice beneath chi, chi 0 then 90: the second scan turns about phi carried by chi
        WriteGoniometerMaster("gonio_two", 2 * n, {{"chi", "", {0, 0, 1}, chi},
                                                   {"phi", "chi", {-1, 0, 0}, omega}}, "phi");
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("gonio_two_master.h5"));
        const auto &dataset = *reader.GetDataset();
        REQUIRE(dataset.scans.size() == 2);
        const Coord a0 = dataset.scans[0].goniometer.GetAxis(), a1 = dataset.scans[1].goniometer.GetAxis();
        CHECK(a0.x == Catch::Approx(-1.0).margin(1e-5));
        const Coord expected = RotMatrix(static_cast<float>(20.0 * PI / 180.0), Coord(0, 0, 1)) * Coord(-1, 0, 0);
        CHECK(a1.x == Catch::Approx(expected.x).margin(1e-5));
        CHECK(a1.y == Catch::Approx(expected.y).margin(1e-5));
    }

    SECTION("one scan, a held axis with read-back noise far below a step: one scan, as before") {
        std::vector<double> noisy(2 * n);
        for (size_t i = 0; i < noisy.size(); i++)
            noisy[i] = (i % 2 ? 1e-4 : -1e-4);
        const auto ramp = Ramp(0.0, 0.2, 2 * n);
        // (named after omega: which of two turning axes is the scan is not this test's question)
        WriteGoniometerMaster("gonio_two", 2 * n, {{"omega", "", {-1, 0, 0}, ramp},
                                                   {"phi", "omega", {-1, 0, 0}, noisy}}, "phi");
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("gonio_two_master.h5"));
        const auto &dataset = *reader.GetDataset();
        CHECK(dataset.scans.empty());
        CHECK(dataset.experiment.GetGoniometer()->GetName() == "omega");
        CHECK(dataset.experiment.GetGoniometer()->GetIncrement_deg() == Catch::Approx(0.2));
    }
    RemoveGoniometerMaster("gonio_two");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// Angles stored decreasing are handed on increasing about the opposite axis (JFJochReader_Goniometer_DecreasingAngles),
// and that holds where the axis is composed through its chain and for every scan of a file holding several.
TEST_CASE("JFJochReader_DecreasingScanAxisComposedAndSplit", "[HDF5][Full]") {
    SECTION("one scan beneath a turned parent") {
        // phi turns backwards beneath chi at 20 deg: the axis is phi carried by chi, reversed
        WriteGoniometerMaster("gonio_dec", 4, {{"chi", "", {0, 0, 1}, {20.0}},
                                               {"phi", "chi", {-1, 0, 0}, Ramp(10.0, -0.5, 4)}}, "phi");
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("gonio_dec_master.h5"));
        const auto g = reader.GetDataset()->experiment.GetGoniometer();
        REQUIRE(g.has_value());
        CHECK(g->GetStart_deg() == Catch::Approx(-10.0));
        CHECK(g->GetIncrement_deg() == Catch::Approx(0.5));
        const Coord expected = -(RotMatrix(static_cast<float>(20.0 * PI / 180.0), Coord(0, 0, 1)) * Coord(-1, 0, 0));
        CHECK(g->GetAxis().x == Catch::Approx(expected.x).margin(1e-5));
        CHECK(g->GetAxis().y == Catch::Approx(expected.y).margin(1e-5));
    }

    SECTION("two scans, the second turning the other way") {
        const size_t n = 6;
        std::vector<double> omega = Ramp(90.0, -0.2, n), chi(n, 0.0);
        for (double v: Ramp(80.0, 0.2, n))
            omega.push_back(v);
        chi.insert(chi.end(), n, 20.0);
        WriteGoniometerMaster("gonio_dec", 2 * n, {{"omega", "", {-1, 0, 0}, omega},
                                                   {"chi", "omega", {0, 0, 1}, chi}}, "chi");
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile("gonio_dec_master.h5"));
        const auto &dataset = *reader.GetDataset();
        REQUIRE(dataset.scans.size() == 2);
        CHECK(dataset.scans[0].goniometer.GetAxis() == Coord(1, 0, 0));
        CHECK(dataset.scans[1].goniometer.GetAxis() == Coord(-1, 0, 0));
        // The crystal is where the file put it, on every image of either scan.
        const Coord v(0.3f, 0.5f, -0.7f);
        for (const auto &scan: dataset.scans) {
            CHECK(scan.goniometer.GetIncrement_deg() == Catch::Approx(0.2));
            for (int64_t i = 0; i < scan.images; i++) {
                const auto image = static_cast<float>(scan.first_image + i);
                const GoniometerAxis stored("omega", static_cast<float>(omega[scan.first_image + i]), 0.0f,
                                            Coord(-1, 0, 0), {});
                const Coord a = scan.goniometer.GetTransformationAngle(scan.goniometer.GetAngle_deg(image)) * v;
                const Coord b = stored.GetTransformationAngle(stored.GetAngle_deg(0)) * v;
                CHECK((a - b).Length() < 1e-4f);
            }
        }
    }
    RemoveGoniometerMaster("gonio_dec");
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}
