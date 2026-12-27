// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <filesystem>

#include "../common/DiffractionExperiment.h"
#include "../compression/JFJochCompressor.h"
#include "../reader/JFJochHDF5Reader.h"
#include "../reader/DatasetFromStartMessage.h"
#include "../writer/FileWriter.h"

namespace {
    const std::string out_dir = "dataset_from_start_message_test";

    DiffractionExperiment Experiment(const std::string &prefix) {
        DiffractionExperiment x(DetJF(1));
        x.FilePrefix(prefix).ImagesPerTrigger(7).OverwriteExistingFiles(true);
        x.BitDepthImage(16).ImagesPerFile(2).SetFileWriterFormat(FileWriterFormat::NXmxVDS).PixelSigned(true);
        x.Compression(CompressionAlgorithm::BSHUF_ZSTD);
        x.BeamX_pxl(512.5).BeamY_pxl(256.25).DetectorDistance_mm(120.0).IncidentEnergy_keV(12.4);
        x.Goniometer(GoniometerAxis("omega", 10.0f, 0.25f, Coord(-1, 0, 0), {}));
        return x;
    }

    std::vector<uint8_t> Image(const DiffractionExperiment &x, int i) {
        std::vector<int16_t> image(x.GetPixelsNum());
        for (size_t p = 0; p < image.size(); p++)
            image[p] = static_cast<int16_t>((p * 13 + 17 * i + 3) % 20000);
        JFJochBitShuffleCompressor compressor(CompressionAlgorithm::BSHUF_ZSTD);
        return compressor.Compress(image);
    }

    DataMessage Message(const DiffractionExperiment &x, const std::vector<uint8_t> &compressed, int i) {
        DataMessage message{};
        message.image = CompressedImage(compressed, x.GetXPixelsNum(), x.GetYPixelsNum(),
                                        CompressedImageMode::Int16, CompressionAlgorithm::BSHUF_ZSTD);
        message.number = i;
        return message;
    }
}

TEST_CASE("DatasetFromStartMessage", "[HDF5]") {
    RegisterHDF5Filter();
    std::filesystem::remove_all(out_dir);
    const auto x = Experiment(out_dir + "/sm");
    StartMessage start;
    x.FillMessage(start);
    {
        FileWriter writer(start);
        for (int i = 0; i < 5; i++)
            writer.Write(Message(x, Image(x, i), i));
        EndMessage end;
        end.max_image_number = 5;
        writer.WriteHDF5(end);
        writer.Finalize();
    }

    // The dataset is the one the master file describes.
    const auto dataset = DatasetFromStartMessage(start, DiffractionExperiment());
    JFJochHDF5Reader offline;
    offline.ReadFile(out_dir + "/sm_master.h5");
    const auto &a = dataset->experiment;
    const auto &b = offline.GetDataset()->experiment;
    CHECK(a.GetBeamX_pxl() == b.GetBeamX_pxl());
    CHECK(a.GetBeamY_pxl() == b.GetBeamY_pxl());
    CHECK(a.GetDetectorDistance_mm() == Catch::Approx(b.GetDetectorDistance_mm()));
    CHECK(a.GetWavelength_A() == Catch::Approx(b.GetWavelength_A()));
    CHECK(a.GetPixelSize_mm() == Catch::Approx(b.GetPixelSize_mm()));
    CHECK(a.GetXPixelsNum() == b.GetXPixelsNum());
    CHECK(a.GetYPixelsNum() == b.GetYPixelsNum());
    REQUIRE(a.GetGoniometer());
    REQUIRE(b.GetGoniometer());
    CHECK(a.GetGoniometer()->GetStart_deg() == Catch::Approx(b.GetGoniometer()->GetStart_deg()));
    CHECK(a.GetGoniometer()->GetIncrement_deg() == Catch::Approx(b.GetGoniometer()->GetIncrement_deg()));
    CHECK(dataset->pixel_mask->GetMask() == offline.GetDataset()->pixel_mask->GetMask());
    CHECK(a.GetJungfrauConversionFactor_keV() == b.GetJungfrauConversionFactor_keV());
    offline.Close();

    std::filesystem::remove_all(out_dir);
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}
