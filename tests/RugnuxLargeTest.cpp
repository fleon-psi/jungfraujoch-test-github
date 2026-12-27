// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// End-to-end Rugnux runs over real JUNGFRAU datasets that are kept in git-LFS under
// tests/data. They are tagged [large] and SKIP() when the data is not present (e.g. LFS not
// pulled), so the default test run stays fast and CI without the data still passes.

#include <catch2/catch_all.hpp>
#include <catch2/reporters/catch_reporter_event_listener.hpp>
#include <catch2/reporters/catch_reporter_registrars.hpp>

#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <thread>

#include <hdf5.h>

#include "TestData.h"
#include "../common/DiffractionExperiment.h"
#include "../common/HostMemory.h"
#include "../common/IndexingSettings.h"
#include "../reader/JFJochHDF5Reader.h"
#include "../rugnux/Rugnux.h"
#include "../rugnux/RugnuxDefaults.h"
#include "../rugnux/RugnuxOutputFiles.h"

namespace {
    // Start-up hook: report once whether the large datasets are available, so it is obvious why
    // the [large] tests skip when they do.
    class LargeDataListener : public Catch::EventListenerBase {
    public:
        using Catch::EventListenerBase::EventListenerBase;
        void testRunStarting(Catch::TestRunInfo const &) override {
            const bool rot = jfjoch_test::LargeDataFile("rotation_master.h5").has_value();
            std::cout << "[jfjoch_test] large dataset in " << jfjoch_test::LargeDataDir()
                      << ": rotation=" << (rot ? "yes" : "no")
                      << " ([large] tests skip when absent)" << std::endl;
        }
    };

    int default_threads() {
        const unsigned hc = std::thread::hardware_concurrency();
        return hc == 0 ? 4 : static_cast<int>(hc);
    }
}

CATCH_REGISTER_LISTENER(LargeDataListener)

TEST_CASE("Rugnux_Rotation", "[large]") {
    const auto master = jfjoch_test::LargeDataFile("rotation_master.h5");
    if (!master)
        SKIP("rotation_master.h5 not available (git-lfs data not pulled)");

    RegisterHDF5Filter();
    JFJochHDF5Reader reader;
    REQUIRE_NOTHROW(reader.ReadFile(*master));
    auto dataset = reader.GetDataset();
    REQUIRE(dataset);

    DiffractionExperiment experiment(dataset->experiment);
    IndexingSettings indexing;
    indexing.Algorithm(IndexingAlgorithmEnum::Auto);
    indexing.RotationIndexing(true);
    indexing.GeomRefinementAlgorithm(GeomRefinementAlgorithmEnum::BeamCenter);
    experiment.ImportIndexingSettings(indexing);

    ProcessConfig config;
    config.mode = ProcessMode::FullAnalysis;
    config.nthreads = default_threads();
    config.spot_finding = DiffractionExperiment::DefaultDataProcessingSettings();
    config.spot_finding.indexing = true;
    config.rotation_indexing = true;

    Rugnux process(reader, experiment, *dataset->pixel_mask, config);
    ProcessResult result;
    REQUIRE_NOTHROW(result = process.Run());

    CHECK_FALSE(result.cancelled);
    CHECK(result.images_processed == reader.GetNumberOfImages());
    REQUIRE(result.indexing_rate.has_value());
    CHECK(result.indexing_rate.value() > 0.1f);          // a real rotation series indexes well
    CHECK(result.consensus_cell.has_value());

    reader.Close();
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// A rotation run reuses what its first pass found - an indexing probe's validation evidence, each
// frame's spot list, the rotation indexer's outcome - wherever it asks the same question again: in the
// rotation-scale walk's probes and in the canonical pass after them. verify_first_pass_memo recomputes
// at every one of those hits instead and throws where the recomputation differs, so this run passing
// is the check that the reuse is exact. The geometry post-refinement and the scaling it runs inside
// are on because they are what starts the walk.
TEST_CASE("Rugnux_FirstPassMemoMatchesRecomputation", "[large]") {
    const auto master = jfjoch_test::LargeDataFile("rotation_master.h5");
    if (!master)
        SKIP("rotation_master.h5 not available (git-lfs data not pulled)");

    RegisterHDF5Filter();
    JFJochHDF5Reader reader;
    REQUIRE_NOTHROW(reader.ReadFile(*master));
    auto dataset = reader.GetDataset();
    REQUIRE(dataset);

    DiffractionExperiment experiment(dataset->experiment);
    IndexingSettings indexing;
    indexing.Algorithm(IndexingAlgorithmEnum::Auto);
    indexing.RotationIndexing(true);
    experiment.ImportIndexingSettings(indexing);

    ProcessConfig config;
    config.mode = ProcessMode::FullAnalysis;
    config.nthreads = default_threads();
    config.spot_finding = DiffractionExperiment::DefaultDataProcessingSettings();
    config.spot_finding.indexing = true;
    config.rotation_indexing = true;
    config.rotation_postrefine_geometry = true;
    config.run_scaling = true;
    config.verify_first_pass_memo = true;

    Rugnux process(reader, experiment, *dataset->pixel_mask, config);
    ProcessResult result;
    REQUIRE_NOTHROW(result = process.Run());
    CHECK(result.consensus_cell.has_value());

    reader.Close();
}

// The host memory budget decides only what runs side by side - the quality guard's merge beside the
// ingest, the post-refinement beside the merge chain, the two search merges beside each other, how many
// large per-worker buffers are held at once - and never what is computed. So a run planned against a
// budget nothing fits in (everything in series) writes what a run with room for everything writes, to
// the byte.
TEST_CASE("Rugnux_HostBudgetChangesOnlyTheSchedule", "[large]") {
    const auto master = jfjoch_test::LargeDataFile("rotation_master.h5");
    if (!master)
        SKIP("rotation_master.h5 not available (git-lfs data not pulled)");

    RegisterHDF5Filter();
    const auto slurp = [](const std::string &path) {
        std::ifstream f(path, std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
    };
    const auto run = [&](size_t budget, const std::string &prefix) {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile(*master));
        auto dataset = reader.GetDataset();
        REQUIRE(dataset);
        DiffractionExperiment experiment(dataset->experiment);
        IndexingSettings indexing;
        indexing.Algorithm(IndexingAlgorithmEnum::Auto);
        indexing.RotationIndexing(true);
        experiment.ImportIndexingSettings(indexing);

        ProcessConfig config;
        config.mode = ProcessMode::FullAnalysis;
        config.nthreads = default_threads();
        config.spot_finding = DiffractionExperiment::DefaultDataProcessingSettings();
        config.spot_finding.indexing = true;
        config.rotation_indexing = true;
        config.rotation_postrefine_geometry = true;
        config.run_scaling = true;
        config.host_memory_budget_bytes = budget;

        Rugnux process(reader, experiment, *dataset->pixel_mask, config);
        ProcessResult result;
        REQUIRE_NOTHROW(result = process.Run());
        reader.Close();
        // The library writes nothing: the files are the CLI's, written from the result
        Logger logger("Rugnux_HostBudgetChangesOnlyTheSchedule");
        WriteRugnuxOutputs(result, prefix, config.provenance, config.nthreads, logger);
        return result;
    };
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "rugnux_host_budget_test";
    std::filesystem::create_directories(dir);
    const ProcessResult roomy = run(size_t(1) << 40, (dir / "roomy").string());
    const ProcessResult tight = run(size_t(1) << 20, (dir / "tight").string());

    REQUIRE(roomy.has_merge_statistics);
    CHECK(tight.merge_statistics_text == roomy.merge_statistics_text);
    CHECK(tight.merged_i_sigma == roomy.merged_i_sigma);
    const std::string hkl = slurp((dir / "roomy.hkl").string());
    CHECK_FALSE(hkl.empty());
    CHECK(slurp((dir / "tight.hkl").string()) == hkl);
    std::filesystem::remove_all(dir);
    HostWorkerPool::Instance().SetSize(0);   // process-wide: back to the machine's for the tests after this one
    HostWorkerPool::Instance().SetBudget(0);
}

// The merges made ahead of the space-group decision - in the group the geometry pre-pass predicts, a light merge
// and the rocking widths after it - change only when the answer is ready, never what it is. A run whose prediction
// is the group it adopts (the merges ahead are taken), one whose prediction is wrong (they are made and left) and
// one without a prediction write the same, to the byte. Without a card for them the three are the same run.
TEST_CASE("Rugnux_PredictedGroupChangesOnlyTheSchedule", "[large]") {
    const auto master = jfjoch_test::LargeDataFile("rotation_master.h5");
    if (!master)
        SKIP("rotation_master.h5 not available (git-lfs data not pulled)");

    RegisterHDF5Filter();
    Logger::ServiceLevel("Rugnux", spdlog::level::debug);   // the log tells which merges were made ahead and taken
    const auto slurp = [](const std::string &path) {
        std::ifstream f(path, std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
    };
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "rugnux_predicted_group_test";
    std::filesystem::create_directories(dir);
    const auto run = [&](const std::optional<gemmi::SpaceGroup> &predicted, const std::string &name) {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile(*master));
        auto dataset = reader.GetDataset();
        REQUIRE(dataset);
        DiffractionExperiment experiment(dataset->experiment);
        IndexingSettings indexing;
        indexing.Algorithm(IndexingAlgorithmEnum::Auto);
        indexing.RotationIndexing(true);
        experiment.ImportIndexingSettings(indexing);

        ProcessConfig config;
        config.mode = ProcessMode::FullAnalysis;
        config.nthreads = default_threads();
        config.spot_finding = DiffractionExperiment::DefaultDataProcessingSettings();
        config.spot_finding.indexing = true;
        config.rotation_indexing = true;
        config.rotation_postrefine_geometry = true;
        config.run_scaling = true;

        Rugnux process(reader, experiment, *dataset->pixel_mask, config);
        process.SetPredictedGroupForTest(predicted);
        ProcessResult result;
        REQUIRE_NOTHROW(result = process.Run());
        reader.Close();
        Logger logger("Rugnux_PredictedGroupChangesOnlyTheSchedule");
        WriteRugnuxOutputs(result, (dir / name).string(), config.provenance, config.nthreads, logger);
        return result;
    };
    const ProcessResult none = run(std::nullopt, "none");
    REQUIRE(none.has_merge_statistics);
    REQUIRE(none.space_group.has_value());
    REQUIRE(none.space_group->number > 1);
    const ProcessResult right = run(none.space_group, "right");
    const ProcessResult wrong = run(gemmi::get_spacegroup_p1(), "wrong");

    const std::string hkl = slurp((dir / "none.hkl").string());
    CHECK_FALSE(hkl.empty());
    for (const auto &[r, name] : {std::pair{&right, "right"}, std::pair{&wrong, "wrong"}}) {
        CHECK(r->space_group->xhm() == none.space_group->xhm());
        CHECK(r->merge_statistics_text == none.merge_statistics_text);
        CHECK(r->merged_i_sigma == none.merged_i_sigma);
        CHECK(slurp((dir / (std::string(name) + ".hkl")).string()) == hkl);
    }
    std::filesystem::remove_all(dir);
    Logger::ServiceLevel("Rugnux", spdlog::level::info);
}

// A sub-range (-s) or strided (-t) run maps the processed ordinal i to the file's image start + i * stride by
// moving the goniometer for the pass. Every pass must do so from the file's angles: a pass that inherits an
// earlier pass's moved goniometer moves it again, and integrates at angles out by the start and the stride.
// So the run's goniometer is the file's again after the run, the output's angles are those of the images it
// read, and the lattice is the one the same images give without a stride.
TEST_CASE("Rugnux_RotationSubRangeAndStride", "[large]") {
    const auto master = jfjoch_test::LargeDataFile("rotation_master.h5");
    if (!master)
        SKIP("rotation_master.h5 not available (git-lfs data not pulled)");

    RegisterHDF5Filter();
    const auto run = [&](int start, int stride) {
        JFJochHDF5Reader reader;
        REQUIRE_NOTHROW(reader.ReadFile(*master));
        auto dataset = reader.GetDataset();
        REQUIRE(dataset);
        DiffractionExperiment experiment(dataset->experiment);
        IndexingSettings indexing;
        indexing.Algorithm(IndexingAlgorithmEnum::Auto);
        indexing.RotationIndexing(true);
        experiment.ImportIndexingSettings(indexing);
        const GoniometerAxis file_goniometer = *experiment.GetGoniometer();

        ProcessConfig config;
        config.mode = ProcessMode::FullAnalysis;
        config.nthreads = default_threads();
        config.spot_finding = DiffractionExperiment::DefaultDataProcessingSettings();
        config.spot_finding.indexing = true;
        config.rotation_indexing = true;
        config.rotation_postrefine_geometry = true;
        config.run_scaling = true;
        config.start_image = start;
        config.end_image = start + 720;
        config.stride = stride;

        Rugnux process(reader, experiment, *dataset->pixel_mask, config);
        ProcessResult result;
        REQUIRE_NOTHROW(result = process.Run());
        REQUIRE(result.consensus_cell.has_value());

        // The run's goniometer is the file's once more: the start never moves for good, the increment only by the
        // rotation scale the first pass may have fitted (ScaleRotation), never by the stride.
        const auto after = process.GetExperiment().GetGoniometer();
        REQUIRE(after.has_value());
        CHECK(after->GetStart_deg() == file_goniometer.GetStart_deg());
        const float k = after->GetIncrement_deg() / file_goniometer.GetIncrement_deg();
        CHECK(k == Catch::Approx(1.0).margin(0.05));

        // The output's angles are those of the file's images start + i * stride.
        REQUIRE(result.outputs);
        REQUIRE(result.outputs->plot.has_value());
        const auto &plot = *result.outputs->plot;
        REQUIRE(plot.angle_deg.size() >= 2);
        CHECK(plot.image[1] - plot.image[0] == stride);
        CHECK(plot.angle_deg[1] - plot.angle_deg[0]
              == Catch::Approx(after->GetIncrement_deg() * static_cast<float>(stride)).epsilon(1e-4));
        CHECK(plot.angle_deg[0] - after->GetWedge_deg() / 2.0f
              == Catch::Approx(file_goniometer.GetStart_deg() + after->GetIncrement_deg() * static_cast<float>(start))
                         .margin(1e-3));
        reader.Close();
        return *result.consensus_cell;
    };
    const UnitCell plain = run(300, 1);
    for (const auto &[start, stride] : {std::pair{300, 3}, std::pair{450, 1}}) {
        INFO("start " << start << ", stride " << stride);
        const UnitCell moved = run(start, stride);
        CHECK(moved.a == Catch::Approx(plain.a).epsilon(0.01));
        CHECK(moved.b == Catch::Approx(plain.b).epsilon(0.01));
        CHECK(moved.c == Catch::Approx(plain.c).epsilon(0.01));
        CHECK(moved.beta == Catch::Approx(plain.beta).epsilon(0.01));
    }
}

// A file that leaves the rotation axis open: the first pass decides it from the frames (AxisHypotheses).
// The rotation dataset with its header falsified two ways: a second axis that sorts before the scan and
// drifts 0.001 deg a frame, which the run starts about and must leave for omega; and the goniometer
// replaced by a microscope stage that records the turn but no axis, whose direction the first pass finds
// on its in-plane grid. Either way the run must index about the true axis, (-1,0,0).
TEST_CASE("Rugnux_RotationAxisFromTheFrames", "[large]") {
    const auto master = jfjoch_test::LargeDataFile("rotation_master.h5");
    if (!master)
        SKIP("rotation_master.h5 not available (git-lfs data not pulled)");
    const bool drifting_axis = GENERATE(true, false);

    // Beside the original, so its links to the data files hold
    const std::string copy = jfjoch_test::LargeDataDir() + "/rotation_axes_master.h5";
    std::filesystem::copy_file(*master, copy, std::filesystem::copy_options::overwrite_existing);
    const auto write = [](hid_t file, const std::string &path, const std::vector<double> &v) {
        const hsize_t n = v.size();
        const hid_t space = (n == 1) ? H5Screate(H5S_SCALAR) : H5Screate_simple(1, &n, nullptr);
        const hid_t ds = H5Dcreate2(file, path.c_str(), H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT,
                                    H5P_DEFAULT);
        REQUIRE(H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, v.data()) >= 0);
        return std::make_pair(ds, space);
    };
    {
        const hid_t file = H5Fopen(copy.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
        REQUIRE(file >= 0);
        const size_t n = 1799;
        if (drifting_axis) {
            std::vector<double> chi(n), chi_end(n);
            for (size_t i = 0; i < n; i++) {
                chi[i] = 0.001 * static_cast<double>(i);
                chi_end[i] = chi[i] + 0.001;
            }
            auto [ds, space] = write(file, "/entry/sample/goniometer/chi", chi);
            const char *rotation = "rotation";
            const hid_t str = H5Tcopy(H5T_C_S1);
            H5Tset_size(str, strlen(rotation));
            const hid_t scalar = H5Screate(H5S_SCALAR);
            const hid_t attr = H5Acreate2(ds, "transformation_type", str, scalar, H5P_DEFAULT, H5P_DEFAULT);
            H5Awrite(attr, str, rotation);
            const double vector[3] = {0.0, 1.0, 0.0};
            const hsize_t three = 3;
            const hid_t vspace = H5Screate_simple(1, &three, nullptr);
            const hid_t vattr = H5Acreate2(ds, "vector", H5T_NATIVE_DOUBLE, vspace, H5P_DEFAULT, H5P_DEFAULT);
            H5Awrite(vattr, H5T_NATIVE_DOUBLE, vector);
            H5Aclose(vattr); H5Sclose(vspace); H5Aclose(attr); H5Sclose(scalar); H5Tclose(str);
            H5Dclose(ds); H5Sclose(space);
            auto [de, se] = write(file, "/entry/sample/goniometer/chi_end", chi_end);
            H5Dclose(de); H5Sclose(se);
        } else {
            // the master links the one group under both names
            REQUIRE(H5Ldelete(file, "/entry/sample/goniometer", H5P_DEFAULT) >= 0);
            REQUIRE(H5Ldelete(file, "/entry/sample/transformations", H5P_DEFAULT) >= 0);
            H5Gclose(H5Gcreate2(file, "/entry/instrument/stage", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
            for (const auto &[name, value]: {std::make_pair("stage_tx_start", 0.0),
                                             std::make_pair("stage_tx_end", 0.2 * static_cast<double>(n))}) {
                auto [ds, space] = write(file, std::string("/entry/instrument/stage/") + name, {value});
                H5Dclose(ds); H5Sclose(space);
            }
        }
        H5Fclose(file);
    }

    RegisterHDF5Filter();
    JFJochHDF5Reader reader;
    REQUIRE_NOTHROW(reader.ReadFile(copy));
    auto dataset = reader.GetDataset();
    REQUIRE(dataset);
    CHECK(dataset->rotation_axis_unstated == !drifting_axis);
    CHECK(dataset->other_turning_axes.size() == (drifting_axis ? 1 : 0));

    DiffractionExperiment experiment(dataset->experiment);
    IndexingSettings indexing;
    indexing.Algorithm(IndexingAlgorithmEnum::Auto);
    indexing.RotationIndexing(true);
    experiment.ImportIndexingSettings(indexing);

    ProcessConfig config;
    config.mode = ProcessMode::FullAnalysis;
    config.nthreads = default_threads();
    config.spot_finding = DiffractionExperiment::DefaultDataProcessingSettings();
    config.spot_finding.indexing = true;
    config.rotation_indexing = true;

    Rugnux process(reader, experiment, *dataset->pixel_mask, config);
    ProcessResult result;
    REQUIRE_NOTHROW(result = process.Run());
    REQUIRE(result.indexing_rate.has_value());
    CHECK(result.indexing_rate.value() > 0.1f);
    CHECK(result.consensus_cell.has_value());
    REQUIRE(result.used_rotation_axis.has_value());
    CHECK(*result.used_rotation_axis * Coord(-1, 0, 0) > 0.99f);

    reader.Close();
    std::filesystem::remove(copy);
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}

// --rotation-axis closes the axis question the file leaves open: a turned stage that states no axis is processed
// about the given axis, which the first pass neither searches around nor replaces. Given at right angles to the
// true axis (-1, 0, 0), the run stays far from the true one; with only the step given (--oscillation) the search
// still runs and finds it. (0, -1, 0) is a direction the indexer does not refine its way back from on these
// frames: the axis search indexes 1/60 validation frames there; at (0, 1, 0) it indexes 60/60.
TEST_CASE("Rugnux_GivenRotationAxisIsNotSearched", "[large]") {
    const auto master = jfjoch_test::LargeDataFile("rotation_master.h5");
    if (!master)
        SKIP("rotation_master.h5 not available (git-lfs data not pulled)");
    const bool axis_given = GENERATE(true, false);

    const std::string copy = jfjoch_test::LargeDataDir() + "/rotation_given_axis_master.h5";
    std::filesystem::copy_file(*master, copy, std::filesystem::copy_options::overwrite_existing);
    const size_t n = 1799;
    {
        const hid_t file = H5Fopen(copy.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
        REQUIRE(file >= 0);
        REQUIRE(H5Ldelete(file, "/entry/sample/goniometer", H5P_DEFAULT) >= 0);
        REQUIRE(H5Ldelete(file, "/entry/sample/transformations", H5P_DEFAULT) >= 0);
        H5Gclose(H5Gcreate2(file, "/entry/instrument/stage", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
        for (const auto &[name, value]: {std::make_pair("stage_tx_start", 0.0),
                                         std::make_pair("stage_tx_end", 0.2 * static_cast<double>(n))}) {
            const hid_t space = H5Screate(H5S_SCALAR);
            const hid_t ds = H5Dcreate2(file, (std::string("/entry/instrument/stage/") + name).c_str(),
                                        H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            REQUIRE(H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &value) >= 0);
            H5Dclose(ds);
            H5Sclose(space);
        }
        H5Fclose(file);
    }

    RegisterHDF5Filter();
    JFJochHDF5Reader reader;
    REQUIRE_NOTHROW(reader.ReadFile(copy));
    auto dataset = reader.GetDataset();
    REQUIRE(dataset);
    REQUIRE(dataset->rotation_axis_unstated);

    ProcessConfig config;
    const std::optional<Coord> given = axis_given ? std::optional(Coord(0, -1, 0)) : std::nullopt;
    reader.SetGoniometer(RugnuxUserGoniometer(dataset->experiment.GetGoniometer(), 0.2f, given));
    config.rotation_axis_given = axis_given;
    config.oscillation_given = true;
    dataset = reader.GetDataset();

    DiffractionExperiment experiment(dataset->experiment);
    IndexingSettings indexing;
    indexing.Algorithm(IndexingAlgorithmEnum::Auto);
    indexing.RotationIndexing(true);
    experiment.ImportIndexingSettings(indexing);
    config.mode = ProcessMode::FullAnalysis;
    config.nthreads = default_threads();
    config.spot_finding = DiffractionExperiment::DefaultDataProcessingSettings();
    config.spot_finding.indexing = true;
    config.rotation_indexing = true;

    Rugnux process(reader, experiment, *dataset->pixel_mask, config);
    ProcessResult result;
    try {
        result = process.Run();
    } catch (const std::exception &) {
        REQUIRE(axis_given);   // a run about a wrong given axis may fail; the search may not
    }
    if (axis_given)
        CHECK((!result.used_rotation_axis || std::fabs(*result.used_rotation_axis * Coord(-1, 0, 0)) < 0.5f));
    else {
        REQUIRE(result.used_rotation_axis.has_value());
        CHECK(*result.used_rotation_axis * Coord(-1, 0, 0) > 0.99f);
    }

    reader.Close();
    std::filesystem::remove(copy);
    REQUIRE(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL) == 0);
}
