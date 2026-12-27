// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>

#include <gemmi/mtz.hpp>
#include <gemmi/mmread_gz.hpp>
#include <gemmi/calculate.hpp>  // count_atom_sites
#include <nlohmann/json.hpp>

#include "../common/Definitions.h"
#include "../common/DiffractionExperiment.h"
#include "../common/GitInfo.h"
#include "../common/Logger.h"
#include "../image_analysis/WriteReflections.h"
#include "../image_analysis/structure_refinement/DensityBlobs.h"
#include "../frame_serialize/CBORStream2Serializer.h"
#include "../frame_serialize/CBORStream2Deserializer.h"
#include "../frame_serialize/tinycbor/cbor.h"
#include "../writer/WriteModel.h"
#include "../writer/WriteRugnuxFiles.h"
#include "../writer/RugnuxResultBlocks.h"
#include "../rugnux/ResultReport.h"
#include "../rugnux/RugnuxOutputFiles.h"
#include "SyntheticMergedReflections.h"

namespace {
    constexpr UnitCell TEST_CELL{47.0f, 47.0f, 63.0f, 90.0f, 90.0f, 90.0f};

    std::string ReadFile(const std::string &path) {
        std::ifstream f(path, std::ios::binary);
        return {std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>()};
    }

    std::vector<std::string> Labels(const gemmi::Mtz &mtz) {
        std::vector<std::string> v;
        for (const auto &c : mtz.columns)
            v.push_back(c.label);
        return v;
    }

    // A small model with what a placed model carries: two chains, a ligand, a water, an alternate
    // conformation, an anisotropic atom, an insertion code and a charge.
    gemmi::Structure TestModel() {
        gemmi::Structure st;
        st.name = "test";
        st.cell = TEST_CELL;
        st.spacegroup_hm = "P 43 21 2";
        gemmi::Model &m = st.models.emplace_back(1);
        double x = 1.0;
        auto add_atom = [&x](gemmi::Residue &r, const std::string &name, const char *el, char altloc = 0) {
            gemmi::Atom &a = r.atoms.emplace_back();
            a.name = name;
            a.element = gemmi::Element(el);
            a.altloc = altloc;
            a.pos = gemmi::Position(x, 2.0 * x + 0.123, 3.0 * x - 0.456);
            a.b_iso = 15.0f + static_cast<float>(x);
            a.occ = altloc ? 0.5f : 1.0f;
            x += 1.37;
            return &a;
        };
        for (const std::string chain : {"A", "B"}) {
            gemmi::Chain &ch = m.chains.emplace_back(chain);
            for (int i = 1; i <= 3; i++) {
                gemmi::Residue &r = ch.residues.emplace_back(gemmi::ResidueId{gemmi::SeqId(i, i == 3 ? 'A' : ' '), {}, "ALA"});
                r.het_flag = 'A';
                add_atom(r, "N", "N");
                add_atom(r, "CA", "C");
                add_atom(r, "C", "C");
                add_atom(r, "O", "O");
                add_atom(r, "CB", "C", 'A');
                add_atom(r, "CB", "C", 'B');
            }
        }
        gemmi::Residue &zn = m.chains[0].residues.emplace_back(gemmi::ResidueId{gemmi::SeqId(101, ' '), {}, "ZN"});
        zn.het_flag = 'H';
        gemmi::Atom *a = add_atom(zn, "ZN", "Zn");
        a->charge = 2;
        a->aniso = {0.2f, 0.25f, 0.3f, 0.01f, -0.02f, 0.03f};
        gemmi::Residue &w = m.chains[1].residues.emplace_back(gemmi::ResidueId{gemmi::SeqId(201, ' '), {}, "HOH"});
        w.het_flag = 'H';
        add_atom(w, "O", "O");
        st.setup_cell_images();
        return st;
    }

    // What jfjoch_writer adds to a file rugnux writes: Jungfraujoch beside Rugnux as the software that made it.
    MtzTable WithJungfraujoch(MtzTable table) {
        if (table.history.empty())
            table.history.push_back("From Rugnux " + jfjoch_version());
        table.history.insert(table.history.begin() + 1, "From Jungfraujoch " + jfjoch_version() + ", data collection");
        return table;
    }

    gemmi::Structure WithJungfraujoch(gemmi::Structure st, gemmi::SoftwareItem::Classification rugnux_role) {
        st.meta.software.push_back({.name = "Rugnux", .version = jfjoch_version(), .classification = rugnux_role});
        st.meta.software.push_back({.name = "Jungfraujoch", .version = jfjoch_version(),
                                    .classification = gemmi::SoftwareItem::DataCollection});
        return st;
    }
}

TEST_CASE("RugnuxResultFiles: rugnux's outputs -> END blocks -> CBOR -> writer, byte for byte", "[rugnux_result_files]") {
    Logger logger("RugnuxResultFiles");
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "rugnux_result_files_test";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    const std::string original = (dir / "rugnux").string();
    const std::string written = (dir / "writer").string();

    // About the size of a standard-crystal run (~25k reflections), with an anomalous split.
    jfjoch_test::SyntheticMergeParams params;
    params.true_space_group = "P 43 21 2";
    params.twin_supergroup = "P 43 21 2";
    params.d_min_A = 2.25;
    auto reflections = jfjoch_test::GenerateSyntheticMerged(params);
    for (size_t i = 0; i < reflections.size(); i++) {
        auto &r = reflections[i];
        r.I_plus = r.I * 1.01f; r.sigma_plus = r.sigma * 1.4f;
        r.F_plus = std::sqrt(std::max(r.I, 1.0f)); r.sigmaF_plus = 0.1f;
        if (i % 7 != 0) {
            r.I_minus = r.I * 0.99f; r.sigma_minus = r.sigma * 1.4f;
            r.F_minus = std::sqrt(std::max(r.I, 1.0f)); r.sigmaF_minus = 0.12f;
        }
        r.rfree_flag = (i % 20 == 0);
    }
    DiffractionExperiment experiment;
    experiment.IncidentEnergy_keV(12.7f);
    experiment.SpaceGroupNumber(96);
    experiment.SetUnitCell(TEST_CELL);
    OutputProvenance provenance;
    provenance.command_line = "rugnux -N 8 input_master.h5";
    provenance.input_file = "/some/where/input_master.h5";
    // The files as rugnux writes them from its outputs (RugnuxOutputFiles.cpp), and the same outputs as the
    // broker puts them in the END message (JFJochReceiverRugnuxRotation::AddToEndMessage).
    EndMessage end{};
    end.max_image_number = 100;
    end.merged = MergedMtzTable(reflections, TEST_CELL, experiment, provenance);
    WriteMtz(WithJungfraujoch(*end.merged), original + ".mtz");

    // Map coefficients as model validation lays them out (ModelMaps::coefficients).
    MtzTable maps;
    maps.unit_cell = TEST_CELL;
    maps.space_group_name = "P 43 21 2";
    maps.datasets = {{"HKL_base", "HKL_base", "HKL_base", 0.0f},
                     {"model_validation", "model_validation", "model_validation", experiment.GetWavelength_A()}};
    for (const auto &[label, type] : std::vector<std::pair<const char *, char>>{
             {"H", 'H'}, {"K", 'H'}, {"L", 'H'}, {"FP", 'F'}, {"FC", 'F'}, {"PHIC", 'P'}, {"FWT", 'F'},
             {"PHWT", 'P'}, {"DELFWT", 'F'}, {"PHDELWT", 'P'}, {"FOM", 'W'}, {"FREE", 'I'}})
        maps.columns.push_back({label, type, type == 'H' ? 0 : 1, {}});
    for (size_t i = 0; i < reflections.size(); i++) {
        const float phi = static_cast<float>((i * 37) % 360);
        const float row[] = {static_cast<float>(reflections[i].h), static_cast<float>(reflections[i].k),
                             static_cast<float>(reflections[i].l), reflections[i].F, reflections[i].F * 0.9f, phi,
                             reflections[i].F * 1.1f, phi, reflections[i].F * 0.1f, phi, 0.8f,
                             reflections[i].rfree_flag ? 0.0f : 1.0f};
        for (size_t c = 0; c < maps.columns.size(); c++)
            maps.columns[c].values.push_back(row[c]);
    }
    WriteMtz(WithJungfraujoch(maps), original + "_maps.mtz");
    end.map_coefficients = maps;

    WritePlacedModel(WithJungfraujoch(TestModel(), gemmi::SoftwareItem::Phasing), TEST_CELL,
                     experiment.GetSpaceGroupOrP1(), original, logger);
    end.placed_model = PlacedModelFromStructure(TestModel(), TEST_CELL, experiment.GetSpaceGroupOrP1().xhm());
    REQUIRE(end.merged->columns.size() == 19);   // with the anomalous columns and the three N
    CHECK(end.merged->columns[0].values.size() == reflections.size());
    CHECK(end.placed_model->atom_name.size() == 2 * 3 * 6 + 2);

    std::vector<uint8_t> buffer(MESSAGE_SIZE_FOR_START_END);
    CBORStream2Serializer serializer(buffer.data(), buffer.size());
    REQUIRE_NOTHROW(serializer.SerializeSequenceEnd(end));
    std::cout << "END message with " << reflections.size() << " merged reflections, as many map coefficients and "
              << end.placed_model->atom_name.size() << " atoms: " << serializer.GetBufferSize() << " bytes" << std::endl;
    auto deserialized = CBORStream2Deserialize(buffer.data(), serializer.GetBufferSize());
    REQUIRE(deserialized);
    REQUIRE(deserialized->end_message);
    const EndMessage &out = *deserialized->end_message;
    REQUIRE(out.merged);
    REQUIRE(out.map_coefficients);
    REQUIRE(out.placed_model);
    CHECK(out.merged->history == end.merged->history);
    CHECK(out.placed_model->x == end.placed_model->x);

    WriteRugnuxResultFiles(out, written, false, logger);

    CHECK(ReadFile(written + ".mtz") == ReadFile(original + ".mtz"));
    CHECK(ReadFile(written + "_maps.mtz") == ReadFile(original + "_maps.mtz"));
    CHECK(ReadFile(written + "_model.cif") == ReadFile(original + "_model.cif"));
    CHECK(ReadFile(written + "_model.pdb") == ReadFile(original + "_model.pdb"));

    const gemmi::Mtz mtz = gemmi::read_mtz_file(written + ".mtz");
    CHECK(Labels(mtz) == std::vector<std::string>{"H", "K", "L", "IMEAN", "SIGIMEAN", "N", "I(+)", "SIGI(+)", "I(-)",
                                                  "SIGI(-)", "N(+)", "N(-)", "F", "SIGF", "F(+)", "SIGF(+)", "F(-)",
                                                  "SIGF(-)", "FreeR_flag"});
    CHECK(mtz.nreflections == static_cast<int>(reflections.size()));
    CHECK(mtz.datasets.back().wavelength == Catch::Approx(experiment.GetWavelength_A()).epsilon(1e-5));
    const gemmi::Mtz maps_mtz = gemmi::read_mtz_file(written + "_maps.mtz");
    CHECK(Labels(maps_mtz) == std::vector<std::string>{"H", "K", "L", "FP", "FC", "PHIC", "FWT", "PHWT", "DELFWT",
                                                       "PHDELWT", "FOM", "FREE"});
    CHECK(maps_mtz.get_column_with_label("K")[5] == maps.columns[1].values[5]);
    CHECK(maps_mtz.get_column_with_label("PHWT")[5] == maps.columns[7].values[5]);
    CHECK(mtz.history.at(1) == "From Jungfraujoch " + jfjoch_version() + ", data collection");
    const gemmi::Structure st = gemmi::read_structure_gz(written + "_model.cif");
    CHECK(gemmi::count_atom_sites(st) == 2 * 3 * 6 + 2);
    REQUIRE(st.meta.software.size() == 2);
    CHECK(st.meta.software[0].name == "Rugnux");
    CHECK(st.meta.software[1].name == "Jungfraujoch");

    std::filesystem::remove_all(dir);
}

TEST_CASE("RugnuxResultFiles: an existing file is kept when overwrite is off", "[rugnux_result_files]") {
    Logger logger("RugnuxResultFiles");
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "rugnux_result_files_overwrite";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    const std::string prefix = (dir / "run").string();

    EndMessage end{};
    DiffractionExperiment experiment;
    experiment.SpaceGroupNumber(96);
    end.merged = MergedMtzTable({MergedReflection{.h = 1, .k = 2, .l = 3, .I = 10, .sigma = 1, .F = 3, .sigmaF = 0.2}},
                                TEST_CELL, experiment, OutputProvenance{});

    { std::ofstream f(prefix + ".mtz"); f << "keep"; }
    WriteRugnuxResultFiles(end, prefix, false, logger);
    CHECK(ReadFile(prefix + ".mtz") == "keep");
    CHECK(!std::filesystem::exists(prefix + ".mtz.tmp"));

    WriteRugnuxResultFiles(end, prefix, true, logger);
    const gemmi::Mtz mtz = gemmi::read_mtz_file(prefix + ".mtz");
    CHECK(mtz.nreflections == 1);
    CHECK(Labels(mtz) == std::vector<std::string>{"H", "K", "L", "IMEAN", "SIGIMEAN", "N", "F", "SIGF", "FreeR_flag"});

    std::filesystem::remove_all(dir);
}

TEST_CASE("RugnuxResultFiles: an MTZ table that describes no file is refused", "[rugnux_result_files]") {
    const std::string path = (std::filesystem::temp_directory_path() / "rugnux_result_files_refused.mtz").string();
    DiffractionExperiment experiment;
    experiment.SpaceGroupNumber(96);
    const MtzTable good = MergedMtzTable({MergedReflection{.h = 1, .k = 2, .l = 3, .I = 10, .sigma = 1, .F = 3,
                                                           .sigmaF = 0.2}},
                                         TEST_CELL, experiment, OutputProvenance{});
    REQUIRE_NOTHROW(WriteMtz(good, path));

    MtzTable short_column = good;
    short_column.columns.back().values.clear();
    CHECK_THROWS(WriteMtz(short_column, path));

    MtzTable no_dataset = good;
    no_dataset.columns.back().dataset_id = 2;
    CHECK_THROWS(WriteMtz(no_dataset, path));

    MtzTable unknown_group = good;
    unknown_group.space_group_name = "not a group";
    CHECK_THROWS(WriteMtz(unknown_group, path));

    MtzTable bad_batch = good;
    bad_batch.batches.push_back({1, "Rugnux", std::vector<int32_t>(28, 0), std::vector<float>(156, 0.0f), {}});
    CHECK_THROWS(WriteMtz(bad_batch, path));

    std::filesystem::remove(path);
}

TEST_CASE("RugnuxResultFiles: a placed model block that describes no model is refused", "[rugnux_result_files]") {
    Logger logger("RugnuxResultFiles");
    const PlacedModelMessage good = PlacedModelFromStructure(TestModel(), TEST_CELL, "P 43 21 2");
    REQUIRE_NOTHROW(PlacedModelStructure(good));

    PlacedModelMessage short_field = good;
    short_field.b_iso.pop_back();
    CHECK_THROWS(PlacedModelStructure(short_field));

    PlacedModelMessage bad_aniso = good;
    bad_aniso.aniso.resize(5);
    CHECK_THROWS(PlacedModelStructure(bad_aniso));

    // The writer reports it and goes on: no file, no crash.
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "rugnux_result_files_bad_model";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    const std::string prefix = (dir / "run").string();
    EndMessage end{};
    end.placed_model = short_field;
    REQUIRE_NOTHROW(WriteRugnuxResultFiles(end, prefix, false, logger));
    end.placed_model = good;
    end.placed_model->space_group_name = "not a group";
    REQUIRE_NOTHROW(WriteRugnuxResultFiles(end, prefix, false, logger));
    CHECK(!std::filesystem::exists(prefix + "_model.cif"));
    std::filesystem::remove_all(dir);
}

TEST_CASE("RugnuxResultFiles: the input model's metadata reaches _model.cif through the END block", "[rugnux_result_files]") {
    Logger logger("RugnuxResultFiles");
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "rugnux_result_files_metadata";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    const std::string original = (dir / "rugnux").string();
    const std::string written = (dir / "writer").string();

    // A predicted model of a standard test protein (myoglobin), with entities, sequence references, authors and
    // software, as a model given to rugnux carries them.
    const gemmi::Structure st = gemmi::read_structure_gz("../../tools/battery/models/AF-P68082-F1-model_v6.cif");
    const gemmi::SpaceGroup &p1 = *gemmi::find_spacegroup_by_name("P 1");
    WritePlacedModel(WithJungfraujoch(st, gemmi::SoftwareItem::Phasing), TEST_CELL, p1, original, logger);

    EndMessage end{};
    end.placed_model = PlacedModelFromStructure(st, TEST_CELL, p1.xhm());
    std::vector<uint8_t> buffer(MESSAGE_SIZE_FOR_START_END);
    CBORStream2Serializer serializer(buffer.data(), buffer.size());
    REQUIRE_NOTHROW(serializer.SerializeSequenceEnd(end));
    auto deserialized = CBORStream2Deserialize(buffer.data(), serializer.GetBufferSize());
    REQUIRE(deserialized);
    REQUIRE(deserialized->end_message);
    WriteRugnuxResultFiles(*deserialized->end_message, written, false, logger);

    const std::string cif = ReadFile(written + "_model.cif");
    CHECK(cif == ReadFile(original + "_model.cif"));
    // What the broker serves at /rugnux/model.cif, but for the two software rows jfjoch_writer adds.
    CHECK(cif == PlacedModelMmcif(WithJungfraujoch(st, gemmi::SoftwareItem::Phasing), TEST_CELL, p1));
    for (const char *category : {"_audit_author.", "_entity_poly_seq.", "_struct_ref.", "_software.", "_struct_conf."})
        CHECK(cif.find(category) != std::string::npos);
    CHECK(ReadFile(written + "_model.pdb") == ReadFile(original + "_model.pdb"));
    const gemmi::Structure back = gemmi::read_structure_gz(written + "_model.cif");
    CHECK(gemmi::count_atom_sites(back) == gemmi::count_atom_sites(st));
    CHECK(back.entities.size() == st.entities.size());

    std::filesystem::remove_all(dir);
}

TEST_CASE("RugnuxResultFiles: the refinement's model, maps and blobs reach the writer through the END block",
          "[rugnux_result_files]") {
    Logger logger("RugnuxResultFiles");
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "rugnux_result_files_refined";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    const std::string original = (dir / "rugnux").string();
    const std::string written = (dir / "writer").string();
    const gemmi::SpaceGroup &sg = *gemmi::find_spacegroup_by_name("P 43 21 2");

    // As rugnux writes them (RugnuxOutputFiles.cpp): WritePlacedModel at <prefix>_refined, the maps' MTZ, and
    // the blobs' JSON.
    WritePlacedModel(WithJungfraujoch(TestModel(), gemmi::SoftwareItem::Refinement), TEST_CELL, sg,
                     original + "_refined", logger);
    MtzTable maps;
    maps.unit_cell = TEST_CELL;
    maps.space_group_name = sg.xhm();
    maps.datasets = {{"HKL_base", "HKL_base", "HKL_base", 0.0f}, {"refined", "refined", "refined", 1.0f}};
    for (const auto &[label, type] : std::vector<std::pair<const char *, char>>{
             {"H", 'H'}, {"K", 'H'}, {"L", 'H'}, {"FWT", 'F'}, {"PHWT", 'P'}, {"DELFWT", 'F'}, {"PHDELWT", 'P'}})
        maps.columns.push_back({label, type, type == 'H' ? 0 : 1, {}});
    for (int i = 1; i <= 30; i++) {
        const float row[] = {static_cast<float>(i % 5), static_cast<float>(i % 7), static_cast<float>(i),
                             10.0f + i, static_cast<float>((i * 37) % 360), 0.5f * i, static_cast<float>(i)};
        for (size_t c = 0; c < maps.columns.size(); c++)
            maps.columns[c].values.push_back(row[c]);
    }
    WriteMtz(WithJungfraujoch(maps), original + "_refined_maps.mtz");
    std::vector<DensityBlob> blobs(2);
    blobs[0] = {.kind = DensityBlob::Kind::Ligand, .centroid = {12.25, -3.5, 40.125}, .peak_sigma = 7.3,
                .volume = 41.2, .score = 160.4, .nearest_atom_distance = 3.1, .nearest_atom = "OG1 THR A42",
                .polar_contacts = 2, .metal_contacts = 0, .anomalous_sigma = 0.0};
    blobs[1] = {.kind = DensityBlob::Kind::Water, .centroid = {1.0 / 3.0, 2.0, 3.0}, .peak_sigma = 4.4,
                .volume = 2.5, .score = 9.1, .nearest_atom_distance = 2.8, .nearest_atom = "O HOH A101",
                .polar_contacts = 3, .metal_contacts = 1, .anomalous_sigma = 1.25};
    { std::ofstream f(original + "_blobs.json"); f << DensityBlobsJson(DensityBlobsToMessage(blobs)); }

    // As the broker puts them in the END message (JFJochReceiverRugnuxRotation::AddToEndMessage).
    EndMessage end{};
    end.refined_model = PlacedModelFromStructure(TestModel(), TEST_CELL, sg.xhm());
    end.refined_map_coefficients = maps;
    end.blobs = DensityBlobsToMessage(blobs);
    std::vector<uint8_t> buffer(16 * 1024 * 1024);
    CBORStream2Serializer serializer(buffer.data(), buffer.size());
    REQUIRE_NOTHROW(serializer.SerializeSequenceEnd(end));
    auto deserialized = CBORStream2Deserialize(buffer.data(), serializer.GetBufferSize());
    REQUIRE(deserialized);
    REQUIRE(deserialized->end_message);
    const EndMessage &out = *deserialized->end_message;
    REQUIRE(out.refined_model);
    REQUIRE(out.refined_map_coefficients);
    REQUIRE(out.blobs);
    CHECK(!out.placed_model);
    CHECK(out.refined_model->x == end.refined_model->x);
    CHECK(out.blobs->kind == std::vector<std::string>{"LIGAND", "WATER"});
    CHECK(out.blobs->x == end.blobs->x);
    CHECK(out.blobs->nearest_atom == end.blobs->nearest_atom);
    CHECK(out.blobs->metal_contacts == end.blobs->metal_contacts);
    CHECK(out.blobs->anomalous_sigma == end.blobs->anomalous_sigma);

    WriteRugnuxResultFiles(out, written, false, logger);
    CHECK(ReadFile(written + "_refined_model.cif") == ReadFile(original + "_refined_model.cif"));
    CHECK(ReadFile(written + "_refined_model.pdb") == ReadFile(original + "_refined_model.pdb"));
    CHECK(ReadFile(written + "_refined_maps.mtz") == ReadFile(original + "_refined_maps.mtz"));
    CHECK(ReadFile(written + "_blobs.json") == ReadFile(original + "_blobs.json"));
    CHECK(!std::filesystem::exists(written + "_model.cif"));
    CHECK(!std::filesystem::exists(written + "_blobs.json.tmp"));
    const auto json = nlohmann::json::parse(ReadFile(written + "_blobs.json"));
    REQUIRE(json["blobs"].size() == 2);
    CHECK(json["blobs"][0]["kind"] == "LIGAND");
    CHECK(json["blobs"][1]["centroid"][0].get<double>() == 1.0 / 3.0);

    // A blobs block whose fields disagree is reported, not written.
    DensityBlobsMessage bad = *end.blobs;
    bad.score.pop_back();
    CHECK_THROWS(DensityBlobsJson(bad));
    EndMessage bad_end{};
    bad_end.blobs = bad;
    REQUIRE_NOTHROW(WriteRugnuxResultFiles(bad_end, written + "_bad", false, logger));
    CHECK(!std::filesystem::exists(written + "_bad_blobs.json"));

    std::filesystem::remove_all(dir);
}

TEST_CASE("RugnuxResultFiles: the results report reaches the writer through the END block as rugnux writes it",
          "[rugnux_result_files]") {
    Logger logger("RugnuxResultFiles");
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "rugnux_result_files_report";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    const std::string original = (dir / "rugnux").string();
    const std::string written = (dir / "writer").string();

    DiffractionExperiment x(DetJF(1));
    x.ImagesPerTrigger(600);
    ProcessResult result;
    result.images_processed = 600;
    result.consensus_cell = TEST_CELL;
    result.space_group = *gemmi::find_spacegroup_by_name("P 43 21 2");

    // As rugnux writes it (WriteResultReport), and as the broker puts it in the END message
    // (JFJochReceiverRugnuxRotation): the text of the same document
    const ReportDocument doc = WriteResultReport(original, "in.h5", x, result, logger);
    EndMessage end{};
    end.report = RenderReportText(doc, false);
    std::vector<uint8_t> buffer(16 * 1024 * 1024);
    CBORStream2Serializer serializer(buffer.data(), buffer.size());
    REQUIRE_NOTHROW(serializer.SerializeSequenceEnd(end));
    auto deserialized = CBORStream2Deserialize(buffer.data(), serializer.GetBufferSize());
    REQUIRE(deserialized);
    REQUIRE(deserialized->end_message);
    REQUIRE(deserialized->end_message->report);
    WriteRugnuxResultFiles(*deserialized->end_message, written, false, logger);
    CHECK(ReadFile(written + "_report.txt") == ReadFile(original + "_report.txt"));
    CHECK(!std::filesystem::exists(written + "_report.txt.tmp"));
    CHECK(!std::filesystem::exists(written + ".mtz"));

    // A report is tens of kB, longer than a string of the stream used to be read back
    end.report = std::string(100000, 'r') + "\n";
    CBORStream2Serializer long_serializer(buffer.data(), buffer.size());
    REQUIRE_NOTHROW(long_serializer.SerializeSequenceEnd(end));
    deserialized = CBORStream2Deserialize(buffer.data(), long_serializer.GetBufferSize());
    REQUIRE(deserialized->end_message->report);
    CHECK(*deserialized->end_message->report == *end.report);

    // No report, no file
    EndMessage none{};
    WriteRugnuxResultFiles(none, written + "_none", false, logger);
    CHECK(!std::filesystem::exists(written + "_none_report.txt"));

    std::filesystem::remove_all(dir);
}

TEST_CASE("RugnuxResultFiles: a large model, large map coefficients and a long report reach the writer through the "
          "END block", "[rugnux_result_files]") {
    Logger logger("RugnuxResultFiles");
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "rugnux_result_files_large";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    const std::string original = (dir / "rugnux").string();
    const std::string written = (dir / "writer").string();
    const gemmi::SpaceGroup &p1 = *gemmi::find_spacegroup_by_name("P 1");

    // 40 chains of 6000 residues, each chain its own entity with its full sequence: 2.4 10^5 atoms and a metadata
    // block of megabytes, far past the 16 kB the CBOR string decoder once allowed.
    gemmi::Structure st;
    st.name = "large";
    st.cell = gemmi::UnitCell(300, 300, 300, 90, 90, 90);
    st.spacegroup_hm = "P 1";
    gemmi::Model &m = st.models.emplace_back(1);
    for (int c = 0; c < 40; c++) {
        const std::string chain(1, static_cast<char>(c < 26 ? 'A' + c : 'a' + c - 26));
        gemmi::Entity &e = st.entities.emplace_back(std::to_string(c + 1));
        e.entity_type = gemmi::EntityType::Polymer;
        e.polymer_type = gemmi::PolymerType::PeptideL;
        e.subchains = {chain};
        gemmi::Chain &ch = m.chains.emplace_back(chain);
        for (int r = 1; r <= 6000; r++) {
            // The first six residues spell the chain number, so that no two entities are the same
            const char *name = (r <= 6) ? (((c >> (r - 1)) & 1) ? "TRP" : "GLY")
                                        : (r % 3 == 0) ? "ALA" : (r % 3 == 1) ? "GLY" : "SER";
            e.full_sequence.emplace_back(name);
            gemmi::Residue &res = ch.residues.emplace_back(gemmi::ResidueId{gemmi::SeqId(r, ' '), {}, name});
            res.het_flag = 'A';
            res.subchain = chain;
            res.entity_id = e.name;
            res.label_seq = r;
            gemmi::Atom &a = res.atoms.emplace_back();
            a.name = "CA";
            a.element = gemmi::Element("C");
            a.pos = gemmi::Position(0.1 * r, 3.0 * c, 0.01 * r * c);
            a.b_iso = 20.0f + static_cast<float>(r % 17);
            a.occ = 1.0f;
        }
    }
    st.setup_cell_images();

    const UnitCell cell{300.0f, 300.0f, 300.0f, 90.0f, 90.0f, 90.0f};
    WritePlacedModel(WithJungfraujoch(st, gemmi::SoftwareItem::Phasing), cell, p1, original, logger);

    MtzTable maps;
    maps.unit_cell = cell;
    maps.space_group_name = p1.xhm();
    maps.datasets = {{"HKL_base", "HKL_base", "HKL_base", 0.0f}, {"m", "m", "m", 1.0f}};
    for (const auto &[label, type] : std::vector<std::pair<const char *, char>>{
             {"H", 'H'}, {"K", 'H'}, {"L", 'H'}, {"FWT", 'F'}, {"PHWT", 'P'}, {"DELFWT", 'F'}, {"PHDELWT", 'P'}})
        maps.columns.push_back({label, type, type == 'H' ? 0 : 1, {}});
    for (int i = 0; i < 1000000; i++) {
        const float row[] = {static_cast<float>(i % 100), static_cast<float>((i / 100) % 100),
                             static_cast<float>(i / 10000), 10.0f + static_cast<float>(i % 1000),
                             static_cast<float>((i * 37) % 360), 0.5f, static_cast<float>(i % 360)};
        for (size_t c = 0; c < maps.columns.size(); c++)
            maps.columns[c].values.push_back(row[c]);
    }
    WriteMtz(WithJungfraujoch(maps), original + "_maps.mtz");

    std::string report;
    for (int i = 0; i < 20000; i++)
        report += "Line " + std::to_string(i) + " of a long results report\n";

    EndMessage end{};
    end.placed_model = PlacedModelFromStructure(st, cell, p1.xhm());
    end.map_coefficients = maps;
    end.report = report;
    REQUIRE(end.placed_model->metadata_mmcif.size() > 3 * 1024 * 1024);

    std::vector<uint8_t> buffer(MESSAGE_SIZE_FOR_START_END);
    CBORStream2Serializer serializer(buffer.data(), buffer.size());
    REQUIRE_NOTHROW(serializer.SerializeSequenceEnd(end));
    std::cout << "END message with " << end.placed_model->x.size() << " atoms, a metadata block of "
              << end.placed_model->metadata_mmcif.size() << " bytes, " << maps.columns[0].values.size()
              << " map coefficients and a report of " << report.size() << " bytes: " << serializer.GetBufferSize()
              << " bytes" << std::endl;
    auto deserialized = CBORStream2Deserialize(buffer.data(), serializer.GetBufferSize());
    REQUIRE(deserialized);
    REQUIRE(deserialized->end_message);
    const EndMessage &out = *deserialized->end_message;
    REQUIRE(out.placed_model);
    REQUIRE(out.map_coefficients);
    CHECK(out.placed_model->metadata_mmcif == end.placed_model->metadata_mmcif);
    CHECK(out.placed_model->x == end.placed_model->x);
    CHECK(out.placed_model->chain == end.placed_model->chain);
    CHECK(out.map_coefficients->columns[6].values == maps.columns[6].values);
    CHECK(out.report == report);

    WriteRugnuxResultFiles(out, written, false, logger);
    CHECK(ReadFile(written + "_maps.mtz") == ReadFile(original + "_maps.mtz"));
    CHECK(ReadFile(written + "_report.txt") == report);
    const gemmi::Structure back = gemmi::read_structure_gz(written + "_model.cif");
    CHECK(gemmi::count_atom_sites(back) == gemmi::count_atom_sites(st));
    REQUIRE(back.entities.size() == 40);
    CHECK(back.entities[39].full_sequence.size() == 6000);

    std::filesystem::remove_all(dir);

}

TEST_CASE("RugnuxResultFiles: a long text sent uncompressed is still read", "[rugnux_result_files]") {
    // As a producer from before the texts were gzipped sends the report: a plain CBOR text string
    std::string report;
    for (int i = 0; i < 5000; i++)
        report += "Line " + std::to_string(i) + " of a results report\n";
    std::vector<uint8_t> buffer(2 * report.size() + 1024);
    CborEncoder encoder, map_encoder;
    cbor_encoder_init(&encoder, buffer.data(), buffer.size(), 0);
    REQUIRE(cbor_encode_tag(&encoder, CborSignatureTag) == CborNoError);
    REQUIRE(cbor_encoder_create_map(&encoder, &map_encoder, CborIndefiniteLength) == CborNoError);
    REQUIRE(cbor_encode_text_stringz(&map_encoder, "type") == CborNoError);
    REQUIRE(cbor_encode_text_stringz(&map_encoder, "end") == CborNoError);
    REQUIRE(cbor_encode_text_stringz(&map_encoder, "report") == CborNoError);
    REQUIRE(cbor_encode_text_string(&map_encoder, report.data(), report.size()) == CborNoError);
    REQUIRE(cbor_encoder_close_container(&encoder, &map_encoder) == CborNoError);

    auto deserialized = CBORStream2Deserialize(buffer.data(), cbor_encoder_get_buffer_size(&encoder, buffer.data()));
    REQUIRE(deserialized);
    REQUIRE(deserialized->end_message);
    CHECK(deserialized->end_message->report == report);
}
