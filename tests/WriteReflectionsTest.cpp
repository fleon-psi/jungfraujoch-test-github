// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <cstring>
#include <limits>

#include <gemmi/mtz.hpp>
#include <gemmi/read_cif.hpp>
#include <gemmi/numb.hpp>

#include "../common/DiffractionExperiment.h"
#include "../image_analysis/WriteReflections.h"
#include "../image_analysis/IntegrationOutcome.h"
#include "../image_analysis/scale_merge/Merge.h"
#include "../image_analysis/scale_merge/TwinningAnalysis.h"
#include <cmath>
#include "SyntheticMergedReflections.h"

// An MTZ file's bytes, as WriteUnmergedMtz streams them, read back.
gemmi::Mtz ReadMtzBytes(const std::string &bytes) {
    gemmi::Mtz mtz;
    gemmi::MemoryStream stream(bytes.data(), bytes.size());
    mtz.read_stream(stream, true);
    return mtz;
}

namespace {
    // The wavelength CCP4's mtzlib substitutes when the data columns belong to dataset 0, which it
    // takes for the reserved HKL_base: Cu K-alpha, and the wrong edge for anything reading f'/f''
    // out of the file.
    constexpr double CU_KALPHA_A = 1.54187;

    constexpr UnitCell TETRAGONAL_CELL{47.0f, 47.0f, 63.0f, 90.0f, 90.0f, 90.0f};

    DiffractionExperiment TestExperiment() {
        DiffractionExperiment x;
        x.IncidentEnergy_keV(12.7f);         // ~0.976 A, nowhere near the Cu K-alpha default
        x.SpaceGroupNumber(96);              // P 43 21 2
        x.SetUnitCell(TETRAGONAL_CELL);
        return x;
    }
}

TEST_CASE("Merged MTZ: the data dataset is id 1 and carries the wavelength", "[write_reflections][portable]") {
    jfjoch_test::SyntheticMergeParams params;
    params.true_space_group = "P 43 21 2";
    params.twin_supergroup = "P 43 21 2";
    params.d_min_A = 5.0;
    const auto reflections = jfjoch_test::GenerateSyntheticMerged(params);
    REQUIRE(!reflections.empty());

    const auto experiment = TestExperiment();
    const auto path = (std::filesystem::temp_directory_path() / "rugnux_merged_wavelength.mtz").string();
    WriteMtzReflections(reflections, TETRAGONAL_CELL, experiment, OutputProvenance{}, path);
    const gemmi::Mtz mtz = gemmi::read_mtz_file(path);
    std::filesystem::remove(path);

    // HKL_base at id 0, the data at id 1. A data dataset written at id 0 occupies the id MTZ
    // reserves for the base, and mtzlib then reports CU_KALPHA_A instead of the real wavelength.
    REQUIRE(mtz.datasets.size() == 2);
    CHECK(mtz.datasets[0].id == 0);
    CHECK(mtz.datasets[0].dataset_name == "HKL_base");
    CHECK(mtz.datasets[1].id == 1);
    CHECK(mtz.datasets[1].wavelength == Catch::Approx(experiment.GetWavelength_A()).epsilon(1e-5));
    CHECK(mtz.datasets[1].wavelength != Catch::Approx(CU_KALPHA_A).epsilon(1e-3));

    // The wavelength is read off the dataset the data columns belong to, so they have to be on the
    // data dataset and not on the base.
    for (const char *label : {"IMEAN", "SIGIMEAN", "N", "F", "SIGF", "FreeR_flag"}) {
        const gemmi::Mtz::Column *col = mtz.column_with_label(label);
        REQUIRE(col != nullptr);
        CHECK(col->dataset_id == 1);
    }

    // N is the number of observations merged into IMEAN, an integer column as dials.merge writes it.
    const gemmi::Mtz::Column *n_col = mtz.column_with_label("N");
    CHECK(n_col->type == 'I');
    for (size_t i = 0; i < reflections.size(); i++)
        CHECK(mtz.data[i * mtz.columns.size() + n_col->idx] == static_cast<float>(reflections[i].n_obs));
    CHECK(reflections.front().n_obs == std::max(2, params.multiplicity));

    // Cell and space group travel in the same header.
    CHECK(mtz.spacegroup != nullptr);
    CHECK(mtz.spacegroup->number == 96);
    CHECK(mtz.cell.a == Catch::Approx(TETRAGONAL_CELL.a).epsilon(1e-5));
    CHECK(mtz.cell.c == Catch::Approx(TETRAGONAL_CELL.c).epsilon(1e-5));
    CHECK(mtz.cell.gamma == Catch::Approx(90.0).epsilon(1e-5));
    CHECK(mtz.datasets[1].cell.a == Catch::Approx(TETRAGONAL_CELL.a).epsilon(1e-5));

    CHECK(mtz.nreflections == static_cast<int>(reflections.size()));
}

TEST_CASE("Unmerged MTZ: LP is Lorentz-polarization, QE the sensor efficiency, FLIGHT the flight path",
          "[write_reflections][portable]") {
    // The whole point of the split: LP must mean what XDS and DIALS mean by it, and the raw count
    // sum must still be recoverable from the file alone, as I / LP * QE * FLIGHT.
    auto experiment = TestExperiment();
    experiment.Goniometer(GoniometerAxis("omega", 0.0f, 0.1f, Coord(-1, 0, 0), {}));

    IntegrationOutcome outcome;
    const float raw[3] = {1000.0f, 250.0f, 40.0f};
    const float lp[3]  = {1.75f, 2.50f, 0.90f};    // Lorentz x polarization, and nothing else
    const float qe[3]  = {0.9375f, 0.8125f, 1.0f};    // 1.0 = the sensor said nothing to correct
    const float fl[3]  = {1.0125f, 1.0400f, 1.0f};    // >= 1: an oblique reflection crossed more air
    for (int i = 0; i < 3; ++i) {
        Reflection r{};
        r.h = 4 + i; r.k = 2; r.l = 6;
        r.image_number = static_cast<float>(i);
        r.d = 5.0f + i;
        r.I = raw[i];                                 // the writer is what applies the factor
        r.sigma = std::sqrt(raw[i]);
        r.prescaling_corr = lp[i];
        r.qe_corr = qe[i];
        r.flight_corr = fl[i];
        r.partiality = 1.0f;
        r.predicted_x = 100.0f + i; r.predicted_y = 200.0f + i;
        r.observed_x = NAN; r.observed_y = NAN;
        outcome.reflections.push_back(r);
    }

    const auto path = (std::filesystem::temp_directory_path() / "rugnux_unmerged_qe.mtz").string();
    WriteUnmergedMtzReflections({outcome}, TETRAGONAL_CELL, experiment, false, OutputProvenance{}, path);
    const gemmi::Mtz mtz = gemmi::read_mtz_file(path);
    std::filesystem::remove(path);

    const gemmi::Mtz::Column *c_I = mtz.column_with_label("I");
    const gemmi::Mtz::Column *c_lp = mtz.column_with_label("LP");
    const gemmi::Mtz::Column *c_qe = mtz.column_with_label("QE");
    const gemmi::Mtz::Column *c_fl = mtz.column_with_label("FLIGHT");
    REQUIRE(c_I != nullptr);
    REQUIRE(c_lp != nullptr);
    REQUIRE(c_qe != nullptr);          // DIALS writes this column even when there is nothing in it
    REQUIRE(c_fl != nullptr);
    REQUIRE(mtz.nreflections == 3);

    for (int i = 0; i < 3; ++i) {
        const float I = mtz.data[i * mtz.columns.size() + c_I->idx];
        const float LP = mtz.data[i * mtz.columns.size() + c_lp->idx];
        const float QE = mtz.data[i * mtz.columns.size() + c_qe->idx];
        const float FL = mtz.data[i * mtz.columns.size() + c_fl->idx];
        INFO("row " << i);
        // LP holds Lorentz x polarization alone: the sensor term was never inside it.
        CHECK(LP == Catch::Approx(lp[i]).epsilon(1e-5));
        // QE is a divisor normalised to 1 at normal incidence, so it never drops below 1.
        CHECK(QE == Catch::Approx(1.0f / qe[i]).epsilon(1e-5));
        CHECK(QE >= 1.0f);
        // FLIGHT is a divisor in the same convention, and runs the other way: the sensor favours an
        // oblique reflection, the medium attenuates it, so this one never rises above 1.
        CHECK(FL == Catch::Approx(1.0f / fl[i]).epsilon(1e-5));
        CHECK(FL <= 1.0f);
        // ... and the three together put the raw counts back.
        CHECK(I / LP * QE * FL == Catch::Approx(raw[i]).epsilon(1e-4));
        // The intensity itself is the fully corrected value - all three applied.
        CHECK(I == Catch::Approx(raw[i] * lp[i] * qe[i] * fl[i]).epsilon(1e-5));
    }
}

TEST_CASE("Unmerged MTZ: built on several workers, the same rows as on one", "[write_reflections][portable]") {
    // A sweep large enough that the sort, the event sums and the row fill are all split into
    // pieces, with events of several parts, events cut short by the sweep's ends, and parts that
    // share (h,k,l) and image_number - the tie the sort has to break the same way every time.
    auto experiment = TestExperiment();
    experiment.Goniometer(GoniometerAxis("omega", 0.0f, 0.1f, Coord(-1, 0, 0), {}));

    uint32_t seed = 12345;
    const auto next = [&seed] { seed = seed * 1664525u + 1013904223u; return (seed >> 8) / 16777216.0f; };

    std::vector<IntegrationOutcome> outcomes(200);
    for (int f = 0; f < 200; ++f) {
        for (int q = 0; q < 8000; ++q) {
            if ((f + q) % 7 >= 3)
                continue;   // each reflection is seen on three consecutive images out of seven
            Reflection r{};
            r.h = q % 20 - 10; r.k = (q / 20) % 20 - 10; r.l = q / 400 + 1;
            r.image_number = static_cast<float>(f);
            r.I = 1000.0f * next();
            r.sigma = 1.0f + 10.0f * next();
            r.bkg = next();
            r.var_bkg = next();
            r.prescaling_corr = 1.0f + next();
            r.partiality = 0.2f + 0.2f * next();
            r.predicted_x = 1000.0f * next(); r.predicted_y = 1000.0f * next();
            r.observed_x = NAN; r.observed_y = NAN;
            outcomes[f].reflections.push_back(r);
            if (q % 97 == 0) {
                r.I = 1000.0f * next();
                outcomes[f].reflections.push_back(r);
            }
        }
    }

    for (bool sum_partials : {true, false}) {
        INFO("sum_partials " << sum_partials);
        std::ostringstream serial, parallel;
        const auto serial_batches = WriteUnmergedMtz(outcomes, TETRAGONAL_CELL, experiment, sum_partials,
                                                     OutputProvenance{}, 1, nullptr, serial);
        const auto parallel_batches = WriteUnmergedMtz(outcomes, TETRAGONAL_CELL, experiment, sum_partials,
                                                       OutputProvenance{}, 8, nullptr, parallel);
        // The whole file, byte for byte - so the NaN of a missing value compares equal to itself.
        CHECK(parallel.str() == serial.str());
        // ... and written a few rows at a time, the same file again.
        std::ostringstream windowed;
        WriteUnmergedMtz(outcomes, TETRAGONAL_CELL, experiment, sum_partials, OutputProvenance{}, 8, nullptr, windowed,
                         4096);
        CHECK(windowed.str() == serial.str());
        const std::string bytes = serial.str();
        const gemmi::Mtz mtz = ReadMtzBytes(bytes);
        REQUIRE(mtz.nreflections > 100000);
        REQUIRE(parallel_batches.size() == serial_batches.size());
        CHECK(parallel_batches.front().number == serial_batches.front().number);
        CHECK(parallel_batches.back().number == serial_batches.back().number);
        CHECK(mtz.batches.size() == serial_batches.size());
    }
}

TEST_CASE("SHELX .hkl of unmerged fulls: fixed 3I4,2F8.2, scaled to fit, 0 0 0 terminator",
          "[write_reflections][portable]") {
    // Two fulls of the same reflection and a Friedel mate: written as measured, nothing averaged. The
    // largest |I| or sigma is put at 9999.00; an unusable full (sigma not positive) is left out.
    const std::vector<ScaledFull> fulls{
            {1, 2, 3, 200000.0f, 2000.0f},
            {-1, -2, -3, 100000.0f, 1200.0f},
            {1, 2, 3, -50.0f, 20.0f},
            {4, 5, 6, 10.0f, 0.0f},
    };
    const auto path = (std::filesystem::temp_directory_path() / "jfjoch_scaled_fulls_test.hkl").string();
    WriteShelxHklReflections(fulls, path, 2);

    std::vector<std::string> lines;
    {
        // Closed before the remove: Windows refuses to delete a file that is still open.
        std::ifstream in(path);
        for (std::string line; std::getline(in, line);)
            lines.push_back(line);
    }
    std::filesystem::remove(path);

    REQUIRE(lines.size() == 4);
    for (const auto &line : lines)
        CHECK(line.size() == 28);
    CHECK(lines[0] == "   1   2   3 9999.00   99.99");
    CHECK(lines[1] == "  -1  -2  -3 4999.50   59.99");
    CHECK(lines[2] == "   1   2   3   -2.50    1.00");
    CHECK(lines[3] == "   0   0   0    0.00    0.00");
}

TEST_CASE("CrystFEL point group: Laue class or point group, with the setting's axes", "[write_reflections][portable]") {
    const auto pg = [](const char *sg, bool merge_friedel) {
        return CrystfelPointGroup(*gemmi::find_spacegroup_by_name(sg), merge_friedel);
    };
    CHECK(pg("P 43 21 2", true) == "4/mmm");
    CHECK(pg("P 43 21 2", false) == "422");
    CHECK(pg("P 1", true) == "-1");
    CHECK(pg("P 21 21 21", true) == "mmm");
    CHECK(pg("P 1 21 1", true) == "2/m_uab");
    CHECK(pg("C 1 2 1", false) == "2_uab");
    CHECK(pg("P 1 1 21", false) == "2_uac");
    CHECK(pg("P 31 2 1", true) == "-3m1_H");
    CHECK(pg("P 31 2 1", false) == "321_H");
    CHECK(pg("P 31 1 2", false) == "312_H");
    CHECK(pg("P 3", true) == "-3_H");
    CHECK(pg("R 3 2:H", false) == "321_H");
    CHECK(pg("R 3 2:R", false) == "32_R");
    CHECK(pg("P 65 2 2", true) == "6/mmm");
    CHECK(pg("P -4 m 2", false) == "-4m2");
    CHECK(pg("P 2 m m", false) == "mm2_uaa");
    CHECK(pg("I 2 3", true) == "m-3");
}

TEST_CASE("CrystFEL reflection lists: the merge and its two frame-whole halves", "[write_reflections][portable]") {
    MergedReflection both{.h = 1, .k = 2, .l = 3, .I = 1234.5f, .sigma = 12.25f, .d = 3.0f, .n_obs = 7};
    both.I_split[0] = 1200.0f; both.sigma_split[0] = 17.0f; both.n_split[0] = 4;
    both.I_split[1] = 1270.0f; both.sigma_split[1] = 18.0f; both.n_split[1] = 3;
    MergedReflection one{.h = -4, .k = 0, .l = 10, .I = -5.0f, .sigma = 2.0f, .d = 2.0f, .n_obs = 1};
    one.I_split[1] = -5.0f; one.sigma_split[1] = 2.0f; one.n_split[1] = 1;

    DiffractionExperiment experiment;
    experiment.SetSpaceGroup(*gemmi::find_spacegroup_by_name("P 43 21 2"));
    const auto path = (std::filesystem::temp_directory_path() / "rugnux_crystfel_test.hkl").string();
    WriteCrystfelReflections({both, one}, experiment, path);

    const auto read = [](const std::string &p) {
        std::vector<std::string> lines;
        {
            std::ifstream in(p);
            for (std::string line; std::getline(in, line);)
                lines.push_back(line);
        }
        std::filesystem::remove(p);
        return lines;
    };
    const auto full = read(path), half1 = read(path + "1"), half2 = read(path + "2");

    REQUIRE(full.size() == 6);
    CHECK(full[0] == "CrystFEL reflection list version 2.0");
    CHECK(full[1] == "Symmetry: 4/mmm");
    CHECK(full[2] == "   h    k    l          I    phase   sigma(I)   nmeas");
    CHECK(full[3] == "   1    2    3    1234.50        -      12.25       7");
    CHECK(full[4] == "  -4    0   10      -5.00        -       2.00       1");
    CHECK(full[5] == "End of reflections");
    // A half that did not measure a reflection leaves it out.
    REQUIRE(half1.size() == 5);
    CHECK(half1[3] == "   1    2    3    1200.00        -      17.00       4");
    REQUIRE(half2.size() == 6);
    CHECK(half2[3] == "   1    2    3    1270.00        -      18.00       3");
    CHECK(half2[4] == "  -4    0   10      -5.00        -       2.00       1");
}

TEST_CASE("CC* from CC1/2", "[write_reflections][portable]") {
    CHECK(CCStar(1.0) == Catch::Approx(1.0));
    CHECK(CCStar(0.5) == Catch::Approx(std::sqrt(2.0 / 3.0)));
    CHECK(std::isnan(CCStar(0.0)));
    CHECK(std::isnan(CCStar(-0.1)));
    CHECK(std::isnan(CCStar(NAN)));
}

TEST_CASE("Merged mmCIF: PDBx keys, merging R-factors and provenance",
          "[write_reflections][portable]") {
    jfjoch_test::SyntheticMergeParams params;
    params.true_space_group = "P 43 21 2";
    params.twin_supergroup = "P 43 21 2";
    params.d_min_A = 5.0;
    const auto reflections = jfjoch_test::GenerateSyntheticMerged(params);
    REQUIRE(!reflections.empty());

    auto experiment = TestExperiment();
    experiment.SampleTemperature_K(100.0f);

    MergeStatistics statistics;
    MergeStatisticsShell shell;
    shell.d_min = 5.0f; shell.d_max = 30.0f;
    shell.total_observations = 400; shell.unique_reflections = 100; shell.possible_unique_reflections = 110;
    shell.mean_i_over_sigma = 10.0;
    shell.cc_half = 0.98;
    shell.r_merge = 0.05; shell.r_meas = 0.06; shell.r_pim = 0.03;
    statistics.shells = {shell};
    statistics.overall = shell;

    OutputProvenance provenance;
    provenance.collection_date = "2026-07-13T13:48:52.413Z";
    provenance.command_line = "rugnux -o 'my run' /data/x_master.h5";
    provenance.input_file = "/data/x_master.h5";
    provenance.input_identity = "1234 bytes, modified 2026-07-13T14:00:00.000Z";

    const auto path = (std::filesystem::temp_directory_path() / "rugnux_merged_test.cif").string();
    WriteMmcifReflections(reflections, TETRAGONAL_CELL, experiment, statistics, ErrorModelReport{},
                          TwinningAnalysisResult{}, provenance, path, 2);
    gemmi::cif::Document doc = gemmi::read_cif_gz(path);
    std::filesystem::remove(path);

    REQUIRE(doc.blocks.size() == 1);
    gemmi::cif::Block &merged = doc.blocks[0];
    CHECK(merged.name == "sample");
    CHECK(*merged.find_value("_reflns.pdbx_ordinal") == "1");
    CHECK(*merged.find_value("_reflns.pdbx_diffrn_id") == "1");
    CHECK(*merged.find_value("_reflns.pdbx_Rmerge_I_obs") == "0.0500");
    CHECK(*merged.find_value("_reflns.pdbx_Rpim_I_all") == "0.0300");
    CHECK(gemmi::cif::as_number(*merged.find_value("_reflns.pdbx_CC_star"))
          == Catch::Approx(std::sqrt(2 * 0.98 / 1.98)).margin(1e-4));
    CHECK(*merged.find_value("_diffrn.ambient_temp") == "100.0");
    CHECK(*merged.find_value("_diffrn_detector.pdbx_collection_date") == "2026-07-13");
    // Provenance: the command line survives its own quotes, as a text field.
    CHECK(gemmi::cif::as_string(*merged.find_value("_jfjoch_provenance.command_line"))
          == provenance.command_line);
    CHECK(gemmi::cif::as_string(*merged.find_value("_jfjoch_provenance.input_file")) == provenance.input_file);
    CHECK(gemmi::cif::as_string(*merged.find_value("_jfjoch_provenance.input_identity"))
          == provenance.input_identity);

    gemmi::cif::Table software = merged.find("_software.", {"pdbx_ordinal", "classification"});
    REQUIRE(software.length() == 2);
    CHECK(gemmi::cif::as_string(software[0][1]) == "data reduction");
    CHECK(gemmi::cif::as_string(software[1][1]) == "data scaling");

    gemmi::cif::Table shells = merged.find("_reflns_shell.", {"pdbx_ordinal", "Rmerge_I_obs",
                                                                     "pdbx_Rpim_I_all", "pdbx_CC_star"});
    REQUIRE(shells.length() == 1);
    CHECK(shells[0][1] == "0.0500");
    CHECK(shells[0][2] == "0.0300");

}

TEST_CASE("Merged mmCIF: software rows point at their citations, Jungfraujoch only when it collected",
          "[write_reflections][portable]") {
    jfjoch_test::SyntheticMergeParams params;
    params.true_space_group = "P 43 21 2";
    params.twin_supergroup = "P 43 21 2";
    params.d_min_A = 5.0;
    const auto reflections = jfjoch_test::GenerateSyntheticMerged(params);

    const auto read_back = [&](const OutputProvenance &provenance) {
        const auto path = (std::filesystem::temp_directory_path() / "rugnux_citation_test.cif").string();
        WriteMmcifReflections(reflections, TETRAGONAL_CELL, TestExperiment(), MergeStatistics{}, ErrorModelReport{},
                              TwinningAnalysisResult{}, provenance, path, 1);
        gemmi::cif::Document doc = gemmi::read_cif_gz(path);
        std::filesystem::remove(path);
        return doc;
    };

    // Not collected by Jungfraujoch: the two Rugnux rows and the Rugnux paper alone.
    gemmi::cif::Document doc = read_back(OutputProvenance{});
    gemmi::cif::Block &block = doc.blocks.at(0);
    gemmi::cif::Table software = block.find("_software.", {"name", "citation_id"});
    REQUIRE(software.length() == 2);
    CHECK(software[0][1] == "rugnux");
    CHECK(software[1][1] == "rugnux");
    gemmi::cif::Table citation = block.find("_citation.", {"id", "journal_abbrev", "year", "pdbx_database_id_DOI"});
    REQUIRE(citation.length() == 1);
    CHECK(citation[0][0] == "rugnux");
    CHECK(citation[0][1] == "bioRxiv");
    CHECK(citation[0][2] == "2026");
    CHECK(citation[0][3] == "10.64898/2026.10.24.761522");
    gemmi::cif::Table authors = block.find("_citation_author.", {"citation_id", "name", "ordinal"});
    REQUIRE(authors.length() == 2);
    CHECK(gemmi::cif::as_string(authors[0][1]) == "Leonarski, F.");
    CHECK(authors[1][2] == "2");

    // Collected by Jungfraujoch: a data-collection row with its release, citing its own paper.
    OutputProvenance provenance;
    provenance.jfjoch_release = "1.0.0-rc.181";
    gemmi::cif::Document jfjoch_doc = read_back(provenance);
    gemmi::cif::Block &jfjoch_block = jfjoch_doc.blocks.at(0);
    gemmi::cif::Table jfjoch_software = jfjoch_block.find("_software.", {"name", "version", "classification",
                                                                         "citation_id"});
    REQUIRE(jfjoch_software.length() == 3);
    CHECK(jfjoch_software[2][0] == "Jungfraujoch");
    CHECK(jfjoch_software[2][1] == "1.0.0-rc.181");
    CHECK(gemmi::cif::as_string(jfjoch_software[2][2]) == "data collection");
    CHECK(jfjoch_software[2][3] == "jungfraujoch");
    gemmi::cif::Table jfjoch_citation = jfjoch_block.find("_citation.", {"id", "pdbx_database_id_DOI"});
    REQUIRE(jfjoch_citation.length() == 2);
    CHECK(jfjoch_citation[1][0] == "jungfraujoch");
    CHECK(jfjoch_citation[1][1] == "10.1107/S1600577522010268");
}

TEST_CASE("MTZ history: command line and input, in records of at most 80 characters",
          "[write_reflections][portable]") {
    jfjoch_test::SyntheticMergeParams params;
    params.true_space_group = "P 43 21 2";
    params.twin_supergroup = "P 43 21 2";
    params.d_min_A = 5.0;
    const auto reflections = jfjoch_test::GenerateSyntheticMerged(params);

    OutputProvenance provenance;
    // A space falls exactly on the first record's last character, which a reader would strip.
    provenance.command_line = "rugnux -o out " + std::string(56, 'x') + " " + std::string(150, 'x') + "_master.h5";
    provenance.input_file = "/data/" + std::string(150, 'x') + "_master.h5";
    provenance.input_identity = "1234 bytes, modified 2026-07-13T14:00:00.000Z";

    const auto path = (std::filesystem::temp_directory_path() / "rugnux_history.mtz").string();
    WriteMtzReflections(reflections, TETRAGONAL_CELL, TestExperiment(), provenance, path);
    const gemmi::Mtz mtz = gemmi::read_mtz_file(path);
    std::filesystem::remove(path);

    REQUIRE(!mtz.history.empty());
    CHECK(mtz.history.front().rfind("From Rugnux ", 0) == 0);
    std::string joined;
    for (const auto &line : mtz.history) {
        CHECK(line.size() <= 80);
        joined += line;
    }
    // Each value is all there, run on over records that start with '+'.
    std::string command;
    for (size_t i = 0; i < mtz.history.size(); ++i)
        if (mtz.history[i].rfind("Command: ", 0) == 0) {
            command = mtz.history[i].substr(9);
            for (size_t j = i + 1; j < mtz.history.size() && mtz.history[j].rfind("+", 0) == 0; ++j)
                command += mtz.history[j].substr(1);
        }
    CHECK(command == provenance.command_line);
    CHECK(joined.find("Input file: " + provenance.input_identity) != std::string::npos);
    CHECK(mtz.history.size() <= 30);
}

TEST_CASE("Unmerged MTZ: on stills, only the crystals on the run's cell", "[write_reflections][portable]") {
    // A still indexed with its c axis doubled names other reflections by the same indices, so its rows
    // would be read as the wrong reflections; it is left out, the crystal on the run's cell is written.
    const auto experiment = TestExperiment();   // no goniometer: stills
    std::vector<IntegrationOutcome> outcomes(2);
    outcomes[0].latt = CrystalLattice(TETRAGONAL_CELL);
    outcomes[1].latt = CrystalLattice(UnitCell{47.0f, 47.0f, 126.0f, 90.0f, 90.0f, 90.0f});
    for (int f = 0; f < 2; ++f)
        for (int16_t l = 1; l <= 5; ++l)
            outcomes[f].stills.push_back(StillReflection{.h = 1, .k = 2, .l = l, .image_number = static_cast<float>(f),
                                                         .I = 100.0f, .sigma = 10.0f, .corr = 2.0f,
                                                         .partiality = 1.0f});
    std::ostringstream out;
    WriteUnmergedMtz(outcomes, TETRAGONAL_CELL, experiment, false, OutputProvenance{}, 1, nullptr, out);
    const gemmi::Mtz mtz = ReadMtzBytes(out.str());
    CHECK(StillsUnmergedMtzRows(outcomes, TETRAGONAL_CELL, experiment, 1) == 5);
    const gemmi::Mtz::Column *batch = mtz.column_with_label("BATCH");
    REQUIRE(batch != nullptr);
    CHECK(batch->size() == 5);
    for (const float b : *batch)
        CHECK(b == 1.0f);
    // The stills column set: one correction, CORR, which I was multiplied by; no positions.
    const gemmi::Mtz::Column *corr = mtz.column_with_label("CORR");
    REQUIRE(corr != nullptr);
    CHECK(mtz.column_with_label("LP") == nullptr);
    CHECK(mtz.column_with_label("XDET") == nullptr);
    for (const float c : *corr)
        CHECK(c == 2.0f);
    for (const float i : *mtz.column_with_label("I"))
        CHECK(i == 200.0f);
}

TEST_CASE("Unmerged MTZ: stills written window by window, the rows of the whole table sorted in memory",
          "[write_reflections][portable]") {
    // A C-centred run (its centring absences are integrated but not written) with one crystal off the cell,
    // written in windows of one row up to all of them, against the table made the plain way: every row in
    // memory, sorted by H K L M/ISYM BATCH with gemmi's own stable sort.
    const UnitCell cell{60.0f, 40.0f, 50.0f, 90.0f, 105.0f, 90.0f};
    DiffractionExperiment experiment;
    experiment.IncidentEnergy_keV(12.7f);
    experiment.SpaceGroupNumber(5);   // C 1 2 1
    experiment.SetUnitCell(cell);

    uint32_t seed = 777;
    const auto next = [&seed] { seed = seed * 1664525u + 1013904223u; return (seed >> 8) / 16777216.0f; };
    std::vector<IntegrationOutcome> outcomes(300);
    for (size_t f = 0; f < outcomes.size(); ++f) {
        outcomes[f].latt = CrystalLattice(f == 17 ? UnitCell{60.0f, 40.0f, 100.0f, 90.0f, 105.0f, 90.0f} : cell);
        if (f % 50 == 3)
            continue;   // a frame that indexed nothing
        for (int q = 0; q < 400; ++q)
            outcomes[f].stills.push_back(StillReflection{
                    .h = static_cast<int16_t>(next() * 21 - 10), .k = static_cast<int16_t>(next() * 21 - 10),
                    .l = static_cast<int16_t>(next() * 21 - 10), .image_number = static_cast<float>(f),
                    .I = 1000.0f * next() - 100.0f, .sigma = 1.0f + 10.0f * next(), .corr = 0.5f + next(),
                    .partiality = next()});
    }

    gemmi::Mtz reference;
    reference.add_dataset("HKL_base");
    for (const char *label : {"H", "K", "L", "M/ISYM", "BATCH", "I", "SIGI", "FRACTIONCALC", "ROT", "CORR", "FLAG"})
        reference.add_column(label, 'R', 0, -1, false);
    gemmi::UnmergedHklMover mover(&experiment.GetSpaceGroupOrP1());
    for (size_t f = 0; f < outcomes.size(); ++f) {
        if (f == 17)
            continue;
        for (const auto &r : outcomes[f].stills) {
            if ((r.h + r.k) % 2 != 0 || (r.h == 0 && r.k == 0 && r.l == 0))
                continue;   // C centring, and the origin
            std::array<int, 3> hkl{r.h, r.k, r.l};
            const int isym = mover.move_to_asu(hkl);
            reference.data.insert(reference.data.end(),
                                  {static_cast<float>(hkl[0]), static_cast<float>(hkl[1]), static_cast<float>(hkl[2]),
                                   static_cast<float>(isym), static_cast<float>(f + 1), r.I * r.corr, r.sigma * r.corr,
                                   r.partiality, 0.0f, r.corr, 0.0f});
        }
    }
    reference.nreflections = static_cast<int>(reference.data.size() / reference.columns.size());
    reference.sort(5);
    REQUIRE(reference.nreflections > 50000);
    CHECK(StillsUnmergedMtzRows(outcomes, cell, experiment, 4) == static_cast<size_t>(reference.nreflections));

    for (const size_t window_bytes : {size_t{1}, size_t{4096}, size_t{1} << 20, UNMERGED_MTZ_WINDOW_BYTES}) {
        INFO("window_bytes " << window_bytes);
        std::ostringstream out;
        const auto batches = WriteUnmergedMtz(outcomes, cell, experiment, true, OutputProvenance{}, 4, nullptr, out,
                                              window_bytes);
        const gemmi::Mtz mtz = ReadMtzBytes(out.str());
        REQUIRE(mtz.nreflections == reference.nreflections);
        CHECK(mtz.data == reference.data);
        CHECK(mtz.sort_order == std::array<int, 5>{1, 2, 3, 4, 5});
        // A batch for every frame from the first to the last with a row, the unindexed ones among them.
        CHECK(batches.size() == outcomes.size());
        CHECK(batches.front().number == 1);
        CHECK(batches.back().number == static_cast<int>(outcomes.size()));
    }
}

TEST_CASE("Unmerged MTZ: a stills run's window", "[write_reflections][portable]") {
    // In memory: a sixteenth of the file's rows (11 floats each), at least the fixed window; in files: the plan's.
    CHECK(StillsUnmergedMtzWindow(1000, ObservationSpill{}) == UNMERGED_MTZ_WINDOW_BYTES);
    CHECK(StillsUnmergedMtzWindow(MTZ_MAX_ROWS, ObservationSpill{}) == MTZ_MAX_ROWS * 44 / 16);
    CHECK(StillsUnmergedMtzWindow(MTZ_MAX_ROWS, ObservationSpill{"/tmp", size_t{2} << 30}) == size_t{2} << 30);
}

TEST_CASE("Unmerged MTZ: past the rows an MTZ file can count, refused naming the count", "[write_reflections][portable]") {
    // The header counts rows in a 32-bit integer: one more than that is refused, with the count and where the
    // observations are instead, never written cut short or wrapped.
    CHECK(MTZ_MAX_ROWS == static_cast<size_t>(std::numeric_limits<int32_t>::max()));
    const size_t rows = MTZ_MAX_ROWS + 1;
    const std::string refusal = UnmergedMtzRefusal(rows);
    CHECK(refusal.find("2147483648") != std::string::npos);
    CHECK(refusal.find("2147483647") != std::string::npos);
    CHECK(refusal.find("_process.h5") != std::string::npos);
    CHECK(refusal.find("_crystfel.hkl") != std::string::npos);
}

TEST_CASE("Observations MTZ: streamed row by row, the file gemmi writes of the same rows", "[write_reflections][portable]") {
    // Three frames: two indexed (3 and 2 observations), one with no lattice; the verdicts of the second frame
    // missing (a frame changed after its merge) mark its rows as having none.
    const auto experiment = TestExperiment();
    std::vector<IntegrationOutcome> outcomes(3);
    for (int f : {0, 2})
        outcomes[f].latt = CrystalLattice(TETRAGONAL_CELL);
    for (int j = 0; j < 3; ++j)
        outcomes[0].stills.push_back(StillReflection{.h = static_cast<int16_t>(1 + j), .k = 2, .l = 3, .d = 3.0f + j,
                                                     .I = 100.0f, .sigma = 10.0f});
    outcomes[1].stills.push_back(StillReflection{.h = 4, .k = 4, .l = 4, .I = 1.0f, .sigma = 1.0f});
    for (int j = 0; j < 2; ++j)
        outcomes[2].stills.push_back(StillReflection{.h = -1, .k = static_cast<int16_t>(j), .l = 5, .d = 2.0f, .I = 50.0f,
                                                     .sigma = 5.0f});
    ObservationVerdicts verdicts;
    verdicts.first = {0, 3, 4, 4};
    verdicts.v = ObservationArray<ObservationVerdict>(4, ObservationSpill{});
    for (size_t i = 0; i < 4; ++i)
        verdicts.v[i] = {.flags = i == 1 ? uint32_t(OBS_OUTLIER) : 0u, .sigma = 2.0f};

    std::ostringstream out;
    WriteObservationMtz(outcomes, verdicts, 2.5, std::nullopt, TETRAGONAL_CELL, experiment, out);
    const gemmi::Mtz mtz = ReadMtzBytes(out.str());
    REQUIRE(mtz.nreflections == 5);
    const auto *flags = mtz.column_with_label("FLAGS");
    const auto *frame = mtz.column_with_label("IMG");
    REQUIRE(flags != nullptr);
    REQUIRE(frame != nullptr);
    CHECK((*frame)[0] == 0.0f);
    CHECK((*frame)[4] == 2.0f);
    CHECK((*flags)[0] == 0.0f);
    CHECK((*flags)[1] == static_cast<float>(OBS_OUTLIER));
    CHECK((*flags)[3] == 2048.0f + 4096.0f);   // no verdict, and past the written 2.5 A

    std::string again;
    mtz.write_to_string(again);
    CHECK(again == out.str());
}

TEST_CASE("Unmerged MTZ: the merge's scaled fulls replace the summed events, those it did not keep left out",
          "[write_reflections][portable]") {
    auto experiment = TestExperiment();
    experiment.Goniometer(GoniometerAxis("omega", 0.0f, 0.1f, Coord(-1, 0, 0), {}));

    // (1,2,3) crosses twice, on frames 10-12 and 100-102; (2,3,4) once, on frames 50-51
    std::vector<IntegrationOutcome> outcomes(110);
    const auto add = [&](int frame, int h, int k, int l) {
        Reflection r{};
        r.h = h; r.k = k; r.l = l;
        r.image_number = static_cast<float>(frame);
        r.I = 100.0f;
        r.sigma = 10.0f;
        r.prescaling_corr = 1.0f;
        r.partiality = 0.4f;
        r.observed_x = NAN; r.observed_y = NAN;
        outcomes[frame].reflections.push_back(r);
    };
    for (int f : {10, 11, 12, 100, 101, 102})
        add(f, 1, 2, 3);
    for (int f : {50, 51})
        add(f, 2, 3, 4);

    const auto read_back = [&](const std::vector<ScaledFull> *fulls) {
        std::ostringstream out;
        WriteUnmergedMtz(outcomes, TETRAGONAL_CELL, experiment, true, OutputProvenance{}, 2, fulls, out);
        return ReadMtzBytes(out.str());
    };
    const gemmi::Mtz unscaled = read_back(nullptr);
    REQUIRE(unscaled.nreflections == 3);

    // the merge kept the first crossing of (1,2,3) and that of (2,3,4), and rejected the second crossing
    const std::vector<ScaledFull> fulls{{1, 2, 3, 5000.0f, 50.0f, 11.0f}, {2, 3, 4, 7000.0f, 70.0f, 50.0f}};
    const gemmi::Mtz scaled = read_back(&fulls);
    const auto column = [&](const char *label) {
        const gemmi::Mtz::Column *c = scaled.column_with_label(label);
        REQUIRE(c != nullptr);
        return std::vector<float>(c->begin(), c->end());
    };
    REQUIRE(column("I").size() == 2);
    std::vector<std::pair<float, float>> rows;
    for (size_t i = 0; i < 2; ++i)
        rows.emplace_back(column("I")[i], column("SIGI")[i]);
    std::sort(rows.begin(), rows.end());
    CHECK(rows[0] == std::pair<float, float>(5000.0f, 50.0f));
    CHECK(rows[1] == std::pair<float, float>(7000.0f, 70.0f));
    for (float batch : column("BATCH"))
        CHECK(batch < 60.0f);   // not the second crossing, at batch 102
}

TEST_CASE("Unmerged MTZ: one row for each of the merge's fulls, at the batch it took its scale from",
          "[write_reflections][portable]") {
    auto experiment = TestExperiment();
    experiment.Goniometer(GoniometerAxis("omega", 0.0f, 0.1f, Coord(-1, 0, 0), {}));   // events bridge 2 frames

    std::vector<IntegrationOutcome> outcomes(80);
    const auto add = [&](int frame, int h, int k, int l, float partiality) {
        Reflection r{};
        r.h = h; r.k = k; r.l = l;
        r.image_number = static_cast<float>(frame);
        r.I = 100.0f;
        r.sigma = 10.0f;
        r.prescaling_corr = 1.0f;
        r.partiality = partiality;
        r.observed_x = NAN; r.observed_y = NAN;
        outcomes[frame].reflections.push_back(r);
    };
    // (1,2,3) on frames 10, 12, 14: one event as summed here, two fulls of the merge, which left frame 12 out
    for (int f : {10, 12, 14})
        add(f, 1, 2, 3, 0.4f);
    // (2,3,4) on frame 30 alone, short of the captured fraction as summed here, a full of the merge on its own
    // partiality
    add(30, 2, 3, 4, 0.3f);
    // (3,4,5) crosses on frames 40-41 and again on 44, three frames on: the merge kept the first and rejected the
    // second, which lies close enough to the first that the two could be taken for one
    for (int f : {40, 41})
        add(f, 3, 4, 5, 0.5f);
    add(44, 3, 4, 5, 0.9f);

    const std::vector<ScaledFull> fulls{{1, 2, 3, 1000.0f, 10.0f, 10.0f}, {1, 2, 3, 1400.0f, 14.0f, 14.0f},
                                        {2, 3, 4, 3000.0f, 30.0f, 30.0f}, {3, 4, 5, 4100.0f, 41.0f, 41.0f}};
    std::ostringstream out;
    WriteUnmergedMtz(outcomes, TETRAGONAL_CELL, experiment, true, OutputProvenance{}, 2, &fulls, out);
    const gemmi::Mtz mtz = ReadMtzBytes(out.str());
    REQUIRE(mtz.nreflections == 4);
    const auto column = [&](const char *label) {
        const gemmi::Mtz::Column *c = mtz.column_with_label(label);
        REQUIRE(c != nullptr);
        return std::vector<float>(c->begin(), c->end());
    };
    std::vector<std::array<float, 3>> rows;
    for (size_t i = 0; i < 4; ++i)
        rows.push_back({column("I")[i], column("SIGI")[i], column("BATCH")[i]});
    std::sort(rows.begin(), rows.end());
    // each full once, with its own intensity and sigma, at the batch of its peak partial
    CHECK(rows[0] == std::array<float, 3>{1000.0f, 10.0f, 11.0f});
    CHECK(rows[1] == std::array<float, 3>{1400.0f, 14.0f, 15.0f});
    CHECK(rows[2] == std::array<float, 3>{3000.0f, 30.0f, 31.0f});
    CHECK(rows[3] == std::array<float, 3>{4100.0f, 41.0f, 42.0f});
}
