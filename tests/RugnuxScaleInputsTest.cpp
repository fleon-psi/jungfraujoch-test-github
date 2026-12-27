// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include "../common/DiffractionExperiment.h"
#include "../rugnux/ResultReport.h"
#include "../rugnux/StillsLiveMerge.h"

namespace {
    const UnitCell orthorhombic_uc{.a = 40.0f, .b = 60.0f, .c = 90.0f, .alpha = 90.0f, .beta = 90.0f, .gamma = 90.0f};

    ScaleInput Still(const std::string &file, const UnitCell &cell, int space_group = 19) {
        return ScaleInput{file, false, cell, space_group};
    }
}

TEST_CASE("ScaleInputsRefusal_OneCrystal", "[RugnuxScale]") {
    const IndexingSettings settings;
    // The same cell, and the same lattice on permuted axes (the merge relabels those onto the first's).
    const UnitCell permuted{.a = 60.0f, .b = 90.0f, .c = 40.0f, .alpha = 90.0f, .beta = 90.0f, .gamma = 90.0f};
    const UnitCell refined{.a = 40.05f, .b = 59.95f, .c = 90.1f, .alpha = 90.0f, .beta = 90.0f, .gamma = 90.0f};
    CHECK(ScaleInputsRefusal({Still("a", orthorhombic_uc), Still("b", refined), Still("c", permuted)}, false, false,
                             settings).empty());
}

TEST_CASE("ScaleInputsRefusal_CellsDisagree", "[RugnuxScale]") {
    const IndexingSettings settings;
    const UnitCell other{.a = 45.0f, .b = 60.0f, .c = 90.0f, .alpha = 90.0f, .beta = 90.0f, .gamma = 90.0f};
    // An axis doubled: a lattice that contains the first, but is not it.
    const UnitCell doubled{.a = 80.0f, .b = 60.0f, .c = 90.0f, .alpha = 90.0f, .beta = 90.0f, .gamma = 90.0f};
    const auto refusal = ScaleInputsRefusal({Still("a", orthorhombic_uc), Still("b", other)}, false, false, settings);
    CHECK(refusal.find("not one lattice") != std::string::npos);
    CHECK(refusal.find("a=40.000 b=60.000 c=90.000") != std::string::npos);
    CHECK(refusal.find("a=45.000 b=60.000 c=90.000") != std::string::npos);
    CHECK(refusal.find("-C") != std::string::npos);
    CHECK(!ScaleInputsRefusal({Still("a", orthorhombic_uc), Still("b", doubled)}, false, false, settings).empty());
    // A cell given on the command line is what they are merged in.
    CHECK(ScaleInputsRefusal({Still("a", orthorhombic_uc), Still("b", other)}, true, false, settings).empty());
    // A file without a cell, unless one is given.
    ScaleInput no_cell{"b", false, std::nullopt, 19};
    CHECK(ScaleInputsRefusal({Still("a", orthorhombic_uc), no_cell}, false, false, settings).find("no unit cell")
          != std::string::npos);
    CHECK(ScaleInputsRefusal({Still("a", orthorhombic_uc), no_cell}, true, false, settings).empty());
}

TEST_CASE("ScaleInputsRefusal_SpaceGroupsDisagree", "[RugnuxScale]") {
    const IndexingSettings settings;
    const auto refusal = ScaleInputsRefusal({Still("a", orthorhombic_uc, 19), Still("b", orthorhombic_uc, 16)},
                                            false, false, settings);
    CHECK(refusal.find("space group 19") != std::string::npos);
    CHECK(refusal.find("-S") != std::string::npos);
    CHECK(ScaleInputsRefusal({Still("a", orthorhombic_uc, 19), Still("b", orthorhombic_uc, 16)}, false, true,
                             settings).empty());
}

TEST_CASE("ScaleInputsRefusal_Rotation", "[RugnuxScale]") {
    const IndexingSettings settings;
    const ScaleInput sweep{"r", true, orthorhombic_uc, 19};
    // Stills and a rotation sweep: refused, whatever is given.
    const auto mixed = ScaleInputsRefusal({Still("a", orthorhombic_uc), sweep}, true, true, settings);
    CHECK(mixed.find("r is a rotation sweep and a is stills") != std::string::npos);
    // Several sweeps: refused, pointing to --mode mx.
    const auto sweeps = ScaleInputsRefusal({sweep, sweep}, false, false, settings);
    CHECK(sweeps.find("--mode mx") != std::string::npos);
}

TEST_CASE("AppendScaleInput_FramesStayDistinct", "[RugnuxScale]") {
    std::vector<IntegrationOutcome> all(3);
    all[1].reflections.push_back(Reflection{.image_number = 1.0f});
    std::vector<IntegrationOutcome> more(2);
    more[0].reflections.push_back(Reflection{.image_number = 0.0f});
    more[1].reflections.push_back(Reflection{.image_number = 1.0f});
    AppendScaleInput(all, std::move(more));
    REQUIRE(all.size() == 5);
    CHECK(all[1].reflections[0].image_number == 1.0f);
    CHECK(all[3].reflections[0].image_number == 3.0f);
    CHECK(all[4].reflections[0].image_number == 4.0f);
}

TEST_CASE("ScaleInputs_Report", "[RugnuxScale]") {
    DiffractionExperiment x(DetJF(1));
    ProcessResult result;
    result.images_processed = 300;
    result.scale_inputs = {{"run1_process.h5", 100, 90, 85}, {"run2_process.h5", 200, 150, 140}};
    const std::string text = RenderResultReport("p", "run1_process.h5", x, result);
    CHECK(text.find("\nINPUT_01= 100 90 85 5 run1_process.h5\n") != std::string::npos);
    CHECK(text.find("\nINPUT_02= 200 150 140 10 run2_process.h5\n") != std::string::npos);
    // One file: no rows.
    result.scale_inputs.clear();
    CHECK(RenderResultReport("p", "in.h5", x, result).find("INPUT_01") == std::string::npos);
}
