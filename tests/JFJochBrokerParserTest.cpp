// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>
#include "../broker/JFJochBrokerParser.h"

static org::openapitools::server::model::Detector JungfrauDetectorJSON(const nlohmann::json &extra = nlohmann::json::object()) {
    nlohmann::json j = {
        {"description", "JF"},
        {"type", "JUNGFRAU"},
        {"standard_geometry", {{"nmodules", 4}, {"modules_in_row", 2}}}
    };
    j.update(extra);
    org::openapitools::server::model::Detector d = j;
    d.validate();
    return d;
}

TEST_CASE("JFJochBrokerParser_MasterModule_Default") {
    DetectorSetup setup = ParseDetectorSetup(JungfrauDetectorJSON());
    REQUIRE(setup.GetModulesNum() == 4);
    REQUIRE(setup.GetMasterModule() == 0);
}

TEST_CASE("JFJochBrokerParser_MasterModule") {
    DetectorSetup setup = ParseDetectorSetup(JungfrauDetectorJSON({{"master_module", 2}}));
    REQUIRE(setup.GetMasterModule() == 2);
    REQUIRE(setup.IsModuleSync());
}

TEST_CASE("JFJochBrokerParser_MasterModule_OutOfRange") {
    REQUIRE_THROWS(ParseDetectorSetup(JungfrauDetectorJSON({{"master_module", 4}})));
    REQUIRE_THROWS(JungfrauDetectorJSON({{"master_module", -1}}));
}

TEST_CASE("JFJochBrokerParser_SLSDetectorVersion") {
    REQUIRE(ParseDetectorSetup(JungfrauDetectorJSON()).GetSLSDetectorVersion() == 9);
    REQUIRE(ParseDetectorSetup(JungfrauDetectorJSON({{"sls_detector_version", 8}})).GetSLSDetectorVersion() == 8);
    REQUIRE(ParseDetectorSetup(JungfrauDetectorJSON({{"sls_detector_version", 9}})).GetSLSDetectorVersion() == 9);
    REQUIRE_THROWS(JungfrauDetectorJSON({{"sls_detector_version", 10}}));
    REQUIRE_THROWS(DetJF4M().SLSDetectorVersion(7));
}

TEST_CASE("JFJochBrokerParser_HttpListenAddress") {
    HttpListenAddress port_only = ParseHttpListenAddress("5233");
    REQUIRE(port_only.address == "0.0.0.0");
    REQUIRE(port_only.port == 5233);

    HttpListenAddress with_address = ParseHttpListenAddress("127.0.0.1:5234");
    REQUIRE(with_address.address == "127.0.0.1");
    REQUIRE(with_address.port == 5234);
}
