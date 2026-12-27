# SPDX-FileCopyrightText: 2023 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

# OpenAPI model
FILE(GLOB MODEL_SOURCES CONFIGURE_DEPENDS gen/model/*.cpp)
ADD_LIBRARY(JFJochAPI STATIC ${MODEL_SOURCES})
TARGET_INCLUDE_DIRECTORIES(JFJochAPI PUBLIC gen/model)
TARGET_PRECOMPILE_HEADERS(JFJochAPI PRIVATE <nlohmann/json.hpp>)   # nearly all of what a model file parses

# The module placement between the OpenAPI model and common/ - for the broker and the portable programs.
ADD_LIBRARY(JFJochAPIConvert STATIC ModulePlacementConvert.cpp ModulePlacementConvert.h)
TARGET_LINK_LIBRARIES(JFJochAPIConvert JFJochAPI JFJochCommon)

# The broker service pulls in the receiver/detector stack. A portable build (viewer or rugnux)
# needs JFJochAPI (the shared OpenAPI model, above) but none of this machinery.
IF (NOT JFJOCH_PORTABLE_ONLY)
    # Jungfraujoch Broker (abstract from HTTP service)
    ADD_LIBRARY(JFJochBroker STATIC
            JFJochStateMachine.cpp JFJochStateMachine.h
            JFJochServices.cpp JFJochServices.h
            JFJochBrokerParser.cpp JFJochBrokerParser.h
            OpenAPIConvert.h OpenAPIConvert.cpp
            BearerTokens.h BearerTokens.cpp)

    TARGET_LINK_LIBRARIES(JFJochBroker JFJochReceiver JFJochDetector JFJochCommon JFJochAPI JFJochAPIConvert JFJochPreview)

    ADD_EXECUTABLE(jfjoch_broker jfjoch_broker.cpp JFJochBrokerHttp.cpp JFJochBrokerHttp.h)

    TARGET_LINK_LIBRARIES(jfjoch_broker JFJochBroker httplib::httplib ${CMAKE_DL_LIBS})
    TARGET_INCLUDE_DIRECTORIES(jfjoch_broker PUBLIC gen/api)
    # Where it finds the libraries of detector_control/SLSDetectorLoader.cpp
    SET_TARGET_PROPERTIES(jfjoch_broker PROPERTIES BUILD_RPATH "$ORIGIN/../detector_control"
            INSTALL_RPATH "$ORIGIN/../lib/jfjoch-${JFJOCH_VERSION}")
    INSTALL(TARGETS jfjoch_broker RUNTIME COMPONENT jfjoch)
ENDIF()
