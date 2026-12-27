# SPDX-FileCopyrightText: 2023 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFJochDetector STATIC
        SLSDetectorLoader.cpp SLSDetectorLoader.h
        DectrisSimplonClient.cpp
        DectrisSimplonClient.h
        ../include/base64/Base64.h
        DetectorWrapper.h
        DectrisDetectorWrapper.cpp
        DectrisDetectorWrapper.h)
TARGET_LINK_LIBRARIES(JFJochDetector JFJochCommon httplib::httplib ${CMAKE_DL_LIBS})

# libjfjoch_sls<major version>.so: one release of slsDetectorPackage and SLSDetectorWrapper compiled against
# it, loaded by SLSDetectorLoader. The sources of the client are compiled here, as the package's own CMake
# would define the same targets for every version: SOURCE_SUBDIR names a directory without CMakeLists.txt,
# which makes FetchContent only download it.
FUNCTION(JFJOCH_ADD_SLS_PLUGIN RELEASE SHA256)
    STRING(REGEX MATCH "^[0-9]+" _major ${RELEASE})
    SET(_plugin jfjoch_sls${_major})
    FetchContent_Declare(sls_detector_package_${_major}
            URL https://github.com/slsdetectorgroup/slsDetectorPackage/archive/refs/tags/${RELEASE}.tar.gz
            URL_HASH SHA256=${SHA256}
            SOURCE_SUBDIR LICENSES)
    FetchContent_MakeAvailable(sls_detector_package_${_major})
    SET(_src ${sls_detector_package_${_major}_SOURCE_DIR})

    # Without the command line and the receiver
    FILE(GLOB _client ${_src}/slsSupportLib/src/*.cpp ${_src}/slsSupportLib/src/*.c ${_src}/slsDetectorSoftware/src/*.cpp)
    LIST(FILTER _client EXCLUDE REGEX "/(CmdApp|CmdLineApp|ServerInterface|ServerSocket|UdpRxSocket)\\.cpp$")
    SET_SOURCE_FILES_PROPERTIES(${_client} PROPERTIES COMPILE_OPTIONS -w)

    ADD_LIBRARY(${_plugin} MODULE SLSDetectorPlugin.cpp SLSDetectorWrapper.cpp SLSDetectorWrapper.h ${_client})
    TARGET_INCLUDE_DIRECTORIES(${_plugin} SYSTEM PRIVATE
            ${_src}/slsSupportLib/include ${_src}/slsDetectorSoftware/include ${_src}/libs/rapidjson)
    TARGET_LINK_LIBRARIES(${_plugin} PRIVATE JFJochCommon libzmq-static)
    TARGET_COMPILE_DEFINITIONS(${_plugin} PRIVATE SLS_DET_VERSION="${RELEASE}")
    # Everything but the entry point stays inside, so that no version meets the symbols of another one
    TARGET_LINK_OPTIONS(${_plugin} PRIVATE "LINKER:--no-undefined"
            "LINKER:--version-script,${CMAKE_CURRENT_SOURCE_DIR}/SLSDetectorPlugin.map")
    SET_TARGET_PROPERTIES(${_plugin} PROPERTIES LINK_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/SLSDetectorPlugin.map
            CUDA_RESOLVE_DEVICE_SYMBOLS OFF)   # no GPU code in it
    # The version is in the path, so that a broker still running after an upgrade cannot load a library of the
    # new version. jfjoch_broker finds it through its INSTALL_RPATH.
    INSTALL(TARGETS ${_plugin} LIBRARY DESTINATION lib/jfjoch-${JFJOCH_VERSION} COMPONENT jfjoch)
    ADD_DEPENDENCIES(JFJochDetector ${_plugin})
ENDFUNCTION()

JFJOCH_ADD_SLS_PLUGIN(8.0.2 783b557ebff281a537ec70a20a775dd412dd345bfcefff85988ecfafe703222a)
JFJOCH_ADD_SLS_PLUGIN(9.2.0 020a7791934e5a9d034cfa4c1c69df7109488ab2f80a4e7fca07b3e51978933f)

# Linked into these libraries
SET_TARGET_PROPERTIES(JFJochCommon JFJochLogger JFCalibration gemmi spdlog PROPERTIES POSITION_INDEPENDENT_CODE ON)
