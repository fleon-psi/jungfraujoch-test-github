# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFJochRugnux STATIC
        Rugnux.cpp
        RugnuxPipeline.h
        RugnuxSample.h
        RugnuxStills.cpp
        ModuleDiagnostics.cpp
        ModuleDiagnostics.h
        RugnuxCalibration.cpp
        RugnuxPreScan.cpp
        RugnuxPasses.cpp
        RugnuxImagePass.cpp
        RugnuxFarEnd.cpp
        RugnuxFirstPass.h
        RugnuxFirstPass.cpp
        RugnuxFirstPassRescues.cpp
        RugnuxFirstPassAccept.cpp
        RugnuxScaleMerge.cpp
        RugnuxJointSweeps.cpp
        RugnuxJointSweeps.h
        RugnuxDefaults.cpp
        RugnuxDefaults.h
        RugnuxLive.cpp
        RugnuxLive.h
        StillsLiveMerge.cpp
        StillsLiveMerge.h
        StillsWedges.cpp
        StillsWedges.h
        ModelStep.cpp
        ModelStep.h
        ModelStage.cpp
        ModelStage.h
        MergeAnalyses.cpp
        MergeAnalyses.h
        RugnuxRefine.cpp
        RugnuxRefine.h
        Rugnux.h
        RugnuxCommandLine.cpp
        RugnuxCommandLine.h
        ResultReport.cpp
        ResultReport.h
        ReportDocument.h
        DiagnosticOutput.cpp
        DiagnosticOutput.h
)

TARGET_LINK_LIBRARIES(JFJochRugnux JFJochReader JFJochImageAnalysis JFJochPreview gemmi)

# The files of a run, written by the programs that run one (rugnux, the viewer) from what JFJochRugnux
# returns: the library itself writes none.
ADD_LIBRARY(JFJochRugnuxOutput STATIC RugnuxOutputFiles.cpp RugnuxOutputFiles.h RugnuxInputKind.cpp RugnuxInputKind.h
        RugnuxSweeps.cpp RugnuxSweeps.h RugnuxSplit.cpp RugnuxSplit.h)
TARGET_LINK_LIBRARIES(JFJochRugnuxOutput JFJochRugnux JFJochWriter JFJochModelWriter ZLIB::ZLIB)

# rugnux is the single offline analysis CLI; --mode picks what it does: mx (the full pipeline, the
# default), azint, scale (re-scale/merge stored reflections) or calibration (powder-ring geometry).
ADD_EXECUTABLE(rugnux rugnux_cli.cpp RugnuxConsole.cpp RugnuxConsole.h)
TARGET_LINK_LIBRARIES(rugnux JFJochRugnuxOutput JFJochRugnux JFJochReader JFJochImageAnalysis JFJochWriter JFJochAPIConvert)
INSTALL(TARGETS rugnux RUNTIME COMPONENT rugnux)
# macOS: sign the installed binary with the Developer ID (hardened runtime, secure timestamp) so the
# .tgz can be notarized - see JFJOCH_MACOS_SIGNING_IDENTITY in the top-level CMakeLists.txt. The
# binary links only system libraries, so no entitlements are needed.
IF(APPLE AND JFJOCH_MACOS_SIGNING_IDENTITY)
    INSTALL(CODE "execute_process(COMMAND codesign --force --options runtime --timestamp
                                          --sign \"${JFJOCH_MACOS_SIGNING_IDENTITY}\"
                                          \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/bin/rugnux\"
                                  COMMAND_ERROR_IS_FATAL ANY)"
            COMPONENT rugnux)
ENDIF()

# On Windows this CLI gets getopt/getopt_long from the vendored wingetopt shim (libc has none).
IF (WIN32)
    TARGET_LINK_LIBRARIES(rugnux wingetopt)
ENDIF()
