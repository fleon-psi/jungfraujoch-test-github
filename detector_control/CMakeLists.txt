# SPDX-FileCopyrightText: 2023 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFJochDetector STATIC SLSDetectorWrapper.cpp SLSDetectorWrapper.h
        DectrisSimplonClient.cpp
        DectrisSimplonClient.h
        ../include/base64/Base64.h
        DetectorWrapper.h
        DectrisDetectorWrapper.cpp
        DectrisDetectorWrapper.h)
TARGET_LINK_LIBRARIES(JFJochDetector JFJochCommon slsDetectorStatic slsSupportStatic
        httplib::httplib ${CMAKE_DL_LIBS})
