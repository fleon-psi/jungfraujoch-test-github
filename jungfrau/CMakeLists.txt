# SPDX-FileCopyrightText: 2023 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFCalibration STATIC
        JFCalibration.cpp JFCalibration.h
        JFConversionFloatingPoint.cpp JFConversionFloatingPoint.h
        JFModulePedestal.cpp JFModulePedestal.h
        JFModuleGainCalibration.cpp JFModuleGainCalibration.h
        JFPedestalCalc.cpp JFPedestalCalc.h)

TARGET_LINK_LIBRARIES(JFCalibration JFJochCommon)
