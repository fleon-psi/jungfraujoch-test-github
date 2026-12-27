# SPDX-FileCopyrightText: 2023 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFJochAcquisitionDevice STATIC
        AcquisitionDevice.cpp AcquisitionDevice.h
        AcquisitionCounters.cpp AcquisitionCounters.h
        MockAcquisitionDevice.cpp MockAcquisitionDevice.h
        Completion.cpp Completion.h ../fpga/pcie_driver/jfjoch_fpga.h
        PCIExpressDevice.cpp PCIExpressDevice.h
        FPGAAcquisitionDevice.cpp FPGAAcquisitionDevice.h
        AcquisitionDeviceGroup.cpp
        AcquisitionDeviceGroup.h)

TARGET_LINK_LIBRARIES(JFJochAcquisitionDevice JFJochDevice JFJochCommon JFCalibration)