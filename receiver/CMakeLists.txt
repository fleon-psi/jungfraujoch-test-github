# SPDX-FileCopyrightText: 2023 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFJochReceiver STATIC
        FrameTransformation.cpp FrameTransformation.h
        FPGAImagePuller.cpp FPGAImagePuller.h
        JFJochReceiverService.cpp JFJochReceiverService.h
        JFJochReceiverTest.cpp JFJochReceiverTest.h
        JFJochReceiverFPGA.cpp JFJochReceiverFPGA.h
        JFJochReceiverPedestal.cpp JFJochReceiverPedestal.h
        ImageMetadata.cpp
        ImageMetadata.h
        LossyFilter.cpp
        LossyFilter.h
        JFJochReceiverCurrentStatus.cpp
        JFJochReceiverCurrentStatus.h
        JFJochReceiverOutput.h
        JFJochReceiverStream.h JFJochReceiverStream.cpp
        JFJochReceiverLite.h JFJochReceiverLite.cpp
        JFJochReceiverDarkMask.h JFJochReceiverDarkMask.cpp
        JFJochReceiverRugnuxRotation.h JFJochReceiverRugnuxRotation.cpp
        JFJochReceiverRugnuxStills.h JFJochReceiverRugnuxStills.cpp
        StillsPrePass.h StillsPrePass.cpp
        StillsGPUAnalysis.h StillsGPUAnalysis.cpp
        RugnuxLiveStatus.h RugnuxLiveStatus.cpp
        RugnuxStructure.h RugnuxStructure.cpp
        JFJochReceiver.cpp
        JFJochReceiver.h)

TARGET_LINK_LIBRARIES(JFJochReceiver ImagePusher JFJochImagePuller JFJochImageAnalysis JFJochAcquisitionDevice JFJochCommon JFJochPreview JFJochRugnux JFJochModelWriter)
