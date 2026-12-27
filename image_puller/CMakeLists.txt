# SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFJochImagePuller ZMQImagePuller.cpp ZMQImagePuller.h
        ImagePuller.cpp
        ImagePuller.h
        TestImagePuller.cpp
        TestImagePuller.h
        TCPImagePuller.cpp
        TCPImagePuller.h
        ReceiveRingBuffer.cpp
        ReceiveRingBuffer.h)
TARGET_LINK_LIBRARIES(JFJochImagePuller JFJochCommon JFJochZMQ JFJochLogger CBORStream2FrameSerialize)
