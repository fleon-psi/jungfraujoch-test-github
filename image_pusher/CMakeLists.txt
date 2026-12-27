# SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(ImagePusher STATIC
        ImagePusher.cpp ImagePusher.h
        TestImagePusher.cpp TestImagePusher.h
        ZMQStream2Pusher.cpp ZMQStream2Pusher.h
        ZMQWriterNotificationPuller.cpp ZMQWriterNotificationPuller.h
        CBORFilePusher.cpp CBORFilePusher.h
        HDF5FilePusher.cpp HDF5FilePusher.h
        NonePusher.cpp
        NonePusher.h
        ZMQStream2PusherSocket.cpp
        ZMQStream2PusherSocket.h
        TCPStreamPusher.cpp
        TCPStreamPusher.h
)

TARGET_LINK_LIBRARIES(ImagePusher JFJochZMQ CBORStream2FrameSerialize JFJochCommon Compression JFJochWriter)