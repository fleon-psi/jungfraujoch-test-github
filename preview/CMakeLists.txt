# SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

find_package(ZLIB REQUIRED)

ADD_LIBRARY(JFJochPreview STATIC
        JFJochTIFF.cpp JFJochTIFF.h
        JFJochJPEG.cpp JFJochJPEG.h
        PreviewCounter.cpp PreviewCounter.h
        PreviewImage.cpp PreviewImage.h
        ZMQPreviewSocket.cpp
        ZMQPreviewSocket.h
        ZMQMetadataSocket.cpp
        ZMQMetadataSocket.h
)

TARGET_LINK_LIBRARIES(JFJochPreview PUBLIC JFJochZMQ JFJochCommon CBORStream2FrameSerialize)
TARGET_LINK_LIBRARIES(JFJochPreview PUBLIC tiff tiffxx ZLIB::ZLIB)

