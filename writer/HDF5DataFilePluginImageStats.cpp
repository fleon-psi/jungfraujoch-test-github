// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "HDF5DataFilePluginImageStats.h"

void HDF5DataFilePluginImageStats::OpenFile(HDF5File &data_file, const DataMessage &msg, size_t images_per_file) {
    max_value.reserve(images_per_file);
    min_value.reserve(images_per_file);
    error_pixels.reserve(images_per_file);
    saturated_pixels.reserve(images_per_file);
    pixel_sum.reserve(images_per_file);
}

void HDF5DataFilePluginImageStats::Write(const DataMessage &msg, uint64_t image_number) {
    if (msg.max_viable_pixel_value)
        max_value[image_number] = msg.max_viable_pixel_value.value();
    if (msg.min_viable_pixel_value)
        min_value[image_number] = msg.min_viable_pixel_value.value();
    if (msg.error_pixel_count)
        error_pixels[image_number] = msg.error_pixel_count.value();
    if (msg.saturated_pixel_count)
        saturated_pixels[image_number] = msg.saturated_pixel_count.value();
    if (msg.pixel_sum)
        pixel_sum[image_number] = msg.pixel_sum.value();
}

void HDF5DataFilePluginImageStats::WriteFinal(HDF5File &data_file, size_t images) {
    HDF5Group(data_file, "/entry/image").NXClass("NXcollection");
    if (!max_value.empty())
        data_file.SaveVector("/entry/image/max_value", max_value.vec(images));
    if (!min_value.empty())
        data_file.SaveVector("/entry/image/min_value", min_value.vec(images));
    if (!error_pixels.empty())
        data_file.SaveVector("/entry/image/error_pixels", error_pixels.vec(images));
    if (!saturated_pixels.empty())
        data_file.SaveVector("/entry/image/saturated_pixels", saturated_pixels.vec(images));
    if (!pixel_sum.empty())
        data_file.SaveVector("/entry/image/pixel_sum", pixel_sum.vec(images));
}
