// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "HDF5DataFilePluginAzInt.h"

HDF5DataFilePluginAzInt::HDF5DataFilePluginAzInt(const StartMessage &message) :
az_int_bin_to_q(message.az_int_bin_to_q),
az_int_bin_to_two_theta(message.az_int_bin_to_two_theta),
az_int_bin_to_phi(message.az_int_bin_to_phi),
azimuthal_bins(message.az_int_phi_bin_count.value_or(1)),
q_bins(message.az_int_q_bin_count.value_or(1)){
}

void HDF5DataFilePluginAzInt::OpenFile(HDF5File &data_file, const DataMessage &msg, size_t images_per_file) {
    if (az_int_bin_to_q.empty() || q_bins <= 0 || azimuthal_bins <= 0)
        return;

    std::vector<hsize_t> dim = {azimuthal_bins, q_bins};

    HDF5Group(data_file, "/entry/azint").NXClass("NXcollection");
    data_file.SaveVector("/entry/azint/bin_to_q", az_int_bin_to_q, dim);
    if (!az_int_bin_to_two_theta.empty())
        data_file.SaveVector("/entry/azint/bin_to_two_theta", az_int_bin_to_two_theta, dim);
    if (!az_int_bin_to_phi.empty())
        data_file.SaveVector("/entry/azint/bin_to_phi", az_int_bin_to_phi, dim);

    file = &data_file;
    save_profile_std = !msg.az_int_profile_std.empty();
}

void HDF5DataFilePluginAzInt::Write(const DataMessage &msg, uint64_t image_number) {
    if (az_int_bin_to_q.empty() || q_bins <= 0 || azimuthal_bins <= 0)
        return;

    max_image_number = std::max<size_t>(max_image_number, image_number);
    const size_t n = azimuthal_bins * q_bins;
    const auto [it, inserted] = blocks.try_emplace(image_number / PROFILE_BLOCK_IMAGES);
    ProfileBlock &b = it->second;
    if (inserted) {
        b.image.assign(PROFILE_BLOCK_IMAGES * n, NAN);
        if (save_profile_std)
            b.image_std.assign(PROFILE_BLOCK_IMAGES * n, NAN);
    }
    const size_t row = n * (image_number % PROFILE_BLOCK_IMAGES);
    if (msg.az_int_profile.size() == n)
        std::copy(msg.az_int_profile.begin(), msg.az_int_profile.end(), b.image.begin() + row);
    if (save_profile_std && msg.az_int_profile_std.size() == n)
        std::copy(msg.az_int_profile_std.begin(), msg.az_int_profile_std.end(), b.image_std.begin() + row);
    if (++b.images == PROFILE_BLOCK_IMAGES) {
        FlushBlock(it->first, b);
        blocks.erase(it);
    }
}

// Images [block * PROFILE_BLOCK_IMAGES, + PROFILE_BLOCK_IMAGES) of the profile datasets, which grow to take
// them; WriteFinal cuts them to the images written. A block with no image written is never flushed, so its rows
// read the NaN fill value, as a missing image inside a block does.
void HDF5DataFilePluginAzInt::FlushBlock(uint64_t block, const ProfileBlock &b) {
    const hsize_t first = block * PROFILE_BLOCK_IMAGES;
    rows = std::max<hsize_t>(rows, first + PROFILE_BLOCK_IMAGES);
    const auto save = [&](const std::string &name, const std::vector<float> &v) {
        std::unique_ptr<HDF5DataSet> dataset;
        if (!file->Exists(name)) {
            HDF5Dcpl dcpl;
            dcpl.SetChunking({64, azimuthal_bins, q_bins});
            dcpl.SetFillValueFloat(NAN);
            dataset = std::make_unique<HDF5DataSet>(*file, name, HDF5DataType(v[0]),
                                                    HDF5DataSpace({rows, azimuthal_bins, q_bins},
                                                                  {H5S_UNLIMITED, azimuthal_bins, q_bins}), dcpl);
        } else {
            dataset = std::make_unique<HDF5DataSet>(*file, name);
            dataset->SetExtent({rows, azimuthal_bins, q_bins});
        }
        dataset->WriteVec(v, {first, 0, 0}, {PROFILE_BLOCK_IMAGES, azimuthal_bins, q_bins});
    };
    save("/entry/azint/image", b.image);
    if (save_profile_std)
        save("/entry/azint/image_std", b.image_std);
}

void HDF5DataFilePluginAzInt::WriteFinal(HDF5File &data_file) {
    for (const auto &[block, b] : blocks)
        FlushBlock(block, b);
    blocks.clear();
    for (const char *name : {"/entry/azint/image", "/entry/azint/image_std"})
        if (rows > 0 && data_file.Exists(name))
            HDF5DataSet(data_file, name).SetExtent({max_image_number + 1, azimuthal_bins, q_bins});
}
