// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "HDF5DataFilePluginReflection.h"
#include "../include/spdlog/fmt/fmt.h"

void ReflectionColumns::Append(const Reflection &refl) {
    image.emplace_back(refl.image_number);
    h.emplace_back(refl.h);
    k.emplace_back(refl.k);
    l.emplace_back(refl.l);
    I.emplace_back(refl.I);
    sigma.emplace_back(refl.sigma);
    d.emplace_back(refl.d);
    pred_x.emplace_back(refl.predicted_x);
    pred_y.emplace_back(refl.predicted_y);
    obs_x.emplace_back(refl.observed_x);
    obs_y.emplace_back(refl.observed_y);
    bkg.emplace_back(refl.bkg);
    var_bkg.emplace_back(refl.var_bkg);
    lp.emplace_back(1.0/refl.prescaling_corr);
    qe.emplace_back(1.0/refl.qe_corr);
    flight.emplace_back(1.0/refl.flight_corr);
    partiality.emplace_back(refl.partiality);
    phi.emplace_back(refl.delta_phi_deg);
    zeta.emplace_back(refl.zeta);
    scale_factor.emplace_back(refl.image_scale_corr);
    dist_ewald.emplace_back(refl.dist_ewald);
    observed.emplace_back(refl.observed);
    clipped.emplace_back(refl.clipped);
    overloaded.emplace_back(refl.overloaded);
}

namespace {
    void SetUnits(HDF5DataSet &dataset, const std::string &name) {
        if (name == "d")
            dataset.Units("Angstrom");
        else if (name == "excitation_error")
            dataset.Units("Angstrom^-1");
    }
}

HDF5DataFilePluginReflection::HDF5DataFilePluginReflection(const StartMessage &msg)
    : per_image_groups(msg.file_format != FileWriterFormat::NXmxIntegrated) {}

void HDF5DataFilePluginReflection::OpenFile(HDF5File &data_file, const DataMessage &msg, size_t images_per_file) {
    reflection_group = std::make_unique<HDF5Group>(data_file, "/entry/reflections");
    reflection_group->NXClass("NXreflections");
}

void HDF5DataFilePluginReflection::Write(const DataMessage &msg, uint64_t image_number) {
    if (!reflection_group || msg.reflections.empty())
        return;

    // Images can arrive in any order: the rows are appended as they come, and the index says where they went.
    if (image_number >= image_offset.size()) {
        image_offset.resize(image_number + 1, 0);
        image_count.resize(image_number + 1, 0);
    }
    image_offset[image_number] = rows_written + pending.size();
    image_count[image_number] = msg.reflections.size();
    for (const auto &refl : msg.reflections)
        pending.Append(refl);
    if (pending.size() >= 16 * TABLE_CHUNK)
        WritePending();
}

// Appends the pending rows to the table's columns, creating them with the first rows.
void HDF5DataFilePluginReflection::WritePending() {
    if (pending.size() == 0)
        return;
    const hsize_t n = pending.size();
    pending.ForEach([&](const std::string &name, auto &v) {
        std::unique_ptr<HDF5DataSet> dataset;
        if (rows_written == 0) {
            RegisterHDF5Filter();   // a writer that compresses its images directly need not have done it
            HDF5Dcpl dcpl;
            dcpl.SetCompression(CompressionAlgorithm::BSHUF_LZ4, 0);
            dcpl.SetChunking({TABLE_CHUNK});
            dataset = std::make_unique<HDF5DataSet>(*reflection_group, name, HDF5DataType(v[0]),
                                                    HDF5DataSpace({n}, {H5S_UNLIMITED}), dcpl);
            SetUnits(*dataset, name);
        } else {
            dataset = std::make_unique<HDF5DataSet>(*reflection_group, name);
            dataset->SetExtent({rows_written + n});
        }
        dataset->WriteVec(v, {rows_written}, {n});
        v.clear();
    });
    rows_written += n;
}

// image_NNNNNN/<column>: the image's rows of the table column, as a virtual dataset whose source is this
// same file ("."). Built at the end, once every image's rows are where they stay.
void HDF5DataFilePluginReflection::WritePerImageGroups() {
    for (size_t image = 0; image < image_count.size(); image++) {
        if (image_count[image] == 0)
            continue;
        HDF5Group image_group(*reflection_group, fmt::format("image_{:06d}", image));
        image_group.NXClass("NXreflections");
        pending.ForEach([&](const std::string &name, const auto &v) {
            using T = typename std::decay_t<decltype(v)>::value_type;
            HDF5DataSpace source({rows_written});
            source.SelectHyperslab({image_offset[image]}, {image_count[image]});
            HDF5Dcpl dcpl;
            dcpl.SetVirtual(".", "/entry/reflections/" + name, source, HDF5DataSpace({image_count[image]}));
            HDF5DataSet dataset(image_group, name, HDF5DataType(T{}), HDF5DataSpace({image_count[image]}), dcpl);
            SetUnits(dataset, name);
        });
    }
}

void HDF5DataFilePluginReflection::WriteFinal(HDF5File &data_file, size_t images) {
    if (image_count.empty())
        return;
    WritePending();
    image_offset.resize(images, 0);
    image_count.resize(images, 0);
    reflection_group->SaveVector("image_reflection_offset", image_offset);
    reflection_group->SaveVector("image_reflection_count", image_count);
    if (per_image_groups)
        WritePerImageGroups();
}
