// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "HDF5DataFilePlugin.h"
#include "../common/Reflection.h"

// The columns of /entry/reflections as they are written (docs/HDF5.md).
struct ReflectionColumns {
    std::vector<int32_t> h, k, l;
    std::vector<float> I, sigma, d;
    // The three corrections are stored as their reciprocals, in double so that the reciprocal of the
    // value read back is the float the reflection held.
    std::vector<double> lp, qe, flight;
    std::vector<float> image, phi, pred_x, pred_y, obs_x, obs_y, bkg, var_bkg, partiality, zeta,
            scale_factor, dist_ewald;
    std::vector<uint8_t> observed, clipped, overloaded;

    void Append(const Reflection &refl);
    [[nodiscard]] size_t size() const { return h.size(); }
    // f(dataset name, column) for every column.
    template <class F> void ForEach(F &&f) {
        f("h", h); f("k", k); f("l", l); f("d", d); f("delta_phi", phi);
        f("predicted_x", pred_x); f("predicted_y", pred_y); f("observed_x", obs_x); f("observed_y", obs_y);
        f("int_sum", I); f("int_err", sigma); f("background_mean", bkg); f("background_variance", var_bkg);
        f("observed_frame", image); f("lp", lp); f("qe", qe); f("flight", flight); f("partiality", partiality);
        f("zeta", zeta); f("image_scale_corr", scale_factor); f("excitation_error", dist_ewald);
        f("observed", observed); f("clipped", clipped); f("overloaded", overloaded);
    }
};

// Every file keeps the reflections of its images as ONE table: each column a single chunked, compressed
// dataset, the rows of an image consecutive, and image_reflection_offset / image_reflection_count, indexed by
// the image's number WITHIN the file, saying where they are. Reading that back is a few large reads; one group
// of two dozen tiny datasets per image made reading a serial run's file take minutes.
// The data files of a multi-file run also keep the per-image groups older readers - and the master, whose
// image_NNNNNN links point into the data files - know: /entry/reflections/image_NNNNNN, each column a virtual
// dataset over the image's rows of the table in the same file. A self-contained file (NXmxIntegrated) has no
// such groups.
class HDF5DataFilePluginReflection : public HDF5DataFilePlugin {
    std::unique_ptr<HDF5Group> reflection_group;
    const bool per_image_groups;
    ReflectionColumns pending;   // table rows not yet written
    uint64_t rows_written = 0;
    std::vector<uint64_t> image_offset;
    std::vector<uint32_t> image_count;
    void WritePending();
    void WritePerImageGroups();
public:
    // Rows per chunk of a table column.
    static constexpr hsize_t TABLE_CHUNK = 65536;
    explicit HDF5DataFilePluginReflection(const StartMessage &msg);
    void OpenFile(HDF5File &data_file, const DataMessage& msg, size_t images_per_file) override;
    void Write(const DataMessage &msg, uint64_t image_number) override;
    void WriteFinal(HDF5File &data_file, size_t images) override;
    ~HDF5DataFilePluginReflection() override = default;
};
