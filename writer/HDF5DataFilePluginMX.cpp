// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "HDF5DataFilePluginMX.h"

inline std::string to_bravais_code(const std::optional<LatticeMessage> &lm_opt) {
    if (!lm_opt.has_value()) return "";
    const auto &lm = lm_opt.value();
    const char C = lm.centering;

    switch (lm.crystal_system) {
        case gemmi::CrystalSystem::Triclinic:
            if (C == 'P') return "aP";
            break;
        case gemmi::CrystalSystem::Monoclinic:
            if (C == 'P') return "mP";
            if (C == 'A') return "mA";
            if (C == 'B') return "mB";
            if (C == 'C') return "mC";
            break;
        case gemmi::CrystalSystem::Orthorhombic:
            if (C == 'P') return "oP";
            if (C == 'A') return "oA";
            if (C == 'B') return "oB";
            if (C == 'C') return "oC";
            if (C == 'F') return "oF";
            if (C == 'I') return "oI";
            break;
        case gemmi::CrystalSystem::Tetragonal:
            if (C == 'P') return "tP";
            if (C == 'I') return "tI";
            break;
        case gemmi::CrystalSystem::Trigonal:
            if (C == 'R') return "hR"; // rhombohedral in hex setting
            break;
        case gemmi::CrystalSystem::Hexagonal:
            if (C == 'P') return "hP";
            break;
        case gemmi::CrystalSystem::Cubic:
            if (C == 'P') return "cP";
            if (C == 'F') return "cF";
            if (C == 'I') return "cI";
            break;
    }
    return "";
}

HDF5DataFilePluginMX::HDF5DataFilePluginMX(const StartMessage &msg)
    : max_spots(msg.max_spot_count),
      max_extra_lattices(msg.max_extra_lattices),
      indexing(msg.indexing_algorithm != IndexingAlgorithmEnum::None) {
}

void HDF5DataFilePluginMX::OpenFile(HDF5File &data_file, const DataMessage &msg, size_t images_per_file) {
    bkg_estimate.reserve(images_per_file);
    ice_ring_score.reserve(images_per_file);
    spindle_blind_fraction.reserve(images_per_file);

    file = &data_file;
    if (max_spots == 0)
        return;

    if (indexing) {
        indexed_lattice.reserve(images_per_file * 9);
        extra_lattices.reserve(images_per_file * max_extra_lattices * 9);
    }
    beam_corr_x.reserve(images_per_file);
    beam_corr_y.reserve(images_per_file);

    npeaks.reserve(images_per_file);
    strong_pixel_count.reserve(images_per_file);
    indexed.reserve(images_per_file);
    profile_radius.reserve(images_per_file);
    mosaicity_deg.reserve(images_per_file);
    b_factor.reserve(images_per_file);
    resolution_estimate.reserve(images_per_file);

    spot_count_total.reserve(images_per_file);
    spot_count_ice.reserve(images_per_file);
    spot_count_ice_control.reserve(images_per_file);
    spot_count_indexed.reserve(images_per_file);
    spot_count_low_res.reserve(images_per_file);
    integrated_reflections.reserve(images_per_file);

    image_scale_factor.reserve(images_per_file);
    image_scale_cc.reserve(images_per_file);
    image_scale_mosaicity.reserve(images_per_file);
}

void HDF5DataFilePluginMX::Write(const DataMessage &msg, uint64_t image_number) {
    if (msg.bkg_estimate.has_value())
        bkg_estimate[image_number] = msg.bkg_estimate.value();
    if (msg.ice_ring_score.has_value())
        ice_ring_score[image_number] = msg.ice_ring_score.value();
    if (msg.spindle_blind_fraction.has_value())
        spindle_blind_fraction[image_number] = msg.spindle_blind_fraction.value();

    if (max_spots == 0)
        return;

    if (image_number >= max_image_number) {
        max_image_number = image_number;
        if (indexing) {
            indexed_lattice.resize((max_image_number + 1) * 9, NAN);
            extra_lattices.resize((max_image_number + 1) * max_extra_lattices * 9, NAN);
        }
    }

    uint32_t spot_cnt = std::min(msg.spots.size(), max_spots);

    SpotBlock &block = Block(image_number);
    const size_t row = max_spots * (image_number % SPOT_BLOCK_IMAGES);
    for (int i = 0; i < spot_cnt; i++) {
        block.x[row + i] = msg.spots[i].x;
        block.y[row + i] = msg.spots[i].y;
        block.intensity[row + i] = msg.spots[i].intensity;
        block.panel[row + i] = msg.spots[i].panel;
        if (msg.spots[i].panel >= 0)
            spot_panel_present = true;
        if (indexing) {
            block.indexed[row + i] = msg.spots[i].indexed;
            block.lattice[row + i] = msg.spots[i].lattice;
            block.h[row + i] = msg.spots[i].h;
            block.k[row + i] = msg.spots[i].k;
            block.l[row + i] = msg.spots[i].l;
            block.dist_ewald[row + i] = msg.spots[i].dist_ewald_sphere;
        }
        block.ice_ring[row + i] = msg.spots[i].ice_ring;
    }
    if (++block.images == SPOT_BLOCK_IMAGES) {
        FlushBlock(image_number / SPOT_BLOCK_IMAGES, block);
        spot_blocks.erase(image_number / SPOT_BLOCK_IMAGES);
    }

    npeaks[image_number] = spot_cnt;
    strong_pixel_count[image_number] = msg.strong_pixel_count.value_or(0);
    spot_count_total[image_number] = msg.spot_count.value_or(0);
    spot_count_ice[image_number] = msg.spot_count_ice_rings.value_or(0);
    spot_count_ice_control[image_number] = msg.spot_count_ice_control.value_or(NAN);
    spot_count_low_res[image_number] = msg.spot_count_low_res.value_or(0);

    if (indexing) {
        indexed[image_number] = msg.indexing_result.value_or(0);
        // Fallback value is indexing result (1 or 0 lattices)
        indexing_lattice_count[image_number] = msg.indexing_lattice_count.value_or(indexed[image_number]);
        profile_radius[image_number] = msg.profile_radius.value_or(NAN);
        mosaicity_deg[image_number] = msg.mosaicity_deg.value_or(NAN);
        b_factor[image_number] = msg.b_factor.value_or(NAN);
        resolution_estimate[image_number] = msg.resolution_estimate.value_or(NAN);
        beam_corr_x[image_number] = msg.beam_corr_x.value_or(NAN);
        beam_corr_y[image_number] = msg.beam_corr_y.value_or(NAN);
        spot_count_indexed[image_number] = msg.spot_count_indexed.value_or(0);
        integrated_reflections[image_number] = msg.integrated_reflections.value_or(0);

        if (msg.indexing_lattice) {
            auto tmp = msg.indexing_lattice->GetVector();

            for (int i = 0; i < 9; i++)
                indexed_lattice[image_number * 9 + i] = tmp[i];
        } else {
            for (int i = 0; i < 9; i++)
                indexed_lattice[image_number * 9 + i] = NAN;
        }

        for (size_t li = 0; li < max_extra_lattices; li++) {
            const size_t base = (image_number * max_extra_lattices + li) * 9;
            if (li < msg.indexing_extra_lattices.size()) {
                auto tmp = msg.indexing_extra_lattices[li].GetVector();
                for (int i = 0; i < 9; i++)
                    extra_lattices[base + i] = tmp[i];
            } else {
                for (int i = 0; i < 9; i++)
                    extra_lattices[base + i] = NAN;
            }
        }

        if (msg.lattice_type) {
            bravais_lattice[image_number] = to_bravais_code(msg.lattice_type);
            niggli_class[image_number] = msg.lattice_type->niggli_class;
        } else {
            bravais_lattice[image_number] = "";
            niggli_class[image_number] = 0;
        }

        if (msg.image_scale_factor.has_value())
            image_scale_present = true;

        image_scale_factor[image_number] = msg.image_scale_factor.value_or(NAN);
        image_scale_cc[image_number] = msg.image_scale_cc.value_or(NAN);
        image_scale_mosaicity[image_number] = msg.image_scale_mosaicity.value_or(NAN);
    }
}

HDF5DataFilePluginMX::SpotBlock &HDF5DataFilePluginMX::Block(uint64_t image_number) {
    const auto [it, inserted] = spot_blocks.try_emplace(image_number / SPOT_BLOCK_IMAGES);
    SpotBlock &b = it->second;
    if (inserted) {
        const size_t n = SPOT_BLOCK_IMAGES * max_spots;
        b.x.assign(n, 0); b.y.assign(n, 0); b.intensity.assign(n, 0); b.dist_ewald.assign(n, NAN);
        b.indexed.assign(n, 0); b.ice_ring.assign(n, 0); b.lattice.assign(n, -1);
        b.h.assign(n, 0); b.k.assign(n, 0); b.l.assign(n, 0);
        b.panel.assign(n, -1);
    }
    return b;
}

// Rows [block * SPOT_BLOCK_IMAGES, + SPOT_BLOCK_IMAGES) of each peak array, which grows to take them. The
// arrays are mostly padding - an image holds far fewer spots than max_spots - so they are compressed, with
// the same bitshuffle/LZ4 filter as the images. A chunk of 64 images keeps the read of a single image's
// spots cheap. WriteFinal cuts them to the images of the file.
void HDF5DataFilePluginMX::FlushBlock(uint64_t block, SpotBlock &b) {
    if (!file->Exists("/entry/MX"))
        HDF5Group(*file, "/entry/MX").NXClass("NXcollection");
    const hsize_t first = block * SPOT_BLOCK_IMAGES;
    spot_rows = std::max<hsize_t>(spot_rows, first + SPOT_BLOCK_IMAGES);
    const auto save = [&](const std::string &name, const auto &v, std::optional<int16_t> fill = {}) {
        std::unique_ptr<HDF5DataSet> dataset;
        if (!file->Exists(name)) {
            RegisterHDF5Filter();   // a writer that compresses its images directly need not have done it
            HDF5Dcpl dcpl;
            dcpl.SetCompression(CompressionAlgorithm::BSHUF_LZ4, 0);
            dcpl.SetChunking({64, max_spots});
            if (fill)
                dcpl.SetFillValue16(*fill);
            dataset = std::make_unique<HDF5DataSet>(*file, name, HDF5DataType(v[0]),
                                                    HDF5DataSpace({spot_rows, max_spots}, {H5S_UNLIMITED, max_spots}),
                                                    dcpl);
        } else {
            dataset = std::make_unique<HDF5DataSet>(*file, name);
            dataset->SetExtent({spot_rows, max_spots});
        }
        dataset->WriteVec(v, {first, 0}, {SPOT_BLOCK_IMAGES, max_spots});
    };
    save("/entry/MX/peakXPosRaw", b.x);
    save("/entry/MX/peakYPosRaw", b.y);
    save("/entry/MX/peakTotalIntensity", b.intensity);
    save("/entry/MX/peakIceRingRes", b.ice_ring);
    // Written from the first block that holds a spot with a panel; the rows of the blocks before it read -1.
    if (spot_panel_present)
        save("/entry/MX/peakPanel", b.panel, -1);
    if (indexing) {
        save("/entry/MX/peakH", b.h);
        save("/entry/MX/peakK", b.k);
        save("/entry/MX/peakL", b.l);
        save("/entry/MX/peakDistEwaldSphere", b.dist_ewald);
        save("/entry/MX/peakIndexed", b.indexed);
        save("/entry/MX/peakLattice", b.lattice);
    }
}

void HDF5DataFilePluginMX::WriteFinal(HDF5File &data_file, size_t images) {
    if (!data_file.Exists("/entry/MX"))
        HDF5Group(data_file, "/entry/MX").NXClass("NXcollection");

    for (auto &[block, b] : spot_blocks)
        FlushBlock(block, b);
    spot_blocks.clear();
    if (spot_rows > 0) {
        for (const char *name : {"peakXPosRaw", "peakYPosRaw", "peakTotalIntensity", "peakIceRingRes", "peakPanel",
                                 "peakH", "peakK", "peakL", "peakDistEwaldSphere", "peakIndexed", "peakLattice"})
            if (data_file.Exists(std::string("/entry/MX/") + name))
                HDF5DataSet(data_file, std::string("/entry/MX/") + name).SetExtent({images, max_spots});
        data_file.SaveVector("/entry/MX/nPeaks", npeaks.vec(images));
    }

    if (!strong_pixel_count.empty())
        data_file.SaveVector("/entry/MX/strongPixels", strong_pixel_count.vec(images));

    if (!spot_count_ice.empty())
        data_file.SaveVector("/entry/MX/peakCountIceRingRes", spot_count_ice.vec(images));
    if (!spot_count_ice_control.empty())
        data_file.SaveVector("/entry/MX/peakCountIceRingControl", spot_count_ice_control.vec(images));
    if (!spot_count_indexed.empty())
        data_file.SaveVector("/entry/MX/peakCountIndexed", spot_count_indexed.vec(images));
    if (!spot_count_low_res.empty())
        data_file.SaveVector("/entry/MX/peakCountLowRes", spot_count_low_res.vec(images));
    if (!spot_count_total.empty())
        data_file.SaveVector("/entry/MX/peakCountUnfiltered", spot_count_total.vec(images));

    if (!indexed.empty())
        data_file.SaveVector("/entry/MX/imageIndexed", indexed.vec(images));
    if (!indexing_lattice_count.empty())
        data_file.SaveVector("/entry/MX/indexingLatticeCount", indexing_lattice_count.vec(images));
    if (!indexed_lattice.empty()) {
        indexed_lattice.resize(images * 9, NAN);
        data_file.SaveVector("/entry/MX/latticeIndexed", indexed_lattice, {(hsize_t) images, 9})
                ->Units("Angstrom");
    }
    if (!extra_lattices.empty()) {
        extra_lattices.resize(images * max_extra_lattices * 9, NAN);
        data_file.SaveVector("/entry/MX/latticeIndexedExtra", extra_lattices,
                             {(hsize_t) images, (hsize_t) max_extra_lattices, 9})
                ->Units("Angstrom");
    }

    if (!bkg_estimate.empty())
        data_file.SaveVector("/entry/MX/bkgEstimate", bkg_estimate.vec(images));
    if (!ice_ring_score.empty())
        data_file.SaveVector("/entry/MX/iceRingScore", ice_ring_score.vec(images));
    if (!spindle_blind_fraction.empty())
        data_file.SaveVector("/entry/MX/spindleBlindFraction", spindle_blind_fraction.vec(images));
    if (!profile_radius.empty())
        data_file.SaveVector("/entry/MX/profileRadius", profile_radius.vec(images))->Units("Angstrom^-1");
    if (!mosaicity_deg.empty())
        data_file.SaveVector("/entry/MX/mosaicity", mosaicity_deg.vec(images))->Units("deg");
    if (!b_factor.empty())
        data_file.SaveVector("/entry/MX/bFactor", b_factor.vec(images))->Units("Angstrom^2");

    if (!beam_corr_x.empty())
        data_file.SaveVector("/entry/MX/beam_corr_x", beam_corr_x.vec(images))->Units("pixel");
    if (!beam_corr_y.empty())
        data_file.SaveVector("/entry/MX/beam_corr_y", beam_corr_y.vec(images))->Units("pixel");
    if (!niggli_class.empty())
        data_file.SaveVector("/entry/MX/niggliClass", niggli_class.vec(images));
    if (!bravais_lattice.empty())
        data_file.SaveVector("/entry/MX/bravaisLattice", bravais_lattice.vec(images));
    if (!resolution_estimate.empty())
        data_file.SaveVector("/entry/MX/resolutionEstimate", resolution_estimate.vec(images))->Units("Angstrom");
    if (!integrated_reflections.empty())
        data_file.SaveVector("/entry/MX/integratedReflections", integrated_reflections.vec(images));

    if (image_scale_present) {
        data_file.SaveVector("/entry/MX/imageScaleFactor", image_scale_factor.vec(images));
        data_file.SaveVector("/entry/MX/imageScaleCC", image_scale_cc.vec(images));
        data_file.SaveVector("/entry/MX/imageScaleMosaicity", image_scale_mosaicity.vec(images))->Units("deg");
    }
}
