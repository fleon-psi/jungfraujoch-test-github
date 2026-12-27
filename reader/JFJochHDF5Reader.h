// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "JFJochReader.h"
#include "JFJochReaderSpots.h"
#include "HDF5ImageSource.h"
#include "HDF5MetadataSource.h"
#include "../writer/HDF5Objects.h"
#include "../image_analysis/IntegrationOutcome.h"

// Composes one shared raw-image source with one or more metadata sources ("snapshots") over the
// same images: the original _master.h5 plus optional reprocessing _process.h5 results. The active
// snapshot supplies the dataset and per-image metadata; the image source always supplies pixels,
// so switching snapshots never reloads image data.
//
// SWMR / growing files are NOT supported: a file opened here is expected to be final. Dataset
// extents, image counts and per-image metadata are read once at open and never re-polled, so a
// file still being written will be seen at whatever size it had at open - to pick up new frames,
// close and reopen it.
class JFJochHDF5Reader : public JFJochReader {
    HDF5ImageSource image_source_;
    std::map<std::string, std::shared_ptr<HDF5MetadataSource> > snapshots_;
    std::shared_ptr<HDF5MetadataSource> active_metadata_;
    std::string active_snapshot_;
    size_t number_of_images = 0;
    // False for a file of per-image analysis without the images (a _process.h5 of an input it could
    // not link to): its images have metadata, and their pixels come from pixel_reader_ where one is given.
    bool has_pixels = false;
    JFJochReader *pixel_reader_ = nullptr;

    bool LoadImage_i(std::shared_ptr<JFJochReaderDataset> &dataset,
                     DataMessage &message,
                     std::vector<uint8_t> &buffer,
                     int64_t image_number,
                     bool update_dataset) override;

    HDF5ImageLocator::Location GetImageLocation(int64_t image_number) const;
    // An image number outside the sweep throws; one inside it whose data file is missing is a gap.
    bool IsGap(int64_t image_number) const;

public:
    // Closes the files under hdf5_mutex, as every other HDF5 call here is made: a reader is destroyed while
    // others go on reading (the sweeps of a joint run, processed side by side).
    ~JFJochHDF5Reader() override { Close(); }

    // pixels is the reader of the sweep the file was processed from, for a file that holds no images of
    // its own - the _process.h5 of a CBF, marCCD, SMV or SFRM sweep: image i of the file is then frame
    // /entry/detector/number[i] of that sweep. The caller keeps it open while this file is.
    void ReadFile(const std::string &filename, JFJochReader *pixels = nullptr);

    uint64_t GetNumberOfImages() const override;

    void Close() override;

    // stride is the step in the SOURCE between consecutive images of the derived file: image i of the
    // output comes from source image first_image + i * stride. Pass the stride the caller processed
    // with, or the linked pictures and the per-image analysis describe different frames.
    std::vector<HDF5DataSourceMessage> GetHDF5DataSource(
        uint64_t first_image = 0,
        std::optional<uint64_t> image_count = {},
        uint64_t stride = 1
    ) const;

    // Pixel format of the stored images. Needed by anything that links to them instead of writing
    // its own, since the experiment describes the reader's container rather than the file.
    [[nodiscard]] StoredPixelFormat GetStoredPixelFormat() const;

    // stills: into IntegrationOutcome::stills (StillReflection) instead of the full reflections, carved from
    // arena where one is given (HDF5MetadataSource::ReadReflections). as_written: in the setting they were
    // integrated in (the dataset's integration_lattice), without the file's reindex matrix.
    std::vector<IntegrationOutcome> ReadReflections(size_t start_image = 0, std::optional<size_t> end_image = {},
                                                    bool stills = false, ReflectionArena *arena = nullptr,
                                                    bool as_written = false) const;
    // The reflections the file holds, from its reflection table; nullopt for a file without one.
    [[nodiscard]] std::optional<size_t> ReflectionCount() const;

    std::vector<SpotToSave> ReadSpots(int64_t image) const override;
    // True if the loaded file stores spot-finding results; false for a plain DECTRIS dataset (no
    // /entry/MX), so callers can find spots instead of reusing absent ones.
    [[nodiscard]] bool HasStoredSpots() const;

    CompressedImage ReadCalibration(std::vector<uint8_t> &tmp, const std::string &name) const;

    bool ReadRawImage(int64_t image_number, JFJochReaderRawImage &image) override;

    // Metadata snapshots over the same images. The original file is registered as "Original" on
    // ReadFile and is the initial active snapshot; reprocessing results can be added later.
    void RegisterSnapshot(const std::string &name, const std::string &master_path);
    void RemoveSnapshot(const std::string &name);   // "Original" cannot be removed
    void SetActiveSnapshot(const std::string &name);
    std::vector<std::string> SnapshotNames() const;
    std::string ActiveSnapshot() const;

    // All snapshot datasets (name -> dataset), for overlaying every run's plots at once.
    std::vector<std::pair<std::string, std::shared_ptr<const JFJochReaderDataset>>> AllSnapshotDatasets() const;
};
