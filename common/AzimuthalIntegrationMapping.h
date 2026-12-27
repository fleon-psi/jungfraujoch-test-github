// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <memory>
#include <mutex>
#include <optional>
#include "DiffractionExperiment.h"
#include "PixelMask.h"

// The per-pixel geometry of the last few mappings built through it, before the mask: every pixel's
// resolution, correction and bin. None of these depends on the mask - a masked pixel is only left
// out - so a mapping for the same geometry under another mask takes them from here and blanks its own
// masked pixels, instead of evaluating the geometry of every pixel again. Building a mapping is that
// evaluation, and on a 16 Mpx detector it is a tenth of a second on every core. A run alternates
// between a handful of centres - the file's, the measured one, the post-refined one, each built once
// to index and again to score - so several are kept, the
// least recently used going first (~170 MB each at 16 Mpx). A mapping being built holds the cache,
// so two built at once for the same geometry evaluate it once.
class AzimuthalIntegrationGeometryCache {
    friend class AzimuthalIntegrationMapping;
    static constexpr size_t MAX_ENTRIES = 6;
    struct Entry {
        std::vector<uint32_t> key;   // bit patterns of everything SetupPixel reads, and the panel table
        std::vector<uint16_t> pixel_to_bin;
        std::vector<float> pixel_resolution;
        std::vector<float> corrections;
    };
    std::mutex m;
    std::vector<Entry> entries;   // most recently used last
};

// A run of consecutive pixels (in image order) that share a bin, or share none (bin = UINT16_MAX).
struct PixelBinRun {
    uint16_t bin, length;
};

class AzimuthalIntegrationMapping {
protected:
    const AzimuthalIntegrationSettings settings;
    const DiffractionGeometry geometry;
    const float wavelength;
    const size_t width, height;
    // Where the image's pixels are on the plane the geometry describes; empty when they are where the
    // image has them.
    const DetectorModules modules;

    std::vector<float> bin_to_q;
    std::vector<float> bin_to_2theta;
    std::vector<float> bin_to_d;
    std::vector<float> bin_to_phi;
    std::vector<uint16_t> pixel_to_bin;

    std::vector<float> pixel_resolution;
    std::vector<float> corrections;

    std::optional<float> polarization_factor;

    // Checksums of the two tables the GPU engines upload, taken once here. They are part of the key
    // the shared device-table cache looks them up by (CudaSharedTables.h), so an engine that hands
    // its own checksum in does not have to hash tens of megabytes on its way to a cache hit - and
    // there is one engine per worker per pass. Both vectors are written in the constructor and never
    // touched again, so a checksum taken there stays true for the mapping's whole life.
    uint64_t pixel_to_bin_checksum = 0;
    uint64_t corrections_checksum = 0;

    // Bit-packed "this pixel is outside the resolution limits" mask, memoised for the limits it was
    // last built for. Every worker's spot finder wants the identical mask and building it walks every
    // pixel, so it is built once and shared. The mapping is const and read from all the worker threads
    // at once, hence the mutex; and the mask is handed out as a shared_ptr, so a caller keeps the one
    // it was given even if another thread later replaces the cached one.
    mutable std::mutex res_mask_mutex;
    mutable std::optional<float> res_mask_high, res_mask_low;
    mutable std::shared_ptr<const std::vector<uint32_t>> res_mask_bits;

    // pixel_to_bin as runs, built when first asked for and never changed after (GetPixelBinRuns).
    mutable std::mutex pixel_bin_runs_mutex;
    mutable std::vector<PixelBinRun> pixel_bin_runs;

    size_t nthreads;

    void UpdateMaxBinNumber();

    // A null mask sets up every pixel.
    void SetupRawGeom(const DiffractionExperiment& experiment, const std::vector<uint32_t> &mask);
    void SetupConvGeomRows(const DiffractionGeometry &geom, const std::vector<uint32_t> *mask, size_t row0, size_t row_end);
    void SetupConvGeom(const DiffractionGeometry &geom, const std::vector<uint32_t> *mask);
    void SetupConvGeomCached(const DiffractionGeometry &geom, const std::vector<uint32_t> &mask,
                             AzimuthalIntegrationGeometryCache &cache);

    // Pixel pxl of the image, at (x, y) on the plane.
    void SetupPixel(const DiffractionGeometry &geom, const std::vector<uint32_t> *mask,
                    uint32_t pxl, float x, float y);

    AzimuthalIntegrationMapping(const DiffractionExperiment& experiment,
                                const PixelMask& mask,
                                AzimuthalIntegrationGeometryCache *cache,
                                size_t nthreads);
public:

    AzimuthalIntegrationMapping(const DiffractionExperiment& experiment,
                         const PixelMask& mask,
                         size_t nthreads = 0);
    // The same mapping, with the geometry of the pixels taken from `cache` when it holds this geometry
    // (AzimuthalIntegrationGeometryCache), and left there for the next one when it does not.
    AzimuthalIntegrationMapping(const DiffractionExperiment& experiment,
                                const PixelMask& mask,
                                AzimuthalIntegrationGeometryCache &cache,
                                size_t nthreads = 0);

    [[nodiscard]] uint16_t GetBinNumber() const;
    [[nodiscard]] const std::vector<uint16_t>& GetPixelToBin() const;
    // pixel_to_bin as runs of consecutive pixels sharing a bin, in pixel order: a loop over the image that
    // works ring by ring walks these instead of looking every pixel up. Built on the first call, once for
    // all the workers sharing the mapping (4 bytes a run, about 7 MB on a 16 Mpx detector with 500 bins).
    [[nodiscard]] const std::vector<PixelBinRun>& GetPixelBinRuns() const;
    [[nodiscard]] const std::vector<float> &GetBinToQ() const;
    [[nodiscard]] const std::vector<float> &GetBinToD() const;
    [[nodiscard]] const std::vector<float> &GetBinToTwoTheta() const;
    [[nodiscard]] const std::vector<float> &GetBinToPhi() const;
    [[nodiscard]] uint16_t QToBin(float q) const;
    [[nodiscard]] const std::vector<float> &Corrections() const;
    [[nodiscard]] const std::vector<float> &Resolution() const;
    [[nodiscard]] uint64_t GetPixelToBinChecksum() const;
    [[nodiscard]] uint64_t GetCorrectionsChecksum() const;
    // Pixels the spot finders must ignore because their resolution falls outside the limits, packed
    // 32 pixels to a word (bit set = ignore), in the finders' own layout.
    [[nodiscard]] std::shared_ptr<const std::vector<uint32_t>>
        ResolutionMaskBits(std::optional<float> high_res, std::optional<float> low_res) const;
    [[nodiscard]] size_t GetWidth() const;
    [[nodiscard]] size_t GetHeight() const;
    [[nodiscard]] const AzimuthalIntegrationSettings& Settings() const;
    // The geometry the rings are drawn in. Its centre need not be the one the crystal is integrated at
    // (Rugnux::RingMappingExperiment).
    [[nodiscard]] const DiffractionGeometry& GetDiffractionGeometry() const;
    [[nodiscard]] int32_t GetAzimuthalBinCount() const;
    [[nodiscard]] int32_t GetQBinCount() const;
    [[nodiscard]] size_t GetNThreads() const;
};
