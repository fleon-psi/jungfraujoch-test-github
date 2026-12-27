// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>
#include <vector>

#include "JFJochReader.h"
#include "SFRM.h"

// Reads a rotation sweep straight from a directory of Bruker .sfrm frames - what SMART, PROTEUM
// and APEX write - with no conversion step.
//
// The same shape as the other one-file-per-image readers: the sweep's geometry comes from the first
// frame's header, the rotation angle of each image from its own, and images are decoded on demand.
// A Bruker collection directory holds one run per scan, each its own sweep; naming a frame reads its
// run. A raw frame carries no analysis results, so no spots and no reflections.
class JFJochSFRMReader : public JFJochReader {
    std::vector<std::string> files_;
    std::shared_ptr<JFJochReaderDataset> dataset_;
    sfrm::Header header0_;

    bool LoadImage_i(std::shared_ptr<JFJochReaderDataset> &dataset,
                     DataMessage &message,
                     std::vector<uint8_t> &buffer,
                     int64_t image_number,
                     bool update_dataset) override;

    // Decodes one image into the caller's byte buffer and returns the image that points at it. The
    // file is read through scratch, which the caller keeps between frames.
    template <class Buffer>
    CompressedImage DecodeInto(int64_t image_number, Buffer &buffer, std::vector<uint8_t> &scratch) const;

public:
    ~JFJochSFRMReader() override = default;

    // True if the path names something this reader can open: a .sfrm frame, or a directory holding
    // at least one. Cheap - it reads a few bytes.
    static bool CanRead(const std::string &path);

    // path is a directory of .sfrm frames, or one frame inside the run to take the whole run from.
    // stills (--force-still): the frames are independent stills, in file order, whatever angles they state.
    void ReadFiles(const std::string &path, bool stills = false);

    [[nodiscard]] uint64_t GetNumberOfImages() const override;
    void Close() override;


    // Whether the sweep really has an image at this point. A deposited series can be missing frames,
    // and they are kept as gaps so that every image keeps the spindle angle its own header states;
    // ReadRawImage hands such a slot back as "nothing to read".
    [[nodiscard]] bool HasImage(int64_t image_number) const;

    bool ReadRawImage(int64_t image_number, JFJochReaderRawImage &image) override;
    [[nodiscard]] std::vector<SpotToSave> ReadSpots(int64_t image) const override;
};
