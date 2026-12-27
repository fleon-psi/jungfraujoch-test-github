// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

struct JFJochReaderDataset;

// Where the frames of a one-file-per-image sweep sit on the spindle.
//
// A deposited series of CBF / marCCD / SMV files is not always complete: frames go missing between
// the beamline and the archive, and the numbers that are left are scattered through the range. Every
// one of these formats writes each image's own start angle in its own header, so the sweep is fully
// recoverable - but only if the frames are placed at the angles they state rather than laid out
// end to end. Reading a gapped series as contiguous compresses the sweep: one deposited 179.8 degree
// series of 1108 files out of 1800 came out as 111 degrees, and every frame past the first gap was
// analysed at the wrong spindle angle.
//
// So the sweep is a grid of SLOTS, one per rotation step over the range the headers span, and a frame
// occupies the slot its own angle puts it in. A slot with no file is a missing image, not a compressed
// out one: the reader hands it back as "nothing to read", which every image loop already handles, and
// the goniometer's start + increment * image_number is then the true angle of every image.
namespace sweep {

// What one frame's own header says about where it sits and how the instrument stood while it was
// taken. The last four are not used to place the frame - they are what the whole series has to agree
// on for it to be one sweep at all.
struct Frame {
    std::string path;
    double angle_deg = 0;
    double increment_deg = 0;
    double distance_m = 0;
    double beam_x_px = 0;
    double beam_y_px = 0;
    double wavelength_A = 0;
};

struct Layout {
    std::vector<std::string> files;   // one entry per slot; empty where the series has no frame
    double start_deg = 0;             // angle of slot 0
    double increment_deg = 0;         // one slot, signed with the direction the sweep turns
    size_t present = 0;               // files that are really there (files.size() - the gaps)
    // Read as stills: each slot's own start angle, as its header states it (NaN for a gap). Empty otherwise.
    std::vector<double> stills_angles_deg;
};

// The wedges of a series of frames read as stills, from their start angles: a wedge is an unbroken run of frames
// each one `increment_deg` on from the one before (to a quarter of the step); a frame whose angle goes back, jumps
// or is unknown (NaN) starts the next one. Numbered from `first_wedge` on; -1 for a frame with no angle, and for
// every frame of a series that does not turn (increment 0).
std::vector<int32_t> Wedges(const std::vector<float> &angles_deg, double increment_deg, int32_t first_wedge = 0);

// Place the frames on the sweep they describe. frames must be in collection order (the order the
// file names sort in) and must not be empty.
//
// Throws JFJochException, naming the frames, when the series is not one sweep: when the headers
// disagree about the instrument, when two frames claim the same angle (except one extra file at either
// end, which is left out), or when the angles do not sit
// on a single rotation step - a folder of screening images taken at scattered angles is not a sweep,
// and silently averaging it into one is how such a set comes out as an indexing failure instead of a
// clear refusal.
//
// A series that does not turn at all - one angle repeated, a grid scan or a set of stills - is left
// exactly as it came, one slot per file, with the header's nominal increment.
//
// stills (--force-still): the angles place nothing either - the frames are read as independent stills, so
// a series that goes back (wedges of one crystal written under one name) is laid out as it came, like one
// that does not turn. The instrument still has to agree, as the stills take one geometry for all frames.
//
// logger_name is the reader's own logger, so the gap report names the format the user passed.
Layout Place(const std::vector<Frame> &frames, const std::string &logger_name, bool stills = false);

// Stills read from a series that turned (Layout::stills_angles_deg, a non-zero step): each image's angle and
// wedge, and the spindle - the dataset's goniometer - into the dataset (JFJochReaderDataset::spindle_*). Nothing
// for a series that never turned.
void SetStillsSpindle(JFJochReaderDataset &dataset, const Layout &layout);

// A file of no bytes, as an interrupted copy or a full disk leaves behind. It holds no frame, so a series is read
// as if it were not there: a gap like any other missing frame.
bool IsEmptyFile(const std::string &path);

// The empty files of a series taken out of it, and into empty where that is given.
void TakeOutEmptyFiles(std::vector<std::string> &files, std::vector<std::string> *empty);

// The empty files numbered after the last frame, as a disk that filled up leaves them: nothing in the placed frames
// shows that the series went on, so each gets a slot of its own behind them and the run counts it as missing.
void AppendEmptyFiles(Layout &layout, const std::vector<std::string> &empty);

// Say once that a series has empty files, and which. Nothing where it has none.
void ReportEmptyFiles(const std::vector<std::string> &empty, const std::string &logger_name);

// Call fn(i) for every i in [0, n) on up to 8 threads, handing the indices out in order. For reading
// every frame's header: the threads then read neighbouring files at any moment, so a spinning disk
// sees one sweep through the directory rather than eight positions drifting apart (2400 CBF headers
// from a cold spinning disk: 18 s with each thread striding through its own share, 12 s in order).
void ForEachInOrder(size_t n, const std::function<void(size_t)> &fn);

}  // namespace sweep
