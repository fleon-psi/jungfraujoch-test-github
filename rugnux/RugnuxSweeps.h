// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "../common/DiffractionExperiment.h"

// The rotation sweeps a rugnux command line names, decided from the files in the order given:
//   - frame files (CBF, marCCD, SMV, Bruker SFRM): one sweep per file-name template - the name with its last run of
//     digits, the frame number, taken out. Any frame of a sweep names the whole sweep, so several frames
//     of one template are one sweep;
//   - masters: one sweep per rotation scan - a master is one sweep, or one per scan where it holds several
//     (JFJochReaderDataset::scans), also when it is the only input. Several stills masters stay one stills
//     run, as before, and a mix of rotation and stills masters is refused.
// Sweeps at different wavelengths are refused. Nothing is planned for a single input of one scan, or for inputs
// only the stills readers take (XFEL HDF5, CXI, XTC): those are read as they always were.

// What the planner needs to know about one input. `frame_template` is empty for anything but a frame
// file; `rotation` and `wavelength_A` are asked only of the input that stands for a sweep.
struct RugnuxInputDescription {
    std::string frame_template;
    bool foreign = false;        // read only by the stills readers (XFEL HDF5, CXI, XTC)
    bool rotation = false;
    double wavelength_A = 0.0;
    int64_t images = 0;          // the frames of the sweep
    double increment_deg = 0.0;  // ... and the rotation of one of them
    // A master holding several rotation scans (JFJochReaderDataset::scans): the frames of each, [first, end).
    // Empty for one scan.
    std::vector<std::pair<int64_t, int64_t>> scans;
};

struct RugnuxSweep {
    std::string input;           // the file the sweep is read from: its first frame given, or its master
    std::string label;           // the frame template or the master, for messages
    bool frames = false;         // a sweep of frame files (label is its template)
    int64_t images = 0;          // its frames, as its file gives them (0: not known)
    double increment_deg = 0.0;  // ... and the rotation of one of them
    // One scan of a master holding several: its frames [first_image, end_image) of the file. end_image -1: the
    // sweep is the whole input.
    int64_t first_image = 0;
    int64_t end_image = -1;
};

struct RugnuxSweepPlan {
    // Empty: the inputs are read together as before (one input, a stills run, or a mix the readers refuse).
    std::vector<RugnuxSweep> sweeps;
    double wavelength_A = 0.0;   // of every sweep, where there are several
};

// `describe_file` says what an input is from its name and contents without reading the sweep (its
// frame template, or whether it is only for the stills readers); `describe_sweeps` reads the inputs that
// stand for sweeps for their rotation and wavelength, one description per input in the order given. Each
// input is described once. Throws std::runtime_error, with a message for the user, on a mix of rotation
// sweeps and stills, or on sweeps at different wavelengths.
RugnuxSweepPlan PlanRugnuxSweeps(
        const std::vector<std::string> &inputs,
        const std::function<RugnuxInputDescription(const std::string &)> &describe_file,
        const std::function<std::vector<RugnuxInputDescription>(const std::vector<std::string> &)> &describe_sweeps);

// The template of a frame file name, with its directory: the last run of digits in the name replaced by
// '#' characters, one per digit ("/d/x_1_0001.cbf" -> "/d/x_1_####.cbf"). Empty for a name with no digits.
std::string RugnuxFrameTemplate(const std::string &path);

// The sweeps beside the given ones that were not given: frame templates of `extensions` (lower case, with
// the dot; a trailing ".gz" is looked through) in the directories of the frame sweeps, and other
// "*_master.h5" files beside the given masters - one line each, for the log. Only the inputs given are
// processed; these are named so that a sweep left out by accident shows.
std::vector<std::string> RugnuxSiblingSweeps(const RugnuxSweepPlan &plan, const std::vector<std::string> &extensions);

// The inputs of one stills run (--force-still) grouped by setup - detector, wavelength, distance and beam centre
// (JFJochMultiReader::SameGeometry) - as indices into `setups`, one per input: each group in the order given, the
// groups in the order of their first input. A stills run refines one geometry for all its frames, so each group is
// processed on its own and the groups are merged together.
std::vector<std::vector<size_t>> GroupStillsBySetup(const std::vector<DiffractionExperiment> &setups);
