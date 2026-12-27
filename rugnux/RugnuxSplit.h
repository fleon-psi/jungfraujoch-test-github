// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

// A split description (docs/RUGNUX_SPLIT.md): a JSON file that names the input files and puts each of their
// images into one group - dark and light, the time points of a pump-probe series. The images are processed
// and scaled together; each group is merged on its own beside the merge of all of them.
//
//   {"files": [{"path": "run1_master.h5", "assign": [{"group": "dark"}]},
//              {"path": "run2_*_master.h5", "assign": [{"group": "dark", "stride": 2},
//                                                      {"group": "light", "stride": 2, "offset": 1}]}]}
//
// An image goes to the first rule of its file's entry that takes it; an image no rule takes is in no group.

// What a rule can ask of one image.
struct SplitImage {
    size_t file = 0;                     // which of the description's files
    int64_t image = 0;                   // its number within that file, from 0
    std::optional<uint64_t> cell;        // JUNGFRAU storage cell, where the file records it
    std::optional<uint64_t> event_code;  // XFEL event code, where the file records it
};

struct SplitRule {
    std::string group;                   // may hold {cell}, {event_code}, {file}
    std::vector<std::pair<int64_t, int64_t>> images;   // inclusive ranges; empty = any image
    int64_t stride = 1;
    std::vector<std::pair<int64_t, int64_t>> offsets{{0, 0}};   // inclusive ranges: the image's place in a stride

    std::vector<uint64_t> cells;         // empty = any cell
    std::optional<uint64_t> event_mask, event_value;
};

struct SplitFileEntry {
    std::string path;                    // as written, a path pattern (*, ? and [...]) relative to the description
    std::vector<SplitRule> rules;
};

class SplitDescription {
    std::vector<SplitFileEntry> entries;
    std::vector<std::string> files;      // the files the entries name, in order
    std::vector<size_t> file_entry;      // the entry each file is under
    std::optional<std::string> reference;   // the group the difference maps are made against; none: the first
public:
    // `base` is the directory relative paths are taken from; the patterns are expanded there.
    static SplitDescription Parse(const nlohmann::json &j, const std::filesystem::path &base);
    static SplitDescription Load(const std::string &path);

    [[nodiscard]] const std::vector<std::string> &Files() const { return files; }
    [[nodiscard]] const std::optional<std::string> &Reference() const { return reference; }
    // The group of an image, nullopt where no rule takes it.
    [[nodiscard]] std::optional<std::string> GroupOf(const SplitImage &image) const;
};

// The groups of a run's images: names in the order they first appear, and for each image its group (-1: none).
struct ImageGroups {
    std::vector<std::string> names;
    std::vector<int32_t> group;
    int32_t reference = 0;               // the reference group: the description's "reference", else the first
};

// Throws where the description's "reference" names no group of the images.
ImageGroups AssignGroups(const SplitDescription &split, const std::vector<SplitImage> &images);

// The groups of the `count` images a run processed, from image `start` every `stride`-th, by their ordinal - as the
// run's outcomes are indexed - from `group`, by image number. -1 past the end of `group`.
std::vector<int32_t> GroupsOfProcessed(const std::vector<int32_t> &group, int64_t start, int64_t stride, size_t count);

// The frames of group `g` in `group` put alternately into two halves, 0 and 1, in the order they come; every other
// frame -1. Merged on their own, the two halves are a null for a difference map with `g`: their map has the noise of
// the data and no change of structure.
std::vector<int32_t> HalvesOf(const std::vector<int32_t> &group, int32_t g);

// Whether `name` matches `pattern`, where * stands for any run of characters, ? for one and [...] for one of a class
// ([abc], [a-z], negated by a leading ! or ^).
bool MatchesFilePattern(const std::string &name, const std::string &pattern);
