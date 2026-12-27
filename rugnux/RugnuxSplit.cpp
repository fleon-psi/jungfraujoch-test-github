// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RugnuxSplit.h"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <stdexcept>

namespace {
    std::runtime_error Error(const std::string &what) {
        return std::runtime_error("Split description: " + what);
    }

    void OnlyKeys(const nlohmann::json &j, const std::vector<std::string> &allowed, const std::string &where) {
        if (!j.is_object())
            throw Error(where + " must be a JSON object");
        for (const auto &[key, value]: j.items())
            if (std::find(allowed.begin(), allowed.end(), key) == allowed.end())
                throw Error("unknown key \"" + key + "\" in " + where);
    }

    int64_t Integer(const nlohmann::json &j, const std::string &where) {
        if (!j.is_number_integer())
            throw Error(where + " must be an integer");
        return j.get<int64_t>();
    }

    uint64_t Unsigned(const nlohmann::json &j, const std::string &where) {
        const int64_t v = Integer(j, where);
        if (v < 0)
            throw Error(where + " must not be negative");
        return static_cast<uint64_t>(v);
    }

    // "0-999, 2500" (or a single number) into inclusive ranges; `key` is what they are, for the message.
    void ParseRanges(const std::string &text, const std::string &key, std::vector<std::pair<int64_t, int64_t>> &out) {
        size_t pos = 0;
        while (pos <= text.size()) {
            const size_t comma = std::min(text.find(',', pos), text.size());
            std::string item = text.substr(pos, comma - pos);
            item.erase(std::remove_if(item.begin(), item.end(), ::isspace), item.end());
            if (!item.empty()) {
                const size_t dash = item.find('-', 1);
                try {
                    size_t used = 0;
                    const int64_t first = std::stoll(item.substr(0, dash), &used);
                    const int64_t last = dash == std::string::npos ? first : std::stoll(item.substr(dash + 1));
                    if (first < 0 || last < first)
                        throw std::invalid_argument("");
                    out.emplace_back(first, last);
                } catch (const std::exception &) {
                    throw Error("\"" + item + "\" in \"" + key + "\" is not a number or a range first-last");
                }
            }
            pos = comma + 1;
        }
    }

    // "images" or "offset": a number, a string like "0-999, 2500", or a list of numbers and such strings.
    std::vector<std::pair<int64_t, int64_t>> Ranges(const nlohmann::json &j, const std::string &key,
                                                    const std::string &where) {
        std::vector<std::pair<int64_t, int64_t>> out;
        const auto one = [&](const nlohmann::json &x) {
            if (x.is_string())
                ParseRanges(x.get<std::string>(), key, out);
            else if (x.is_number_integer()) {
                const auto n = static_cast<int64_t>(Unsigned(x, "a number in \"" + key + "\" of " + where));
                out.emplace_back(n, n);
            } else
                throw Error("\"" + key + "\" in " + where + " must be a number, a string like \"0-9, 25\" or a list");
        };
        if (j.is_array())
            for (const auto &x: j)
                one(x);
        else
            one(j);
        if (out.empty())
            throw Error("\"" + key + "\" in " + where + " names no number");
        return out;
    }

    SplitRule ParseRule(const nlohmann::json &j, const std::string &where) {
        OnlyKeys(j, {"group", "images", "stride", "offset", "cells", "event_code"}, where);
        SplitRule rule;
        if (!j.contains("group") || !j["group"].is_string() || j["group"].get<std::string>().empty())
            throw Error(where + " needs a \"group\" name");
        rule.group = j["group"].get<std::string>();
        for (size_t open = rule.group.find('{'); open != std::string::npos; open = rule.group.find('{', open + 1)) {
            const size_t close = rule.group.find('}', open);
            const std::string field = rule.group.substr(open, close == std::string::npos ? close : close - open + 1);
            if (field != "{cell}" && field != "{event_code}" && field != "{file}")
                throw Error("group name \"" + rule.group + "\" in " + where
                            + ": only {cell}, {event_code} and {file} can be filled in");
        }
        if (j.contains("images"))
            rule.images = Ranges(j["images"], "images", where);
        if (j.contains("stride")) {
            rule.stride = Integer(j["stride"], "\"stride\" in " + where);
            if (rule.stride < 1)
                throw Error("\"stride\" in " + where + " must be at least 1");
        }
        if (j.contains("offset"))
            rule.offsets = Ranges(j["offset"], "offset", where);
        if (j.contains("cells")) {
            if (!j["cells"].is_array() || j["cells"].empty())
                throw Error("\"cells\" in " + where + " must be a list of storage cell numbers");
            for (const auto &x: j["cells"])
                rule.cells.push_back(Unsigned(x, "a cell in " + where));
        }
        if (j.contains("event_code")) {
            const auto &e = j["event_code"];
            OnlyKeys(e, {"mask", "value"}, "\"event_code\" of " + where);
            if (!e.contains("mask") || !e.contains("value"))
                throw Error("\"event_code\" in " + where + " needs a \"mask\" and a \"value\"");
            rule.event_mask = Unsigned(e["mask"], "\"mask\" in " + where);
            rule.event_value = Unsigned(e["value"], "\"value\" in " + where);
        }
        return rule;
    }

    bool HasWildcard(const std::string &s) {
        return s.find_first_of("*?[") != std::string::npos;
    }

    // The files a path names: itself, or where a part of it holds *, ? or [...], the files that match, sorted by
    // path. A part with a wildcard is matched against the entries of each directory reached so far: the last part
    // against files, the others against directories. Only the path as written is a pattern, not `base`.
    std::vector<std::string> ExpandPath(const std::string &path, const std::filesystem::path &base) {
        const std::filesystem::path written(path);
        const std::filesystem::path full = written.is_relative() ? base / written : written;
        if (!HasWildcard(path)) {
            if (!std::filesystem::is_regular_file(full))
                throw Error(full.string() + " is not a file");
            return {full.string()};
        }
        std::vector<std::filesystem::path> reached{written.is_relative() ? base : std::filesystem::path()};
        // path::iterator is only an input iterator in libc++ (macOS), so std::prev(end()) does not compile there
        for (auto part = written.begin(); part != written.end(); ++part) {
            const bool last = std::next(part) == written.end();
            const std::string pattern = part->string();
            std::vector<std::filesystem::path> next;
            for (const auto &dir: reached) {
                if (!HasWildcard(pattern)) {
                    next.push_back(dir / *part);
                    continue;
                }
                std::error_code ec;
                for (const auto &e: std::filesystem::directory_iterator(dir, ec)) {
                    const bool wanted = last ? e.is_regular_file(ec) : e.is_directory(ec);
                    if (wanted && MatchesFilePattern(e.path().filename().string(), pattern))
                        next.push_back(e.path());
                }
            }
            reached = std::move(next);
        }
        std::vector<std::string> out;
        for (const auto &f: reached)
            if (std::filesystem::is_regular_file(f))
                out.push_back(f.string());
        std::sort(out.begin(), out.end());
        if (out.empty())
            throw Error("no file matches " + path + (written.is_relative() ? " in " + base.string() : ""));
        return out;
    }

    bool InRanges(int64_t image, const std::vector<std::pair<int64_t, int64_t>> &ranges) {
        return std::any_of(ranges.begin(), ranges.end(),
                           [image](const auto &r) { return image >= r.first && image <= r.second; });
    }

    // Whether `image` is at one of the offsets `first`-`last` of a period of `stride` images: at least `first`, and
    // (image - o) a multiple of `stride` for some o of the range.
    bool InOffsets(int64_t image, int64_t stride, const std::vector<std::pair<int64_t, int64_t>> &offsets) {
        return std::any_of(offsets.begin(), offsets.end(), [&](const auto &r) {
            return image >= r.first && (image - r.first) % stride <= r.second - r.first;
        });
    }

    void Fill(std::string &name, const std::string &field, const std::string &value) {
        for (size_t pos = name.find(field); pos != std::string::npos; pos = name.find(field, pos + value.size()))
            name.replace(pos, field.size(), value);
    }

    // The file's name without its directory, extension and a "_master" ending: what {file} stands for.
    std::string FileLabel(const std::string &path) {
        std::string stem = std::filesystem::path(path).stem().string();
        const std::string master = "_master";
        if (stem.size() > master.size() && stem.ends_with(master))
            stem.resize(stem.size() - master.size());
        return stem;
    }
}

namespace {
    // The position after the ']' that closes the class `pattern[p]` = '[' opens, npos where none does. A ']' right
    // after the '[' (or after its negation, '!' or '^') is a member, not the end.
    size_t ClassEnd(const std::string &pattern, size_t p) {
        size_t i = p + 1;
        if (i < pattern.size() && (pattern[i] == '!' || pattern[i] == '^'))
            i++;
        const size_t close = pattern.find(']', i + 1);
        return close == std::string::npos ? close : close + 1;
    }

    // Whether `c` is in the class from `pattern[p]` = '[' to `end`: [abc], [a-z], [!a-z] or [^a-z].
    bool InClass(const std::string &pattern, size_t p, size_t end, char c) {
        size_t i = p + 1;
        const bool negate = pattern[i] == '!' || pattern[i] == '^';
        if (negate)
            i++;
        bool found = false;
        for (; i < end - 1; i++)
            if (i + 2 < end - 1 && pattern[i + 1] == '-') {
                found = found || (c >= pattern[i] && c <= pattern[i + 2]);
                i += 2;
            } else
                found = found || c == pattern[i];
        return found != negate;
    }
}

bool MatchesFilePattern(const std::string &name, const std::string &pattern) {
    // Greedy match with one backtrack point, at the last *. A '[' that no ']' closes is an ordinary character.
    size_t n = 0, p = 0, star = std::string::npos, star_n = 0;
    while (n < name.size()) {
        if (p < pattern.size() && pattern[p] == '*') {
            star = p++;
            star_n = n;
            continue;
        }
        bool step = false;
        size_t next = p + 1;
        if (p < pattern.size()) {
            const size_t class_end = pattern[p] == '[' ? ClassEnd(pattern, p) : std::string::npos;
            if (class_end != std::string::npos) {
                step = InClass(pattern, p, class_end, name[n]);
                next = class_end;
            } else
                step = pattern[p] == '?' || pattern[p] == name[n];
        }
        if (step) {
            n++;
            p = next;
        } else if (star != std::string::npos) {
            p = star + 1;
            n = ++star_n;
        } else
            return false;
    }
    while (p < pattern.size() && pattern[p] == '*')
        p++;
    return p == pattern.size();
}

SplitDescription SplitDescription::Parse(const nlohmann::json &j, const std::filesystem::path &base) {
    OnlyKeys(j, {"files", "reference"}, "the description");
    if (!j.contains("files") || !j["files"].is_array() || j["files"].empty())
        throw Error("\"files\" must be a list with at least one entry");
    SplitDescription out;
    if (j.contains("reference")) {
        if (!j["reference"].is_string() || j["reference"].get<std::string>().empty())
            throw Error("\"reference\" must be the name of a group");
        out.reference = j["reference"].get<std::string>();
    }
    for (size_t e = 0; e < j["files"].size(); e++) {
        const auto &entry = j["files"][e];
        const std::string where = "files[" + std::to_string(e) + "]";
        OnlyKeys(entry, {"path", "assign"}, where);
        if (!entry.contains("path") || !entry["path"].is_string())
            throw Error(where + " needs a \"path\"");
        if (!entry.contains("assign") || !entry["assign"].is_array() || entry["assign"].empty())
            throw Error(where + " needs an \"assign\" list with at least one rule");
        SplitFileEntry f{entry["path"].get<std::string>(), {}};
        for (size_t r = 0; r < entry["assign"].size(); r++)
            f.rules.push_back(ParseRule(entry["assign"][r], where + ".assign[" + std::to_string(r) + "]"));
        // A file two entries name belongs to the first.
        for (const auto &file: ExpandPath(f.path, base))
            if (std::find(out.files.begin(), out.files.end(), file) == out.files.end()) {
                out.files.push_back(file);
                out.file_entry.push_back(out.entries.size());
            }
        out.entries.push_back(std::move(f));
    }
    return out;
}

SplitDescription SplitDescription::Load(const std::string &path) {
    std::ifstream in(path);
    if (!in)
        throw Error("cannot open " + path);
    nlohmann::json j;
    try {
        j = nlohmann::json::parse(in, nullptr, true, /*ignore_comments=*/true);
    } catch (const nlohmann::json::exception &e) {
        throw Error(path + " is not valid JSON: " + e.what());
    }
    return Parse(j, std::filesystem::absolute(path).parent_path());
}

std::optional<std::string> SplitDescription::GroupOf(const SplitImage &image) const {
    const std::string &file = files.at(image.file);
    for (const auto &rule: entries.at(file_entry.at(image.file)).rules) {
        if (!rule.images.empty() && !InRanges(image.image, rule.images))
            continue;
        if (!InOffsets(image.image, rule.stride, rule.offsets))
            continue;
        if (!rule.cells.empty()) {
            if (!image.cell)
                throw Error(file + " records no storage cell for its images, so \"cells\" cannot be used for it");
            if (std::find(rule.cells.begin(), rule.cells.end(), *image.cell) == rule.cells.end())
                continue;
        }
        if (rule.event_mask) {
            if (!image.event_code)
                throw Error(file + " records no event code for its images, so \"event_code\" cannot be used for it");
            if ((*image.event_code & *rule.event_mask) != *rule.event_value)
                continue;
        }
        std::string name = rule.group;
        if (name.find("{cell}") != std::string::npos) {
            if (!image.cell)
                throw Error(file + " records no storage cell for its images, so {cell} cannot be filled in");
            Fill(name, "{cell}", std::to_string(*image.cell));
        }
        if (name.find("{event_code}") != std::string::npos) {
            if (!image.event_code)
                throw Error(file + " records no event code for its images, so {event_code} cannot be filled in");
            Fill(name, "{event_code}", std::to_string(*image.event_code));
        }
        Fill(name, "{file}", FileLabel(file));
        return name;
    }
    return std::nullopt;
}

ImageGroups AssignGroups(const SplitDescription &split, const std::vector<SplitImage> &images) {
    ImageGroups out;
    out.group.reserve(images.size());
    for (const auto &image: images) {
        const auto name = split.GroupOf(image);
        if (!name) {
            out.group.push_back(-1);
            continue;
        }
        auto it = std::find(out.names.begin(), out.names.end(), *name);
        if (it == out.names.end())
            it = out.names.insert(out.names.end(), *name);
        out.group.push_back(static_cast<int32_t>(it - out.names.begin()));
    }
    // A group's files are <prefix>_<group> and, with a model, that with these endings (RugnuxOutputFiles.cpp); the run's
    // own are <prefix> with them. Two outputs under one name would overwrite each other.
    const auto refuse = [&](const std::string &name, const std::string &other) {
        if (std::find(out.names.begin(), out.names.end(), name) != out.names.end())
            throw Error("the group name \"" + name + "\" is also the name of a file of " + other);
    };
    for (const std::string file: {"maps", "refined_maps", "model", "refined_model"}) {
        refuse(file, "the whole run");
        for (const auto &n: out.names)
            refuse(n + "_" + file, "the group \"" + n + "\"");
    }
    for (const std::string file: {"mr", "unmerged"})
        refuse(file, "the whole run");
    for (const auto &n: out.names)
        refuse(n + "_diff", "the group \"" + n + "\"");
    if (const auto &ref = split.Reference()) {
        const auto it = std::find(out.names.begin(), out.names.end(), *ref);
        if (it == out.names.end()) {
            std::string names;
            for (const auto &n: out.names)
                names += (names.empty() ? "" : ", ") + n;
            throw Error("the reference group \"" + *ref + "\" is not a group of any image (the groups: " + names
                        + ")");
        }
        out.reference = static_cast<int32_t>(it - out.names.begin());
    }
    return out;
}
