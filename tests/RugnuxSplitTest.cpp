// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <filesystem>
#include <fstream>

#include "../rugnux/RugnuxSplit.h"

namespace {
    // A directory with files of these names (which may hold subdirectories), removed again at the end of the test.
    struct FileDir {
        std::filesystem::path dir;
        explicit FileDir(const std::vector<std::string> &names) {
            static int n = 0;
            dir = std::filesystem::temp_directory_path() / ("rugnux_split_test_" + std::to_string(n++));
            std::filesystem::remove_all(dir);
            std::filesystem::create_directories(dir);
            for (const auto &n: names) {
                std::filesystem::create_directories((dir / n).parent_path());
                std::ofstream(dir / n).put('x');
            }
        }
        ~FileDir() { std::filesystem::remove_all(dir); }
    };

    std::string Group(const SplitDescription &s, size_t file, int64_t image, std::optional<uint64_t> cell = {},
                      std::optional<uint64_t> event_code = {}) {
        return s.GroupOf(SplitImage{file, image, cell, event_code}).value_or("-");
    }
}

TEST_CASE("SplitFilePattern", "[RugnuxSplit]") {
    CHECK(MatchesFilePattern("run0001_master.h5", "run*_master.h5"));
    CHECK(MatchesFilePattern("run0001_master.h5", "run000?_master.h5"));
    CHECK(MatchesFilePattern("a", "*"));
    CHECK(MatchesFilePattern("abcabc", "*abc"));
    CHECK_FALSE(MatchesFilePattern("run0001_data_000001.h5", "run*_master.h5"));
    CHECK_FALSE(MatchesFilePattern("run01_master.h5", "run000?_master.h5"));
}

TEST_CASE("SplitFilePatternClasses", "[RugnuxSplit]") {
    CHECK(MatchesFilePattern("set3_process.h5", "set[0-9]_process.h5"));
    CHECK(MatchesFilePattern("setb_process.h5", "set[abc]_process.h5"));
    CHECK_FALSE(MatchesFilePattern("setx_process.h5", "set[0-9]_process.h5"));
    CHECK_FALSE(MatchesFilePattern("set12_process.h5", "set[0-9]_process.h5"));   // one character only
    CHECK(MatchesFilePattern("set12_process.h5", "set[0-9]*_process.h5"));
    CHECK(MatchesFilePattern("setx_process.h5", "set[!0-9]_process.h5"));
    CHECK(MatchesFilePattern("setx_process.h5", "set[^0-9]_process.h5"));
    CHECK_FALSE(MatchesFilePattern("set5_process.h5", "set[!0-9]_process.h5"));
    CHECK(MatchesFilePattern("a]b", "a[]]b"));            // a ']' first in the class is a member
    CHECK(MatchesFilePattern("a-b", "a[x-]b"));           // so is a '-' last
    CHECK(MatchesFilePattern("a[b", "a[b"));              // an unclosed '[' is an ordinary character
    CHECK(MatchesFilePattern("run_a1_b2.h5", "*[a-z][0-9]*[0-9].h5"));
}

TEST_CASE("SplitPathWildcardsInDirectories", "[RugnuxSplit]") {
    FileDir d({"day2/run1/s1_process.h5", "day1/run2/s2_process.h5", "day1/run1/s1_process.h5",
               "day1/run1/s10_process.h5", "day1/run1/notes.txt", "day1/s1_process.h5"});
    const auto parse = [&](const std::string &path) {
        return SplitDescription::Parse(nlohmann::json::parse(R"({"files": [{"path": ")" + path
                                                             + R"(", "assign": [{"group": "x"}]}]})"), d.dir);
    };
    const auto names = [&](const SplitDescription &s) {
        std::vector<std::string> out;
        for (const auto &f: s.Files())
            out.push_back(std::filesystem::path(f).lexically_relative(d.dir).generic_string());
        return out;
    };
    // Sorted by path, whatever order the directories were made or listed in
    CHECK(names(parse("*/*/*_process.h5")) == std::vector<std::string>{
            "day1/run1/s10_process.h5", "day1/run1/s1_process.h5", "day1/run2/s2_process.h5",
            "day2/run1/s1_process.h5"});
    CHECK(names(parse("day1/*/s[0-9]_process.h5")) == std::vector<std::string>{
            "day1/run1/s1_process.h5", "day1/run2/s2_process.h5"});
    CHECK(names(parse("day?/run1/s1_process.h5")) == std::vector<std::string>{
            "day1/run1/s1_process.h5", "day2/run1/s1_process.h5"});
    // An absolute pattern
    CHECK(names(parse((d.dir / "day[2]" / "run*" / "*.h5").generic_string())) == std::vector<std::string>{
            "day2/run1/s1_process.h5"});
    // A pattern that matches nothing is an error that names it
    CHECK_THROWS_WITH(parse("day*/run9/*.h5"), Catch::Matchers::ContainsSubstring("day*/run9/*.h5"));
}

TEST_CASE("SplitOffsetRanges", "[RugnuxSplit]") {
    FileDir d({"a.h5"});
    const auto s = SplitDescription::Parse(nlohmann::json::parse(R"({"files": [{"path": "a.h5", "assign": [
        {"group": "pumped", "stride": 16, "offset": "2-4"},
        {"group": "late", "stride": 16, "offset": [6, "8-9"]},
        {"group": "rest"}]}]})"), d.dir);
    CHECK(Group(s, 0, 0) == "rest");
    CHECK(Group(s, 0, 2) == "pumped");
    CHECK(Group(s, 0, 4) == "pumped");
    CHECK(Group(s, 0, 5) == "rest");
    CHECK(Group(s, 0, 18) == "pumped");
    CHECK(Group(s, 0, 20) == "pumped");
    CHECK(Group(s, 0, 21) == "rest");
    CHECK(Group(s, 0, 6) == "late");
    CHECK(Group(s, 0, 7) == "rest");
    CHECK(Group(s, 0, 25) == "late");
    CHECK(Group(s, 0, 22) == "late");

    // A single number, as before, and as a string
    const auto one = SplitDescription::Parse(nlohmann::json::parse(R"({"files": [{"path": "a.h5", "assign": [
        {"group": "x", "stride": 4, "offset": 3}, {"group": "y", "stride": 4, "offset": "1"}]}]})"), d.dir);
    CHECK(Group(one, 0, 3) == "x");
    CHECK(Group(one, 0, 7) == "x");
    CHECK(Group(one, 0, 1) == "y");
    CHECK(Group(one, 0, 2) == "-");

    // Without a stride every image from the range's start is taken
    const auto all = SplitDescription::Parse(nlohmann::json::parse(R"({"files": [{"path": "a.h5", "assign": [
        {"group": "x", "offset": "5-6"}]}]})"), d.dir);
    CHECK(Group(all, 0, 4) == "-");
    CHECK(Group(all, 0, 5) == "x");
    CHECK(Group(all, 0, 100) == "x");

    const auto parse = [&](const std::string &offset) {
        return SplitDescription::Parse(nlohmann::json::parse(R"({"files": [{"path": "a.h5", "assign": [
            {"group": "x", "stride": 4, "offset": )" + offset + "}]}]}"), d.dir);
    };
    CHECK_THROWS_WITH(parse(R"("3-1")"), Catch::Matchers::ContainsSubstring("\"3-1\" in \"offset\""));
    CHECK_THROWS(parse("-1"));
    CHECK_THROWS(parse(R"("a-b")"));
    CHECK_THROWS(parse("1.5"));
    CHECK_THROWS(parse("[]"));
    CHECK_THROWS(parse(R"({"from": 1})"));
}

TEST_CASE("SplitFilesInOrder", "[RugnuxSplit]") {
    FileDir d({"run2_master.h5", "run1_master.h5", "dark_master.h5", "notes.txt"});
    const auto s = SplitDescription::Parse(nlohmann::json::parse(R"({"files": [
        {"path": "dark_master.h5", "assign": [{"group": "dark"}]},
        {"path": "*_master.h5", "assign": [{"group": "light"}]}]})"), d.dir);
    // The first entry keeps its file; the pattern adds the others, by name.
    REQUIRE(s.Files().size() == 3);
    CHECK(std::filesystem::path(s.Files()[0]).filename() == "dark_master.h5");
    CHECK(std::filesystem::path(s.Files()[1]).filename() == "run1_master.h5");
    CHECK(std::filesystem::path(s.Files()[2]).filename() == "run2_master.h5");
    CHECK(Group(s, 0, 5) == "dark");
    CHECK(Group(s, 2, 5) == "light");
}

TEST_CASE("SplitStrideAndImages", "[RugnuxSplit]") {
    FileDir d({"a_master.h5"});
    const auto s = SplitDescription::Parse(nlohmann::json::parse(R"({"files": [{"path": "a_master.h5", "assign": [
        {"group": "skip", "images": "0-9, 50"},
        {"group": "dark", "stride": 2},
        {"group": "light", "stride": 2, "offset": 1, "images": [11, "13-15"]}]}]})"), d.dir);
    CHECK(Group(s, 0, 3) == "skip");
    CHECK(Group(s, 0, 50) == "skip");
    CHECK(Group(s, 0, 10) == "dark");
    CHECK(Group(s, 0, 12) == "dark");
    CHECK(Group(s, 0, 11) == "light");
    CHECK(Group(s, 0, 15) == "light");
    CHECK(Group(s, 0, 17) == "-");   // odd, but not among the light images
}

TEST_CASE("SplitCellsAndTemplates", "[RugnuxSplit]") {
    FileDir d({"run7_master.h5"});
    const auto s = SplitDescription::Parse(nlohmann::json::parse(R"({"files": [{"path": "run7_master.h5", "assign": [
        {"group": "dark", "cells": [0, 1, 2, 3]},
        {"group": "unused", "cells": [15]},
        {"group": "{file}_cell{cell}"}]}]})"), d.dir);
    CHECK(Group(s, 0, 0, 2) == "dark");
    CHECK(Group(s, 0, 0, 15) == "unused");
    CHECK(Group(s, 0, 0, 7) == "run7_cell7");
    // A rule on the cells of a file that records none is an error, not a silent "no group".
    CHECK_THROWS(Group(s, 0, 0));
}

TEST_CASE("SplitEventCode", "[RugnuxSplit]") {
    FileDir d({"xfel.h5"});
    const auto s = SplitDescription::Parse(nlohmann::json::parse(R"({"files": [{"path": "xfel.h5", "assign": [
        {"group": "light", "event_code": {"mask": 8, "value": 8}},
        {"group": "dark"}]}]})"), d.dir);
    CHECK(Group(s, 0, 0, {}, 0x0c) == "light");
    CHECK(Group(s, 0, 0, {}, 0x04) == "dark");
}

TEST_CASE("SplitAssignGroups", "[RugnuxSplit]") {
    FileDir d({"a.h5", "b.h5"});
    const auto s = SplitDescription::Parse(nlohmann::json::parse(R"({"files": [
        {"path": "a.h5", "assign": [{"group": "dark"}]},
        {"path": "b.h5", "assign": [{"group": "light", "stride": 2}, {"group": "dark", "stride": 2, "offset": 1}]}]})"),
        d.dir);
    const auto g = AssignGroups(s, {{0, 0}, {1, 0}, {1, 1}, {1, 2}});
    REQUIRE(g.names == std::vector<std::string>{"dark", "light"});
    CHECK(g.group == std::vector<int32_t>{0, 1, 0, 1});
}

// Two outputs of a run never share a file: a group's maps, models and difference map are named after it, the run's own
// after the prefix alone.
TEST_CASE("SplitGroupNamesShareNoFile", "[RugnuxSplit]") {
    FileDir d({"a.h5", "b.h5", "c.h5"});
    const auto assign = [&](const std::string &second, const std::string &third) {
        const auto s = SplitDescription::Parse(nlohmann::json::parse(R"({"files": [
            {"path": "a.h5", "assign": [{"group": "dark"}]},
            {"path": "b.h5", "assign": [{"group": ")" + second + R"("}]},
            {"path": "c.h5", "assign": [{"group": ")" + third + R"("}]}]})"), d.dir);
        return AssignGroups(s, {{0, 0}, {1, 0}, {2, 0}});
    };
    CHECK_THROWS_WITH(assign("light", "light_diff"), Catch::Matchers::ContainsSubstring("\"light_diff\"")
                                                     && Catch::Matchers::ContainsSubstring("the group \"light\""));
    CHECK_THROWS(assign("light_refined_maps", "light"));
    CHECK_THROWS_WITH(assign("light", "maps"), Catch::Matchers::ContainsSubstring("the whole run"));
    CHECK_THROWS(assign("light", "unmerged"));
    // The endings on their own clash with nothing
    CHECK(assign("light_diff", "diff").names == std::vector<std::string>{"dark", "light_diff", "diff"});
    CHECK(assign("light_1ps", "light_10ps").names.size() == 3);
}

TEST_CASE("SplitGroupsOfProcessed", "[RugnuxSplit]") {
    // Groups by image number; a run from image 1 every 2nd has its outcomes by ordinal: images 1, 3, 5, 7.
    const std::vector<int32_t> group = {0, 1, 0, 1, -1, 0};
    CHECK(GroupsOfProcessed(group, 1, 2, 4) == std::vector<int32_t>{1, 1, 0, -1});
    CHECK(GroupsOfProcessed(group, 0, 1, 6) == group);
}

TEST_CASE("SplitHalvesOf", "[RugnuxSplit]") {
    CHECK(HalvesOf({0, 1, 0, 0, -1, 0, 1}, 0) == std::vector<int32_t>{0, -1, 1, 0, -1, 1, -1});
    CHECK(HalvesOf({0, 1, 1}, 1) == std::vector<int32_t>{-1, 0, 1});
}

TEST_CASE("SplitRefusals", "[RugnuxSplit]") {
    FileDir d({"a.h5"});
    const auto parse = [&](const std::string &text) {
        return SplitDescription::Parse(nlohmann::json::parse(text), d.dir);
    };
    CHECK_THROWS(parse(R"({"files": []})"));
    CHECK_THROWS(parse(R"({"files": [{"path": "missing.h5", "assign": [{"group": "x"}]}]})"));
    CHECK_THROWS(parse(R"({"files": [{"path": "z*.h5", "assign": [{"group": "x"}]}]})"));
    CHECK_THROWS(parse(R"({"files": [{"path": "a.h5", "assign": []}]})"));
    CHECK_THROWS(parse(R"({"files": [{"path": "a.h5", "assign": [{"group": "x", "strde": 2}]}]})"));
    CHECK_THROWS(parse(R"({"files": [{"path": "a.h5", "assign": [{"group": "x", "stride": 0}]}]})"));
    CHECK_THROWS(parse(R"({"files": [{"path": "a.h5", "assign": [{"group": "x", "images": "5-2"}]}]})"));
    CHECK_THROWS(parse(R"({"files": [{"path": "a.h5", "assign": [{"group": "{run}"}]}]})"));
    CHECK_THROWS(parse(R"({"files": [{"path": "a.h5", "assign": [{"group": "x", "event_code": {"mask": 1}}]}]})"));
    CHECK_THROWS(parse(R"({"files": [{"path": "a.h5", "assign": [{"group": "x"}]}], "reference": 1})"));
    CHECK_THROWS(parse(R"({"files": [{"path": "a.h5", "assign": [{"group": "x"}]}], "reference": ""})"));
    CHECK_THROWS(parse(R"({"files": [{"path": "a.h5", "assign": [{"group": "x"}]}], "referense": "x"})"));
}

TEST_CASE("SplitReference", "[RugnuxSplit]") {
    FileDir d({"a.h5"});
    const auto parse = [&](const std::string &reference) {
        return SplitDescription::Parse(nlohmann::json::parse(R"({"files": [{"path": "a.h5", "assign": [
            {"group": "light", "stride": 2}, {"group": "dark"}]}])" + reference + "}"), d.dir);
    };
    const std::vector<SplitImage> images = {{0, 0}, {0, 1}, {0, 2}};
    // Without "reference" the first group is the reference, here the light one
    CHECK(AssignGroups(parse(""), images).reference == 0);
    const auto g = AssignGroups(parse(R"(, "reference": "dark")"), images);
    REQUIRE(g.names == std::vector<std::string>{"light", "dark"});
    CHECK(g.reference == 1);
    // A name no image's group has is an error that names it
    CHECK_THROWS_WITH(AssignGroups(parse(R"(, "reference": "drak")"), images),
                      Catch::Matchers::ContainsSubstring("\"drak\""));
}
