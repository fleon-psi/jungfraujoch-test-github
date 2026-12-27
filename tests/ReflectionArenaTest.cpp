// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <filesystem>

#include "../image_analysis/IntegrationOutcome.h"

TEST_CASE("ReflectionArena: vectors are carved from blocks and the blocks go back", "[ReflectionArena]") {
    ReflectionArena arena;
    const ArenaAllocator<Reflection> alloc(&arena);
    REQUIRE(arena.Bytes() == 0);
    {
        std::vector<ReflectionVector> frames;
        for (int i = 0; i < 100; i++) {
            ReflectionVector v(alloc);
            v.resize(1000, Reflection{.h = static_cast<int16_t>(i)});
            frames.push_back(std::move(v));
        }
        REQUIRE(arena.Bytes() == ReflectionArena::kBlockBytes);   // 8.8 MB fit one block
        for (int i = 0; i < 100; i++)
            REQUIRE(frames[i][999].h == i);
        // Larger than a block: a block of its own, full, so the next vector opens another.
        ReflectionVector big(alloc);
        big.resize(ReflectionArena::kBlockBytes / sizeof(Reflection) + 1);
        ReflectionVector small(alloc);
        small.resize(1);
        REQUIRE(arena.Bytes() > 3 * ReflectionArena::kBlockBytes);
        // The last vector in a block that is not the one being filled frees it...
        big = ReflectionVector(alloc);
        REQUIRE(arena.Bytes() == 2 * ReflectionArena::kBlockBytes);
        // ... and a copy lives on the heap, not in the arena.
        std::vector<Reflection> copy(frames[5].begin(), frames[5].end());
        REQUIRE(copy[0].h == 5);
    }
    // The block being filled is kept for the next vector.
    REQUIRE(arena.Bytes() == ReflectionArena::kBlockBytes);
}

#ifndef _WIN32
TEST_CASE("ReflectionArena: spilled blocks are file mappings that read back", "[ReflectionArena]") {
    const auto dir = std::filesystem::temp_directory_path() / "jfjoch_arena_test";
    std::filesystem::create_directories(dir);
    ReflectionArena arena;
    const ArenaAllocator<Reflection> alloc(&arena);
    ReflectionVector before(alloc);
    before.resize(10, Reflection{.h = 1});
    REQUIRE(!arena.Spilled());
    REQUIRE(arena.SpillTo(dir.string()));
    REQUIRE(arena.Spilled());
    // The block already in memory is kept; the next ones are mappings (the files are unlinked at once,
    // so the directory shows nothing).
    ReflectionVector spilled(alloc);
    spilled.resize(2 * ReflectionArena::kBlockBytes / sizeof(Reflection) + 1);
    for (size_t i = 0; i < spilled.size(); i++)
        spilled[i].I = static_cast<float>(i);
    ReflectionVector small(alloc);
    small.resize(1);
    REQUIRE(arena.Bytes() > 4 * ReflectionArena::kBlockBytes);
    REQUIRE(std::filesystem::is_empty(dir));
    for (size_t i = 0; i < spilled.size(); i += 100'000)
        REQUIRE(spilled[i].I == static_cast<float>(i));
    REQUIRE(before[9].h == 1);
    spilled = ReflectionVector(alloc);   // its mapping goes
    REQUIRE(arena.Bytes() == 2 * ReflectionArena::kBlockBytes);
    std::filesystem::remove_all(dir);
}

TEST_CASE("ReflectionArena: a directory that cannot take the files is an error at allocation", "[ReflectionArena]") {
    ReflectionArena arena;
    const ArenaAllocator<Reflection> alloc(&arena);
    REQUIRE(arena.SpillTo("/nonexistent_directory_for_jfjoch_arena_test"));
    ReflectionVector v(alloc);
    REQUIRE_THROWS_AS(v.resize(10), std::runtime_error);
}
#endif
