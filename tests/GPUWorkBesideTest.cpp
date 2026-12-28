// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>
#include "../common/CUDAWrapper.h"

#include <optional>
#include <thread>

// A merge that finds the card full waits for the GPU work running beside it: until the last one
// ends, and not forever.
TEST_CASE("GPUWorkBeside_WaitEndsWithTheWork", "[CUDAMemHelpers]") {
    CHECK(wait_for_gpu_work_beside(std::chrono::seconds(0)));

    std::optional<GPUWorkBeside> work;
    work.emplace();
    CHECK_FALSE(wait_for_gpu_work_beside(std::chrono::seconds(0)));

    std::thread ends([&work] {
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
        work.reset();
    });
    CHECK(wait_for_gpu_work_beside(std::chrono::seconds(60)));
    ends.join();
}

// Work that holds every card (a probe pass) is judged beside the merges of each card on that card's own total:
// a merge on one card leaves the others' room as it is, and a card with no merge, or none to share, takes
// any work.
TEST_CASE("GPUWorkBeside_FitsBesideTheMergesOfEachCard", "[CUDAMemHelpers]") {
    constexpr size_t GB = 1'000'000'000;
    const auto merges = [](size_t total, int n, int unsized_n, size_t bytes) {
        return GPUCardMerges{total, n, unsized_n, bytes};
    };
    CHECK(gpu_work_fits_beside_merges(std::vector<GPUCardMerges>{}, 100 * GB));
    CHECK(gpu_work_fits_beside_merges({merges(0, 3, 3, 0)}, 100 * GB));   // no card
    // One card, as before: within 80% of it, once every merge has said what it holds.
    CHECK(gpu_work_fits_beside_merges({merges(16 * GB, 1, 0, 10 * GB)}, 2 * GB));
    CHECK_FALSE(gpu_work_fits_beside_merges({merges(16 * GB, 1, 0, 10 * GB)}, 3 * GB));
    CHECK_FALSE(gpu_work_fits_beside_merges({merges(16 * GB, 2, 1, 0)}, 1));
    CHECK(gpu_work_fits_beside_merges({merges(16 * GB, 0, 0, 0)}, 12 * GB));
    // Merges on the first card, a bigger second card: only the first's room counts for them.
    CHECK(gpu_work_fits_beside_merges({merges(16 * GB, 1, 0, 10 * GB), merges(80 * GB, 0, 0, 0)}, 2 * GB));
    CHECK_FALSE(gpu_work_fits_beside_merges({merges(16 * GB, 1, 0, 10 * GB), merges(80 * GB, 0, 0, 0)}, 3 * GB));
    // Merges spread over two cards are not added up as if on one: 2 x 8 GB of 16 GB cards leaves room for 4 GB.
    CHECK(gpu_work_fits_beside_merges({merges(16 * GB, 1, 0, 8 * GB), merges(16 * GB, 1, 0, 8 * GB)}, 4 * GB));
    CHECK_FALSE(gpu_work_fits_beside_merges({merges(16 * GB, 1, 0, 8 * GB), merges(16 * GB, 1, 0, 8 * GB)}, 5 * GB));
    // A merge that has not said what it holds keeps the work off every card, its own included.
    CHECK_FALSE(gpu_work_fits_beside_merges({merges(80 * GB, 0, 0, 0), merges(80 * GB, 1, 1, 0)}, 1));
    // Each card on its own total: 10 GB of merges leave 2 GB on a 16 GB card, 54 GB on an 80 GB one.
    CHECK_FALSE(gpu_work_fits_beside_merges({merges(80 * GB, 1, 0, 10 * GB), merges(16 * GB, 1, 0, 10 * GB)}, 3 * GB));
}
