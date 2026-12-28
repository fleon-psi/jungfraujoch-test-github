// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "CUDAWrapper.h"

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <mutex>

// Build-independent: the CUDA build gets get_gpu_names() from CUDAWrapper.cu, the CPU-only build from
// the stub below, and this collapses whichever list came back. Four identical cards read better as
// "4x <name>" than as the same name four times, and a mixed machine keeps one group per model.
std::string get_gpu_description() {
    const auto names = get_gpu_names();

    std::string out;
    for (size_t i = 0; i < names.size();) {
        size_t n = 1;
        while (i + n < names.size() && names[i + n] == names[i])
            n++;
        if (!out.empty())
            out += ", ";
        if (n > 1)
            out += std::to_string(n) + "x ";
        out += names[i];
        i += n;
    }
    return out;
}

namespace {
    // How many probe passes (GPUWorkBeside) and main-line image passes (GPUImagePass) are running, for a
    // thread to wait until none of one kind is. Both put their workers on every card (pin_gpu, round-robin),
    // so one count holds for each card.
    std::mutex gpu_work_m;
    std::condition_variable gpu_work_changed;
    int gpu_work_beside_n = 0, gpu_image_passes_n = 0;

    // The merges on each card (GPUMerge), with the card's total memory; one entry without a card.
    std::vector<GPUCardMerges> &card_merges() {
        static std::vector<GPUCardMerges> cards = [] {
            const int32_t n = get_gpu_count();
            std::vector<GPUCardMerges> v(std::max(n, 1));
            for (int32_t d = 0; d < n; d++)
                v[d].total_bytes = get_gpu_total_memory(d);
            return v;
        }();
        return cards;
    }

    // A card too small for a probe pass beside the main line's image pass, or beside another probe pass:
    // measured on a 16 Mpx detector, two of them together held 8.6 GB. On such a card a probe pass waits,
    // before it starts, for every other one and for the image passes to end, and an image pass for the
    // probe passes - so they take turns, and only when each runs depends on the card, never what it
    // computes. None waits once it is running, so nothing waits in a circle. Both run on every card, so
    // the smallest decides.
    constexpr size_t TAKE_TURNS_BELOW_BYTES = 12'000'000'000ull;
    // Runs in progress whose frames are large enough that their two passes do not fit even a bigger card
    // together (GPUTakeTurns).
    int turns_asked_n = 0;

    bool take_turns() {
        static const bool small = get_gpu_count() > 0 && get_gpu_smallest_total_memory() < TAKE_TURNS_BELOW_BYTES;
        return small || turns_asked_n > 0;
    }

    void remove(int &n) {
        {
            std::lock_guard lock(gpu_work_m);
            --n;
        }
        gpu_work_changed.notify_all();
    }
}

size_t get_gpu_smallest_total_memory() {
    const int32_t n = get_gpu_count();
    size_t smallest = n > 0 ? get_gpu_total_memory(0) : 0;
    for (int32_t d = 1; d < n; d++)
        smallest = std::min(smallest, get_gpu_total_memory(d));
    return smallest;
}

bool gpu_work_fits_beside_merges(const std::vector<GPUCardMerges> &cards, size_t bytes) {
    for (const GPUCardMerges &c : cards)
        if (c.n > 0 && c.total_bytes > 0 && (c.unsized_n > 0 || bytes + c.bytes > c.total_bytes / 5 * 4))
            return false;
    return true;
}

bool gpu_takes_turns() {
    std::lock_guard lock(gpu_work_m);
    return take_turns();
}

GPUTakeTurns::GPUTakeTurns() {
    std::lock_guard lock(gpu_work_m);
    ++turns_asked_n;
}

GPUTakeTurns::~GPUTakeTurns() {
    remove(turns_asked_n);
}

std::string gpu_work_holding() {
    std::lock_guard lock(gpu_work_m);
    int merges_n = 0;
    for (const GPUCardMerges &c : card_merges())
        merges_n += c.n;
    return std::to_string(gpu_image_passes_n) + " image pass(es), " + std::to_string(gpu_work_beside_n)
           + " probe pass(es) beside them and " + std::to_string(merges_n) + " merge(s) of this run hold the card";
}

GPUWorkBeside::GPUWorkBeside(bool after_merges, size_t bytes) {
    std::unique_lock lock(gpu_work_m);
    gpu_work_changed.wait(lock, [after_merges, bytes] {
        return (!take_turns() || (gpu_image_passes_n == 0 && gpu_work_beside_n == 0))
               && (!after_merges || gpu_work_fits_beside_merges(card_merges(), bytes));
    });
    ++gpu_work_beside_n;
}

GPUWorkBeside::~GPUWorkBeside() {
    remove(gpu_work_beside_n);
}

bool gpu_work_fits_beside_merges(size_t bytes) {
    std::lock_guard lock(gpu_work_m);
    return gpu_work_fits_beside_merges(card_merges(), bytes);
}

bool wait_for_gpu_work_beside(std::chrono::seconds timeout) {
    std::unique_lock lock(gpu_work_m);
    return gpu_work_changed.wait_for(lock, timeout, [] { return gpu_work_beside_n == 0; });
}

GPUImagePass::GPUImagePass() {
    std::unique_lock lock(gpu_work_m);
    if (take_turns())
        gpu_work_changed.wait(lock, [] { return gpu_work_beside_n == 0; });
    ++gpu_image_passes_n;
}

GPUImagePass::~GPUImagePass() {
    remove(gpu_image_passes_n);
}

GPUMerge::GPUMerge(int32_t device) : device_(device) {
    std::lock_guard lock(gpu_work_m);
    GPUCardMerges &c = card_merges().at(device_);
    ++c.n;
    ++c.unsized_n;
}

GPUMerge::~GPUMerge() {
    {
        std::lock_guard lock(gpu_work_m);
        GPUCardMerges &c = card_merges()[device_];
        if (bytes_)
            c.bytes -= *bytes_;
        else
            --c.unsized_n;
        --c.n;
    }
    gpu_work_changed.notify_all();
}

void GPUMerge::Holds(size_t bytes) {
    {
        std::lock_guard lock(gpu_work_m);
        GPUCardMerges &c = card_merges()[device_];
        if (bytes_)
            c.bytes -= *bytes_;
        else
            --c.unsized_n;
        c.bytes += bytes;
        bytes_ = bytes;
    }
    gpu_work_changed.notify_all();
}

void wait_for_gpu_image_passes() {
    std::unique_lock lock(gpu_work_m);
    gpu_work_changed.wait(lock, [] { return gpu_image_passes_n == 0; });
}

#ifndef JFJOCH_USE_CUDA

int32_t get_gpu_count() {
    return 0;
}

namespace {
    std::atomic<bool> gpus_hidden{false};
}

void hide_gpus() {
    gpus_hidden = true;
}

bool gpus_are_hidden() {
    return gpus_hidden;
}

ScopedHideGPUs::ScopedHideGPUs() : hidden_before(gpus_hidden.exchange(true)) {}

ScopedHideGPUs::~ScopedHideGPUs() {
    gpus_hidden = hidden_before;
}

std::vector<std::string> get_gpu_names() {
    return {};
}

size_t get_gpu_total_memory(int32_t) {
    return 0;
}

bool get_gpu_free_memory(size_t &, size_t &) {
    return false;
}

void set_gpu(int32_t dev_id) {}

int32_t get_gpu() {
    return 0;
}

bool gpu_direct_host_read() {
    return false;
}

void pin_gpu() {}

void pin_gpu(int32_t dev_id) {}

ScopedGpuPin::ScopedGpuPin(int32_t) {}

ScopedGpuPin::~ScopedGpuPin() {}

void enable_gpu_numa_binding() {}

std::vector<int> get_gpu_numa_nodes() { return {}; }

void set_gpu_blocking_sync() {}

void create_gpu_contexts(int32_t) {}

void release_gpu_contexts() {}

void cuda_clear_error() {}

void cuda_throw_if_context_lost() {}

#endif
