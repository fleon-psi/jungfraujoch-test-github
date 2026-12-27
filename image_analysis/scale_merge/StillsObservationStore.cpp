// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "StillsObservationStore.h"

#include <algorithm>
#include <filesystem>
#include <functional>
#include <stdexcept>
#include <unordered_map>

#include <spdlog/fmt/fmt.h>

#include "../../common/JFJochException.h"
#include "../../common/ParallelFor.h"
#include "Merge.h"

StillsObservationStore::StillsObservationStore(const MergeOnTheFly &merge, const std::vector<IntegrationOutcome> &outcomes,
                                               size_t nthreads, const ObservationSpill &spill) : spill(spill) {
    const HKLKeyGenerator &generator = merge.Generator();
    const size_t n_images = outcomes.size();
    first.assign(n_images + 1, 0);
    for (size_t i = 0; i < n_images; ++i)
        first[i + 1] = first[i] + outcomes[i].stills.size();
    const size_t n = first.back();
    // reflection, place and (below) the observations are allocated without being filled: every element is
    // written by the passes that follow, on the workers, which is also where its memory is first touched.
    // Filled first, they were a pass over tens of GB on one thread, and all of it on one thread's memory.
    reflection = ObservationArray<uint32_t>(n, spill);
    place = ObservationArray<uint64_t>(n, spill);

    // The images in pieces of contiguous ranges, one piece per worker, the same pieces in every step below:
    // each piece numbers the keys it meets in a table of its own, and later deals its observations out in
    // its own image order, so that inside every reflection the observations come piece by piece and image
    // by image - the order a serial walk of the images would have added them in.
    const size_t pieces = std::max<size_t>(1, std::min(nthreads, n_images));
    const auto bound = [&](size_t p) { return n_images * p / pieces; };
    // Every reflection that is not systematically absent is numbered; only those that pass the merge's static
    // filter get a place in the view (place[o], NO_PLACE for the others, the position dealt out below for these).
    // The rest are numbered so that a per-image fit can look up their reference - none, since no observation
    // of theirs is merged - without a key of its own.
    std::vector<std::vector<uint64_t>> piece_keys(pieces);   // local number -> packed key
    ParallelFor(static_cast<int>(pieces), nthreads, [&](int p) {
        std::unordered_map<uint64_t, uint32_t> local;
        for (size_t i = bound(p); i < bound(p + 1); ++i)
            for (size_t j = 0; j < outcomes[i].stills.size(); ++j) {
                const StillReflection &r = outcomes[i].stills[j];
                const size_t o = first[i] + j;
                reflection[o] = NONE;
                place[o] = NO_PLACE;
                if (generator.IsSystematicallyAbsent(r))
                    continue;
                const uint64_t key = generator(r).pack();
                const auto [it, inserted] = local.try_emplace(key, static_cast<uint32_t>(piece_keys[p].size()));
                if (inserted)
                    piece_keys[p].push_back(key);
                reflection[o] = it->second;
                if (merge.Accept(r, merge.HighResolutionLimit(), std::nullopt))
                    place[o] = 0;   // in the view; its position is dealt out below
            }
    });
    // All the keys, ascending, and each piece's local numbers renumbered to them. (Two equal keys are the
    // same bits, so a parallel sort leaves the one sorted list.)
    for (const auto &pk: piece_keys)
        keys.insert(keys.end(), pk.begin(), pk.end());
    ParallelSort(keys.begin(), keys.end(), nthreads, std::less<uint64_t>());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    std::vector<std::vector<uint32_t>> rank(pieces);
    ParallelFor(static_cast<int>(pieces), nthreads, [&](int p) {
        rank[p].resize(piece_keys[p].size());
        for (size_t m = 0; m < piece_keys[p].size(); ++m)
            rank[p][m] = static_cast<uint32_t>(std::lower_bound(keys.begin(), keys.end(), piece_keys[p][m]) - keys.begin());
    });
    const size_t n_keys = keys.size();
    // Counting sort by reflection: each piece's histogram, the offsets piece after piece within a reflection.
    std::vector<std::vector<uint64_t>> offset(pieces, std::vector<uint64_t>(n_keys, 0));
    ParallelFor(static_cast<int>(pieces), nthreads, [&](int p) {
        for (size_t o = first[bound(p)]; o < first[bound(p + 1)]; ++o)
            if (reflection[o] != NONE) {
                reflection[o] = rank[p][reflection[o]];
                if (place[o] != NO_PLACE)
                    ++offset[p][reflection[o]];
            }
    });
    start.assign(n_keys + 1, 0);
    uint64_t running = 0;
    for (size_t k = 0; k < n_keys; ++k) {
        start[k] = running;
        for (size_t p = 0; p < pieces; ++p) {
            const uint64_t count = offset[p][k];
            offset[p][k] = running;
            running += count;
        }
    }
    start[n_keys] = running;
    n_observations = running;
    observations = ObservationArray<Observation>(n_observations, spill);
    // Dealt out a window of reflections at a time: each pass writes one contiguous stretch of the view.
    const std::vector<size_t> windows = Windows(spill.window_bytes);
    for (size_t w = 0; w + 1 < windows.size(); ++w)
        ParallelFor(static_cast<int>(pieces), nthreads, [&](int p) {
            for (size_t i = bound(p); i < bound(p + 1); ++i)
                for (size_t j = 0; j < outcomes[i].stills.size(); ++j) {
                    const size_t o = first[i] + j;
                    if (place[o] == NO_PLACE || reflection[o] < windows[w] || reflection[o] >= windows[w + 1])
                        continue;
                    const StillReflection &r = outcomes[i].stills[j];
                    const uint64_t pos = offset[p][reflection[o]]++;
                    place[o] = pos;
                    observations[pos] = Observation{.I = r.I, .sigma = r.sigma, .var_bkg = r.var_bkg,
                                                    .partiality = r.partiality, .image_scale_corr = r.image_scale_corr,
                                                    .d = merge.Resolution(r), .image = static_cast<uint32_t>(i),
                                                    .on_ice_ring = r.on_ice_ring};
                }
        });
}

std::vector<size_t> StillsObservationStore::Windows(size_t window_bytes) const {
    const size_t n_keys = keys.size();
    const uint64_t per_window = std::max<uint64_t>(1, window_bytes / sizeof(Observation));
    std::vector<size_t> out{0};
    for (size_t k = 0; k < n_keys; ++k)
        if (start[k + 1] - start[out.back()] > per_window && k > out.back())
            out.push_back(k);
    out.push_back(n_keys);
    return out;
}

void StillsObservationStore::Refresh(const std::vector<IntegrationOutcome> &outcomes, size_t nthreads) {
    const std::vector<size_t> windows = Windows(spill.window_bytes);
    for (size_t w = 0; w + 1 < windows.size(); ++w) {
        const uint64_t lo_pos = start[windows[w]], hi_pos = start[windows[w + 1]];
        ParallelChunks(static_cast<int>(outcomes.size()), nthreads, [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i)
                for (size_t j = 0; j < outcomes[i].stills.size(); ++j) {
                    const uint64_t pos = place[first[i] + j];
                    if (pos == NO_PLACE || pos < lo_pos || pos >= hi_pos)
                        continue;
                    observations[pos].partiality = outcomes[i].stills[j].partiality;
                    observations[pos].image_scale_corr = outcomes[i].stills[j].image_scale_corr;
                }
        });
    }
}

std::vector<size_t> StillsObservationStore::Ranges(size_t pieces) const {
    const size_t n_keys = keys.size();
    pieces = std::max<size_t>(1, std::min(pieces, n_keys));
    std::vector<size_t> ranges;
    ranges.push_back(0);
    for (size_t p = 1; p < pieces; ++p) {
        // the first reflection whose segment starts at or past this piece's share of the observations
        const uint64_t target = n_observations * p / pieces;
        const size_t k = std::lower_bound(start.begin(), start.begin() + n_keys, target) - start.begin();
        if (k > ranges.back())
            ranges.push_back(k);
    }
    ranges.push_back(n_keys);
    return ranges;
}

std::vector<double> StillsObservationStore::ReferenceByReflection(const std::vector<MergedReflection> &merged,
                                                                  const HKLKeyGenerator &generator) const {
    std::vector<double> out(keys.size(), NAN);
    for (const auto &m: merged) {
        const auto it = std::lower_bound(keys.begin(), keys.end(), generator(m).pack());
        if (it != keys.end() && *it == generator(m).pack())
            out[it - keys.begin()] = m.I;
    }
    return out;
}

void StillsObservationStore::ReferenceForImage(size_t i, std::span<const double> by_reflection, std::vector<double> &out) const {
    out.resize(first[i + 1] - first[i]);
    for (size_t j = 0; j < out.size(); ++j) {
        const uint32_t k = reflection[first[i] + j];
        out[j] = k == NONE ? NAN : by_reflection[k];
    }
}

StillsMemoryPlan PlanStillsObservations(size_t frames, size_t observations, size_t spots, size_t budget) {
    StillsMemoryPlan plan;
    plan.frames_bytes = observations * sizeof(StillReflection) + spots * STILLS_BYTES_PER_SPOT;
    plan.scaling_bytes = observations * STILLS_SCALING_BYTES_PER_OBSERVATION;
    plan.per_frame_bytes = frames * STILLS_BYTES_PER_FRAME;
    if (plan.frames_bytes + plan.scaling_bytes + plan.per_frame_bytes <= budget)
        return plan;
    plan.spill = true;
    // What the budget leaves beside the per-frame part, at least half of it.
    plan.window_bytes = (budget - std::min(plan.per_frame_bytes, budget / 2)) / 4;
    if (plan.per_frame_bytes > budget / 2)
        plan.warning = fmt::format("what the run keeps in memory of each of its {} frames, about {:.1f} GB, is more "
                                   "than half the host budget of {:.1f} GB: the run goes on, but may run short of "
                                   "memory (--host-memory)", frames, plan.per_frame_bytes / 1e9, budget / 1e9);
    return plan;
}

void CheckSpillSpace(const std::string &dir, const StillsMemoryPlan &plan) {
    std::error_code ec;
    const auto space = std::filesystem::space(dir, ec);
    if (ec)
        throw JFJochException(JFJochExceptionCategory::FileWriteError,
                              "Cannot tell how much disk is free in " + dir + ": " + ec.message());
    if (space.available < plan.DiskBytes())
        throw JFJochException(JFJochExceptionCategory::FileWriteError,
                              fmt::format("The observations do not fit the host memory and need about {:.1f} GB of disk "
                                          "in {} to be kept in files, but only {:.1f} GB is free there",
                                          plan.DiskBytes() / 1e9, dir, space.available / 1e9));
}
