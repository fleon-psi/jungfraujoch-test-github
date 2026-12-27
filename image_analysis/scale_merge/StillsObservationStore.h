// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstdint>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "../IntegrationOutcome.h"
#include "../ReflectionArena.h"

class HKLKeyGenerator;
class MergeOnTheFly;

// The observations of a stills run sorted by unique reflection - the view every merge of the run reads.
//
// A merge adds each observation to its reflection, and the images hold them by image: added as they come,
// every observation is a lookup of its reflection in a table of all of them, and the one thread that
// keeps the table in order is the merge's floor. Sorted once by reflection, with the images' order kept
// inside each reflection, a merge is one streaming walk of the view in which each reflection's sums run
// over the same observations in the same order as before - the same result, bit for bit, and no table.
// A reflection's segment is small enough to stay in cache, so the reweighting rounds that each took a
// pass over every image are walked over the segment instead.
//
// The images stay the master copy: the view holds what the merge reads, and Refresh copies the two fields
// scaling changes - partiality and image_scale_corr - back into it through the permutation. What never
// changes is settled when the view is built: an observation that is systematically absent or that the
// merge's static filter (AcceptReflection, the resolution limit in the reference cell) leaves out has no
// place in the view. The reflections are numbered in the order of their packed ASU keys, which is the
// order a merge exports them in.
//
// The view and its two indices are per-observation arrays: on a run whose observations do not fit the host they
// are files mapped into memory (ObservationSpill), and the two writes that scatter - dealing the observations
// into the view, and Refresh - each go a window of the view at a time, one pass over the images per window.
// A merge's walk of the view and a pass over the images read in order.
class StillsObservationStore {
public:
    struct Observation {
        float I, sigma, var_bkg;
        float partiality, image_scale_corr;   // Refresh
        float d;                              // the merge's resolution of it (MergeOnTheFly::Resolution)
        uint32_t image;                       // index into the outcomes it was built from
        uint32_t on_ice_ring;
    };
    static constexpr uint32_t NONE = UINT32_MAX;
    static constexpr uint64_t NO_PLACE = UINT64_MAX;

    // merge supplies the key generator and the static filter; its reference cell is the view's.
    StillsObservationStore(const MergeOnTheFly &merge, const std::vector<IntegrationOutcome> &outcomes, size_t nthreads,
                           const ObservationSpill &spill = {});

    // partiality and image_scale_corr of every observation, from the images.
    void Refresh(const std::vector<IntegrationOutcome> &outcomes, size_t nthreads);

    [[nodiscard]] size_t Reflections() const { return keys.size(); }
    [[nodiscard]] size_t Observations() const { return n_observations; }
    [[nodiscard]] uint64_t Key(size_t k) const { return keys[k]; }   // packed HKLKey, ascending in k
    [[nodiscard]] std::span<const uint64_t> Keys() const { return keys; }
    [[nodiscard]] std::span<const Observation> Segment(size_t k) const {
        return {observations.data() + start[k], observations.data() + start[k + 1]};
    }
    // Reflection j of image i: its number, NONE where it is systematically absent. Every other reflection
    // of an image is numbered, in the view or not, so that a per-image fit can look up its reference.
    [[nodiscard]] uint32_t Reflection(size_t i, size_t j) const { return reflection[first[i] + j]; }
    // A merge's intensities by reflection number (NaN where the merge has none)...
    [[nodiscard]] std::vector<double> ReferenceByReflection(const std::vector<MergedReflection> &merged,
                                                            const HKLKeyGenerator &generator) const;
    // ... and from those, image i's reflections' references, one per reflection of the image, in its order.
    void ReferenceForImage(size_t i, std::span<const double> by_reflection, std::vector<double> &out) const;

    // The reflections cut into about `pieces` ranges of about equal observation counts - the unit of a
    // parallel walk, so a range of a few strong reflections weighs as much as one of many weak ones.
    [[nodiscard]] std::vector<size_t> Ranges(size_t pieces) const;
    // Where the view's arrays are (in memory, or in files), for other per-observation arrays beside it.
    [[nodiscard]] const ObservationSpill &Spill() const { return spill; }

private:
    // The view's positions in windows of at most window_bytes of it, each window whole reflections:
    // window w is positions [start[k[w]], start[k[w + 1]]).
    [[nodiscard]] std::vector<size_t> Windows(size_t window_bytes) const;

    ObservationSpill spill;
    ObservationArray<Observation> observations;   // sorted by reflection, image order inside a reflection
    size_t n_observations = 0;
    std::vector<uint64_t> start;             // reflection k's segment is observations[start[k] .. start[k + 1])
    std::vector<uint64_t> keys;
    std::vector<size_t> first;               // image i's reflections are reflection/place[first[i] .. first[i + 1])
    ObservationArray<uint32_t> reflection;   // per reflection of an image: its number, NONE if left out
    ObservationArray<uint64_t> place;        // per reflection of an image: its position in observations, NO_PLACE if left out
};

// Where a stills run's observations and their scaling live, decided once from the counts (frames, the
// observations they hold and their indexed spots) against the host budget. In memory where everything fits;
// otherwise the frames' store (StillReflection, and the spots beside it) and the per-observation arrays of the
// scaling (ObservationSpill) go to files, written a window at a time, and memory holds only what is kept per
// frame and per reflection. Nothing is refused for its size: what the files need is checked against the disk
// (CheckSpillSpace), and a per-frame part past half the budget is said (warning) and the run goes on.
struct StillsMemoryPlan {
    size_t frames_bytes = 0;    // the frames' store
    size_t scaling_bytes = 0;   // the scaling's per-observation arrays: the view and its indices, and the like
    size_t per_frame_bytes = 0; // what the run keeps of every frame in memory, wherever the observations are
    bool spill = false;
    size_t window_bytes = SIZE_MAX;   // a quarter of what the budget leaves beside the per-frame part
    std::string warning;        // empty where the per-frame part is within half the budget
    [[nodiscard]] size_t DiskBytes() const { return spill ? frames_bytes + scaling_bytes : 0; }
};
// Per observation: the view's record and its two indices, plus the per-observation arrays other steps of the
// scaling make beside it (a search merge's saved scales, the reindexing's amplitudes and keys).
constexpr size_t STILLS_SCALING_BYTES_PER_OBSERVATION = sizeof(StillsObservationStore::Observation) + 4 + 8 + 24;
// Per indexed spot of a still (FrameSpotIndices), kept with the frames' store.
constexpr size_t STILLS_BYTES_PER_SPOT = 6;
// Per frame, in memory: the outcome, the frame's cell and scalars, its plot points and the merge's per-frame
// arrays (measured, MEMORY_ACCOUNT of the large-stills work, with a margin).
constexpr size_t STILLS_BYTES_PER_FRAME = 1536;
StillsMemoryPlan PlanStillsObservations(size_t frames, size_t observations, size_t spots, size_t budget);
// Throws where the plan keeps its observations in files in dir and the disk there has not the room.
void CheckSpillSpace(const std::string &dir, const StillsMemoryPlan &plan);
