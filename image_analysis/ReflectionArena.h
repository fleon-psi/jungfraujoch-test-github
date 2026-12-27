// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <algorithm>
#include <cstdint>
#include <cstddef>
#include <memory>
#include <mutex>
#include <string>
#include <type_traits>
#include <vector>

// Large blocks that a whole pass's per-image reflection vectors are carved from.
//
// A rotation pass keeps every frame's integrated reflections until its scaling is done - thousands of
// vectors of a few megabytes each, gigabytes together, allocated by the image workers in the
// allocator's per-thread arenas. When the pass hands them back, that memory mostly stays in those
// arenas, as holes between whatever else the workers allocated, and the next pass's workers, being
// new threads, do not reuse it: on a fine-sliced long axis gigabytes of freed reflections were carried
// to the end of the run. Here a block is allocated in one piece (large enough that it is its own
// mapping) and returned in one piece once the last vector in it is gone, so a pass's reflections
// leave nothing behind.
//
// A vector is carved from the current block by bumping a pointer; the space of a vector freed early
// is only reclaimed with its whole block. That suits the use here: the vectors are written once,
// when the frame is integrated, and handed back together.
//
// A pass whose reflections would not fit the host beside their scaling keeps them in files instead
// (SpillTo): each block is then a mapping of an unlinked file in a directory of the caller's choosing,
// and the kernel writes its pages out and reads them back as the memory is needed elsewhere. The
// vectors are the same, so nothing that reads them changes; what changes is that the reflections are
// page cache rather than process memory, and can leave it.
class ReflectionArena {
public:
    ReflectionArena() = default;
    ReflectionArena(const ReflectionArena &) = delete;
    ReflectionArena &operator=(const ReflectionArena &) = delete;
    ~ReflectionArena();

    void *Allocate(size_t bytes);
    void Deallocate(void *p);

    // Blocks allocated from now on are mappings of unlinked files in dir, on POSIX systems; elsewhere
    // this does nothing and returns false. The blocks already allocated stay where they are.
    bool SpillTo(const std::string &dir);
    bool Spilled() const { return !spill_dir.empty(); }
    // The blocks' bytes, allocated or mapped.
    size_t Bytes() const;

    // 64 MiB: above the largest size glibc ever serves from its heaps (32 MiB), so every block is a
    // mapping of its own and goes back to the system when freed. A frame's reflections are a few
    // megabytes, so the tail a block cannot fit is a few percent of it.
    static constexpr size_t kBlockBytes = size_t(64) << 20;

private:
    static constexpr size_t kAlign = alignof(std::max_align_t);
    struct Block {
        char *data;
        size_t size, used, live;
        bool mapped;   // a file mapping (SpillTo) rather than memory
    };
    Block NewBlock(size_t size) const;
    static void FreeBlock(const Block &b);
    mutable std::mutex m;
    std::vector<Block> blocks;
    std::string spill_dir;
};

// A std::allocator that carves from a ReflectionArena, or is plain new/delete without one. A copy of
// a container is made on the heap (select_on_container_copy_construction), so only the containers the
// arena's owner fills itself live in the arena; a move carries the arena along with the storage.
template <class T>
struct ArenaAllocator {
    using value_type = T;
    using propagate_on_container_move_assignment = std::true_type;
    using propagate_on_container_swap = std::true_type;

    ReflectionArena *arena = nullptr;

    ArenaAllocator() = default;
    explicit ArenaAllocator(ReflectionArena *a) : arena(a) {}
    template <class U> ArenaAllocator(const ArenaAllocator<U> &o) : arena(o.arena) {}

    T *allocate(size_t n) {
        if (arena)
            return static_cast<T *>(arena->Allocate(n * sizeof(T)));
        return static_cast<T *>(::operator new(n * sizeof(T)));
    }
    void deallocate(T *p, size_t) {
        if (arena)
            arena->Deallocate(p);
        else
            ::operator delete(p);
    }
    ArenaAllocator select_on_container_copy_construction() const { return ArenaAllocator(); }

    template <class U> bool operator==(const ArenaAllocator<U> &o) const { return arena == o.arena; }
    template <class U> bool operator!=(const ArenaAllocator<U> &o) const { return arena != o.arena; }
};

// Where a step's per-observation arrays live: in memory (dir empty), or - for a run whose observations do not
// fit the host - in files in dir, mapped into memory (ReflectionArena::SpillTo), which the kernel pages in and
// out. window_bytes: how much of such an array a scattered write may cover at once, so that the pages it
// touches fit the host beside everything else; reads go in order and need no window.
struct ObservationSpill {
    std::string dir;
    size_t window_bytes = SIZE_MAX;
};

// n elements of T, uninitialised, for per-observation data: on the heap, or in a file as `spill` says.
template <class T>
class ObservationArray {
    std::unique_ptr<ReflectionArena> arena;
    T *p = nullptr;
    size_t n = 0;
public:
    ObservationArray() = default;
    ObservationArray(size_t count, const ObservationSpill &spill)
        : arena(std::make_unique<ReflectionArena>()), n(count) {
        if (!spill.dir.empty())
            arena->SpillTo(spill.dir);
        p = static_cast<T *>(arena->Allocate(std::max<size_t>(1, n) * sizeof(T)));
    }
    T &operator[](size_t i) { return p[i]; }
    const T &operator[](size_t i) const { return p[i]; }
    T *data() { return p; }
    const T *data() const { return p; }
    [[nodiscard]] size_t size() const { return n; }
};
