// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <condition_variable>
#include <deque>
#include <exception>
#include <functional>
#include <iterator>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

#include "ThreadAffinity.h"

// Two shapes of "run this over a range on several threads", used by the analysis code. Both take the
// worker count from the caller rather than asking the hardware, so a run that was told how many
// threads to use keeps to it.

// How many workers a pass over `n` cheap items should use: enough that each gets at least
// `min_per_thread` of them, and never more than the caller was given. A pass whose data is small can
// otherwise spend more on splitting the work than on doing it. That is not a large machine's problem:
// it is what makes the same code right on an 8-core laptop, a 16-core desktop and a two-socket node,
// none of which should be handed 48 chunks of a few thousand items.
inline size_t ThreadsForWork(size_t n, size_t nthreads, size_t min_per_thread = 32768) {
    if (nthreads <= 1 || n == 0) return 1;
    return std::clamp<size_t>(n / min_per_thread, 1, nthreads);
}

namespace parallel_detail {
    // The threads both helpers below run on. They are made once and kept, because the analysis code
    // repeats some of its passes thousands of times in a run and a thread costs tens of microseconds
    // to create and join - more, on a short pass, than the pass itself.
    class WorkerPool {
    public:
        static WorkerPool &Instance() {
            static WorkerPool pool;
            return pool;
        }

        // True on a thread the pool owns. A parallel pass reached from inside one runs inline instead
        // of queueing: the workers are already occupied by the outer pass, so waiting for one of them
        // to pick up the inner work could wait forever.
        static bool InWorker() { return InWorkerFlag(); }

        size_t WorkerCount() const { return workers.size(); }

        void Submit(std::function<void()> job) {
            {
                std::lock_guard lock(m);
                queue.push_back(std::move(job));
            }
            cv.notify_one();
        }

    private:
        WorkerPool() {
            const unsigned hw = AvailableCpus();
            workers.reserve(hw - 1);
            try {
                for (unsigned i = 0; i + 1 < hw; i++)      // the submitting thread takes a share too
                    workers.emplace_back([this] {
                        // It inherited whatever CPUs the thread that first used the pool was kept to.
                        RestoreThreadAffinity();
                        InWorkerFlag() = true;
                        Loop();
                    });
            } catch (...) {
                // A thread that cannot be started (no memory left for its stack) fails the caller with
                // that error - after joining the ones already running, since destroying a joinable
                // std::thread calls std::terminate instead.
                StopAndJoin();
                throw;
            }
        }

        ~WorkerPool() { StopAndJoin(); }

        void StopAndJoin() {
            {
                std::lock_guard lock(m);
                stop = true;
            }
            cv.notify_all();
            for (auto &t: workers) t.join();
        }

        void Loop() {
            for (;;) {
                std::function<void()> job;
                {
                    std::unique_lock lock(m);
                    cv.wait(lock, [this] { return stop || !queue.empty(); });
                    if (stop) return;
                    job = std::move(queue.front());
                    queue.pop_front();
                }
                job();
            }
        }

        std::mutex m;
        std::condition_variable cv;
        std::deque<std::function<void()> > queue;
        std::vector<std::thread> workers;
        bool stop = false;

        // A function-local thread_local rather than an inline static member: Apple's linker rejects the
        // TLS wrapper clang emits for the latter as a duplicate symbol once two libraries include this.
        static bool &InWorkerFlag() {
            static thread_local bool in_worker = false;
            return in_worker;
        }
    };

    // What the tasks of one pass share: the body to call, how many of them are still outstanding, and
    // the first exception any of them threw.
    struct RunState {
        const std::function<void(int)> *body = nullptr;
        std::atomic<int> remaining{0};
        std::mutex done_m;
        std::condition_variable done_cv;
        bool done = false;              // guarded by done_m; see RunOneTask
        std::mutex err_m;
        std::exception_ptr error;
    };

    inline void RunOneTask(RunState &s, int t) {
        try {
            (*s.body)(t);
        } catch (...) {
            std::lock_guard lock(s.err_m);
            if (!s.error) s.error = std::current_exception();
        }
        if (s.remaining.fetch_sub(1, std::memory_order_acq_rel) == 1) {
            // The flag the waiter tests is set UNDER done_m, and the counter is not that flag. If the
            // waiter watched the counter it could see zero the instant the decrement above lands -
            // before this thread has taken the lock - find its predicate already true, never block,
            // and return from RunTasks. RunState is a local of that frame, so the lock and the notify
            // below would then run on a destroyed mutex and condition variable, writing pthread state
            // into a stack frame the submitting thread has already reused. Watching a flag set under
            // the lock means completion cannot be observed until this thread has released it.
            std::lock_guard lock(s.done_m);
            s.done = true;
            s.done_cv.notify_all();
        }
    }

    // Call body(t) for every t in [0, ntasks) on the pool and on this thread, and return once they have
    // all finished. An exception from any of them is held until then and rethrown here, so the others
    // still run to completion - which is what waiting on futures used to give.
    inline void RunTasks(int ntasks, const std::function<void(int)> &body) {
        if (ntasks <= 0) return;
        WorkerPool &pool = WorkerPool::Instance();
        if (ntasks == 1 || WorkerPool::InWorker() || pool.WorkerCount() == 0) {
            for (int t = 0; t < ntasks; t++) body(t);
            return;
        }
        RunState s;
        s.body = &body;
        s.remaining.store(ntasks, std::memory_order_relaxed);
        RunState *sp = &s;
        for (int t = 1; t < ntasks; t++)
            pool.Submit([sp, t] { RunOneTask(*sp, t); });
        RunOneTask(s, 0);
        {
            std::unique_lock lock(s.done_m);
            s.done_cv.wait(lock, [sp] { return sp->done; });
        }
        if (s.error) std::rethrow_exception(s.error);
    }
}

// Chunked: each worker gets one contiguous [lo, hi) range and there is no per-item synchronisation.
// Right for millions of cheap uniform items - the CPU stand-in for a flat CUDA grid-stride kernel.
// The split is fixed and deterministic, so a pass whose per-element work is independent gives the
// same answer as the serial loop, bit for bit. A sum folded per chunk does not - use ParallelBlocks.
template <typename Fn>
void ParallelChunks(int n, size_t nthreads, Fn fn) {
    if (n <= 0) return;
    const int nt = static_cast<int>(std::max<size_t>(1, std::min(nthreads, static_cast<size_t>(n))));
    if (nt == 1) { fn(0, n); return; }
    const int chunk = (n + nt - 1) / nt;
    parallel_detail::RunTasks(nt, [&](int t) {
        const int lo = t * chunk, hi = std::min(n, lo + chunk);
        if (lo < hi) fn(lo, hi);
    });
}

// Work-stealing per item, off a shared atomic counter: one atomic per item, so use it only where the
// per-item work is heavy and uneven (per-frame fits, per-ring selections) and the atomic amortises.
// For millions of tiny uniform items a per-item atomic is pure contention - use ParallelChunks.
template <typename Fn>
void ParallelFor(int n, size_t nthreads, Fn fn) {
    if (n <= 0) return;
    if (nthreads <= 1 || n == 1) {
        for (int i = 0; i < n; i++) fn(i);
        return;
    }
    const size_t local = std::min(nthreads, static_cast<size_t>(n));
    std::atomic<int> next = 0;
    parallel_detail::RunTasks(static_cast<int>(local), [&](int) {
        for (int i = next.fetch_add(1); i < n; i = next.fetch_add(1)) fn(i);
    });
}

// Fixed blocks, for a floating-point reduction. ParallelChunks cuts the range once per worker, so a sum
// folded per chunk and then added up rounds differently at another thread count - and a result sitting
// on a decision gate can then flip with -N. Here the cut depends on n alone: n / min_per_block blocks,
// at most MAX_REDUCTION_BLOCKS, block b being [n*b/nb, n*(b+1)/nb). Fold each block into its own slot
// (ReductionBlocks(n) of them), add the slots up in block order afterwards, and the sum has the same
// bits at any thread count; nthreads only says how many workers share the blocks.
constexpr int MAX_REDUCTION_BLOCKS = 256;

inline int ReductionBlocks(int n, int min_per_block = 4096) {
    if (n <= 0) return 0;
    return std::clamp(n / min_per_block, 1, MAX_REDUCTION_BLOCKS);
}

template <typename Fn>
void ParallelBlocks(int n, size_t nthreads, Fn fn, int min_per_block = 4096) {
    const int nb = ReductionBlocks(n, min_per_block);
    const auto begin = [n, nb](int b) { return static_cast<int>(static_cast<int64_t>(n) * b / nb); };
    ParallelFor(nb, nthreads, [&](int b) { fn(b, begin(b), begin(b + 1)); });
}

// Calls reduce(i, out) for the images in parallel, a block of them at a time, and then consume(i, out)
// for each image of the block in image order - the order that every floating-point sum, every
// half-set choice and every hash-map insertion of a merge depends on. The result is therefore the
// serial loop's, bit for bit, at any thread count.
template <typename T, typename Reduce, typename Consume>
void ReduceImagesInOrder(size_t n_images, size_t nthreads, Reduce reduce, Consume consume) {
    constexpr size_t BLOCK_IMAGES = 4096;
    std::vector<std::vector<T>> out(std::min(BLOCK_IMAGES, n_images));
    for (size_t first = 0; first < n_images; first += BLOCK_IMAGES) {
        const int n = static_cast<int>(std::min(BLOCK_IMAGES, n_images - first));
        ParallelChunks(n, nthreads, [&](int lo, int hi) {
            for (int j = lo; j < hi; ++j) {
                out[j].clear();
                reduce(first + j, out[j]);
            }
        });
        for (int j = 0; j < n; ++j)
            consume(first + j, out[j]);
    }
}

// How many elements of the sorted run a (na long) are among the first k of the merge of a with the
// sorted run b (nb long): the cut that lets the merge's output [k, ...) be formed on its own.
template <typename T, typename Cmp>
size_t MergeSplit(const T *a, size_t na, const T *b, size_t nb, size_t k, Cmp cmp) {
    size_t lo = k > nb ? k - nb : 0, hi = std::min(k, na);
    while (lo < hi) {
        const size_t i = (lo + hi) / 2;     // i of a and k - i of b: too few of a if a[i] comes before b[k - i - 1]
        if (cmp(b[k - i - 1], a[i])) hi = i; else lo = i + 1;
    }
    return lo;
}

// std::sort on several workers: the range is cut into one piece per worker, the pieces are sorted
// in parallel and then merged pairwise. Only for a comparator that is a strict TOTAL order on the
// elements present - no two of them equivalent - because then there is exactly one sorted sequence
// and this returns it, the same as the serial sort, bit for bit. (With ties the two could order the
// equivalent elements differently.) Break ties on something unique, such as the element's index.
// The merges run on all the workers as well, the last one included, which is otherwise a single
// thread walking the whole range: a merge's output is cut where the pieces were, and each stretch
// of it is formed by one worker from the parts of the two runs that belong there (MergeSplit),
// from the range into a buffer and back on alternate levels.
template <typename It, typename Cmp>
void ParallelSort(It first, It last, size_t nthreads, Cmp cmp) {
    using T = typename std::iterator_traits<It>::value_type;
    const size_t n = static_cast<size_t>(last - first);
    const size_t pieces = ThreadsForWork(n, nthreads);
    if (pieces <= 1) {
        std::sort(first, last, cmp);
        return;
    }
    std::vector<size_t> bound(pieces + 1);
    for (size_t p = 0; p <= pieces; p++)
        bound[p] = p * n / pieces;
    parallel_detail::RunTasks(static_cast<int>(pieces), [&](int p) {
        std::sort(first + bound[p], first + bound[p + 1], cmp);
    });
    const auto buffer = std::make_unique_for_overwrite<T[]>(n);   // its pages are first touched by the workers
    T *src = std::to_address(first), *dst = buffer.get();
    for (size_t width = 1; width < pieces; width *= 2) {
        parallel_detail::RunTasks(static_cast<int>(pieces), [&](int p) {
            // Piece p's stretch of the output of the merge its run takes part in (a run without a
            // partner has an empty b, and is copied).
            const size_t lo = p / (2 * width) * (2 * width), mid = std::min(lo + width, pieces), hi = std::min(lo + 2 * width, pieces);
            const T *a = src + bound[lo], *b = src + bound[mid];
            const size_t na = bound[mid] - bound[lo], nb = bound[hi] - bound[mid];
            const size_t k0 = bound[p] - bound[lo], k1 = bound[p + 1] - bound[lo];
            const size_t a0 = MergeSplit(a, na, b, nb, k0, cmp), a1 = MergeSplit(a, na, b, nb, k1, cmp);
            std::merge(a + a0, a + a1, b + (k0 - a0), b + (k1 - a1), dst + bound[p], cmp);
        });
        std::swap(src, dst);
    }
    if (src == buffer.get())
        parallel_detail::RunTasks(static_cast<int>(pieces), [&](int p) {
            std::copy(src + bound[p], src + bound[p + 1], first + bound[p]);
        });
}
