// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ReflectionArena.h"

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <new>
#include <stdexcept>
#include <string>

#ifndef _WIN32
#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>

// Takes the file's space now, so a disk too small for the reflections is an error here and not a bus error
// on a later write through the mapping. macOS has no posix_fallocate: F_PREALLOCATE reserves the blocks and
// ftruncate sets the length. Returns 0 or the errno.
static int ReserveFile(int fd, size_t size) {
#ifdef __APPLE__
    fstore_t store{F_ALLOCATEALL, F_PEOFPOSMODE, 0, static_cast<off_t>(size), 0};
    if (fcntl(fd, F_PREALLOCATE, &store) == -1 || ftruncate(fd, static_cast<off_t>(size)) == -1)
        return errno;
    return 0;
#else
    return posix_fallocate(fd, 0, static_cast<off_t>(size));
#endif
}
#endif

ReflectionArena::~ReflectionArena() {
    for (auto &b : blocks)
        FreeBlock(b);
}

void *ReflectionArena::Allocate(size_t bytes) {
    bytes = (bytes + kAlign - 1) / kAlign * kAlign;
    std::unique_lock ul(m);
    if (blocks.empty() || blocks.back().size - blocks.back().used < bytes)
        blocks.push_back(NewBlock(std::max(kBlockBytes, bytes)));
    Block &b = blocks.back();
    void *p = b.data + b.used;
    b.used += bytes;
    b.live++;
    return p;
}

void ReflectionArena::Deallocate(void *p) {
    std::unique_lock ul(m);
    for (size_t i = 0; i < blocks.size(); ++i) {
        Block &b = blocks[i];
        if (static_cast<char *>(p) < b.data || static_cast<char *>(p) >= b.data + b.size)
            continue;
        if (--b.live == 0) {
            if (i + 1 == blocks.size()) {
                b.used = 0;   // the block being filled: keep it for the next vector
            } else {
                FreeBlock(b);
                blocks.erase(blocks.begin() + static_cast<std::ptrdiff_t>(i));
            }
        }
        return;
    }
}

bool ReflectionArena::SpillTo(const std::string &dir) {
#ifdef _WIN32
    (void) dir;
    return false;
#else
    std::unique_lock ul(m);
    spill_dir = dir.empty() ? "." : dir;
    return true;
#endif
}

size_t ReflectionArena::Bytes() const {
    std::unique_lock ul(m);
    size_t bytes = 0;
    for (const auto &b : blocks)
        bytes += b.size;
    return bytes;
}

ReflectionArena::Block ReflectionArena::NewBlock(size_t size) const {
#ifndef _WIN32
    if (!spill_dir.empty()) {
        // The file is unlinked at once: the mapping keeps it alive for as long as the block is, and
        // nothing is left behind however the run ends. Its space is taken now (ReserveFile).
        std::string path = spill_dir + "/rugnux_reflections_XXXXXX";
        const int fd = mkstemp(path.data());
        if (fd < 0)
            throw std::runtime_error("Cannot create a reflection file in " + spill_dir + ": " + std::strerror(errno));
        unlink(path.c_str());
        const int err = ReserveFile(fd, size);
        void *p = err == 0 ? mmap(nullptr, size, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0) : MAP_FAILED;
        const int map_err = errno;
        close(fd);
        if (err != 0)
            throw std::runtime_error("Cannot make room for the reflections in " + spill_dir + ": " + std::strerror(err));
        if (p == MAP_FAILED)
            throw std::runtime_error("Cannot map a reflection file in " + spill_dir + ": " + std::strerror(map_err));
        // The passes read a block forwards, a vector at a time: the kernel's read-ahead window on a fault then
        // lies ahead of it, not half behind (measured: a cold store read at 118 MB/s from a 250 MB/s disk
        // with the default window, 150 MB/s with this).
        madvise(p, size, MADV_SEQUENTIAL);
        return Block{static_cast<char *>(p), size, 0, 0, true};
    }
#endif
    return Block{static_cast<char *>(::operator new(size)), size, 0, 0, false};
}

void ReflectionArena::FreeBlock(const Block &b) {
#ifndef _WIN32
    if (b.mapped) {
        munmap(b.data, b.size);
        return;
    }
#endif
    ::operator delete(b.data);
}
