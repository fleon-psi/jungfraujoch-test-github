// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// Reads a master file through an XDS read plugin ("LIB=" in XDS.INP), calling it as XDS does, and compares
// every pixel of every frame and the header with what write_files put there (test_case.h).
//
// The calling sequence is that of the interface's reference host (https://wiki.uni-konstanz.de/xds/index.php/LIB):
// dlopen(RTLD_NOW | RTLD_GLOBAL), plugin_open with info[0] = 1 (XDS), plugin_get_header, then
// plugin_get_data from several OpenMP threads at once, plugin_close, dlclose.
// It links no HDF5: a plugin must find its own, not this program's.

#include <dlfcn.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <mutex>
#include <sstream>
#include <thread>
#include <vector>

#include "test_case.h"

namespace {
    // Durin and the Jungfraujoch plugin differ in how they mark a pixel, see docs/SOFTWARE_INTEGRATION.md
    bool durin = true;
    std::string plugin_path, master;
    TestCase tc;

    constexpr int NOT_WRITTEN = 0x5A5A5A5A;
    constexpr int GUARD = 1024;

    std::mutex print_mutex;
    void Fail(const std::string &what) {
        std::lock_guard lock(print_mutex);
        std::cout << "FAIL " << master << ": " << what << std::endl;
    }

    struct Plugin {
        void *handle = nullptr;
        void (*open)(const char *, int *, int *) = nullptr;
        void (*get_header)(int *, int *, int *, float *, float *, int *, int *, int *) = nullptr;
        void (*get_data)(int *, int *, int *, int *, int *, int *) = nullptr;
        void (*close)(int *) = nullptr;

        Plugin() {
            handle = dlopen(plugin_path.c_str(), RTLD_NOW | RTLD_GLOBAL);
            if (!handle)
                throw std::runtime_error(std::string("Cannot load the plugin: ") + dlerror());
            Symbol(open, "plugin_open");
            Symbol(get_header, "plugin_get_header");
            Symbol(get_data, "plugin_get_data");
            Symbol(close, "plugin_close");
        }
        ~Plugin() { dlclose(handle); }

        template<class F> void Symbol(F &f, const char *name) {
            f = reinterpret_cast<F>(dlsym(handle, name));
            if (!f)
                throw std::runtime_error(std::string("The plugin has no ") + name);
        }
    };

    // What the plugin is to return for a stored value: a negative value is a pixel XDS does not use.
    template<class T>
    int Expected(T stored, uint32_t mask) {
        const bool marker = !std::is_signed_v<T> && stored == std::numeric_limits<T>::max();
        if (durin) {
            // Bits 1-4 give -2 and the rest of the low byte -1. Bit 31 gives -2 as well: HDF5 clips it to
            // INT32_MAX, which has bits 1-4 set. Bits 8-30 are ignored.
            if (mask & ((1u << 31) | 0x1Eu)) return -2;
            if (mask & 0xFFu) return -1;
            if (marker) return -1;
            return static_cast<int>(stored);   // a uint32 above INT32_MAX turns negative
        }
        if (mask & (3u << 30)) return -2;
        if (mask & 0xFFFFu) return -1;
        if (marker || (std::is_signed_v<T> && stored < 0)) return -1;
        return static_cast<int>(std::min<int64_t>(stored, INT32_MAX));
    }

    template<class T>
    std::vector<int> ExpectedImage(int frame) {
        std::vector<int> v;
        v.reserve(static_cast<size_t>(tc.width) * tc.height);
        for (int y = 0; y < tc.height; y++)
            for (int x = 0; x < tc.width; x++)
                v.push_back(Expected(StoredValue<T>(tc, frame, x, y), MaskValue(x, y)));
        return v;
    }

    std::vector<int> ExpectedImage(int frame) {
        return DispatchType(tc.type, [&](auto t) { return ExpectedImage<decltype(t)>(frame); });
    }

    // image_size_ok: whether images can be read into buffers of the size this file has
    bool CheckHeader(const Plugin &p, bool &image_size_ok) {
        int nx = 0, ny = 0, nbytes = 0, frames = 0, info[1024] = {1}, error = 0;
        float qx = 0, qy = 0;
        p.get_header(&nx, &ny, &nbytes, &qx, &qy, &frames, info, &error);
        bool ok = true;
        auto check = [&](const std::string &name, double got, double expected) {
            if (std::fabs(got - expected) > 1e-6 * std::fabs(expected)) {
                std::ostringstream message;
                message << "header: " << name << " is " << got << ", expected " << expected;
                Fail(message.str());
                ok = false;
            }
        };
        const double unit = durin ? 1.0 : 1e3;   // Durin gives the pixel size in m, the Jungfraujoch plugin in mm
        check("error flag", error, 0);
        check("nx", nx, tc.width);
        check("ny", ny, tc.height);
        check("nbytes", nbytes, tc.ByteDepth());
        check("number of frames", frames, tc.frames);
        check("qx", qx, PIXEL_SIZE_X_M * unit);
        check("qy", qy, PIXEL_SIZE_Y_M * unit);
        check("info(1), vendor", info[0], 1);
        check("info(2), major version", info[1], 0);   // XDS refuses any other
        image_size_ok = error == 0 && nx == tc.width && ny == tc.height && nbytes == tc.ByteDepth();
        return ok;
    }

    // Which frame an image is, if it is one of them - tells a wrong frame from wrong pixels.
    std::string Recognise(const std::vector<int> &image) {
        for (int f = 1; f <= tc.frames; f++)
            if (ExpectedImage(f) == image)
                return "; it is the image of frame " + std::to_string(f);
        return "";
    }

    bool CheckFrame(const Plugin &p, int frame, bool verbose = false) {
        const size_t npixel = static_cast<size_t>(tc.width) * tc.height;
        std::vector<int> image(npixel + GUARD, NOT_WRITTEN);
        int number = frame, nx = tc.width, ny = tc.height, info[1024] = {1}, error = 0;
        p.get_data(&number, &nx, &ny, image.data(), info, &error);
        const std::string name = "frame " + std::to_string(frame);

        if (std::any_of(image.begin() + npixel, image.end(), [](int v) { return v != NOT_WRITTEN; })) {
            Fail(name + ": the plugin wrote past the end of the image");
            return false;
        }
        image.resize(npixel);

        if (frame < 1 || frame > tc.frames) {
            if (error == 0)
                Fail(name + " is outside the dataset, but the plugin reports no error");
            return error != 0;
        }
        if (tc.lost.count(frame)) {
            // Nothing was measured: an error or an image without a valid pixel, not counts
            if (error == 0 && std::any_of(image.begin(), image.end(), [](int v) { return v >= 0; })) {
                Fail(name + " was never written, but the plugin returns valid pixels" + Recognise(image));
                return false;
            }
            if (verbose)
                std::cout << "     " << name << " was never written: "
                          << (error ? "error " + std::to_string(error) : "all pixels invalid") << std::endl;
            return true;
        }
        if (error != 0) {
            Fail(name + ": the plugin reports error " + std::to_string(error));
            return false;
        }

        const auto expected = ExpectedImage(frame);
        if (image == expected)
            return true;
        size_t first = npixel, count = 0;
        for (size_t i = 0; i < npixel; i++)
            if (image[i] != expected[i]) {
                first = std::min(first, i);
                count++;
            }
        Fail(name + ": " + std::to_string(count) + " of " + std::to_string(npixel) + " pixels differ, first x="
             + std::to_string(first % tc.width) + " y=" + std::to_string(first / tc.width) + ": got "
             + (image[first] == NOT_WRITTEN ? "nothing" : std::to_string(image[first])) + ", expected "
             + std::to_string(expected[first]) + Recognise(image));
        return false;
    }

    // Mask bits NXmx tells a program to act on (the low 16) that leave the pixel valid in this file
    void ReportIgnoredMaskBits() {
        std::set<int> bits;
        const auto image = ExpectedImage(1);   // CheckFrame has established that this is what is returned
        for (int y = 0; y < tc.height; y++)
            for (int x = 0; x < tc.width; x++)
                for (int b = 0; b < 16; b++)
                    if ((MaskValue(x, y) & (1u << b)) && image[static_cast<size_t>(y) * tc.width + x] >= 0)
                        bits.insert(b);
        if (bits.empty())
            return;
        std::cout << "KNOWN FAULT of the plugin: pixels masked only by these pixel_mask bits are returned as valid:";
        for (int b: bits)
            std::cout << ' ' << b;
        std::cout << std::endl;
    }

    bool Session(int nthreads, bool verbose) {
        Plugin p;
        int info[1024] = {1, 20260101}, error = 0;   // consumer 1 = XDS, and its version
        p.open(master.c_str(), info, &error);
        if (error != 0) {
            Fail("plugin_open reports error " + std::to_string(error));
            return false;
        }
        bool image_size_ok = false;
        std::atomic<bool> ok = CheckHeader(p, image_size_ok);

        if (image_size_ok) {
            // From the last frame to the first, so that every data file boundary is crossed backwards
            for (int f = tc.frames; f >= 1; f--)
                if (!CheckFrame(p, f, verbose)) ok = false;
            for (int f: {0, tc.frames + 1})
                if (!CheckFrame(p, f)) ok = false;

            std::atomic<int> next = 1;
            std::vector<std::thread> threads;
            for (int t = 0; t < nthreads; t++)
                threads.emplace_back([&] {
                    for (int f = next++; f <= tc.frames; f = next++)
                        if (!CheckFrame(p, f)) ok = false;
                });
            for (auto &t: threads)
                t.join();
        }

        p.close(&error);
        if (error != 0) {
            Fail("plugin_close reports error " + std::to_string(error));
            ok = false;
        }
        return ok;
    }
}

int main(int argc, char **argv) {
    if (argc != 5 + TEST_CASE_ARGS) {
        std::cerr << "Usage: " << argv[0] << " <durin|jfjoch> <plugin.so> <master.h5> <threads> "
                  << TEST_CASE_USAGE << std::endl;
        return 2;
    }
    durin = std::string(argv[1]) == "durin";
    plugin_path = argv[2];
    master = argv[3];
    const int nthreads = std::atoi(argv[4]);
    tc = ParseTestCase(argv + 5);

    try {
        // XDS runs COLSPOT and INTEGRATE as several processes, each opening the plugin for itself
        std::vector<pid_t> children;
        for (int i = 0; i < 2; i++) {
            const pid_t pid = fork();
            if (pid == 0)
                _exit(Session(nthreads, false) ? 0 : 1);
            children.push_back(pid);
        }
        bool ok = true;
        for (pid_t pid: children) {
            int status = 0;
            waitpid(pid, &status, 0);
            if (WIFSIGNALED(status))
                Fail("the plugin crashed with signal " + std::to_string(WTERMSIG(status)));
            ok = ok && status == 0;
        }
        // A second time in one process, as for the next step of the JOB= line
        for (int i = 0; i < 2 && ok; i++)
            ok = Session(nthreads, i == 0);
        if (ok)
            ReportIgnoredMaskBits();
        return ok ? 0 : 1;
    } catch (const std::exception &e) {
        Fail(e.what());
        return 1;
    }
}
