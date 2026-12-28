// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// The program of the cases that need a card. A run without a usable one is a failure, never a skip: a runner without
// a GPU, or with a broken driver, has tested nothing. After the cases it prints how close the engines came, one line
// per engine and quantity.

#include <catch2/catch_session.hpp>

#include <cstdio>
#include <map>
#include <mutex>
#include <utility>

#include "../common/CUDAWrapper.h"
#include "GpuParity.h"

namespace {
    struct Parity {
        double largest = 0;
        double allowed = 0;
        bool good = true;
    };
    std::mutex parity_mutex;
    std::map<std::pair<std::string, std::string>, Parity> parity;
}

bool RecordParity(const std::string &engine, const std::string &compared, double largest, double allowed) {
    const std::lock_guard lock(parity_mutex);
    Parity &p = parity[{engine, compared}];
    const bool good = largest <= allowed;
    p.largest = Larger(p.largest, largest);
    p.allowed = allowed;
    p.good = p.good && good;
    return good;
}

int main(int argc, char *argv[]) {
    Catch::Session session;
    if (const int error = session.applyCommandLine(argc, argv); error != 0)
        return error;
    const Catch::ConfigData &config = session.configData();
    if (config.showHelp || config.listTests || config.listTags || config.listReporters || config.listListeners)
        return session.run();

    if (get_gpu_count() == 0) {
        std::fprintf(stderr, "jfjoch_gpu_test: no usable CUDA GPU - every case here needs one, so this run FAILS\n");
        return 1;
    }

    const int result = session.run();

    if (!parity.empty())
        std::printf("\nGPU against CPU engines on %s\n%-22s %-58s %12s %10s\n", get_gpu_description().c_str(),
                    "engine", "compared", "largest diff", "allowed");
    for (const auto &[key, p] : parity)
        std::printf("%-22s %-58s %12.3g %10.3g%s\n", key.first.c_str(), key.second.c_str(), p.largest, p.allowed,
                    p.good ? "" : "  OVER");
    return result;
}
