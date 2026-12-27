// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "spdlog/sinks/daily_file_sink.h"
#include "spdlog/sinks/stdout_color_sinks.h"
#include "spdlog/sinks/base_sink.h"
#include "spdlog/fmt/bin_to_hex.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#include <map>
#include <set>

#include "Logger.h"
#include "GitInfo.h"

#ifdef JFJOCH_USE_NVTX
#include <nvtx3/nvToolsExt.h>

uint64_t NvtxRangeStart(const std::string &name) {
    return nvtxRangeStartA(name.c_str());
}

void NvtxRangeEnd(uint64_t id) {
    nvtxRangeEnd(id);
}
#else
uint64_t NvtxRangeStart(const std::string &) {
    return 0;
}

void NvtxRangeEnd(uint64_t) {}
#endif

double PeakResidentGB() {
#ifdef __linux__
    std::ifstream status("/proc/self/status");
    std::string line;
    while (std::getline(status, line))
        if (line.rfind("VmHWM:", 0) == 0)
            return std::stod(line.substr(6)) / (1024.0 * 1024.0);   // kB
#endif
    return NAN;
}

std::string MemoryNow() {
#ifdef __linux__
    std::ifstream status("/proc/self/status");
    std::string line;
    double rss = NAN, anon = NAN, file = NAN;
    while (std::getline(status, line)) {
        const auto kb = [&](size_t n) { return std::stod(line.substr(n)) / (1024.0 * 1024.0); };
        if (line.rfind("VmRSS:", 0) == 0) rss = kb(6);
        else if (line.rfind("RssAnon:", 0) == 0) anon = kb(8);
        else if (line.rfind("RssFile:", 0) == 0) file = kb(8);
    }
    std::string out = fmt::format("rss {:.2f} GB (anonymous {:.2f}, files {:.2f})", rss, anon, file);
#ifdef __GLIBC__
    // glibc's own account of its heap (malloc_info: mallinfo counts in int and wraps past 2 GB), from the totals
    // it closes with: what its arenas took from the system, what of that it holds free, what it serves from
    // mappings of their own, and how many arenas (heaps) there are.
    char *text = nullptr;
    size_t text_size = 0;
    if (FILE *f = open_memstream(&text, &text_size)) {
        malloc_info(0, f);
        fclose(f);
        const std::string xml(text, text_size);
        free(text);
        const auto size_of = [&](const std::string &tag) {
            const auto at = xml.rfind(tag);
            if (at == std::string::npos)
                return 0.0;
            const auto size = xml.find("size=\"", at);
            return std::stod(xml.substr(size + 6)) / 1e9;
        };
        size_t arenas = 0;
        for (auto at = xml.find("<heap nr="); at != std::string::npos; at = xml.find("<heap nr=", at + 1))
            ++arenas;
        const double system = size_of("<system type=\"current\""), free_bytes = size_of("<total type=\"fast\"")
                              + size_of("<total type=\"rest\""), mapped = size_of("<total type=\"mmap\"");
        out += fmt::format(", heap {:.2f} GB in use in {} arenas + {:.2f} GB held free, {:.2f} GB in its own mappings",
                           system - free_bytes, arenas, free_bytes, mapped);
    }
#endif
    return out;
#else
    return {};
#endif
}

namespace {
    spdlog::sink_ptr routed_sink;   // set once, at start-up, before any thread logs
    std::map<std::string, spdlog::level::level_enum> service_levels;   // the same
    thread_local spdlog::sink_ptr thread_sink;   // RouteThread
}

void Logger::RouteAll(spdlog::sink_ptr sink) {
    routed_sink = std::move(sink);
}

void Logger::RouteThread(spdlog::sink_ptr sink) {
    thread_sink = std::move(sink);
}

spdlog::sink_ptr Logger::ThreadRoute() {
    return thread_sink;
}

void Logger::ServiceLevel(const std::string &service, spdlog::level::level_enum level) {
    service_levels[service] = level;
}

Logger::Logger(const std::string &service_name, const std::string &file_name) {
    if (thread_sink || routed_sink) {
        spdlog_logger = std::make_shared<spdlog::logger>(service_name, thread_sink ? thread_sink : routed_sink);
        spdlog_logger->set_level(spdlog::level::debug);
        return;
    }
    std::string variant = "";
#ifdef JFJOCH_USE_CUDA
    variant += "C";
#endif
    variant += "F";
    std::vector<spdlog::sink_ptr> sinks;

    sinks.push_back(std::make_shared<spdlog::sinks::stdout_color_sink_mt>());
    if (!file_name.empty())
        sinks.push_back(std::make_shared<spdlog::sinks::daily_file_sink_mt>(file_name, 23, 59));

    spdlog_logger = std::make_shared<spdlog::logger>(service_name, std::begin(sinks), std::end(sinks));
    if (const auto it = service_levels.find(service_name); it != service_levels.end())
        spdlog_logger->set_level(it->second);
    {
        // The version line goes out once per service: a run makes many loggers of one service (every FFT indexer
        // is one). Function-local, as a static Logger (jfjoch_writer's) is made before this file's own statics.
        static std::mutex version_mutex;
        static std::set<std::string> version_logged;
        std::unique_lock ul(version_mutex);
        if (!version_logged.insert(service_name).second)
            return;
    }
    if (jfjoch_git_sha1().empty())
        spdlog_logger->info("Version {} {}", jfjoch_version(), variant);
    else
        spdlog_logger->info("Version {} (git {} {}) {}",
                            jfjoch_version(),
                            jfjoch_git_sha1().substr(0, 6),
                            jfjoch_git_date(),
                            variant);
}

class LogBufferSink : public spdlog::sinks::base_sink<std::mutex> {
public:
    struct Line {
        spdlog::log_clock::time_point time;
        spdlog::level::level_enum level;
        std::string text;
    };
    std::vector<Line> lines;
protected:
    void sink_it_(const spdlog::details::log_msg &msg) override {
        lines.push_back({msg.time, msg.level, std::string(msg.payload.data(), msg.payload.size())});
    }
    void flush_() override {}
};

Logger::Logger(std::shared_ptr<LogBufferSink> sink) : buffer(std::move(sink)) {
    spdlog_logger = std::make_shared<spdlog::logger>("buffer", buffer);
    spdlog_logger->set_level(spdlog::level::trace);   // the logger it is replayed into filters
}

Logger Logger::Buffered() {
    return Logger(std::make_shared<LogBufferSink>());
}

// Called once the work that logged is finished, so nothing is still writing to the buffer. Each line
// keeps the time it was logged at, not the time of the replay, so a timestamped log still shows when
// the work happened.
void Logger::ReplayInto(Logger &to) const {
    for (const auto &l : buffer->lines)
        to.spdlog_logger->log(l.time, spdlog::source_loc{}, l.level, l.text);
}

void Logger::ErrorException(const std::exception &e) {
    spdlog_logger->error(e.what());
}

Logger &Logger::Verbose(bool input) {
    if (input)
        spdlog_logger->set_level(spdlog::level::debug);
    else
        spdlog_logger->set_level(spdlog::level::info);
    return *this;
}