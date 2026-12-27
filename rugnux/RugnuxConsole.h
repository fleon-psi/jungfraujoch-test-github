// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <atomic>
#include <chrono>
#include <cstdint>
#include <memory>
#include <mutex>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <spdlog/spdlog.h>

#include "../common/Logger.h"
#include "Rugnux.h"

// What rugnux prints on its terminal: the run as numbered steps, each with one-line notes and the
// time it took, warnings and errors among them, and nothing else - every other line goes to the log
// file. On a terminal it draws a progress bar in place and shows durations only; written to a file or
// a pipe it prints plain ASCII lines, each opened by the time of day, so the output can be read back
// against the log.
//
//   Step 3  Integration (geometry pre-pass), 1800 images
//           ... 1800 images, 415 per second                              4.34 s
//           ------------------------------------------------------------ 4.40 s
//
// A note's time is how long the step had run since the line before it; the rule closes the step with
// its total, so the steps add up to the wall time.
class RugnuxConsole : public RugnuxObserver {
public:
    static constexpr int WIDTH = 78;

    // verbose: the whole log is shown on the terminal instead (-v), so this prints only the banner and
    // the summary itself and writes the steps into the log, where they appear among the other lines.
    // held: the lines are kept instead of printed, and TakeHeld hands them over - for a run beside others (a
    // sweep of a joint run), whose steps are printed as one block once it ends. It draws no live status line.
    explicit RugnuxConsole(bool verbose, bool held = false);

    bool Terminal() const { return terminal_; }

    // A line outside the steps (banner, summary), and the frame around them.
    void Line(const std::string &text);
    void Rule(char c);
    // "label   value", the value wrapped under itself.
    void Field(const std::string &label, const std::string &value);
    // Lines printed as they are: a held console's block (TakeHeld).
    void Block(const std::string &lines);
    // A held console's lines so far, which it then no longer holds.
    std::string TakeHeld();

    void OnStep(const std::string &title) override;
    void OnNote(const std::string &text) override;
    void OnPhase(const std::string &phase) override;
    void OnProgress(uint64_t done, uint64_t total) override;

    // Closes the step that is open: Finish when the run is done, Fail when it ends on an error.
    void Finish();
    void Fail();
    bool StepOpen();

    double Elapsed() const;   // seconds since the console was made

    // Called by the sink.
    void Message(spdlog::level::level_enum level, const std::string &text);
    void Heartbeat();

private:
    using Clock = std::chrono::steady_clock;

    const bool verbose_;
    const bool terminal_;
    const bool held_;
    std::string held_lines_;

    std::mutex m_;
    const Clock::time_point start_ = Clock::now();
    int step_ = 0;                 // the open step, 0 when none is
    int last_step_ = 0;
    std::string step_title_;
    Clock::time_point step_start_{};
    uint64_t step_nvtx_ = 0;       // the open step's NVTX range
    Clock::time_point mark_{};     // the last line of the open step
    int notes_ = 0;

    std::string status_;           // the live line at the bottom of a terminal, empty when none
    bool status_shown_ = false;
    unsigned spin_ = 0;
    std::vector<std::string> pending_log_;
    std::vector<std::string> pending_timing_;   // "TIMING step ..." lines, logged at debug level
    // Warnings by kind (the text without its numbers): how often each was raised, and how many of the
    // open step's repeats were held back.
    std::map<std::string, int> warnings_seen_;
    std::map<std::string, std::pair<int, std::string>> warnings_held_;   // log lines made under m_, written once it is released
    std::string phase_;            // what the pipeline says it is doing, for the status line
    std::atomic<int64_t> next_draw_ns_{0};

    // The image loop now running, for the bar and the rate.
    uint64_t loop_total_ = 0;
    uint64_t loop_last_ = 0;
    Clock::time_point loop_start_{};
    int milestone_ = 0;            // quarters already printed, when not on a terminal

    static double Seconds(Clock::duration d) { return std::chrono::duration<double>(d).count(); }
    void Emit(const std::string &line);                    // under m_
    void Timed(const std::string &text, double seconds);   // under m_
    void Wrapped(const std::string &first, const std::string &rest, const std::string &text);   // under m_
    void Close(const char *how);                           // under m_
    void DrawStatus();                                     // under m_
    void ClearStatus();                                    // under m_
    void LogLine(const std::string &text);                 // never under m_
    void FlushLog();                                       // never under m_
};

// The sink every Logger is routed to for the terminal: warnings and errors are printed, the other
// levels only keep the live status line moving. It holds the console, so the console lives as long
// as any Logger that can reach it.
spdlog::sink_ptr MakeConsoleSink(std::shared_ptr<RugnuxConsole> console);
