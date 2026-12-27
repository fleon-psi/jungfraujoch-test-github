// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>

#include "Rugnux.h"
#include "../reader/JFJochReaderDataset.h"

// A rotation collection processed inside the broker while its frames arrive: what a bare `rugnux` on
// the same file would set, with the run made fast_live. What it makes is returned in memory
// (ProcessResult::outputs), for the broker to build the END message from, and the model, where one is
// given, is placed and validated as `rugnux --model` does.
struct RugnuxLiveSetup {
    DiffractionExperiment experiment;
    ProcessConfig config;
};

RugnuxLiveSetup MakeRugnuxLiveSetup(const JFJochReaderDataset &dataset, int nthreads,
                                    std::shared_ptr<const RugnuxModel> model);

// The first frames of a serial collection, processed inside the broker before the rest are analysed:
// what a bare `rugnux --no-merge` (with -C where the collection states a cell) on those frames sets.
// The run's beam centre and mask are what the broker then analyses the whole collection with.
// max_spot_count: as the user gave it for the collection; unset, rugnux's default, the budget measured as rugnux does
RugnuxLiveSetup MakeRugnuxStillsPrePassSetup(const JFJochReaderDataset &dataset, int nthreads,
                                             std::optional<int64_t> max_spot_count = {});

// Builds on every card, at the same time, the GPU FFT indexers a live run of this setup is known to
// need - its first pass's (the settings Rugnux gives it) - and with them the card's CUDA context.
// Meant for the time between the start message and the first image, while the cards are idle, under an
// FFTIndexerReuse that outlives it: they are kept for the passes to borrow, and nothing the run
// computes depends on it. No-op without a GPU.
void WarmUpRugnuxLiveGPU(const RugnuxLiveSetup &setup);
