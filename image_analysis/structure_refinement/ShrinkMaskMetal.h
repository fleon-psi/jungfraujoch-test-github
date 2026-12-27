// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// The bulk-solvent mask's shrink (ModelGrid.cpp, ShrinkMask) on an Apple GPU (macOS only): one thread per point, the
// CPU's rule read from the mask as it was - the same mask, bit for bit. tests/ShrinkMaskMetalTest.cpp holds it to the
// CPU's.

#include <array>
#include <cstddef>
#include <vector>

// `in` shrunk into `out` (nu nv nw floats each, u fastest), with the CPU's offsets: `near`, then `far`, each stored
// wrapped (a positive offset less the grid's size). False where the GPU does not take it - no Metal device the process
// may use (rugnux --no-gpu hides it); `out` is then untouched. Throws JFJochException on a Metal failure.
bool ShrinkMaskMetal(int nu, int nv, int nw, const std::vector<std::array<int, 3>> &near,
                     const std::vector<std::array<int, 3>> &far, const float *in, float *out);
// How many masks the GPU has shrunk in this process.
size_t ShrinkMaskMetalCalls();
