// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only AND MPL-2.0

// The shrink rule follows SolventMasker::shrink() and set_margin_around() of GEMMI's solmask.hpp
// (https://github.com/project-gemmi/gemmi/blob/master/include/gemmi/solmask.hpp)
// (c) Global Phasing Ltd., Mozilla Public License Version 2.0

// The bulk-solvent mask's shrink (ShrinkMaskMetal.h), compiled when first used from this source, which
// CMakeLists.txt copies into the binary.

#include <metal_stdlib>
using namespace metal;

struct Params {
    int nu, nv, nw;
    int n_near, n_far;
};

// gemmi's Grid::index_near_zero(): a coordinate in [-n, n) taken into the grid.
static uint index_near_zero(int u, int v, int w, constant Params &p) {
    u += u < 0 ? p.nu : 0;
    v += v < 0 ? p.nv : 0;
    w += w < 0 ? p.nw : 0;
    return uint(u) + uint(p.nu) * (uint(v) + uint(p.nv) * uint(w));
}

// One thread per point, ModelGrid.cpp's ShrinkMask() rule read from the mask as it was: a masked point becomes
// solvent where a near offset is solvent, or where a far offset is a solvent point with a masked near offset of its
// own. `offsets` holds the near ones, then the far ones, each stored wrapped as the CPU stores it.
kernel void shrink_mask(device const float *in [[buffer(0)]], device float *out [[buffer(1)]],
                        device const int3 *offsets [[buffer(2)]], constant Params &p [[buffer(3)]],
                        uint i [[thread_position_in_grid]]) {
    if (i >= uint(p.nu) * uint(p.nv) * uint(p.nw))
        return;
    const float x = in[i];
    if (x >= 1.0f) {
        out[i] = x;
        return;
    }
    const int u = int(i % uint(p.nu)), v = int(i / uint(p.nu) % uint(p.nv)), w = int(i / (uint(p.nu) * uint(p.nv)));
    bool margin = false;
    for (int k = 0; k < p.n_near && !margin; k++)
        margin = in[index_near_zero(u + offsets[k].x, v + offsets[k].y, w + offsets[k].z, p)] >= 1.0f;
    for (int k = p.n_near; k < p.n_near + p.n_far && !margin; k++) {
        const int3 d = offsets[k];
        if (!(in[index_near_zero(u + d.x, v + d.y, w + d.z, p)] >= 1.0f))
            continue;
        int pu = u + d.x, pv = v + d.y, pw = w + d.z;   // back into [0, n)
        pu += pu < 0 ? p.nu : 0;
        pv += pv < 0 ? p.nv : 0;
        pw += pw < 0 ? p.nw : 0;
        for (int j = 0; j < p.n_near && !margin; j++)
            margin = !(in[index_near_zero(pu + offsets[j].x, pv + offsets[j].y, pw + offsets[j].z, p)] >= 1.0f);
    }
    out[i] = margin ? 1.0f : x;
}
