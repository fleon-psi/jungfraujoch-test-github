// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RefinementNewtonGPU.h"

#include "RefinementRestraints.h"
#include "RefinementXray.h"

size_t RestraintNormalMatrixGPU::DeviceBytes(const RestraintSet &set, size_t n_atoms,
                                             const std::vector<int> &block_atoms, int iterations) {
    size_t entries = 0, rows = 0, params = 0, inverse = 0;
    for (const RestraintRecord &r : set.records)   // as At() lays out J
        switch (static_cast<RestraintKind>(r.kind)) {
            case RestraintKind::Plane:
                entries += static_cast<size_t>(r.atom[1]) * r.atom[1];
                rows += r.atom[1];
                break;
            case RestraintKind::Angle:
                entries += 3;
                rows++;
                break;
            case RestraintKind::Torsion:
            case RestraintKind::Chiral:
            case RestraintKind::NcsDistance:
                entries += 4;
                rows++;
                break;
            default:
                entries += 2;
                rows++;
                break;
        }
    for (int a : block_atoms) {
        params += a;
        inverse += static_cast<size_t>(3 * a) * (3 * a + 1) / 2;
    }
    const size_t n = 3 * params;
    return n_atoms * 4 * sizeof(float)                                                             // the positions
           + set.records.size() * (sizeof(RestraintRecord) + sizeof(int)) + set.plane_atoms.size() * sizeof(int)
           + rows * (sizeof(int) + 2 * sizeof(float))                                               // row starts, J v
           + entries * (8 * sizeof(float) + 3 * sizeof(int)) + params * sizeof(int)       // J, its transposed copy, index
           + n * 15 * sizeof(float)                                                     // seven vectors, diagonal
           + n * (2 * sizeof(float) + 2 * sizeof(int)) + 2 * block_atoms.size() * sizeof(int)        // h, the blocks
           + inverse * 2 * sizeof(float)                                                         // their inverses
           + static_cast<size_t>(iterations) * n * 3 * sizeof(float);                       // the kept residuals
}

// The host half: the index of J, as RestraintGaussNewton lays out its rows, with every row kept.
void RestraintNormalMatrixGPU::At(const RestraintSet &set, const std::vector<std::array<double, 4>> &xyzb) {
    if (!indexed_) {
        const RefinementStage stage("normal.index");
        // per record its first entry, and how many rows and entries there are
        const size_t records = set.records.size();
        std::vector<int> record_entry(records);
        size_t rows = 0, entries = 0;
        for (size_t i = 0; i < records; i++) {
            const RestraintRecord &r = set.records[i];
            record_entry[i] = static_cast<int>(entries);
            const int m = RestraintAtomCount(r);
            const bool plane = static_cast<RestraintKind>(r.kind) == RestraintKind::Plane;
            rows += plane ? m : 1;   // a plane: one row per atom, each over all of them
            entries += plane ? static_cast<size_t>(m) * m : m;
        }
        // per row its entries, per entry its parameter atom, and how many entries each parameter atom has
        std::vector<int> start(rows + 1), param(entries), entry_start(n_params_ + 1, 0);
        size_t row = 0, e = 0;
        auto add = [&](int atom) {
            const int k = param_of_[atom];
            param[e++] = k;
            if (k >= 0)
                entry_start[k + 1]++;
        };
        for (const RestraintRecord &r : set.records) {
            const int m = RestraintAtomCount(r);
            const bool plane = static_cast<RestraintKind>(r.kind) == RestraintKind::Plane;
            for (int i = 0; i < (plane ? m : 1); i++) {
                for (int k = 0; k < m; k++)
                    add(plane ? set.plane_atoms[r.atom[0] + k] : r.atom[k]);
                start[++row] = static_cast<int>(e);
            }
        }
        for (size_t k = 0; k < n_params_; k++)
            entry_start[k + 1] += entry_start[k];
        // per parameter atom its entries in their order, and the row of each
        std::vector<int> entry(entry_start.back()), row_at(entry_start.back());
        std::vector<int> fill(entry_start.begin(), entry_start.end() - 1);
        for (size_t r = 0; r < rows; r++)
            for (int q = start[r]; q < start[r + 1]; q++)
                if (const int k = param[q]; k >= 0) {
                    entry[fill[k]] = q;
                    row_at[fill[k]++] = static_cast<int>(r);
                }
        const RefinementStage upload("normal.index.upload");
        Upload(set.records, set.plane_atoms, record_entry, start, param, row_at, entry_start, entry);
        indexed_ = true;
    }
    Fill(xyzb);
}
