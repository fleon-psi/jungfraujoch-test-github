// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>
#include <cmath>
#include <fstream>
#include <sstream>

#include "../image_analysis/indexing/FFBIDXIndexer.h"
#include "../image_analysis/indexing/FFBIDXIndexerCPU.h"
#include "FFBIDXTestData.h"
#include "GpuParity.h"

namespace {
    // The best cell is refined by least squares in float, a hundred roundings of 6e-8, and its score a mean over the spots.
    constexpr double FFBIDX_CELL = 1e-5, FFBIDX_SCORE = 1e-6;

    // The GPU library's raw output, before Refine(), with the configuration FFBIDXIndexer uses
    FFBIDXCells RunGPU(const Eigen::Matrix3f &cell, const std::vector<Coord> &spots) {
        fast_feedback::config_runtime<float> crt{};
        fast_feedback::config_persistent<float> cpers{
            .max_output_cells = 32,
            .max_input_cells = 1,
            .max_spots = static_cast<unsigned>(spots.size()),
            .num_candidate_vectors = 32,
            .redundant_computations = true,
        };
        fast_feedback::refine::indexer<float> indexer{cpers, crt};
        indexer.iCellM() = cell;
        for (size_t i = 0; i < spots.size(); i++) {
            indexer.spotX(i) = spots[i].x;
            indexer.spotY(i) = spots[i].y;
            indexer.spotZ(i) = spots[i].z;
        }
        indexer.index(1, spots.size());
        return {indexer.oCellM(), indexer.oScoreV()};
    }

    // Cell (rows) and spots of one of the library's test files: the first line is the cell, then a
    // spot per line; '#' starts a comment
    std::pair<Eigen::Matrix3f, std::vector<Coord>> ReadSimpleData(const std::string &path) {
        std::ifstream f(path);
        REQUIRE(f.good());
        std::vector<float> v;
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#')
                continue;
            std::istringstream s(line);
            float x;
            while (s >> x)
                v.push_back(x);
        }
        REQUIRE(v.size() >= 12);
        Eigen::Matrix3f cell;
        cell << v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8];
        std::vector<Coord> spots;
        for (size_t i = 9; i + 2 < v.size(); i += 3)
            spots.emplace_back(v[i], v[i + 1], v[i + 2]);
        return {cell, spots};
    }

    float RelativeDifference(const Eigen::Matrix3f &a, const Eigen::Matrix3f &b) {
        return (a - b).norm() / b.norm();
    }

    // CPU and GPU agree when the best scores agree and the CPU's best cell is one of the GPU's best
    // cells - the samples are the same, so a matching cell agrees to rounding, and two cells within
    // rounding of each other in score may come out in either order
    void CompareWithGPU(const std::string &name, const Eigen::Matrix3f &cell, const std::vector<Coord> &spots) {
        const auto gpu = RunGPU(cell, spots);
        const auto cpu = FFBIDXFindCells(cell, spots, spots.size());

        float best_match = INFINITY;
        for (int k = 0; k < gpu.scores.size(); k++)
            best_match = std::min(best_match, RelativeDifference(cpu.cells.block<3, 3>(0, 0), gpu.cells.block<3, 3>(3 * k, 0)));

        int top_matched = 0;
        for (int j = 0; j < cpu.scores.size(); j++)
            for (int k = 0; k < gpu.scores.size(); k++)
                if (RelativeDifference(cpu.cells.block<3, 3>(3 * j, 0), gpu.cells.block<3, 3>(3 * k, 0)) < 1e-3f) {
                    top_matched++;
                    break;
                }

        UNSCOPED_INFO(name << ": " << spots.size() << " spots, score CPU " << cpu.scores(0) << " GPU " << gpu.scores(0)
                      << ", best cell to GPU " << best_match << ", " << top_matched << "/32 cells matched");
        CHECK_PARITY("Indexer FFBIDX", "best score, relative",
                     std::abs(cpu.scores(0) - gpu.scores(0)) / std::abs(gpu.scores(0)), FFBIDX_SCORE);
        CHECK_PARITY("Indexer FFBIDX", "best cell, relative", best_match, FFBIDX_CELL);
        CHECK_PARITY("Indexer FFBIDX", "of the 32 candidate cells, not among the GPU's", cpu.scores.size() - top_matched, 3);
    }
}

TEST_CASE("FFBIDXIndexerCPU_MatchesGPU", "[gpu][Indexing]") {

    for (int i = 0; i < 9; i++) {
        for (const std::string kind: {"local", "peakfinder8", "radial"}) {
            const std::string name = "image" + std::to_string(i) + "_" + kind + ".txt";
            const auto [cell, spots] = ReadSimpleData(std::string(FFBIDX_SIMPLE_DATA_DIR) + "/" + name);
            CompareWithGPU(name, cell, spots);
        }
    }

    for (size_t i = 0; i < TestCells().size(); i++) {
        const auto spots = SyntheticStill(TestCells()[i], 1234 + i, 10);
        CompareWithGPU("synthetic " + std::to_string(i), CellMatrix(TestCells()[i]), spots);
    }
}
