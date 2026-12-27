// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <optional>
#include <utility>
#include <vector>

#include "../../common/UnitCell.h"

// Two groups of frames whose cells differ by less than this (relative: in volume for a given cell, in the
// cell's shape for SeparateCellForms) are one crystal form - a cell drifting with dose, or refined a little
// differently in different orientations, falls into groups too.
constexpr double MIN_FORM_SEPARATION = 0.01;

// The populations of a histogram of one value per frame: each a peak out to the valley on either side that
// separates it from the next (an infinite bound where none does), holding at least a tenth of the frames.
// The bin follows the spread of the data, so neither the width of a population nor its distance to the next
// is a fixed number. None for too few frames to tell.
struct CellPopulationRange {
    double low, high;
    size_t count;
    double mean;
};
std::vector<CellPopulationRange> CellPopulations(const std::vector<double> &relative_volume);

// Serial stills given a cell: which frames belong to that crystal. A sample can hold two crystal forms
// (a polymorph, a different hydration state), and a known-cell indexer fits both to the given cell's
// orientation search - the refined cells then fall into two volume populations, and merging both mixes
// two structures. The populations are the peaks of the histogram of v / v_given - 1, each out to the
// valley on either side that separates it from another (CellPopulations). The one kept is the population
// whose mean cell is nearest the given cell - in its proportions (the ratios of its edges and its angles),
// which a wrong detector distance leaves alone, before its size, which the distance scales: in volume alone,
// a distance 4% long put the other form of a two-form sample nearer the given cell than its own. A run with
// one population has no such valley and keeps every frame.
//
// cells: the refined cell of each indexed frame. Returns the [low, high] range of v / v_given - 1 to keep.
std::pair<double, double> GivenCellPopulation(const std::vector<UnitCell> &cells, const UnitCell &given);

// Serial stills with the cell found by the run: whether the frames merged on its cell are two crystal forms.
// A sample can hold two forms whose cells are within the tolerance that puts a frame on the run's cell, and
// merging both mixes two structures. Each frame's cell is put on the axes of `reference` (AlignedCell) and
// described by its edges, as logarithms, which are projected on the direction they spread along most, where
// two forms lie apart; the populations of that coordinate
// (CellPopulations) are the forms. The largest is the major form; the next, where its mean shape is
// MIN_FORM_SEPARATION away, the minor one.
struct CellForms {
    std::vector<int> form;            // per cell: 1 in the minor form, 0 otherwise
    std::vector<double> coordinate;   // per cell, along the direction of the largest spread
    size_t minor_frames = 0;
    std::optional<UnitCell> minor_cell;   // its mean, on the reference's axes
    double separation = 0.0;          // between the two forms' mean shapes
};
CellForms SeparateCellForms(const std::vector<UnitCell> &cells, const UnitCell &reference);

// A cell with its axes (each with the angle opposite it) in the order whose edges are nearest `reference`'s:
// a frame indexed with two near-equal axes the other way round, described as the reference is.
UnitCell AlignedCell(const UnitCell &cell, const UnitCell &reference);
