// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "../../common/CrystalLattice.h"
#include "../../common/UnitCell.h"
#include "../../common/Coord.h"
#include <Eigen/Dense>
#include <optional>
#include "gemmi/symmetry.hpp"

struct LatticeSearchResult {
    int niggli_class = 44;
    CrystalLattice primitive_reduced;
    CrystalLattice conventional;
    gemmi::CrystalSystem system = gemmi::CrystalSystem::Triclinic;
    char centering = 'P'; // 'P','A','B','C','I','F','R'

    // Change-of-basis from primitive_reduced to conventional:
    // conventional = primitive_reduced.Multiply(reindex)
    gemmi::Mat33 reindex = gemmi::Mat33(1, 0, 0, 0, 1, 0, 0, 0, 1);
};

// The tolerance the 44-character walk holds its LENGTH equalities to, relative: two axes that agree
// to this are read as equal and the metric is promoted to the class that equality carries. Named
// rather than written into the signature because a geometry error can manufacture the equality - a
// beam centre off by delta px moves an axis of length a by delta*p*a/(D*lambda) relative - and the
// code that has to ask whether that is what happened compares against this very number.
constexpr double LATTICE_SEARCH_DIST_TOLERANCE = 0.03;

// The tolerance the same walk holds its ANGLE equalities to, in degrees.
constexpr double LATTICE_SEARCH_ANGLE_TOLERANCE_DEG = 3.0;

LatticeSearchResult LatticeSearch(const CrystalLattice& L,
                                  double dist_tolerance = LATTICE_SEARCH_DIST_TOLERANCE,
                                  double angle_tolerance_deg = LATTICE_SEARCH_ANGLE_TOLERANCE_DEG);

// The same 44-character walk, restricted to the characters of ONE Bravais class: the setting of L
// that carries exactly (system, centering), or nothing when no character of that class fits the
// metric. LatticeSearch returns the FIRST character that fits, which is the most symmetric setting
// the metric supports, so a tetragonal-P lattice never comes back in its C-centred orthorhombic
// setting even though the same lattice has one. Used where a space group has been fixed by hand and
// the setting the reflections must be indexed in is that group's own lattice, not the most
// symmetric one. A trigonal-P group has a hexagonal-P lattice - ask for Hexagonal, 'P'.
std::optional<LatticeSearchResult> LatticeSearchForClass(const CrystalLattice& L,
                                                         gemmi::CrystalSystem system, char centering,
                                                         double dist_tolerance = LATTICE_SEARCH_DIST_TOLERANCE,
                                                         double angle_tolerance_deg = LATTICE_SEARCH_ANGLE_TOLERANCE_DEG);

// The lattice of a space group the user fixed, searched for in L's metric: L is put in the setting of
// the group's own Bravais class and never promoted past it (a P 1 run stays triclinic on a metrically
// monoclinic cell). A trigonal-P group sits on a hexagonal-P lattice; a primitive group the lattice
// has no primitive cell for is put on a centred cell of its system, labelled 'P'. Empty where the
// metric cannot carry the group's system at all.
std::optional<LatticeSearchResult> LatticeSearchForGroup(const CrystalLattice &L, const gemmi::SpaceGroup &sg);

// The lattice of a crystal system the user fixed (the cell given with -C): of the system's centrings
// the metric carries - the cell typed cannot say which the crystal has, the data can - the one it fits
// best. Primitive first on a tie: a C-centred monoclinic lattice with beta near 90 also passes, 2 deg
// off, as a primitive one, and that cell is not the crystal's.
// The hexagonal family takes a rhombohedral lattice as well. Empty where the metric carries none.
std::optional<LatticeSearchResult> LatticeSearchForSystem(const CrystalLattice &L, gemmi::CrystalSystem system);

// Order of the lattice point group, so "lower symmetry" is a well-defined comparison
// (gemmi's enum orders Trigonal after Tetragonal, which have 6 and 8 rotations).
int LatticePointGroupOrder(gemmi::CrystalSystem system);

// The free parameters of a metric held to a crystal system: six for triclinic down to one for cubic. A
// trigonal metric, rhombohedral or on hexagonal axes, has two, as a hexagonal one does. So a group whose
// system has more of them than the lattice it was indexed on holds the cell to less than the lattice did.
int LatticeMetricFreedom(gemmi::CrystalSystem system);

// Whether the conventional metric of this class asserts an equality between cell LENGTHS (a = b, and
// for cubic a = b = c). Those are the promotions the relative tolerance above admits far more widely
// than the spot positions resolve; every other class is carried by its angles alone. The walk run
// with dist_tolerance = 0 grants no such equality, and so returns the class the metric carries on
// its angles alone - the OTHER hypothesis about any of these promotions, which rugnux runs as its
// own pass and judges on what it realises (see RunAllPasses).
bool ClassImposesLengthEquality(gemmi::CrystalSystem system);

// How far `free_primitive` departs from the length equality `sr`'s class asserts, relative: the
// larger of |a-b| and (cubic only) |b-c| over their mean, read in that class's CONVENTIONAL basis.
// 0 where the class asserts no length equality.
//
// `free_primitive` is a lattice in `sr.primitive_reduced`'s basis - the free (triclinic) refinement
// of the same candidate - and the point of the function is to put it in the basis where a and b are
// the pair the class equates. The basis map is derived from the `primitive_reduced` / `conventional`
// pair `sr` carries, NOT from `sr.reindex`: a caller that re-expresses a metrically hexagonal
// lattice in hexagonal axes rewrites `conventional` and leaves `reindex` describing the C-centred
// orthorhombic setting it replaced, and that setting has b = a*sqrt(3) BY CONSTRUCTION - so reading
// a against b through the stale matrix reports 2(sqrt(3)-1)/(sqrt(3)+1) = 53.6 % on EVERY hexagonal
// lattice there is, whatever the crystal. The two cells describe one lattice, so the map between
// them is the integer relabelling of its basis vectors.
double LengthEqualityDeparture(const LatticeSearchResult &sr, const CrystalLattice &free_primitive);

// The same question for the classes carried by their angles alone (monoclinic, orthorhombic): the
// largest departure, in degrees, of an angle the class holds at 90 in its CONVENTIONAL basis, read on
// `free_primitive` (the free refinement, in `sr.primitive_reduced`'s basis). The walk admits such an
// angle up to LATTICE_SEARCH_ANGLE_TOLERANCE_DEG away, which on a large cell is far wider than the spot
// positions resolve. 0 for every other class.
double AngleEqualityDeparture_deg(const LatticeSearchResult &sr, const CrystalLattice &free_primitive);

// How far the matched lattice's metric sits from the IDEAL metric of its class, as a fraction of the
// tolerance that admitted it: 0 is exactly the class, 1 is the edge of what the walk accepts. The
// walk computes this and throws it away - a cell 0.02 deg from being C-centred monoclinic and one
// 0.74 deg from it are both reported as C-centred monoclinic, and on a free refinement the
// difference between them is the difference between a lattice and one drifting away from a lattice.
// A triclinic match has no condition to violate, so it is 0.
double MetricDeviation(const LatticeSearchResult &sr);

// The nearest lattice whose metric the rotations of `sg` leave invariant, with L's own orientation.
// Averaging the metric tensor over the group is the projection onto the metrics it fixes, and
// A' = G_sym^(1/2) G^(-1/2) A is the lattice carrying that metric in A's own orientation - the
// smallest change to the cell that lets the group describe it at all. For a caller that has ADOPTED a
// group on a cell no fit under that group ever produced: a C 1 2 1 whose alpha is 88.5 is not a cell
// to report, whatever confirmed the two-fold. Where the spots can be asked instead - a constrained
// re-refinement - they are the better answer; this is what is left when that is refused.
CrystalLattice SymmetrizeMetric(const CrystalLattice &L, const gemmi::SpaceGroup &sg);
