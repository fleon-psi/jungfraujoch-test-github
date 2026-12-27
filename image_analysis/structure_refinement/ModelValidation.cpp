// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ModelValidation.h"
#include "ModelScaling.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <array>
#include <atomic>
#include <chrono>
#include <mutex>
#include <functional>
#include <memory>
#include <future>
#include <numeric>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>
#include <limits>
#include <unordered_map>

#include <gemmi/assembly.hpp>   // expand_ncs
#include <gemmi/blob.hpp>       // find_blobs_by_flood_fill (the anomalous peaks)
#include <gemmi/modify.hpp>     // transform_pos_and_adp
#include <gemmi/neighbor.hpp>   // NeighborSearch
#include <gemmi/it92.hpp>      // IT92 x-ray form factors
#include <gemmi/dencalc.hpp>   // DensityCalculator
#include <gemmi/fourier.hpp>   // get_size_for_hkl, get_f_phi_on_grid (the maps)
#include <gemmi/solmask.hpp>   // SolventMasker
#include <gemmi/scaling.hpp>   // Scaling (bulk solvent + anisotropic B)
#include <gemmi/stats.hpp>     // calculate_data_statistics

#include "../../common/CorrelationCoefficient.h"
#include "../../common/JFJochMath.h"   // PI (M_PI is not standard, and MSVC does not define it)
#include "../../common/HostMemory.h"
#include "../../common/Logger.h"
#include "../../common/ParallelFor.h"
#include "../scale_merge/ReindexAmbiguity.h"   // ReindexReflections
#include "../scale_merge/CrystalSetting.h"     // CellMappingOperators
#include "ModelFFT.h"
#include "ModelGrid.h"   // PutModelDensityOnGrid, PutMaskOnGrid
#include "RigidBodyRefine.h"
#include "MolecularReplacement.h"   // the warm-up of a prediction
#include "PortableRandom.h"
#include "SigmaA.h"
#include "RefinementADP.h"   // PlaceTlsGroups
#ifdef JFJOCH_USE_CUDA
#include "ModelStructureFactorsGPU.h"
#include "../indexing/CUDAMemHelpers.h"   // cuda_trim_allocation_pool
#include "RigidBodyGPU.h"
#include "RigidBodyGPUEngine.h"   // RigidBodyGPUEngine::CurrentDevice
#include "RefinementGPUEngine.h"  // RefinementGPUEngine::LoadModules
#include "../../common/CUDAWrapper.h"
#include "../../common/JFJochException.h"
#else
class ModelStructureFactorsGPU;
#endif

void ExpandStrictNcs(gemmi::Structure &st) {
    if (std::any_of(st.ncs.begin(), st.ncs.end(), [](const gemmi::NcsOp &op) { return !op.given; }))
        gemmi::expand_ncs(st, gemmi::HowToNameCopiedChain::Short);
}

// How many Bijvoet differences a resolution shell of AnomalousDifferenceWeights holds, and how many shells
// there are at least and at most.
constexpr size_t ANOMALOUS_WEIGHT_SHELL_PAIRS = 500;
constexpr size_t ANOMALOUS_WEIGHT_MIN_SHELLS = 5;
constexpr size_t ANOMALOUS_WEIGHT_MAX_SHELLS = 20;

std::vector<float> AnomalousDifferenceWeights(const std::vector<double> &inv_d2, const std::vector<float> &difference,
                                              const std::vector<float> &variance) {
    const size_t n = difference.size();
    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return std::make_pair(inv_d2[a], a) < std::make_pair(inv_d2[b], b);
    });
    const size_t shells = std::clamp(n / ANOMALOUS_WEIGHT_SHELL_PAIRS, ANOMALOUS_WEIGHT_MIN_SHELLS,
                                     ANOMALOUS_WEIGHT_MAX_SHELLS);
    std::vector<float> weight(n);
    for (size_t s = 0; s < shells; s++) {
        const size_t begin = s * n / shells, end = (s + 1) * n / shells;
        double mean_square = 0;
        for (size_t i = begin; i < end; i++)
            mean_square += difference[order[i]] * difference[order[i]];
        mean_square /= static_cast<double>(end - begin);
        // The shell's observed <dF^2> stands in for the variance of the signal, so the weight only ranks the
        // differences of one shell by their sigma and cannot switch a shell off where the sigmas are too large.
        // Related: Ursby & Bourgeois (1997) Acta Cryst. A53, 564-575; Read & McCoy (2011) Acta Cryst. D67, 338-344
        for (size_t i = begin; i < end; i++)
            weight[order[i]] = static_cast<float>(mean_square / (mean_square + variance[order[i]]));
    }
    return weight;
}

namespace {

using Table = gemmi::IT92<float>;

// Stable key for a Miller index reduced into the ASU (indices are small, well within +/-512).
long hkl_key(const gemmi::Miller &h) {
    return (h[0] + 512L) * 1048576 + (h[1] + 512L) * 1024 + (h[2] + 512L);
}

// FFT ASU map coefficients into a real-space map, on `gpu` where the validation has one.
gemmi::Grid<float> map_from_coefficients(gemmi::AsuData<std::complex<float>> &coef, ModelStructureFactorsGPU *gpu) {
#ifdef JFJOCH_USE_CUDA
    if (gpu != nullptr) {
        try {
            return gpu->Map(coef);
        } catch (const JFJochException &e) {
            throw RigidBodyGPUFailure(e.what());
        }
    }
#else
    (void) gpu;
#endif
    coef.ensure_sorted();
    std::array<int, 3> size = gemmi::get_size_for_hkl(coef, {{0, 0, 0}}, 3.0);
    return MapFromFPhi(gemmi::get_f_phi_on_grid<float>(coef, size, true));
}

// The RMS of a map, the sigma it is read in: the one its CCP4 header states (Ccp4::update_ccp4_header).
double map_rms(const gemmi::Grid<float> &map) {
    return gemmi::calculate_data_statistics(map.data).rms;
}

// Cubic, not the default linear, for reading a map at a point. The maps are sampled every d_min/3,
// and a peak that sharp read by trilinear interpolation comes out up to a quarter low - unevenly
// enough to reorder the anomalous sites.
constexpr int MAP_INTERPOLATION_ORDER = 3;

// How deep a trough at an atom has to be before the anomalous map is called inverted. Well clear of
// the couple of sigma a map with no anomalous signal reaches at its noisiest atom.
constexpr double ANOMALOUS_INVERSION_SIGMA = 5.0;

// How many anomalous sites the report names. The strongest few are what says whether the anomalous
// signal is there and what carries it; a full site list is what the map file is for.
constexpr size_t MAX_ANOMALOUS_SITES = 10;

// The lightest element counted as an anomalous scatterer: phosphorus. Below it (C, N, O, Na, Mg) f''
// is a fraction of sulfur's at any wavelength these data are taken at.
constexpr int ANOMALOUS_SCATTERER_MIN_Z = 15;

// A peak of the anomalous map is reported as unexplained at this height or more where no anomalous scatterer
// of the model is within ANOMALOUS_PEAK_EXPLAINED of it; at most MAX_ANOMALOUS_PEAKS of them.
constexpr double ANOMALOUS_PEAK_SIGMA = 5.0;
constexpr double ANOMALOUS_PEAK_EXPLAINED = 1.5;   // A
constexpr size_t MAX_ANOMALOUS_PEAKS = 10;

// How many random placements of the same model the real fit is compared against. The verdict is
// (real - mean)/sd of this sample, so what matters is not the mean but how well the SPREAD is
// pinned: the relative error on an sd from n draws is 1/sqrt(2(n-1)), and a sample that happens to
// come out narrow is what turns a model that does not fit into one that appears to. Measured on the
// case that sits closest to the gate - a model of an unrelated protein, 1.83 sigma against a
// threshold of 3 - the chance of it reading over the gate on a different seed is 31% at n=3, 17% at
// n=5, 6% at n=9.
//
// Nine rather than five because the replicates run concurrently: the null costs the SLOWEST of them
// rather than their sum, and the slowest of nine is barely above the slowest of five, so the extra
// four are close to free in wall clock (measured 2.5 s against 2.6 s) up to the thread count.
constexpr int NULL_REPLICATES = 9;

// Fixed, so the same data and the same model give the same verdict on every run.
constexpr unsigned NULL_SEED = 20260902;

// How many draws the null may throw away for lying within the rigid body's reach of the model's own
// orientation. Only a model small enough for that reach to cover most orientations gets near it, and
// there the remaining draws are taken as they come rather than the run searching forever.
constexpr int NULL_MAX_REDRAWS = 1000;
// The same for a replicate drawn again after it was placed, each of which costs a whole placement.
constexpr int NULL_MAX_PLACED_REDRAWS = 10;

// How far above its own null a fit has to sit before the model is allowed to decide anything. The cut
// is in sigma of that null and not in R: measured, the R a model that explains nothing reaches moves
// with the model's atom count and B-factors as much as with the data, so no value of R separates the
// two on its own. Measured at nine replicates, the crystal's own model reads +17.7 sigma and an
// unrelated protein +1.7, so the cut sits in a gap an order of magnitude wider than the sd it is
// measured in.
//
// The cut is 3 sigma of the null - one-sided, 0.135% - but the null's mean and sd are not known, only
// estimated from NULL_REPLICATES draws, and the fit is one more draw. At the same probability that
// draw lies t(n-1) * sqrt(1 + 1/n) sample sds above the sample mean: 4.28 * 1.054 = 4.51 for n = 9.
// Read as if the sd were known, a narrow sample is what lets a model that does not fit through:
// measured, an unrelated helical protein on a helical crystal read +3.05 against nine draws and +2.09
// against 48, whose best random placement fitted as well as it did. Across the open arm the deposited
// models read +7.0 and up.
constexpr double MODEL_FIT_SIGMA = 4.51;

// The lead an indexing must take over its runner-up, in sd of the lead random placements take. It is
// read only for a model that has already passed MODEL_FIT_SIGMA, so it is never all that stands between
// a wrong model and a decision; across the open arm the deposited models that settle an indexing lead
// by +4.2 sigma and up.
constexpr double INDEXING_MARGIN_SIGMA = 3.0;

// The resolution the null and the real fit's side of it are scored to (see the null below), and the
// fewest free reflections it may leave the indexing margin, which is read in R-free.
constexpr double NULL_D_MIN = 3.5;
constexpr size_t NULL_MIN_FREE = 1000;

// Mean and sample standard deviation of a small sample.
std::pair<double, double> mean_sd(const std::vector<double> &v) {
    if (v.size() < 2)
        return {v.empty() ? 0.0 : v.front(), 0.0};
    const double mean = std::accumulate(v.begin(), v.end(), 0.0) / static_cast<double>(v.size());
    double s2 = 0;
    for (double x : v)
        s2 += (x - mean) * (x - mean);
    return {mean, std::sqrt(s2 / static_cast<double>(v.size() - 1))};
}

// A rotation drawn uniformly from SO(3), through a uniform random unit quaternion.
// Following Shoemake (1992) Graphics Gems III, 124-132
gemmi::Mat33 random_rotation(std::mt19937 &rng) {
    const double u1 = PortableUniform(rng), t2 = 2 * PI * PortableUniform(rng), t3 = 2 * PI * PortableUniform(rng);
    const double r1 = std::sqrt(1 - u1), r2 = std::sqrt(u1);
    const double x = r1 * std::sin(t2), y = r1 * std::cos(t2), z = r2 * std::sin(t3), w = r2 * std::cos(t3);
    return {1 - 2 * (y * y + z * z), 2 * (x * y - z * w),     2 * (x * z + y * w),
            2 * (x * y + z * w),     1 - 2 * (x * x + z * z), 2 * (y * z - x * w),
            2 * (x * z - y * w),     2 * (y * z + x * w),     1 - 2 * (x * x + y * y)};
}

// A rotation of the lattice, given on fractional coordinates as a symmetry operator is, in Cartesian
// coordinates - the frame the null's orientations are drawn in.
gemmi::Mat33 cartesian_rotation(const gemmi::Op &op, const gemmi::UnitCell &cell) {
    gemmi::Mat33 f;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            f.a[i][j] = static_cast<double>(op.rot[i][j]) / gemmi::Op::DEN;
    return cell.orth.mat.multiply(f).multiply(cell.frac.mat);
}

// Whether a Cartesian matrix keeps lengths and angles. An operator of a group the cell does not obey - a centred
// group's on a primitive cell of the same lattice - becomes a matrix that shears. On a cell within the tolerances of
// its group R R^T stays within 0.25 of the identity; an operator off the cell is 0.5 or more away.
bool is_rotation(const gemmi::Mat33 &r) {
    const gemmi::Mat33 d = r.multiply(r.transpose());
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            if (std::fabs(d.a[i][j] - (i == j ? 1.0 : 0.0)) > 0.3)
                return false;
    return true;
}

// The angle, in degrees, of the rotation from `rot` to the nearest of `orientations`.
double angle_to_nearest_deg(const gemmi::Mat33 &rot, const std::vector<gemmi::Mat33> &orientations) {
    double best = 180.0;
    for (const gemmi::Mat33 &o : orientations) {
        const gemmi::Mat33 d = rot.multiply(o.transpose());
        const double c = std::clamp((d.a[0][0] + d.a[1][1] + d.a[2][2] - 1.0) / 2.0, -1.0, 1.0);
        best = std::min(best, std::acos(c) * 180.0 / PI);
    }
    return best;
}

// Everything one fit moves: the model itself, and the structure factors that follow it. The real
// model has one of these and every null replicate gets a copy of its own, which is what lets the
// replicates run at the same time without stepping on each other.
struct ModelState {
    gemmi::Structure st;
    gemmi::AsuData<std::complex<float>> fcalc, fmask;
};

// Turn the model about its own centroid, so it keeps its place in the cell and loses its orientation. A model
// expanded into symmetry images (expand_into_data_group) is turned as one image and the others follow by the
// symmetry - `images`, the rotation that makes each, the identity alone for a model as read: a null whose images
// had lost the symmetry between them would fit worse than any model that has it, a wrong one included.
void reorient_about_centroid(gemmi::Model &model, const gemmi::Mat33 &rot, const std::vector<gemmi::Mat33> &images) {
    std::vector<gemmi::Position> pos = ModelPositions(model);
    if (pos.empty())
        return;
    const size_t atoms = pos.size() / images.size();   // of one image; they follow one another
    for (size_t k = 0; k < images.size(); k++) {
        const gemmi::Mat33 turn = images[k].multiply(rot).multiply(images[k].inverse());
        gemmi::Vec3 centre;
        for (size_t i = k * atoms; i < (k + 1) * atoms; i++)
            centre += pos[i];
        centre *= 1.0 / static_cast<double>(atoms);
        for (size_t i = k * atoms; i < (k + 1) * atoms; i++)
            pos[i] = gemmi::Position(turn.multiply(gemmi::Vec3(pos[i]) - centre) + centre);
    }
    SetModelPositions(model, pos);
}

// Move a model into another cell by keeping its fractional coordinates. Correct only when the two
// cells describe the same axes in the same order, which is what the probe below is there to arrange.
void refractionalize_into(gemmi::Structure &st, const gemmi::UnitCell &target) {
    const gemmi::UnitCell from = st.cell;
    for (gemmi::Model &m : st.models)
        for (gemmi::Chain &ch : m.chains)
            for (gemmi::Residue &r : ch.residues)
                for (gemmi::Atom &a : r.atoms)
                    a.pos = target.orthogonalize(from.fractionalize(a.pos));
    st.cell = target;
}

// --- putting the model in the data's description of the lattice ---------------------------------
//
// A model arrives in the cell its depositor chose and rugnux indexes in the cell its own reduction
// chose, and the two are often different descriptions of the SAME lattice: I-centred where the other
// is C-centred, unique axis c where the other took b, a cyclic permutation of an orthorhombic cell.
// The space-group NUMBER is identical in every one of those, so no comparison of numbers can see it,
// and re-fractionalizing straight across such a pair scrambles the model. The rigid body further
// down cannot undo it either - six parameters about a centroid are not a change of basis - so the
// run would otherwise report a placement R-free near 0.6 for data that are perfectly good.

// Two candidates that differ by a rotation the model's own group already has describe the same
// structure, so only one of each class is worth scoring. On a holohedral cell that collapses two
// dozen candidates to one, which is what keeps the probe free on the ordinary isomorphous run.
bool same_frame(const gemmi::Op &a, const gemmi::Op &b, const gemmi::GroupOps &gops) {
    const gemmi::Op::Rot d = a.inverse().combine(b).rot;
    for (const gemmi::Op &s : gops.sym_ops)
        if (s.rot == d)
            return true;
    return false;
}

// Do two groups have the same rotations - the same point group in the same setting? I 2 3 and
// I 21 3 do, and so does an enantiomorphic pair; P 4 and P 4 2 2 do not, nor do P 1 2 1 and P 1 1 2.
bool same_rotations(const gemmi::GroupOps &a, const gemmi::GroupOps &b) {
    if (a.sym_ops.size() != b.sym_ops.size())
        return false;
    for (const gemmi::Op &op : a.sym_ops)
        if (b.find_by_rotation(op.rot) == nullptr)
            return false;
    return true;
}

// A change of basis is a matrix AND an origin shift, and the shift is not optional: an odd
// permutation of a screw-axis group lands on a group that is the same group on a moved origin, whose
// operator list GEMMI cannot name because it compares those lists exactly. Swapping b and c in
// P 21 21 21 is the everyday example - it needs (1/4, 1/4, 1/4) before it reads as P 21 21 21 again.
// So where the bare matrix names nothing, the shift that makes it name something is searched for, on
// the twelfths every crystallographic origin shift lies on. The order tries the common shifts first,
// so the search almost always ends on one of its first few candidates.
gemmi::Op with_origin_shift(const gemmi::SpaceGroup *sg, const gemmi::Op &op,
                            const gemmi::SpaceGroup **named) {
    static const int TWELFTHS[] = {0, 6, 3, 9, 4, 8, 2, 10, 1, 5, 7, 11};
    for (int i : TWELFTHS)
        for (int j : TWELFTHS)
            for (int k : TWELFTHS) {
                gemmi::Op shifted = op;
                shifted.tran = {i * gemmi::Op::DEN / 12, j * gemmi::Op::DEN / 12,
                                k * gemmi::Op::DEN / 12};
                gemmi::GroupOps gops = sg->operations();
                gops.change_basis_forward(shifted);
                if (const gemmi::SpaceGroup *found = gemmi::find_spacegroup_by_ops(gops)) {
                    *named = found;
                    return shifted;
                }
            }
    *named = nullptr;
    return op;
}

// Put a model through a change of basis: coordinates, cell and space group together. Returns false -
// leaving the model untouched - when no origin shift makes the transformed group one GEMMI can name,
// which is how a basis that would leave a standard setting is refused rather than adopted.
bool change_model_basis(gemmi::Structure &st, const gemmi::SpaceGroup *&sg, gemmi::Op &op) {
    const gemmi::SpaceGroup *moved = nullptr;
    op = with_origin_shift(sg, op, &moved);
    if (moved == nullptr)
        return false;
    gemmi::UnitCell old_cell = st.cell;
    gemmi::Op rot_only = op;
    rot_only.tran = {0, 0, 0};   // the cell follows the axes; only the atoms feel the origin shift
    const gemmi::UnitCell new_cell = old_cell.changed_basis_forward(rot_only, false);
    for (gemmi::Model &m : st.models)
        for (gemmi::Chain &ch : m.chains)
            for (gemmi::Residue &r : ch.residues)
                for (gemmi::Atom &a : r.atoms) {
                    const gemmi::Fractional f = old_cell.fractionalize(a.pos);
                    const std::array<double, 3> t = op.apply_to_xyz({{f.x, f.y, f.z}});
                    a.pos = new_cell.orthogonalize(gemmi::Fractional(t[0], t[1], t[2]));
                }
    st.cell = new_cell;
    st.spacegroup_hm = moved->xhm();
    sg = moved;
    return true;
}

// Whether change_model_basis() can put a model of group `sg` through `op` onto axes where it has every rotation
// of the group `data_gops` the data were merged in.
bool basis_holds_data_group(const gemmi::SpaceGroup *sg, const gemmi::Op &op, const gemmi::GroupOps &data_gops) {
    gemmi::GroupOps moved = sg->operations();
    moved.change_basis_forward(op);
    for (const gemmi::Op &d : data_gops.sym_ops)
        if (moved.find_by_rotation(d.rot) == nullptr)
            return false;
    const gemmi::SpaceGroup *named = sg;
    if (!(op == gemmi::Op::identity()))
        with_origin_shift(sg, op, &named);
    return named != nullptr;
}

// Put a model on the axes of data merged in a lower group than its own, where its own group has no setting: the
// data's cell is another one of the same lattice (P 1 on a primitive cell of an F-centred lattice), or its axes are
// in an order the group is not written in (P 43 21 2 with the four-fold along a). `op` carries the model's
// coordinates to the data's axes (LatticeMappingOperators). The model keeps those of its operators that have the
// rotations of the data's group, which make the data's group or one that differs from it in its screws, and the
// images the others make become atoms, so the crystal stays the same. Returns false, the model untouched, where the
// model does not have every rotation of the data's group on these axes. `images`: the rotation of each image on the
// data's axes, the model's own first, in the order their atoms are in.
bool expand_into_data_group(gemmi::Structure &st, const gemmi::SpaceGroup *&sg, gemmi::Op op,
                            const gemmi::UnitCell &data_cell, const gemmi::SpaceGroup &data_sg,
                            std::vector<gemmi::Mat33> &images) {
    const std::vector<gemmi::Op> model_ops = sg->operations().sym_ops;
    std::vector<gemmi::Op> moved_ops;   // the same on the data's axes
    for (const gemmi::Op &s : model_ops)
        moved_ops.push_back(op.combine(s).combine(op.inverse()).wrap());
    gemmi::GroupOps kept = data_sg.operations();   // its centring is the lattice's
    for (gemmi::Op &d : kept.sym_ops) {
        const auto m = std::find_if(moved_ops.begin(), moved_ops.end(), [&](const gemmi::Op &o) { return o.rot == d.rot; });
        if (m == moved_ops.end())
            return false;
        d = *m;
    }

    // The group the kept operators make, and the origin it is written on. On 24ths: the two-folds of an I 41 or
    // F 41 group lie at eighths of the cell.
    const gemmi::SpaceGroup *named = nullptr;
    for (const gemmi::SpaceGroup &g : SameRotationGroups(data_sg)) {
        const gemmi::GroupOps gops = g.operations();
        for (int n = 0; n < gemmi::Op::DEN * gemmi::Op::DEN * gemmi::Op::DEN && named == nullptr; n++) {
            gemmi::Op shift = gemmi::Op::identity();
            shift.tran = {n / (gemmi::Op::DEN * gemmi::Op::DEN), n / gemmi::Op::DEN % gemmi::Op::DEN, n % gemmi::Op::DEN};
            gemmi::GroupOps shifted = kept;
            shifted.change_basis_forward(shift);
            if (shifted.is_same_as(gops)) {
                named = gemmi::find_spacegroup_by_ops(gops);
                op = shift.combine(op);
            }
        }
        if (named != nullptr)
            break;
    }
    if (named == nullptr)
        return false;

    // One image for each coset of the kept operators, by the lattice translation that brings it nearest the model,
    // so that the rigid body turns one compact body.
    gemmi::Vec3 centre;
    const std::vector<gemmi::Position> pos = ModelPositions(st.models[0]);
    for (const gemmi::Position &p : pos)
        centre += p;
    const gemmi::Fractional c = st.cell.fractionalize(gemmi::Position(centre / static_cast<double>(pos.size())));
    std::vector<gemmi::Op> cosets{moved_ops[0]};   // the identity, the model itself
    images = {cartesian_rotation(moved_ops[0], data_cell)};
    for (size_t i = 1; i < model_ops.size(); i++) {
        const bool made = std::any_of(cosets.begin(), cosets.end(), [&](const gemmi::Op &k) {
            return std::any_of(kept.sym_ops.begin(), kept.sym_ops.end(),
                               [&](const gemmi::Op &d) { return d.combine(k).rot == moved_ops[i].rot; });
        });
        if (made)
            continue;
        cosets.push_back(moved_ops[i]);
        images.push_back(cartesian_rotation(moved_ops[i], data_cell));
        gemmi::Vec3 nearest;
        double nearest_distance = INFINITY;
        for (const gemmi::Op::Tran &cen : sg->operations().cen_ops) {
            const gemmi::Op image = model_ops[i].translated(cen);
            const std::array<double, 3> x = image.apply_to_xyz({{c.x, c.y, c.z}});
            const gemmi::Fractional t(std::round(c.x - x[0]), std::round(c.y - x[1]), std::round(c.z - x[2]));
            const double d = st.cell.orthogonalize_difference(gemmi::Fractional(x[0], x[1], x[2]) + t - c).length();
            if (d < nearest_distance) {
                nearest_distance = d;
                nearest = gemmi::tran_as_vec3(image) + t;
            }
        }
        st.ncs.push_back({"image" + std::to_string(cosets.size()), false,
                          gemmi::Transform{cartesian_rotation(model_ops[i], st.cell), st.cell.orth.mat.multiply(nearest)}});
    }
    // No merging of atoms on special positions: each image carries the part of the occupancy it had as an image.
    gemmi::expand_ncs(st, gemmi::HowToNameCopiedChain::Short, /*merge_dist=*/0.0);
    st.ncs.clear();   // operators on the axes left here

    const gemmi::Transform to_data{data_cell.orth.mat.multiply(gemmi::rot_as_mat33(op)).multiply(st.cell.frac.mat),
                                   data_cell.orth.mat.multiply(gemmi::tran_as_vec3(op))};
    for (gemmi::Model &m : st.models) {
        gemmi::transform_pos_and_adp(m, to_data);
        gemmi::assign_serial_numbers(m);
    }
    st.cell = data_cell;
    st.spacegroup_hm = named->xhm();
    sg = named;
    return true;
}

// The coarse shell the frame is decided on. A frame that is wrong is wrong at low resolution, so the
// probe never goes near the resolution the real fit uses - that is what makes trying every candidate
// affordable. The very lowest resolution is left out with it: there a bulk solvent this scorer does
// not model would dominate, equally for every candidate, and only add noise to the comparison.
constexpr double FRAME_PROBE_D_MIN = 3.5;
constexpr double FRAME_PROBE_D_MAX = 8.0;
constexpr size_t FRAME_PROBE_MIN_REFLECTIONS = 200;

// R of the model against the observed amplitudes after an overall scale and an isotropic B, over
// that coarse shell - the lowest over `labellings`, the labellings of the data it is scored against,
// each on the same F_calc. Only the ranking is ever used, never the value.
double frame_probe_r(const gemmi::Structure &st, const gemmi::SpaceGroup *sg,
                     const std::vector<const std::vector<MergedReflection> *> &labellings, double d_min,
                     size_t nthreads) {
    const double probe_d_min = std::max(d_min, FRAME_PROBE_D_MIN);
    gemmi::DensityCalculator<Table, float> dc;
    dc.d_min = probe_d_min;
    dc.rate = 1.5;
    dc.set_grid_cell_and_spacegroup(st);
    dc.set_refmac_compatible_blur(st.models[0]);
    // put_model_density_on_grid() spread over the threads, the same grid bit for bit (ModelGrid.h); the
    // orbits are those of the grid initialize_grid() sizes.
    gemmi::Grid<float> sized;
    sized.unit_cell = dc.grid.unit_cell;
    sized.spacegroup = dc.grid.spacegroup;
    sized.set_size_from_spacing(dc.requested_grid_spacing(), gemmi::GridSizeRounding::Up);
    PutModelDensityOnGrid(dc, st.models[0], OrbitLeaders(sized, nthreads), nthreads);
    gemmi::AsuData<std::complex<float>> fcalc =
        MapToFPhi(dc.grid)
            .prepare_asu_data(probe_d_min, dc.blur, false, false, false);

    gemmi::GroupOps gops = sg->operations();
    gemmi::ReciprocalAsu asu(sg);
    double best = 0;
    for (size_t i = 0; i < labellings.size(); i++) {
        gemmi::AsuData<gemmi::ValueSigma<float>> fobs;
        fobs.unit_cell_ = st.cell;
        fobs.spacegroup_ = sg;
        // The low-resolution cap is dropped, rather than the probe abandoned, when a small cell does not
        // put enough reflections in the shell.
        for (double d_max : {FRAME_PROBE_D_MAX, 1e9}) {
            fobs.v.clear();
            for (const MergedReflection &r : *labellings[i]) {
                if (std::isnan(r.F) || r.d < probe_d_min || r.d > d_max)
                    continue;
                gemmi::Miller h{{r.h, r.k, r.l}};
                if (!asu.is_in(h))
                    h = asu.to_asu(h, gops).first;
                fobs.v.push_back({h, {r.F, 1.0f}});
            }
            if (fobs.v.size() >= FRAME_PROBE_MIN_REFLECTIONS)
                break;
        }
        double r = 1.0;
        if (!fobs.v.empty()) {
            fobs.ensure_asu();
            fobs.ensure_sorted();
            gemmi::Scaling<float> scaling(st.cell, sg);
            scaling.use_solvent = false;
            scaling.prepare_points(fcalc, fobs, nullptr);
            scaling.fit_isotropic_b_approximately();
            r = scaling.calculate_r_factor();
        }
        best = i == 0 ? r : std::min(best, r);
    }
    return best;
}

// The anomalous difference map's coefficients on the reflections of `fmodel`: F(+) - F(-) carried on the
// model phase turned back by 90 degrees.
//
// Read from the merged reflections as they came in, and carry each one into the model's frame here: the
// hand each Bijvoet difference belongs to is a property of the frame the merge was made in, and both
// operators can change it. F(+) and F(-) are attached to the + index of the Friedel ASU of that frame, so
// an anomalous merge - which keeps each mate as a row of its own, both carrying the same pair - is read on
// its + rows only. Taking the - rows as well would give one reflection both signs of its difference, and
// the last row written would decide.
// Each is weighted among the differences of its resolution shell (AnomalousDifferenceWeights).
gemmi::AsuData<std::complex<float>> anomalous_coefficients(const std::vector<MergedReflection> &merged,
                                                           const gemmi::SpaceGroup *data_sg,
                                                           const gemmi::Op &indexing_op,
                                                           const gemmi::AsuData<std::complex<float>> &fmodel) {
    const gemmi::ReciprocalAsu data_asu(data_sg);
    const gemmi::GroupOps data_gops = data_sg->operations();
    const gemmi::ReciprocalAsu asu(fmodel.spacegroup_);
    const gemmi::GroupOps gops = fmodel.spacegroup_->operations();

    struct Difference {
        float value, variance;
    };
    std::unordered_map<long, Difference> danom_by_hkl;
    for (const MergedReflection &r : merged) {
        if (!std::isfinite(r.F_plus) || !std::isfinite(r.F_minus))
            continue;
        gemmi::Op::Miller h{{r.h, r.k, r.l}};
        if (data_gops.is_reflection_centric(h))   // a centric reflection has no anomalous difference
            continue;
        if (!data_asu.to_asu_sign(h, data_gops).second)
            continue;
        if (!(indexing_op == gemmi::Op::identity()))
            h = indexing_op.apply_to_hkl(h);
        const auto [hasu, plus] = asu.to_asu_sign(h, gops);
        danom_by_hkl[hkl_key(hasu)] = {plus ? r.F_plus - r.F_minus : r.F_minus - r.F_plus,
                                       r.sigmaF_plus * r.sigmaF_plus + r.sigmaF_minus * r.sigmaF_minus};
    }

    gemmi::AsuData<std::complex<float>> mapanom;
    mapanom.unit_cell_ = fmodel.unit_cell_;
    mapanom.spacegroup_ = fmodel.spacegroup_;
    std::vector<double> inv_d2;
    std::vector<float> difference, variance;
    for (const auto &hv : fmodel.v) {
        const auto it = danom_by_hkl.find(hkl_key(hv.hkl));
        if (it == danom_by_hkl.end())
            continue;
        const auto phi = static_cast<float>(std::arg(hv.value) - PI / 2);
        mapanom.v.push_back({hv.hkl, it->second.value * std::polar(1.0f, phi)});
        inv_d2.push_back(fmodel.unit_cell_.calculate_1_d2(hv.hkl));
        difference.push_back(it->second.value);
        variance.push_back(it->second.variance);
    }
    const std::vector<float> weight = AnomalousDifferenceWeights(inv_d2, difference, variance);
    for (size_t i = 0; i < weight.size(); i++)
        mapanom.v[i].value *= weight[i];
    return mapanom;
}

// The anomalous map read at every atom of `st`, in units of its RMS: the strongest sites, the mean at the
// anomalous scatterers, and whether the map is inverted at the model's atoms.
void read_anomalous_map(const gemmi::Grid<float> &grid, double rms, gemmi::Structure &st,
                        ModelValidationResult &result) {
    std::vector<ModelValidationResult::AnomalousSite> sites;
    double scatterer_sum = 0;
    for (gemmi::Model &m : st.models)
        for (gemmi::Chain &ch : m.chains)
            for (gemmi::Residue &r : ch.residues)
                for (gemmi::Atom &a : r.atoms) {
                    if (a.is_hydrogen())   // hydrogen scatters no anomalous signal
                        continue;
                    sites.push_back({fmt::format("{} {} {}{}", a.name, r.name, ch.name, r.seqid.str()),
                                     rms > 0 ? grid.interpolate_value(a.pos, MAP_INTERPOLATION_ORDER) / rms : 0.0});
                    if (a.element.atomic_number() >= ANOMALOUS_SCATTERER_MIN_Z) {
                        scatterer_sum += sites.back().sigma;
                        result.anomalous_scatterers++;
                    }
                }
    if (result.anomalous_scatterers > 0)
        result.anomalous_scatterer_mean_sigma = scatterer_sum / result.anomalous_scatterers;
    std::sort(sites.begin(), sites.end(), [](const auto &x, const auto &y) { return x.sigma > y.sigma; });

    // A model and a dataset in opposite hands turn every anomalous peak into a trough, so a map whose
    // deepest hole at an atom is both deep and deeper than its highest peak says the two disagree about
    // the hand. That is worth reporting: it is real evidence about the crystal, and the alternative -
    // reindexing until the two agree - would erase it.
    if (!sites.empty()) {
        const auto &deepest = sites.back();
        if (deepest.sigma < -ANOMALOUS_INVERSION_SIGMA && -deepest.sigma > sites.front().sigma) {
            result.anomalous_hands_disagree = true;
            result.anomalous_deepest_site = deepest.label;
            result.anomalous_deepest_sigma = deepest.sigma;
        }
    }

    if (sites.size() > MAX_ANOMALOUS_SITES)
        sites.resize(MAX_ANOMALOUS_SITES);
    result.anomalous_sites = std::move(sites);

    // The peaks of the map, each symmetry copy once (gemmi's flood fill over the asymmetric unit), that no
    // anomalous scatterer of the model sits on: what reading the map at the model's atoms cannot show.
    if (!(rms > 0) || st.models.empty())
        return;
    gemmi::Grid<float> map = grid;
    for (float &v : map.data)
        v = static_cast<float>(v / rms);
    gemmi::BlobCriteria criteria;
    criteria.cutoff = ANOMALOUS_PEAK_SIGMA;
    criteria.min_volume = 0.0;
    criteria.min_score = 0.0;
    criteria.min_peak = ANOMALOUS_PEAK_SIGMA;
    std::vector<gemmi::Blob> peaks = gemmi::find_blobs_by_flood_fill(map, criteria);
    std::sort(peaks.begin(), peaks.end(), [](const gemmi::Blob &x, const gemmi::Blob &y) {
        return x.peak_value > y.peak_value;
    });
    gemmi::Model &model = st.models[0];
    gemmi::UnitCell cell = map.unit_cell;
    cell.set_cell_images_from_spacegroup(map.spacegroup);
    gemmi::NeighborSearch ns(model, cell, 5.0);
    ns.populate(false);
    for (const gemmi::Blob &b : peaks) {
        bool explained = false;
        ns.for_each(b.peak_pos, '\0', ANOMALOUS_PEAK_EXPLAINED, [&](gemmi::NeighborSearch::Mark &m, double) {
            explained = explained || gemmi::Element(m.element).atomic_number() >= ANOMALOUS_SCATTERER_MIN_Z;
        });
        if (explained)
            continue;
        ModelValidationResult::AnomalousPeak p;
        p.pos = b.peak_pos;
        p.sigma = b.peak_value;
        p.nearest_atom_distance = INFINITY;
        // the copy of the peak beside the atom nearest to it
        if (gemmi::NeighborSearch::Mark *m = ns.find_nearest_atom(b.peak_pos, 12.0)) {
            const gemmi::CRA cra = m->to_cra(model);
            const gemmi::NearestImage im = cell.find_nearest_image(cra.atom->pos, b.peak_pos, gemmi::Asu::Any);
            p.pos = cell.find_nearest_pbc_position(cra.atom->pos, b.peak_pos, im.sym_idx);
            p.nearest_atom_distance = p.pos.dist(cra.atom->pos);
            p.nearest_atom = fmt::format("{} {} {}{}", cra.atom->name, cra.residue->name, cra.chain->name,
                                         cra.residue->seqid.str());
        }
        result.anomalous_unexplained.push_back(p);
        if (result.anomalous_unexplained.size() == MAX_ANOMALOUS_PEAKS)
            break;
    }
}

#ifdef JFJOCH_USE_CUDA
// An engine for the model's structure factors to d_min (and the maps) on `device`, nothing reserved yet;
// null, logged, where the cell is too small for the GPU's gridding.
std::unique_ptr<ModelStructureFactorsGPU> StructureFactorsEngine(int device, const gemmi::Model &model,
                                                                 const gemmi::UnitCell &cell,
                                                                 const gemmi::SpaceGroup &sg, double d_min,
                                                                 Logger &logger) {
    std::unique_ptr<ModelStructureFactorsGPU> sf;
    try {
        sf = std::make_unique<ModelStructureFactorsGPU>(device, model, cell, sg, d_min);
    } catch (const JFJochException &e) {
        throw RigidBodyGPUFailure(e.what());
    }
    if (!sf->Supported()) {
        logger.Info("Model validation: structure factors to {:.2f} A on the CPU - the cell is too small for the "
                    "GPU's gridding", d_min);
        return nullptr;
    }
    return sf;
}

void Reserve(ModelStructureFactorsGPU &sf) {
    try {
        sf.Reserve();
    } catch (const JFJochException &e) {
        throw RigidBodyGPUFailure(e.what());
    }
}

// The validation's scale fits can use this many engines at once.
constexpr size_t SCALE_GPU_ENGINES = 4;

#endif

std::string GBytes(size_t bytes) {
    return fmt::format("{:.2f} GB", bytes / 1e9);
}

}  // namespace

bool SameIntensities(const gemmi::SpaceGroup &a, const gemmi::SpaceGroup &b) {
    const gemmi::GroupOps ga = a.operations(), gb = b.operations();
    const auto rotations = [](const gemmi::GroupOps &g) {
        std::vector<gemmi::Op::Rot> r;
        for (const gemmi::Op &op : g.sym_ops)
            r.push_back(op.rot);
        std::sort(r.begin(), r.end());
        return r;
    };
    if (rotations(ga) != rotations(gb))
        return false;
    for (int h = -6; h <= 6; ++h)
        for (int k = -6; k <= 6; ++k)
            for (int l = -6; l <= 6; ++l)
                if (ga.is_systematically_absent({{h, k, l}}) != gb.is_systematically_absent({{h, k, l}}))
                    return false;
    return true;
}

namespace {
// Defined at the end of the file: MSVC 14.44 takes what follows it for a part of namespace std
ModelValidationResult Validate(const std::vector<MergedReflection> &merged,
                               const UnitCell &cell,
                               const RugnuxModel &model,
                               Logger &logger,
                               const gemmi::SpaceGroup *data_space_group,
                               bool probe_indexing_ambiguity,
                               size_t nthreads,
                               double wavelength_A,
                               const std::vector<float> &report_shell_d_min,
                               const ModelValidationSchedule &schedule,
                               const gemmi::Op *twin_law,
                               bool rigid_body_gpu,
                               const gemmi::Structure *placed);
}  // namespace

size_t ModelGPUBudget(size_t card, size_t resident) {
    const size_t usable = card / 5 * 4;
    return usable > resident ? usable - resident : 0;
}

ModelValidationGPUPlan PlanModelValidationGPU(const ModelValidationGPUNeed &need) {
    ModelValidationGPUPlan plan;
    plan.budget = ModelGPUBudget(need.card, need.resident);
    auto take = [&](size_t bytes, size_t limit) {
        if (bytes == 0 || plan.bytes + bytes > limit)
            return false;
        plan.bytes += bytes;
        return true;
    };
    plan.structure_factors = take(need.structure_factors, plan.budget);
    plan.rigid_body_engines = need.rigid_body_engines > 0 && take(need.rigid_body, plan.budget) ? 1 : 0;
    plan.null_structure_factors = take(need.null_structure_factors, plan.budget);
    plan.scale_fit_engines = need.scale_fit_engines > 0 && take(need.scale_fit, plan.budget) ? 1 : 0;

    // More engines only within half of the budget (see the declaration). The rigid body's past this card's first go
    // one card after the other in turn, from the next card and this one last, so that the fits run on every card
    // even where this one alone has room for them all.
    const auto room = [&](size_t budget) { return std::min(budget / 2, budget > need.beside ? budget - need.beside : 0); };
    plan.rigid_body_per_card.assign(1 + need.other_cards.size(), 0);
    plan.rigid_body_per_card[0] = plan.rigid_body_engines;
    std::vector<size_t> held(plan.rigid_body_per_card.size(), 0);
    for (bool added = plan.rigid_body_engines > 0; added;) {
        added = false;
        for (size_t i = 1; i <= held.size() && plan.rigid_body_engines < need.rigid_body_engines; i++) {
            const size_t k = i % held.size();   // this card last in each turn
            const bool fits = k == 0 ? take(need.rigid_body, room(plan.budget))
                                     : held[k] + need.rigid_body
                                       <= room(ModelGPUBudget(need.other_cards[k - 1], need.resident));
            if (!fits)
                continue;
            if (k > 0)
                held[k] += need.rigid_body;
            plan.rigid_body_per_card[k]++;
            plan.rigid_body_engines++;
            added = true;
        }
    }
    while (plan.scale_fit_engines > 0 && plan.scale_fit_engines < need.scale_fit_engines
           && take(need.scale_fit, room(plan.budget)))
        plan.scale_fit_engines++;
    held[0] = plan.bytes;
    plan.most_on_a_card = *std::max_element(held.begin(), held.end());

    const size_t cards = held.size();
    size_t smallest_budget = plan.budget;
    for (size_t total : need.other_cards)
        smallest_budget = std::min(smallest_budget, ModelGPUBudget(total, need.resident));
    const size_t whole = (plan.structure_factors ? need.structure_factors : 0)
                         + (plan.null_structure_factors ? need.null_structure_factors : 0)
                         + (plan.rigid_body_engines > 0 ? need.rigid_body * need.rigid_body_engines : 0)
                         + (plan.scale_fit_engines > 0 ? need.scale_fit * need.scale_fit_engines : 0);
    plan.may_run_beside = 2 * whole <= cards * plan.budget && 2 * plan.most_on_a_card <= smallest_budget;
    return plan;
}

std::vector<size_t> OtherCardsTotalMemory(int device) {
    std::vector<size_t> out;
#ifdef JFJOCH_USE_CUDA
    const int cards = get_gpu_count();
    for (int k = 1; k < cards; k++)
        out.push_back(get_gpu_total_memory((device + k) % cards));
#else
    (void) device;
#endif
    return out;
}

namespace {

// The warm-up last started (WarmUpModelValidation); invalid before the first.
std::mutex warm_up_m;
std::shared_future<void> warm_up;

std::shared_future<void> LastWarmUp() {
    std::lock_guard lock(warm_up_m);
    return warm_up;
}

} // namespace

ModelValidationResult ValidateAgainstModel(const std::vector<MergedReflection> &merged,
                                           const UnitCell &cell,
                                           const RugnuxModel &model,
                                           Logger &logger,
                                           const gemmi::SpaceGroup *data_space_group,
                                           bool probe_indexing_ambiguity,
                                           size_t nthreads,
                                           double wavelength_A,
                                           const std::vector<float> &report_shell_d_min,
                                           const ModelValidationSchedule &schedule,
                                           const gemmi::Op *twin_law,
                                           const gemmi::Structure *placed) {
    WaitForModelWarmUp();
#ifdef JFJOCH_USE_CUDA
    // A CUDA failure ends the validation, not the run, and nothing is moved to the CPU part way through:
    // the validation reports why it did not finish, and a validation that did not finish decides nothing,
    // so the reflection files are those of a run without a model.
    try {
        return Validate(merged, cell, model, logger, data_space_group,
                        probe_indexing_ambiguity, nthreads, wavelength_A, report_shell_d_min, schedule, twin_law,
                        true, placed);
    } catch (const RigidBodyGPUFailure &e) {
        ModelValidationResult failed;
        failed.model_name = model.name;
        failed.failure_reason = fmt::format("the GPU failed during the validation ({})", e.what());
        logger.Error("Model validation: {}", failed.failure_reason);
        cuda_throw_if_context_lost();   // a lost device ends the run here, not at its next user
        cuda_clear_error();
        return failed;
    }
#else
    return Validate(merged, cell, model, logger, data_space_group, probe_indexing_ambiguity,
                    nthreads, wavelength_A, report_shell_d_min, schedule, twin_law, false, placed);
#endif
}

void WaitForModelWarmUp() {
    if (const auto w = LastWarmUp(); w.valid())
        w.wait();
}

void WarmUpModelValidation(std::shared_ptr<const RugnuxModel> model, size_t nthreads, Logger logger) {
#ifdef JFJOCH_USE_CUDA
    if (!model || get_gpu_count() == 0)
        return;
    std::lock_guard lock(warm_up_m);
    std::shared_future<void> previous = warm_up;
    warm_up = std::async(std::launch::async, [model, nthreads, logger, previous]() mutable {
        if (previous.valid())
            previous.wait();
        const auto start = std::chrono::steady_clock::now();
        // Held for as long as it runs: work beside a run waits for it where the card is too small for both.
        GPUWorkBeside beside;
        // The refinement's kernels that a validation does not launch, on every card: lazily their modules would be
        // loaded at their first launch, in the refinement, from the executable - 1-3 s in a live run where its
        // pages had left the page cache and the disk was busy.
        try {
            for (int d = 0; d < get_gpu_count(); d++) {
                const ScopedGpuPin pin(d);
                RefinementGPUEngine::LoadModules();
            }
        } catch (const std::exception &e) {
            cuda_clear_error();
            logger.Warning("Refinement modules not loaded ahead: {}", e.what());
        }
        Logger quiet = Logger::Buffered();
        if (const SearchModel search = PrepareSearchModel(*model); search.failure_reason.empty() && search.predicted) {
            std::string failure;
            try {
                const MolecularReplacementWarmUp w = WarmUpMolecularReplacement(*model, nthreads);
                failure = w.failure_reason;
                if (w.placed) {
                    ModelValidationSchedule placed_elsewhere;
                    placed_elsewhere.fit_test = false;
                    failure = Validate(w.merged, w.cell, *model, quiet, &w.space_group, false, nthreads, 0.0, {},
                                       placed_elsewhere, nullptr, true, w.placed.get()).failure_reason;
                }
            } catch (const std::exception &e) {
                cuda_clear_error();
                failure = e.what();
            }
            logger.Info("Molecular replacement warm-up on the GPU: {:.2f} s{}",
                        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(),
                        failure.empty() ? "" : " (did not finish: " + failure + ")");
            return;
        }
        const double d_min = model->structure.resolution > 0.0 ? model->structure.resolution : 2.0;
        std::vector<MergedReflection> fake = ModelReferenceIntensities(*model, std::nullopt, nullptr, d_min, quiet);
        for (size_t i = 0; i < fake.size(); i++) {
            fake[i].F = std::sqrt(fake[i].I);
            fake[i].rfree_flag = i % 20 == 0;
        }
        const gemmi::UnitCell &c = model->structure.cell;
        const UnitCell cell{static_cast<float>(c.a), static_cast<float>(c.b), static_cast<float>(c.c),
                            static_cast<float>(c.alpha), static_cast<float>(c.beta), static_cast<float>(c.gamma)};
        std::string failure;
        try {
            failure = Validate(fake, cell, *model, quiet, nullptr, true, nthreads, 0.0, {}, {}, nullptr, true,
                               nullptr).failure_reason;
        } catch (const std::exception &e) {
            cuda_clear_error();
            failure = e.what();
        }
        logger.Info("Model validation warm-up on the GPU: {:.2f} s{}",
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(),
                    failure.empty() ? "" : " (did not finish: " + failure + ")");
    }).share();
#else
    (void) model;
    (void) nthreads;
    (void) logger;
#endif
}

namespace {

// The reindexing operator as it reads on Miller indices ("k,h,-l" rather than "y,x,-z").
std::string hkl_triplet(const gemmi::Op &op) {
    std::string t = op.triplet();
    std::replace(t.begin(), t.end(), 'x', 'h');
    std::replace(t.begin(), t.end(), 'y', 'k');
    std::replace(t.begin(), t.end(), 'z', 'l');
    return t;
}

}  // namespace

const gemmi::SpaceGroup *AdoptModelFrame(const ModelValidationResult &validation,
                                         std::vector<MergedReflection> &merged,
                                         const gemmi::SpaceGroup &data_space_group,
                                         bool merge_friedel,
                                         Logger &logger) {
    const gemmi::SpaceGroup *space_group = &data_space_group;
    // A model that could not be read, or that did not fit, decides nothing: the reflections are
    // written exactly as a run with no model at all would have written them. Both flags are already
    // folded into the fields below, and the guard states the rule where the frame is actually adopted.
    if (!validation.ok || !validation.model_fits)
        return space_group;

    // Adopting the model's enantiomorph is a change of the space-group LABEL and nothing else. The
    // two groups have the same rotation operations, so the same reflections, indexed the way they
    // already are, are as good a description of one group as of the other; what the file gains is a
    // group that agrees with the model it will be refined against. Reindexing here would swap the
    // Bijvoet mates and so change the data - see the note in ValidateAgainstModel.
    if (validation.adopted_model_enantiomorph && validation.model_space_group_number > 0) {
        space_group = gemmi::find_spacegroup_by_number(validation.model_space_group_number);
        logger.Info("Model validation: the written reflections take the model's group, {} ({}), "
                    "as a label - no reflection moved",
                    space_group ? space_group->short_name() : "?", validation.model_space_group_number);
    }

    // The alternative indexing, by contrast, is metric- and group-preserving: only the labels move.
    if (!(validation.indexing_op == gemmi::Op::identity())) {
        merged = ReindexMergedIntoAsu(merged, validation.indexing_op, *space_group, merge_friedel);
        logger.Info("Model validation: the written reflections take the model's indexing, reindexed by {}",
                    hkl_triplet(validation.indexing_op));
    }
    return space_group;
}

ModelValidationResult ReadModelAnomalousMap(const std::vector<MergedReflection> &merged,
                                            const gemmi::Structure &placed, const gemmi::SpaceGroup &data_space_group,
                                            double k_sol, double b_sol, Logger &logger, size_t nthreads,
                                            size_t gpu_resident_bytes) {
    ModelValidationResult result;
    gemmi::Structure st = placed;
    st.setup_cell_images();
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    double d_min = 0.0;
    for (const MergedReflection &r : merged)
        if (r.d > 0 && (d_min == 0.0 || r.d < d_min))
            d_min = r.d;
    if (sg == nullptr || d_min <= 0.0) {
        result.failure_reason = "no space group or no resolution";
        return result;
    }

    // F_calc and F_mask to the data's resolution, as the validation computes them (compute_model_factors).
    gemmi::AsuData<std::complex<float>> fcalc, fmask;
    ModelStructureFactorsGPU *gpu = nullptr;
#ifdef JFJOCH_USE_CUDA
    std::unique_ptr<ModelStructureFactorsGPU> engine;
    // After molecular replacement, whose engines are gone: alone on the card beside what is resident.
    if (get_gpu_count() > 0) {
        cuda_trim_allocation_pool();
        engine = StructureFactorsEngine(RigidBodyGPUEngine::CurrentDevice(), st.models[0], st.cell, *sg, d_min, logger);
    }
    if (engine && engine->DeviceBytes() > ModelGPUBudget(engine->DeviceTotalMemory(), gpu_resident_bytes)) {
        logger.Info("Model validation: structure factors to {:.2f} A on the CPU - {} of GPU memory, over the "
                    "budget of 80% of the card's {}{}", d_min, GBytes(engine->DeviceBytes()),
                    GBytes(engine->DeviceTotalMemory()),
                    gpu_resident_bytes > 0 ? fmt::format(" less {} held by the merge", GBytes(gpu_resident_bytes)) : "");
        engine.reset();
    }
    if (engine)
        Reserve(*engine);
    gpu = engine.get();
    if (gpu != nullptr) {
        try {
            gpu->Compute(st.models[0], fcalc, fmask);
        } catch (const JFJochException &e) {
            throw RigidBodyGPUFailure(e.what());
        }
    }
#else
    (void) logger;
    (void) gpu_resident_bytes;
#endif
    if (gpu == nullptr) {
        gemmi::DensityCalculator<Table, float> dc;
        dc.d_min = d_min;
        dc.rate = 1.5;
        dc.set_grid_cell_and_spacegroup(st);
        dc.set_refmac_compatible_blur(st.models[0]);
        gemmi::Grid<float> mask_grid =
            SolventMaskGrid(dc.grid.unit_cell, *dc.grid.spacegroup, d_min, dc.requested_grid_spacing());
        mask_grid.data.resize(mask_grid.point_count());
        gemmi::Grid<float> sized;
        sized.unit_cell = dc.grid.unit_cell;
        sized.spacegroup = dc.grid.spacegroup;
        sized.set_size_from_spacing(dc.requested_grid_spacing(), gemmi::GridSizeRounding::Up);
        const bool same = sized.nu == mask_grid.nu && sized.nv == mask_grid.nv && sized.nw == mask_grid.nw;
        const std::vector<size_t> mask_leaders = OrbitLeaders(mask_grid, nthreads);
        PutMaskOnGrid(mask_grid, st.models[0], mask_leaders, nthreads);
        fmask = MapToFPhi(mask_grid).prepare_asu_data(d_min, 0);
        PutModelDensityOnGrid(dc, st.models[0], same ? mask_leaders : OrbitLeaders(sized, nthreads), nthreads);
        fcalc = MapToFPhi(dc.grid).prepare_asu_data(dc.d_min, dc.blur, false, false, false);
    }

    // With the bulk solvent the placement was scored with: the overall scale and the anisotropic B are
    // real and positive and leave the phases where they are, so the solvent is all of fit_model's scaling
    // that the map's phases see.
    gemmi::AsuData<std::complex<float>> fmodel = fcalc;
    gemmi::Scaling<float> scaling(st.cell, sg);
    scaling.use_solvent = true;
    scaling.k_sol = k_sol;
    scaling.b_sol = b_sol;
    scaling.scale_data(fmodel, &fmask);

    gemmi::AsuData<std::complex<float>> mapanom =
            anomalous_coefficients(merged, &data_space_group, gemmi::Op::identity(), fmodel);
    result.anomalous_pairs = static_cast<int>(mapanom.v.size());
    if (!mapanom.v.empty()) {
        const gemmi::Grid<float> grid = map_from_coefficients(mapanom, gpu);
        // The RMS write_ccp4 reads the map in.
        read_anomalous_map(grid, map_rms(grid), st, result);
    }
    result.ok = true;
    return result;
}

void KeepModelVerdict(ModelValidationResult &remade, const ModelValidationResult &decided) {
    remade.fit_tested = decided.fit_tested;
    remade.model_fits = decided.model_fits;
    remade.null_r_work_mean = decided.null_r_work_mean;
    remade.null_r_work_sd = decided.null_r_work_sd;
    remade.r_work_sigma = decided.r_work_sigma;
    remade.null_replicates = decided.null_replicates;
    remade.indexing_op = decided.indexing_op;
    remade.indexing_probed = decided.indexing_probed;
    remade.indexing_decided = decided.indexing_decided;
    remade.indexing_margin = decided.indexing_margin;
    remade.indexing_margin_null_mean = decided.indexing_margin_null_mean;
    remade.indexing_margin_null_sd = decided.indexing_margin_null_sd;
    remade.indexing_margin_sigma = decided.indexing_margin_sigma;
    remade.model_enantiomorph_candidate = decided.model_enantiomorph_candidate;
    remade.adopted_model_enantiomorph = decided.adopted_model_enantiomorph;
    remade.model_space_group_number = decided.model_space_group_number;
}

std::vector<MergedReflection> ModelReferenceIntensities(const RugnuxModel &model,
                                                        const std::optional<UnitCell> &cell,
                                                        const gemmi::SpaceGroup *space_group,
                                                        double d_min,
                                                        Logger &logger) {
    std::vector<MergedReflection> out;
    if (!(d_min > 0.0)) {
        logger.Warning("Model reference: no resolution limit to compute the model intensities to");
        return out;
    }

    gemmi::Structure st = model.structure;
    try {
        ExpandStrictNcs(st);
    } catch (const std::exception &e) {
        logger.Error("Model reference: cannot read model {}: {}", model.name, e.what());
        return out;
    }
    if (st.models.empty() || !st.cell.is_crystal()) {
        logger.Error("Model reference: model {} has no atoms or no unit cell", model.name);
        return out;
    }

    // Put the model in the cell and group the run works in, where it knows them, so the reference is
    // indexed the way the data are. The correlation that consumes this matches on hkl, so a small cell
    // difference costs nothing; the space group is what has to agree.
    if (cell.has_value()) {
        const gemmi::UnitCell target = *cell;
        if (target.is_crystal()) {
            const gemmi::UnitCell old = st.cell;
            for (gemmi::Model &m : st.models)
                for (gemmi::Chain &ch : m.chains)
                    for (gemmi::Residue &r : ch.residues)
                        for (gemmi::Atom &a : r.atoms)
                            a.pos = target.orthogonalize(old.fractionalize(a.pos));
            st.cell = target;
        }
    }
    if (space_group != nullptr)
        st.spacegroup_hm = space_group->xhm();
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    if (!sg) {
        logger.Error("Model reference: model {} has no usable space group", model.name);
        return out;
    }
    st.setup_cell_images();

    gemmi::DensityCalculator<Table, float> dc;
    dc.d_min = d_min;
    dc.rate = 1.5;
    dc.set_grid_cell_and_spacegroup(st);
    dc.set_refmac_compatible_blur(st.models[0]);
    dc.put_model_density_on_grid(st.models[0]);
    gemmi::AsuData<std::complex<float>> fcalc =
        MapToFPhi(dc.grid).prepare_asu_data(dc.d_min, dc.blur, false, false, false);

    // Flat bulk solvent at the standard constants. Nothing here is fitted - there are no observations
    // yet - but without it the few lowest-resolution reflections are the largest and the most wrong,
    // and a correlation on raw intensities would be led by them.
    constexpr double K_SOL = 0.35;
    constexpr double B_SOL = 46.0;
    // On the density's grid, unlike the scored masks (SolventMaskGrid): a reference at fixed solvent constants,
    // which the tests' amplitudes are made from as well.
    gemmi::SolventMasker masker(gemmi::AtomicRadiiSet::Refmac);
    gemmi::Grid<float> mask_grid;
    mask_grid.unit_cell = dc.grid.unit_cell;
    mask_grid.spacegroup = dc.grid.spacegroup;
    mask_grid.set_size_from_spacing(dc.requested_grid_spacing(), gemmi::GridSizeRounding::Up);
    masker.put_mask_on_grid(mask_grid, st.models[0]);
    gemmi::AsuData<std::complex<float>> fmask =
        MapToFPhi(mask_grid).prepare_asu_data(dc.d_min, 0);

    std::unordered_map<long, std::complex<float>> mask_by_hkl;
    mask_by_hkl.reserve(fmask.v.size());
    for (const auto &hv : fmask.v)
        mask_by_hkl[hkl_key(hv.hkl)] = hv.value;

    const gemmi::UnitCell &ucell = st.cell;
    out.reserve(fcalc.v.size());
    for (const auto &hv : fcalc.v) {
        const double d = ucell.calculate_d(hv.hkl);
        if (!(d > 0.0))
            continue;
        std::complex<float> f = hv.value;
        const auto it = mask_by_hkl.find(hkl_key(hv.hkl));
        if (it != mask_by_hkl.end())
            f += static_cast<float>(K_SOL * std::exp(-B_SOL / (4.0 * d * d))) * it->second;
        const double F = std::abs(f);
        out.push_back(MergedReflection{.h = hv.hkl[0], .k = hv.hkl[1], .l = hv.hkl[2],
                                       .I = static_cast<float>(F * F),
                                       .d = static_cast<float>(d)});
    }

    logger.Info("Model reference: {} intensities computed from {} to {:.2f} A, space group {}",
                out.size(), model.name, d_min, sg->short_name());
    return out;
}

namespace {

// ValidateAgainstModel() with the rigid body, the structure factors and the maps on the GPU where
// `rigid_body_gpu` allows it and a card is there to take them, on the CPU otherwise - for the whole
// validation either way.
ModelValidationResult Validate(const std::vector<MergedReflection> &merged,
                               const UnitCell &cell,
                               const RugnuxModel &model,
                               Logger &logger,
                               const gemmi::SpaceGroup *data_space_group,
                               bool probe_indexing_ambiguity,
                               size_t nthreads,
                               double wavelength_A,
                               const std::vector<float> &report_shell_d_min,
                               const ModelValidationSchedule &schedule,
                               const gemmi::Op *twin_law,
                               bool rigid_body_gpu,
                               const gemmi::Structure *placed) {
    ModelValidationResult result;
    result.model_name = model.name;

    // --- the atomic model ---
    ModelState mdl;
    gemmi::Structure &st = mdl.st;   // the real model, the one the maps and the report describe
    try {
        st = placed != nullptr ? *placed : model.structure;
        ExpandStrictNcs(st);
    } catch (const std::exception &e) {
        result.failure_reason = fmt::format("cannot read model {}: {}", model.name, e.what());
        logger.Error("Model validation: {}", result.failure_reason);
        return result;
    }
    if (st.models.empty() || !st.cell.is_crystal()) {
        result.failure_reason = fmt::format("model {} has no atoms or no unit cell", model.name);
        logger.Error("Model validation: {}", result.failure_reason);
        return result;
    }
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    if (!sg) {
        result.failure_reason = fmt::format("model {} has no usable space group", model.name);
        logger.Error("Model validation: {}", result.failure_reason);
        return result;
    }
    result.model_space_group_number = sg->number;

    // If the data were merged in a group the merged intensities cannot tell from the model's - its
    // enantiomorph (data P4(1)2(1)2, model P4(3)2(1)2), or a group of the same absences (data I23,
    // model I2(1)3: the search reports the lowest number of such a pair) - the model's group is a
    // CANDIDATE for the label the reflections are written under, and so for the group the model is
    // refined in. Only a candidate: this is arithmetic on two groups and says nothing about whether the
    // model belongs to this crystal, and a model that does not is exactly as capable of rewriting the
    // label as one that does. Whether it is taken up is settled at the end, on the fit against its own
    // null and, for an enantiomorph, on the anomalous map.
    //
    // It is tempting to reindex by the change-of-hand operator instead, and that is wrong. The two
    // groups have the same rotation operations - only their translations differ - so they transform
    // hkl identically, share a reciprocal ASU, and split into Bijvoet hands identically: the label
    // carries no handedness at all, and nothing about it needs undoing.
    // What does carry the hand is the indexing the data already have, from the diffraction geometry,
    // and with it the sign of every anomalous difference. The change-of-hand operator is the
    // inversion, so reindexing by it swaps I(+) with I(-) - it does not correct the hand, it flips
    // it, on the strength of a label the space-group search itself reports as undetermined. Where
    // the model really is the wrong enantiomorph for this crystal, that flip does not reveal the
    // disagreement but manufactures agreement. The anomalous difference map below is the only honest
    // arbiter, and it is used to report the disagreement rather than to bury it.
    const std::vector<MergedReflection> &obs = merged;
    const auto ask_for_label = [&] {
        if (data_space_group && data_space_group->number != sg->number && SameIntensities(*data_space_group, *sg)) {
            result.model_enantiomorph_candidate = true;
            logger.Info("Model validation: data space group {} and the model's {} have the same absences; the "
                        "model's group is a candidate for the label, pending the fit - a change of label only, "
                        "since the two groups index identically",
                        data_space_group->short_name(), sg->hm);
        }
    };
    ask_for_label();

    // Resolution limit from the data (the merged set is already resolution-trimmed).
    double d_min = 0.0;
    for (const MergedReflection &r : obs)
        if (r.d > 0 && (d_min == 0.0 || r.d < d_min))
            d_min = r.d;
    if (d_min <= 0.0) {
        result.failure_reason = "the merged reflections carry no resolution";
        logger.Error("Model validation: {}", result.failure_reason);
        return result;
    }

    const gemmi::UnitCell data_cell = cell;  // UnitCell -> gemmi::UnitCell

    // --- indexing (merohedral) ambiguity: the candidates ---
    // When a reference MTZ was supplied, the data were already reindexed to agree with the reference
    // intensities (at the merge stage for rotation data, per image in stills scaling), and that
    // choice is authoritative - we keep it. Only with a model and NO reference do we resolve the
    // ambiguity here, as a fallback, by fitting each candidate reindexing and keeping the lowest
    // R-free. A no-op either way for a holohedral crystal (no twin laws). The
    // enantiomorph/screw ambiguity is never probed by R-free: |Fcalc| is the same for both hands, so
    // it cannot distinguish them - that is taken from the model hand above.
    //
    // The candidates are a property of the DATA's lattice and point group: it is the observed
    // intensities that are relabelled. Asking the model's group instead enumerates nothing at all
    // wherever the two groups differ - measured, a model in P4(3)2(1)2 against data merged in P4(3)
    // probes zero operators - which is exactly the case the probe exists for. They are proper
    // rotations of the lattice, never the inversion, so relabelling by one keeps the hand.
    const gemmi::SpaceGroup &ambiguity_sg = data_space_group != nullptr ? *data_space_group : *sg;
    std::vector<gemmi::Op> reindex_ops =
        probe_indexing_ambiguity ? ReindexAmbiguityOperators(cell, ambiguity_sg)
                                 : std::vector<gemmi::Op>{};

    // --- same lattice, whose description of it? ---
    // Scored, never asserted. The identity is always among the candidates, so a probe that finds
    // nothing better than leaving the model where it is leaves it there; and the ordinary isomorphous
    // run - where the only operators mapping the cell are the identity and its own symmetry
    // equivalents - collapses to a single candidate and never reaches the scoring at all.
    //
    // An alternative indexing maps the cell onto itself too, but it is not a description of the
    // lattice for the model to be moved into. Where the model and the data share a point group, it
    // is left out here and the DATA are relabelled into the model's indexing by the probe further
    // down instead - so that every dataset of one crystal form comes out in the model's convention,
    // and their maps and reflection files can be compared directly. Moving the model would leave
    // each dataset in whichever indexing its own run happened to pick.
    std::vector<gemmi::Mat33> model_images{gemmi::Mat33()};   // the images it is expanded into; as read, itself
    // A model handed over already placed in the data's cell (molecular replacement) is on the data's axes.
    if (data_cell.is_crystal() && placed == nullptr) {
        // Another lattice, where no change of basis of CellMappingOperators carries the model's cell onto the
        // data's AND the two primitive cells differ in volume by more than CellsCorrespond lets three lengths
        // differ. The second condition keeps a description of the same lattice that the unimodular set does not
        // reach - a centred cell against its primitive one (a C-centred orthorhombic cell and the primitive
        // monoclinic one of its twin-subgroup), the hexagonal and rhombohedral settings - on the path it took.
        std::vector<gemmi::Op> mapping = CellMappingOperators(st.cell, data_cell);
        const auto primitive_volume = [](const gemmi::UnitCell &c, const gemmi::SpaceGroup *g) {
            return c.volume / static_cast<double>(g != nullptr ? g->operations().cen_ops.size() : 1);
        };
        const double volume_ratio = primitive_volume(st.cell, sg) / primitive_volume(data_cell, data_space_group);
        constexpr double SAME_VOLUME = 1.05 * 1.05 * 1.05;   // CellsCorrespond's 5% in each length
        if (mapping.empty() && (volume_ratio > SAME_VOLUME || volume_ratio < 1.0 / SAME_VOLUME)) {
            const auto cell_text = [](const gemmi::UnitCell &c) {
                return fmt::format("{:.2f} {:.2f} {:.2f} {:.1f} {:.1f} {:.1f}", c.a, c.b, c.c, c.alpha, c.beta, c.gamma);
            };
            result.cell_mismatch = true;
            result.failure_reason = fmt::format(
                    "the model's cell {} ({}) is not this lattice's {} (primitive volume ratio {:.2f}): no change "
                    "of basis carries one onto the other", cell_text(st.cell), sg->xhm(), cell_text(data_cell),
                    volume_ratio);
            logger.Warning("Model validation: {}", result.failure_reason);
            return result;
        }
        const gemmi::GroupOps model_gops = sg->operations();

        // Data in a lower group, on axes the model's own group has no setting on: the model is expanded into the
        // data's group there (expand_into_data_group). Every way the lattice can be laid onto the data's axes is
        // scored, those apart by a rotation of the model's own group once, so the alternative indexings are among
        // them: the model is moved to the data's, and the data are not relabelled. The written files stay as they
        // were merged - there is no setting of the model's to take them to.
        const gemmi::SpaceGroup &merged_sg =
            data_space_group != nullptr ? *data_space_group : *gemmi::find_spacegroup_by_number(1);
        const gemmi::GroupOps merged_gops = merged_sg.operations();
        if (std::none_of(mapping.begin(), mapping.end(),
                         [&](const gemmi::Op &op) { return basis_holds_data_group(sg, op, merged_gops); })) {
            std::vector<gemmi::Op> layings;
            for (const gemmi::Op &op : LatticeMappingOperators(st.cell, *sg, data_cell, merged_sg))
                if (std::none_of(layings.begin(), layings.end(),
                                 [&](const gemmi::Op &kept) { return same_frame(kept, op, model_gops); }))
                    layings.push_back(op);
            double best_r = INFINITY;
            gemmi::Structure best_st;
            const gemmi::SpaceGroup *best_sg = nullptr;
            std::vector<gemmi::Mat33> images;
            for (const gemmi::Op &op : layings) {
                gemmi::Structure trial = st;
                const gemmi::SpaceGroup *trial_sg = sg;
                if (!expand_into_data_group(trial, trial_sg, op, data_cell, merged_sg, images))
                    continue;
                trial.setup_cell_images();
                const HostWorkerPool::Reservation reserved(
                        HostWorkerPool::Instance(),
                        MODEL_FACTORS_BYTES_PER_GRID_POINT
                                * ModelGridPoints(data_cell, trial_sg, std::max(d_min, FRAME_PROBE_D_MIN)));
                const double r = frame_probe_r(trial, trial_sg, {&obs}, d_min, nthreads);
                logger.Info("Model validation:   {:<12} -> {:<12} R {:.4f} on the coarse shell", op.triplet(),
                            trial_sg->xhm(), r);
                if (r < best_r) {
                    best_r = r;
                    best_st = std::move(trial);
                    best_sg = trial_sg;
                    model_images = images;
                }
            }
            if (best_sg != nullptr) {
                logger.Info("Model validation: the data were merged in {} on a cell the model's {} has no setting "
                            "on; the model is put there as {} atoms in {}, from {}", merged_sg.xhm(), sg->xhm(),
                            gemmi::count_atom_sites(best_st.models[0]), best_sg->xhm(),
                            gemmi::count_atom_sites(st.models[0]));
                result.setting_as_read = sg->xhm();
                st = std::move(best_st);
                sg = best_sg;
                result.model_space_group_number = sg->number;
                reindex_ops.clear();
                mapping.clear();   // nothing further to be put through
                ask_for_label();
            } else if (mapping.empty() && !layings.empty()) {
                // Carried into the data's cell as it is, the model is scored with operators that are no symmetry of
                // these axes, so that even the crystal's own would read as no fit: the R-factors and the maps are
                // made as ever, and no verdict is taken on them.
                result.fit_not_tested_reason = fmt::format(
                        "the data were merged in {}, which is not a subgroup of the model's {} on their common "
                        "lattice, and the two describe it by different cells", merged_sg.xhm(), sg->xhm());
                reindex_ops.clear();
            }
        }
        const bool same_point_group =
            data_space_group != nullptr && same_rotations(data_space_group->operations(), model_gops);
        std::vector<gemmi::Op> frames{gemmi::Op::identity()};
        for (const gemmi::Op &op : mapping) {
            bool seen = false;
            for (const gemmi::Op &kept : frames)
                seen = seen || same_frame(kept, op, model_gops);
            if (same_point_group)
                for (const gemmi::Op &law : reindex_ops)
                    seen = seen || same_frame(law, op, model_gops);
            if (!seen)
                frames.push_back(op);
        }
        if (frames.size() > 1) {
            logger.Info("Model validation: the model's cell {:.2f} {:.2f} {:.2f} {:.1f} {:.1f} {:.1f} ({}) "
                        "is not how the data describe this lattice; scoring {} change(s) of basis",
                        st.cell.a, st.cell.b, st.cell.c, st.cell.alpha, st.cell.beta, st.cell.gamma,
                        sg->xhm(), frames.size() - 1);
            // The candidates are scored at the same time, each on its own copy of the model, and read
            // in their own order below, so the ranking and its tie-break are those of one after another.
            // On threads of their own, not on ParallelFor's pool, so that each one's gridding spreads over
            // the pool (a parallel pass reached from a pool worker runs inline, ParallelFor.h).
            std::vector<double> frame_r(frames.size(), 0.0);
            std::vector<const gemmi::SpaceGroup *> frame_sg(frames.size(), nullptr);
            // The data as merged and, where the alternative indexings are left to the probe below, in each
            // of them: the lowest R over these is the frame's.
            std::vector<std::vector<MergedReflection>> relabelled;
            if (same_point_group)
                for (const gemmi::Op &law : reindex_ops)
                    relabelled.push_back(ReindexReflections(obs, law));
            std::vector<const std::vector<MergedReflection> *> labellings{&obs};
            for (const auto &v : relabelled)
                labellings.push_back(&v);
            // Each holds its grids against the host's worker pool (HostWorkerPool) while it scores: as many
            // run at once as fit beside what the run holds, and each scores the same either way.
            auto score_frame = [&](size_t i) {
                gemmi::Structure trial = st;
                const gemmi::SpaceGroup *trial_sg = sg;
                if (i > 0 && !change_model_basis(trial, trial_sg, frames[i]))
                    return;   // no origin shift names the transformed group; not a basis we can take
                const HostWorkerPool::Reservation reserved(
                        HostWorkerPool::Instance(),
                        MODEL_FACTORS_BYTES_PER_GRID_POINT
                                * ModelGridPoints(data_cell, trial_sg, std::max(d_min, FRAME_PROBE_D_MIN)));
                refractionalize_into(trial, data_cell);
                trial.setup_cell_images();
                // Each frame at the data's best indexing: the alternative indexings are only probed
                // further down, so a frame scored against the data in the wrong one reads as random
                // as every other and the ranking is noise. Measured on a pseudo-orthorhombic P2
                // crystal: every frame read R 0.77-0.81 in the merged indexing, and the frame chosen
                // on that noise swapped two axes the model shares with the data.
                frame_r[i] = frame_probe_r(trial, trial_sg, labellings, d_min, nthreads);
                frame_sg[i] = trial_sg;
            };
            std::vector<std::future<void>> scored;
            for (size_t i = 0; i < frames.size(); i++)
                scored.push_back(std::async(std::launch::async, score_frame, i));
            for (std::future<void> &f : scored)
                f.get();
            size_t best = 0;
            double best_r = 0;
            for (size_t i = 0; i < frames.size(); i++) {
                if (frame_sg[i] == nullptr)
                    continue;
                const double r = frame_r[i];
                logger.Info("Model validation:   {:<12} -> {:<12} R {:.4f} on the coarse shell",
                            frames[i].triplet(), frame_sg[i]->xhm(), r);
                if (i == 0 || r < best_r) {
                    best_r = r;
                    best = i;
                }
            }
            if (best > 0) {
                result.setting_as_read = sg->xhm();
                if (change_model_basis(st, sg, frames[best])) {
                    result.change_of_basis_op = frames[best];
                    logger.Info("Model validation: model put through {} into {} - the data's own "
                                "description of the same lattice", frames[best].triplet(), sg->xhm());
                } else {
                    result.setting_as_read.clear();
                }
            }
        }
    }

    // Re-fractionalize the model into the data cell (rigid cell adjustment; no refinement).
    if (data_cell.is_crystal())
        refractionalize_into(st, data_cell);
    st.setup_cell_images();
    const gemmi::UnitCell &ucell = st.cell;

    logger.Info("Model validation: {} atoms, cell a={:.2f} b={:.2f} c={:.2f}, sg {}, to {:.2f} A",
                gemmi::count_atom_sites(st.models[0]), ucell.a, ucell.b, ucell.c, sg->hm, d_min);

    // Whether the model is asked to fit at all (see "does the model fit at all?" below), and the resolution
    // its null is scored to, which the null's structure-factor engine is sized for.
    const bool decision_pending = schedule.fit_test && result.fit_not_tested_reason.empty();
    double null_d_min = d_min;
    if (decision_pending) {
        // The null and the side of the real fit it is compared with are both scored to NULL_D_MIN,
        // not to the data's resolution. The placement already stops there (RigidBodyRefine's ladder
        // ends at 3.5 A), and whether a model is in the right orientation, or the data in its
        // indexing, is decided at low resolution: the finer shells only add reflections to the scale
        // fits, which were most of the null's cost. Both sides go through the same fits on the same
        // reflections, so the comparison stays like for like. On a small cell 3.5 A leaves too few
        // free reflections for a real indexing margin to be told from a random placement's, so the
        // limit then moves out to where NULL_MIN_FREE of them are - to the data's own on the
        // smallest, which are the cheap ones.
        std::vector<float> free_d;
        for (const MergedReflection &r : obs)
            if (r.rfree_flag && !std::isnan(r.F))
                free_d.push_back(r.d);
        std::sort(free_d.begin(), free_d.end(), std::greater<>());
        null_d_min = std::max(d_min, NULL_D_MIN);
        if (free_d.size() < NULL_MIN_FREE)
            null_d_min = d_min;
        else
            null_d_min = std::min<double>(null_d_min, free_d[NULL_MIN_FREE - 1]);
    }

    // What runs on the GPU, where `rigid_body_gpu` allows it and there is a card: the structure factors to
    // d_min and the maps, the null's structure factors to its coarser limit (where that is not d_min), the
    // rigid body and the scale fits - all decided here, at once, by PlanModelValidationGPU, before any of
    // them is computed, and never revisited: nothing is moved to the CPU part way through. Every engine is
    // reserved now and kept to the end, the real fit and every replicate of the null on the same ones, so
    // that a verdict never depends on how full the card was when a replicate started. One card for the
    // structure factors and the scale fits, the current one; the rigid body's engines count on from it.
    ModelStructureFactorsGPU *sf_gpu = nullptr, *sf_null = nullptr;
    RigidBodyGPUPool *rigid_body_pool = nullptr;
    size_t gpu_bytes = 0;
    bool may_run_beside = true;
#ifdef JFJOCH_USE_CUDA
    std::unique_ptr<ModelStructureFactorsGPU> sf_engine, sf_null_engine;
    std::unique_ptr<RigidBodyGPUPool> rigid_body_engines;
    std::unique_ptr<ModelScaleGPUPool> scale_gpu;
    ModelValidationGPUPlan gpu_plan;
    if (rigid_body_gpu && get_gpu_count() > 0) {
        const int device = RigidBodyGPUEngine::CurrentDevice();
        // What the stream-ordered pool holds with no buffer in it - freed by the passes before, measured
        // at 1-2 GB - goes back to the driver first: the engines below are allocated outside the pool and
        // cannot use it, and the budget counts only what is still held.
        cuda_trim_allocation_pool();
        ModelValidationGPUNeed need;
        need.card = get_gpu_total_memory(device);
        need.other_cards = OtherCardsTotalMemory(device);
        need.resident = schedule.gpu_resident_bytes;
        need.beside = schedule.gpu_beside_bytes;
        sf_engine = StructureFactorsEngine(device, st.models[0], ucell, *sg, d_min, logger);
        if (sf_engine)
            need.structure_factors = sf_engine->DeviceBytes();
        if (null_d_min != d_min) {
            sf_null_engine = StructureFactorsEngine(device, st.models[0], ucell, *sg, null_d_min, logger);
            if (sf_null_engine)
                need.null_structure_factors = sf_null_engine->DeviceBytes();
        }
        // The rigid body's engines are sized for the most observations a fit gives its finest zone,
        // counted as the zones count them: by the resolution of the index once it is in the model's
        // ASU, under each indexing the data may be placed in. The model's group need not keep the
        // data's metric - a wrong model's cubic group on an orthorhombic cell sends h to an index of
        // another resolution - so the data's own d can put a reflection on the wrong side of the zone.
        const double finest_zone = RigidBodyLadder(d_min).back();
        const gemmi::GroupOps zone_gops = sg->operations();
        const gemmi::ReciprocalAsu zone_asu(sg);
        auto in_finest_zone = [&](const std::vector<MergedReflection> &v) {
            size_t n = 0;
            for (const MergedReflection &r : v)
                if (!std::isnan(r.F) && ucell.calculate_d(zone_asu.to_asu({r.h, r.k, r.l}, zone_gops).first) >= finest_zone)
                    ++n;
            return n;
        };
        size_t zone_observations = in_finest_zone(obs);
        for (const gemmi::Op &law : reindex_ops)
            zone_observations = std::max(zone_observations, in_finest_zone(ReindexReflections(obs, law)));
        rigid_body_engines = RigidBodyGPUPool::Plan(st.models[0], ucell, *sg, d_min, zone_observations, logger);
        if (rigid_body_engines) {
            need.rigid_body = rigid_body_engines->EngineBytes();
            // One for the real model and one for each replicate of the null placed beside it.
            need.rigid_body_engines = std::min<size_t>(std::max<size_t>(nthreads, 1), NULL_REPLICATES) + 1;
        }
        // For as many reflections as the data have.
        need.scale_fit = ModelScaleGPUPool::DeviceBytes(obs.size(), 1);
        need.scale_fit_engines = SCALE_GPU_ENGINES;

        gpu_plan = PlanModelValidationGPU(need);
        gpu_bytes = gpu_plan.most_on_a_card;
        may_run_beside = gpu_plan.may_run_beside;

        std::string parts;
        auto part = [&](const std::string &what, bool on_gpu, size_t bytes, size_t engines) {
            if (bytes == 0)
                return;   // no such part, or one the GPU cannot grid (logged where that was found)
            parts += fmt::format("{}{} on the ", parts.empty() ? "" : ", ", what);
            if (!on_gpu)
                parts += fmt::format("CPU ({} do not fit)", GBytes(bytes));
            else if (engines > 0)
                parts += fmt::format("GPU ({} x {})", engines, GBytes(bytes));
            else
                parts += fmt::format("GPU ({})", GBytes(bytes));
        };
        part(fmt::format("structure factors to {:.2f} A", d_min), gpu_plan.structure_factors,
             need.structure_factors, 0);
        part(fmt::format("the null's to {:.2f} A", null_d_min), gpu_plan.null_structure_factors,
             need.null_structure_factors, 0);
        part("rigid body", gpu_plan.rigid_body_engines > 0, need.rigid_body, gpu_plan.rigid_body_engines);
        if (gpu_plan.rigid_body_engines > gpu_plan.rigid_body_per_card[0]) {
            std::string per_card;
            for (size_t n : gpu_plan.rigid_body_per_card)
                per_card += fmt::format("{}{}", per_card.empty() ? "" : "/", n);
            parts += fmt::format(" - {} on the cards from this one", per_card);
        }
        part("scale fits", gpu_plan.scale_fit_engines > 0, need.scale_fit, gpu_plan.scale_fit_engines);
        logger.Info("Model validation: {} - {} held of a {} budget, 80% of the card's {}{}{}", parts,
                    GBytes(gpu_plan.bytes), GBytes(gpu_plan.budget), GBytes(need.card),
                    need.resident > 0 ? fmt::format(" less {} held by the merge", GBytes(need.resident)) : "",
                    need.beside > 0 ? fmt::format("; {} held by a validation beside", GBytes(need.beside)) : "");

        if (!gpu_plan.structure_factors)
            sf_engine.reset();
        if (!gpu_plan.null_structure_factors)
            sf_null_engine.reset();
        if (sf_engine)
            Reserve(*sf_engine);
        if (sf_null_engine)
            Reserve(*sf_null_engine);
    }
    sf_gpu = sf_engine.get();
    sf_null = sf_null_engine.get();
#else
    (void) rigid_body_gpu;
#endif
    // The real model's grids, where its structure factors are made on the CPU, are held for as long as the
    // validation runs, beside the run's own bytes (HostWorkerPool::Held): the null's replicates below, and any
    // other worker, take only what the two leave of the host budget.
    const HostWorkerPool::Held model_grids(
            HostWorkerPool::Instance(),
            sf_gpu == nullptr ? MODEL_FACTORS_BYTES_PER_GRID_POINT * ModelGridPoints(ucell, sg, d_min) : 0);

    // --- Fcalc (atomic) via electron density on a grid + FFT, plus a flat bulk-solvent mask -> Fmask.
    // A lambda because the rigid-body step below moves the model and then needs both again, and it
    // takes the state to work on so that a null replicate can run it on its own copy. ---
    auto compute_model_factors = [&](ModelState &ms, double to_d) {
#ifdef JFJOCH_USE_CUDA
        ModelStructureFactorsGPU *gpu = sf_gpu != nullptr && to_d == sf_gpu->DMin()     ? sf_gpu
                                        : sf_null != nullptr && to_d == sf_null->DMin() ? sf_null
                                                                                         : nullptr;
        if (gpu != nullptr) {
            try {
                gpu->Compute(ms.st.models[0], ms.fcalc, ms.fmask);
            } catch (const JFJochException &e) {
                throw RigidBodyGPUFailure(e.what());
            }
            return;
        }
#endif
        gemmi::DensityCalculator<Table, float> dc;
        dc.d_min = to_d;
        dc.rate = 1.5;
        dc.set_grid_cell_and_spacegroup(ms.st);
        dc.set_refmac_compatible_blur(ms.st.models[0]);

        // The mask is made on a thread of its own, beside the density: both only read the model, each
        // fills a grid of its own, and between them they are the whole cost of this step. Both are
        // gemmi's gridding spread over the threads (ModelGrid.h), the same grids bit for bit at any
        // thread count. The mask is on the density's grid, and shares its symmetry's orbits, but where that
        // grid is too coarse for the mask's shrink (SolventMaskGrid).
        // Refmac radii give a slightly lower R than the Cctbx set on our test cases, at no cost.
        gemmi::Grid<float> mask_grid =
            SolventMaskGrid(dc.grid.unit_cell, *dc.grid.spacegroup, to_d, dc.requested_grid_spacing());
        mask_grid.data.resize(mask_grid.point_count());
        gemmi::Grid<float> sized;
        sized.unit_cell = dc.grid.unit_cell;
        sized.spacegroup = dc.grid.spacegroup;
        sized.set_size_from_spacing(dc.requested_grid_spacing(), gemmi::GridSizeRounding::Up);
        const bool same = sized.nu == mask_grid.nu && sized.nv == mask_grid.nv && sized.nw == mask_grid.nw;
        const std::vector<size_t> mask_leaders = OrbitLeaders(mask_grid, nthreads);
        const std::vector<size_t> density_leaders = same ? mask_leaders : OrbitLeaders(sized, nthreads);
        std::future<gemmi::AsuData<std::complex<float>>> fmask = std::async(std::launch::async, [&] {
            PutMaskOnGrid(mask_grid, ms.st.models[0], mask_leaders, nthreads);
            return MapToFPhi(mask_grid).prepare_asu_data(to_d, 0);
        });
        PutModelDensityOnGrid(dc, ms.st.models[0], density_leaders, nthreads);
        ms.fcalc = MapToFPhi(dc.grid)
                       .prepare_asu_data(dc.d_min, dc.blur, false, false, false);
        ms.fmask = fmask.get();
    };
    // The model's structure factors are made beside the reservation of the rigid body's and the scale
    // fits' engines below, which does not need them.
    std::future<void> model_factors = std::async(std::launch::async, [&] { compute_model_factors(mdl, d_min); });

#ifdef JFJOCH_USE_CUDA
    if (rigid_body_engines && gpu_plan.rigid_body_engines > 0) {
        rigid_body_engines->Reserve(gpu_plan.rigid_body_per_card);
        rigid_body_pool = rigid_body_engines.get();
    }
    if (gpu_plan.scale_fit_engines > 0) {
        try {
            scale_gpu = std::make_unique<ModelScaleGPUPool>(RigidBodyGPUEngine::CurrentDevice(), obs.size(),
                                                            gpu_plan.scale_fit_engines);
        } catch (const JFJochException &e) {
            throw RigidBodyGPUFailure(e.what());
        }
    }
#endif
    model_factors.get();

    gemmi::GroupOps gops = sg->operations();
    gemmi::ReciprocalAsu asu(sg);

    // --- fit the (scaled, solvent-corrected) model to one observed set and score it ---
    // Factored into a lambda so we can probe indexing (merohedral) ambiguities: run the same scale +
    // R computation on each reindexing of the observed reflections and keep the lowest-R-free one.
    // What one observed reflection contributes: the amplitude the R-factors and the maps are built
    // from, the intensity CC(model, data) correlates, and the resolution that bins it.
    struct Obs { double F; double I; float d; bool free; };
    struct Fit {
        gemmi::AsuData<std::complex<float>> fmodel;
        gemmi::AsuData<gemmi::ValueSigma<float>> fobs_work;   // what it was fitted to
        std::unordered_map<long, Obs> obs_by_hkl;
        double r_work = 1, r_free = 1, k_sol = 0, b_sol = 0, k_overall = 0;
        gemmi::SMat33<double> b_star{0, 0, 0, 0, 0, 0};   // the overall anisotropic B of the scale
        int n_w = 0, n_f = 0;
    };
    auto fit_model = [&](ModelState &ms, const std::vector<MergedReflection> &obs_in) -> Fit {
        Fit out;
        out.fmodel = ms.fcalc;   // copy the atomic structure factors; scaling mutates them in place

        // --- observed amplitudes into the model ASU, keyed by hkl (also remember free flag) ---
        // Observed amplitudes are the French-Wilson |F| already computed at the end of the merge
        // (MergedReflection.F), so the model R-free / maps use exactly the same amplitudes as the
        // written reflection file.
        //
        // Every reflection goes into the map that the R-factors and the maps are read from, but only
        // the WORKING ones into the amplitudes the scale is fitted to. R-free is only worth quoting if
        // no parameter the model was scaled by ever saw a free reflection, and the scale below is
        // eleven of them - a scale, an anisotropic B and two bulk-solvent constants - fitted to
        // minimise exactly the sum R is made of. Fitting them on all the data pulls Fmodel towards the
        // free set as well and reports an R-free that is a little too good, by an amount nobody
        // downstream can subtract off again. The same working set is what the rigid-body placement
        // below is refined against.
        gemmi::AsuData<gemmi::ValueSigma<float>> &fobs_work = out.fobs_work;
        fobs_work.unit_cell_ = ucell;
        fobs_work.spacegroup_ = sg;
        for (const MergedReflection &r : obs_in) {
            if (std::isnan(r.F)) continue;
            gemmi::Miller h{{r.h, r.k, r.l}};
            if (!asu.is_in(h)) h = asu.to_asu(h, gops).first;
            if (!r.rfree_flag)
                fobs_work.v.push_back({h, {r.F, 1.0f}});
            out.obs_by_hkl[hkl_key(h)] = {r.F, r.I, r.d, r.rfree_flag};
        }
        fobs_work.ensure_asu();
        fobs_work.ensure_sorted();

        // --- scale Fmodel(+solvent) to the WORKING Fobs: k_overall, anisotropic B, k_sol, b_sol ---
        // Fitted on the working set, then applied to every reflection: scale_data walks the whole of
        // fmodel, so the free reflections are put on the same scale as the rest without having had a
        // say in what that scale is, and R-free below is computed against them.
        gemmi::Scaling<float> scaling(ucell, sg);
        scaling.use_solvent = true;
        scaling.prepare_points(out.fmodel, fobs_work, &ms.fmask);
#ifdef JFJOCH_USE_CUDA
        if (scale_gpu) {
            try {
                scale_gpu->Fit(scaling, SolventBMax(ms.st.models[0]), nthreads);
            } catch (const JFJochException &e) {
                throw RigidBodyGPUFailure(e.what());
            }
        } else
#endif
        FitModelScale(scaling, {.b_hi = SolventBMax(ms.st.models[0])}, nthreads);
        scaling.scale_data(out.fmodel, &ms.fmask);   // out.fmodel now holds the scaled, solvent-corrected Fmodel
        out.k_sol = scaling.k_sol;
        out.b_sol = scaling.b_sol;
        out.k_overall = scaling.k_overall;
        out.b_star = scaling.b_star;

        // The model is scaled to the data with an overall scale, an anisotropic B and a flat bulk
        // solvent only - the standard, few-parameter model that refinement programs use. A dataset-
        // specific free-form per-resolution-shell rescale would lower this dataset's R a little, but
        // it reshapes each map's radial amplitude profile differently, so a batch of maps would no
        // longer be directly comparable. For a fragment-screening / PanDDA campaign, comparable maps
        // across datasets matter more than the last bit of per-dataset R, so it is deliberately omitted.
        // (The sigma_A weighting further down is a different thing and does not reopen this: it never
        // rescales Fobs, and it leaves the R-factors below untouched. It does weight the map
        // coefficients per shell and per dataset - see the note where it is computed.)

        // --- R-work / R-free ---
        double num_w = 0, den_w = 0, num_f = 0, den_f = 0;
        for (const auto &hv : out.fmodel.v) {
            auto it = out.obs_by_hkl.find(hkl_key(hv.hkl));
            if (it == out.obs_by_hkl.end()) continue;
            double Fo = it->second.F;
            double Fc = std::abs(hv.value);
            if (it->second.free) { num_f += std::fabs(Fo - Fc); den_f += Fo; ++out.n_f; }
            else                 { num_w += std::fabs(Fo - Fc); den_w += Fo; ++out.n_w; }
        }
        out.r_work = den_w > 0 ? num_w / den_w : 1;
        out.r_free = den_f > 0 ? num_f / den_f : 1;
        return out;
    };

    // --- the model placed against one observed set: fit, then a rigid-body placement ---
    // The real model and every null replicate below go through this same lambda, so the two are
    // comparable - a null that was not placed would be the null of a weaker procedure than the one it
    // is there to judge. It leaves the model where it ends up, and the caller puts it back.
    //
    // `fitted`: fit_model(ms, obs_in) where the caller already has it - the indexing probe fits the
    // identity labelling first, on the same structure factors and the same reflections - so the same
    // fit is not made twice in a row.
    //
    // A rejected placement puts the atoms back but not ms.fcalc/ms.fmask, which are left at the
    // rejected placement: nothing reads them afterwards - every later fit_model on this state is
    // preceded by its own compute_model_factors - and recomputing them was a full Fcalc and mask
    // for nothing.
    struct Placement {
        Fit fit;
        bool rb_applied = false;
        double rb_angle_deg = 0, rb_shift_A = 0, r_free_before_rb = 0;
        gemmi::Mat33 rb_rotation;   // the committed rotation about the centroid, identity if none
    };
    auto place_and_fit = [&](ModelState &ms, const std::vector<MergedReflection> &obs_in,
                             std::optional<Fit> fitted, double to_d) -> Placement {
        Placement out;
        out.fit = fitted ? std::move(*fitted) : fit_model(ms, obs_in);

        // --- rigid-body placement of the model in the data cell ---
        // Re-fractionalizing the model above puts it in the right box but not in the right place: a
        // non-isomorphous cell squeezes the box without moving the body inside it, and the body's own
        // position differs from crystal to crystal anyway. Six parameters recover that - a rotation about
        // the model's centroid and a translation - which is all a fragment-screening model needs, since it
        // arrives already solved. The step is committed only if the FREE reflections, which the refinement
        // never saw, agree that it helped; on data the model cannot be placed against, the model stays
        // exactly where it was read.
        const std::vector<gemmi::Position> before = ModelPositions(ms.st.models[0]);
        const RigidBodyRefineResult rb =
            RefineRigidBody(ms.st.models[0], ucell, *sg, out.fit.fobs_work, to_d, logger, nthreads, rigid_body_pool);
        if (!rb.converged) {
            // RefineRigidBody leaves the model wherever the solver left it, usable answer or not, so
            // the restore cannot be conditional on the same flag the re-fit is.
            SetModelPositions(ms.st.models[0], before);
            return out;
        }
        {
            compute_model_factors(ms, to_d);
            Fit moved = fit_model(ms, obs_in);
            const bool commit = moved.r_free < out.fit.r_free;
            logger.Info("Model validation: rigid body held-out R-free {:.4f} -> {:.4f} => {}",
                        out.fit.r_free, moved.r_free, commit ? "committed" : "rejected, model put back");
            if (commit) {
                out.rb_applied = true;
                out.rb_angle_deg = rb.angle_deg;
                out.rb_rotation = rb.rotation;
                out.rb_shift_A = rb.shift_A;
                out.r_free_before_rb = out.fit.r_free;
                out.fit = std::move(moved);
            } else {
                SetModelPositions(ms.st.models[0], before);
            }
        }
        return out;
    };

    // --- indexing (merohedral) ambiguity: the probe over the candidates reindex_ops holds ---
    struct IndexingProbe {
        gemmi::Op op = gemmi::Op::identity();   // the lowest-R-free relabelling
        double margin = 0;                      // by how much in R-free it leads the runner-up
        std::optional<Fit> identity_fit;        // fit_model(ms, obs), for place_and_fit to reuse
    };
    auto probe_indexing = [&](ModelState &ms, const std::vector<MergedReflection> &obs_in) {
        IndexingProbe out;
        // Each relabelling is fitted on a thread of its own: the fits only read the structure factors.
        std::vector<std::future<double>> relabelled;
        for (const auto &op : reindex_ops)
            relabelled.push_back(std::async(std::launch::async, [&, op] {
                return fit_model(ms, ReindexReflections(obs_in, op)).r_free;
            }));
        out.identity_fit = fit_model(ms, obs_in);
        std::vector<double> r_free{out.identity_fit->r_free};   // identity first, then the twin laws
        double best_r_free = r_free.front();
        for (size_t i = 0; i < reindex_ops.size(); i++) {
            const gemmi::Op &op = reindex_ops[i];
            const double cand = relabelled[i].get();
            r_free.push_back(cand);
            if (cand < best_r_free) {
                best_r_free = cand;
                out.op = op;
            }
        }
        // The runner-up as well as the winner: the margin between them is what says whether the choice
        // was made on evidence, and on weak data the two can come out within noise.
        std::sort(r_free.begin(), r_free.end());
        out.margin = r_free[1] - r_free[0];
        return out;
    };

    const std::vector<gemmi::Position> as_read = ModelPositions(st.models[0]);

    IndexingProbe indexing;
    std::vector<MergedReflection> reindexed;
    const std::vector<MergedReflection> *obs_model = &obs;
    if (!reindex_ops.empty()) {
        indexing = probe_indexing(mdl, obs);
        if (!(indexing.op == gemmi::Op::identity())) {
            reindexed = ReindexReflections(obs, indexing.op);
            obs_model = &reindexed;
        }
    }
    // The probe's identity fit is this fit exactly when the identity won: same structure factors
    // (nothing has moved the model since), same reflections.
    std::optional<Fit> identity_fit;
    if (obs_model == &obs)
        identity_fit = std::move(indexing.identity_fit);
    indexing.identity_fit.reset();

    // --- does the model fit at all? ---
    // Asked of every model, whether or not it claims anything about the written reflections: the
    // answer is also what says whether the model was placed at all, and a model the rigid body could
    // not place is searched for by molecular replacement instead (Rugnux). Only a validation whose
    // verdict is taken from another one (KeepModelVerdict), or that is not wanted (a placement already
    // judged elsewhere, scored for its maps), skips it.
    // A second validation is allowed beside this one where PlanModelValidationGPU says it fits.
    if (schedule.on_forecast)
        schedule.on_forecast({result.change_of_basis_op, indexing.op, result.model_enantiomorph_candidate,
                              may_run_beside, gpu_bytes});
    std::vector<gemmi::Mat33> equivalent;      // the orientations the crystal cannot tell from the model's
    double reach_deg = 0;
    std::vector<gemmi::Mat33> null_rotation;
    std::vector<MergedReflection> obs_null;
    if (decision_pending) {
        // --- the null: this model, this data, in random orientations ---
        // An R-factor on its own says nothing about whether a model belongs to a crystal. What a model
        // that explains nothing reaches against these data depends on its atom count and its B-factors as
        // much as on the data, so a threshold on R calibrated on one dataset misjudges the next; and the
        // classical random-structure value does not apply either, because the scale here is fitted to
        // minimise the very sum the R is made of. The only null that fits is made of the same model: it is
        // reoriented about its own centroid and run through the identical fit and rigid-body placement,
        // and the real fit is asked how far above the resulting distribution it sits.
        //
        // R-work, not R-free. Not because nothing is refined against it - the placement's six parameters
        // are, and the scale's four - but because every null replicate is placed and scaled the same
        // way, so whatever that optimism is worth is bought on both sides and cancels in
        // (mean - real)/sd. R-work is then decided on an order of magnitude more reflections.
        //
        // The replicates are fitted to the data as merged even where a reindexing won above: a reindexing
        // is a relabelling of the same intensities, and a model in a random orientation has no more to do
        // with one labelling than with the other.
        logger.Info("Model validation: scoring the fit against a null of {} random placements of the same "
                    "model", NULL_REPLICATES);
        // The orientations are drawn here, up front and in order, and not inside the loop: the
        // replicates run at the same time below, and a draw taken on whichever thread reached the
        // generator first would make the answer depend on the scheduling. Replicate i gets rotation i
        // on every run, so the sigma reported is a property of the data and not of the machine.
        //
        // A replicate has to start from an orientation the model does NOT have, and there is more than
        // one orientation to keep away from. The crystal looks the same from every orientation its
        // lattice's rotations take the model to: the space group's own, and those composed with a twin
        // law, which is where the model sits against data merged in the other indexing - and the
        // replicates are fitted to the data as merged. A draw within the rigid body's reach of any of
        // them is walked onto it and scores like the real model: measured on a cubic crystal with a
        // twin law, one replicate of nine drawn 7.9 deg from the twin-related orientation was placed
        // to R-work 0.20 against 0.57 for the other eight, and the spread that one gave the null was
        // enough for the crystal's own model to read as not fitting. Such a draw is not a sample of
        // the null, so it is drawn again. Everywhere else the draws are exactly the ones taken before.
        std::vector<gemmi::Op> lattice_ops{gemmi::Op::identity()};
        for (const gemmi::Op &law : ReindexAmbiguityOperators(cell, ambiguity_sg))
            lattice_ops.push_back(law);
        for (const gemmi::Op &law : lattice_ops)
            for (const gemmi::Op &s : gops.sym_ops) {
                const gemmi::Mat33 rot = cartesian_rotation(s.combine(law), ucell);
                // One that is no rotation is no orientation either, and would read as near every draw.
                if (is_rotation(rot))
                    equivalent.push_back(rot);
            }
        reach_deg = RigidBodyReachDeg(st.models[0], d_min);
        {
            std::mt19937 rng(NULL_SEED);
            int redraws = 0;
            while (static_cast<int>(null_rotation.size()) < NULL_REPLICATES) {
                const gemmi::Mat33 rot = random_rotation(rng);
                if (angle_to_nearest_deg(rot, equivalent) < reach_deg && redraws < NULL_MAX_REDRAWS) {
                    redraws++;
                    continue;
                }
                null_rotation.push_back(rot);
            }
            if (redraws > 0)
                logger.Info("Model validation: {} random placement(s) fell within the rigid body's reach "
                            "({:.1f} deg) of an orientation equivalent to the model's, and were drawn again",
                            redraws, reach_deg);
        }
        // Scored to null_d_min (above), on its own structure-factor engine where that is not d_min.
        for (const MergedReflection &r : obs)
            if (r.d >= null_d_min)
                obs_null.push_back(r);
    }
    const gemmi::Structure null_model = st;   // the model as read, which the replicates are made from
    // Each replicate works on its own copy of the model as read and of its structure factors, and the
    // replicates share nothing else, so they run concurrently, and beside the real model's placement
    // below, which moves the real model - the one the maps and the atom-density readout are still
    // taken from - and nothing a replicate reads.
    //
    // The check before the fit is only a filter: the rigid body can walk further than its nominal
    // reach, and a replicate it carries onto an orientation equivalent to the model's has been
    // refined into the model's own solution (measured: 24 deg, R-free 0.56 -> 0.39, which took the
    // null's spread from 0.016 to 0.066 and a fitting model below the gate). So where the
    // replicate ENDS is checked as well, and one that ended within reach is drawn again and
    // placed again - from a generator of its own, so the draws a replicate takes do not depend on
    // the order the concurrent replicates finish in.
    std::vector<double> null_r_work(NULL_REPLICATES), null_margin(NULL_REPLICATES);
    std::atomic<int> placed_redraws{0};
    // A replicate whose structure factors are made on the CPU holds a gigabyte or more of grids on a large
    // cell, so it reserves them against the host's worker pool (HostWorkerPool) first: as many replicates
    // run at once as it holds, whatever the thread count, and each computes what it computes either way.
    size_t replicate_bytes = MODEL_FACTORS_BYTES_PER_GRID_POINT
                             * ModelGridPoints(null_model.cell, null_model.find_spacegroup(), null_d_min);
#ifdef JFJOCH_USE_CUDA
    if ((sf_gpu != nullptr && null_d_min == sf_gpu->DMin()) || (sf_null != nullptr && null_d_min == sf_null->DMin()))
        replicate_bytes = 0;
#endif
    if (replicate_bytes > 0 && decision_pending) {
        const size_t room = HostWorkerPool::Instance().Size();
        logger.Info("Model validation: the null's replicates hold {} each on the host, {} of the worker pool beside "
                    "what the run holds - {} at a time", GBytes(replicate_bytes), GBytes(room),
                    std::clamp<size_t>(room / replicate_bytes, 1, NULL_REPLICATES));
    }
    auto run_replicate = [&](int i) {
        const HostWorkerPool::Reservation reserved(HostWorkerPool::Instance(), replicate_bytes);
        std::mt19937 rng(NULL_SEED + 1 + i);
        gemmi::Mat33 rot = null_rotation[i];
        for (int redraw = 0;; redraw++) {
            ModelState rep;
            rep.st = null_model;
            reorient_about_centroid(rep.st.models[0], rot, model_images);
            compute_model_factors(rep, null_d_min);
            std::optional<Fit> identity_fit;
            if (!reindex_ops.empty()) {
                IndexingProbe probe = probe_indexing(rep, obs_null);
                null_margin[i] = probe.margin;
                identity_fit = std::move(probe.identity_fit);   // replicates are placed against obs
            }
            const Placement placed = place_and_fit(rep, obs_null, std::move(identity_fit), null_d_min);
            null_r_work[i] = placed.fit.r_work;
            const gemmi::Mat33 ended = placed.rb_rotation.multiply(rot);
            if (redraw >= NULL_MAX_PLACED_REDRAWS || angle_to_nearest_deg(ended, equivalent) >= reach_deg)
                break;
            ++placed_redraws;
            rot = random_rotation(rng);
            for (int k = 0; k < NULL_MAX_REDRAWS && angle_to_nearest_deg(rot, equivalent) < reach_deg; k++)
                rot = random_rotation(rng);
        }
    };
    // On threads of their own, not on ParallelFor's pool. A parallel pass reached from a pool
    // worker runs inline (ParallelFor.h), so there the scale fits and the rigid-body Jacobian of
    // every replicate but the one on the calling thread ran serially, and the null lasted as long
    // as its slowest serial replicate. From threads outside the pool those passes spread over the
    // pool as the real fit's do. Each pass splits its work the same way wherever it runs, so the
    // numbers are the same.
    std::atomic<int> next_replicate{0};
    std::vector<std::future<void>> replicate_threads;
    if (decision_pending)
        for (size_t t = 0; t < std::min<size_t>(std::max<size_t>(nthreads, 1), NULL_REPLICATES); t++)
            replicate_threads.push_back(std::async(std::launch::async, [&, t] {
                // Each on a card in turn from the one after the real fit's, which its engines are
                // spread the same way over (RigidBodyGPUPool::Reserve).
#ifdef JFJOCH_USE_CUDA
                if (rigid_body_pool != nullptr)
                    pin_gpu((rigid_body_pool->Device() + 1 + static_cast<int>(t)) % get_gpu_count());
#else
                (void) t;
#endif
                for (int i = next_replicate++; i < NULL_REPLICATES; i = next_replicate++)
                    run_replicate(i);
            }));
    // The real model is placed while they run; what is compared with them is read off it below.
    Placement real = place_and_fit(mdl, *obs_model, std::move(identity_fit), d_min);

    // A null that cannot be built is a question that could not be put, and this design already has a
    // state for that. Without this the run dies here - model validation runs BEFORE the reflection
    // files are written, so one failed replicate would take the .mtz, .cif, .hkl and _unmerged.mtz
    // with it, after the merge has already been paid for. The replicates are rotated models fed to a
    // scaling path that throws on data it cannot pair up, so this is the adversarial input for it.
    try {
    if (decision_pending) {
        // The real model's side of it: the indexing margin from the model as read, as a replicate's
        // is, and the R-work of the model where its placement left it, against the reflections that
        // placement was fitted to.
        auto coarse_r_work = [&](const std::vector<MergedReflection> &placed_against) {
            ModelState coarse;
            coarse.st = mdl.st;
            compute_model_factors(coarse, null_d_min);
            std::vector<MergedReflection> in;
            for (const MergedReflection &r : placed_against)
                if (r.d >= null_d_min)
                    in.push_back(r);
            return fit_model(coarse, in).r_work;
        };
        double real_margin = 0;
        if (!reindex_ops.empty()) {
            ModelState coarse;
            coarse.st = mdl.st;
            SetModelPositions(coarse.st.models[0], as_read);
            compute_model_factors(coarse, null_d_min);
            real_margin = probe_indexing(coarse, obs_null).margin;
        }
        double real_r_work = coarse_r_work(*obs_model);

        for (std::future<void> &f : replicate_threads)
            f.get();
        if (placed_redraws > 0)
            logger.Info("Model validation: {} random placement(s) were refined to within the rigid body's reach "
                        "({:.1f} deg) of an orientation equivalent to the model's, and were drawn and placed again",
                        placed_redraws.load(), reach_deg);
        const auto [null_mean, null_sd] = mean_sd(null_r_work);
        result.fit_tested = true;
        result.null_replicates = NULL_REPLICATES;
        result.null_redraws = placed_redraws.load();
        result.null_r_work_mean = null_mean;
        result.null_r_work_sd = null_sd;

        auto record_fit = [&](double r_work) {
            // The spread is floored, not trusted down to zero: sd == 0 and sd == 1e-7 are one ulp apart
            // and would give sigmas of nothing and of millions. A null with no spread - a model too
            // small or too symmetric for a rotation about its own centroid to move |Fcalc| - fits no
            // better than its own random placements, so it still reads near zero here. The floor is
            // not a gate: a large, well-measured crystal has a null as narrow as 0.0006-0.0010
            // (measured), and a real fit 0.3 below it is hundreds of sigma, not none.
            constexpr double NULL_SD_FLOOR = 1e-3;
            result.r_work_sigma = (null_mean - r_work) / std::max(null_sd, NULL_SD_FLOOR);
            result.model_fits = result.r_work_sigma >= MODEL_FIT_SIGMA;
        };
        record_fit(real_r_work);

        // --- does the model get to decide anything? ---
        // The R-factors, the maps and the rigid-body placement are statements about the MODEL and are
        // always computed and always reported, fit or no fit: a model that does not describe these data
        // still has an R against them, and that is the negative result. What the gate below controls is
        // the two decisions that rewrite the DATA - the space-group label and the indexing - which a
        // wrong model must not be able to make.
        if (!reindex_ops.empty()) {
            result.indexing_probed = true;
            result.indexing_margin = real_margin;
            const auto [margin_mean, margin_sd] = mean_sd(null_margin);
            result.indexing_margin_null_mean = margin_mean;
            result.indexing_margin_null_sd = margin_sd;
            constexpr double MARGIN_SD_FLOOR = 1e-4;
            result.indexing_margin_sigma = (real_margin - margin_mean) / std::max(margin_sd, MARGIN_SD_FLOOR);
            // The margin is judged against the margin a random placement produces, not against a value.
            // A random model also picks a winner, and on these data it picks one by a comparable lead
            // (measured), so the raw margin says nothing on its own.
            const bool decided = result.model_fits && result.indexing_margin_sigma >= INDEXING_MARGIN_SIGMA;
            result.indexing_decided = decided;
            if (decided)
                result.indexing_op = indexing.op;
            logger.Info("Model validation: probed {} indexing solution(s) against the model; the winner "
                        "leads the runner-up by {:.4f} in R-free to {:.2f} A, against {:.4f} +- {:.4f} for a "
                        "random placement of the same model ({:+.2f} sigma) => {}",
                        reindex_ops.size() + 1, real_margin, null_d_min, margin_mean, margin_sd,
                        result.indexing_margin_sigma,
                        !decided ? "not decided; the data keep the indexing they were merged in"
                                 : (result.indexing_op == gemmi::Op::identity()
                                    ? "kept the current indexing" : "reindexed to the model's"));
            if (!decided && !(indexing.op == gemmi::Op::identity())) {
                // The R-factors and the maps have to describe the reflections the files carry, and those
                // are now the ones the merge produced, so the fit is remade on them.
                SetModelPositions(st.models[0], as_read);
                compute_model_factors(mdl, d_min);
                real = place_and_fit(mdl, obs, std::nullopt, d_min);
                real_r_work = coarse_r_work(obs);
                record_fit(real_r_work);
            }
        }
        logger.Info("Model validation: R-work {:.4f} to {:.2f} A against a null of {:.4f} +- {:.4f} = "
                    "{:+.2f} sigma => the model {} these data",
                    real_r_work, null_d_min, null_mean, null_sd, result.r_work_sigma,
                    result.model_fits ? "FITS" : "DOES NOT FIT");
    } else if (!result.fit_not_tested_reason.empty()) {
        logger.Warning("Model validation: whether the model fits was not tested: {}", result.fit_not_tested_reason);
    } else {
        logger.Info("Model validation: no null here - the verdict is another validation's; R-work {:.4f}, "
                    "R-free {:.4f}", real.fit.r_work, real.fit.r_free);
    }
#ifdef JFJOCH_USE_CUDA
    } catch (const RigidBodyGPUFailure &) {
        throw;   // not the null's failure but the device's: it ends the whole validation (ValidateAgainstModel)
#endif
    } catch (const std::exception &e) {
        // The null could not be built, so no decision is licensed and none is taken - which is the
        // NOT_TESTED state, not a failure of the run. If the indexing probe had already won on a
        // relabelling, the fit that survives describes those reflections and the files will not carry
        // them, so it is remade on the data as merged.
        logger.Warning("Model validation: the null could not be built ({}), so the model decides "
                       "nothing; the reflections keep the group and the indexing they were merged in",
                       e.what());
        result.fit_tested = false;
        result.model_fits = false;
        result.indexing_probed = false;
        result.indexing_decided = false;
        result.indexing_op = gemmi::Op::identity();
        result.r_work_sigma = 0.0;
        SetModelPositions(st.models[0], as_read);
        compute_model_factors(mdl, d_min);
        real = place_and_fit(mdl, obs, std::nullopt, d_min);
    }

    Fit &best = real.fit;
    result.rigid_body_applied = real.rb_applied;
    result.rigid_body_angle_deg = real.rb_angle_deg;
    result.rigid_body_shift_A = real.rb_shift_A;
    result.r_free_before_rigid_body = real.r_free_before_rb;

    gemmi::AsuData<std::complex<float>> &fmodel = best.fmodel;
    std::unordered_map<long, Obs> &obs_by_hkl = best.obs_by_hkl;

    result.r_work = best.r_work;
    result.r_free = best.r_free;
    result.n_work = best.n_w;
    result.n_free = best.n_f;
    result.k_sol = best.k_sol;
    result.b_sol = best.b_sol;
    result.k_overall = best.k_overall;

    // --- the twin target, where a twin law was given ---
    // The intensity a twinned crystal records at h is (1-a) I(h) + a I(Th), so the model is compared
    // against the data as twinned: |F_twin(h)|^2 = (1-a)|F_model(h)|^2 + a|F_model(Th)|^2 from the
    // placed, scaled model, with one overall scale refitted at each a. The fraction is scanned in steps
    // of 0.01 and chosen on the working set; R-free is read at it. Nothing else is refitted against the
    // twinned target - the placement, the anisotropic B and the bulk solvent are those of the untwinned
    // fit - so this is the same few-parameter comparison as R above, not a twin refinement.
    // Following Yeates (1997) Methods Enzymol. 276, 344-358
    if (twin_law != nullptr) {
        std::unordered_map<long, double> model_i;
        model_i.reserve(fmodel.v.size());
        for (const auto &hv : fmodel.v)
            model_i[hkl_key(hv.hkl)] = std::norm(hv.value);
        struct TwinTerm { double fo, i1, i2; bool free; };
        std::vector<TwinTerm> twin_terms;
        for (const auto &hv : fmodel.v) {
            const auto it = obs_by_hkl.find(hkl_key(hv.hkl));
            if (it == obs_by_hkl.end()) continue;
            const gemmi::Miller mate = asu.to_asu(twin_law->apply_to_hkl(hv.hkl), gops).first;
            const auto m = model_i.find(hkl_key(mate));
            if (m == model_i.end()) continue;
            twin_terms.push_back({it->second.F, std::norm(hv.value), m->second, it->second.free});
        }
        double best_r_work = 2.0;
        for (int step = 0; step <= 50 && !twin_terms.empty(); ++step) {
            const double a = 0.01 * step;
            double fo_fc = 0, fc_fc = 0;
            for (const auto &t : twin_terms)
                if (!t.free) {
                    const double fc = std::sqrt((1.0 - a) * t.i1 + a * t.i2);
                    fo_fc += t.fo * fc;
                    fc_fc += fc * fc;
                }
            const double k = fc_fc > 0 ? fo_fc / fc_fc : 1.0;
            double num_w = 0, den_w = 0, num_f = 0, den_f = 0;
            for (const auto &t : twin_terms) {
                const double diff = std::fabs(t.fo - k * std::sqrt((1.0 - a) * t.i1 + a * t.i2));
                if (t.free) { num_f += diff; den_f += t.fo; }
                else        { num_w += diff; den_w += t.fo; }
            }
            if (den_w > 0 && den_f > 0 && num_w / den_w < best_r_work) {
                best_r_work = num_w / den_w;
                result.r_work_twin = best_r_work;
                result.r_free_twin = num_f / den_f;
                result.twin_fraction = a;
            }
        }
        result.twin_target = std::isfinite(result.r_free_twin);
        if (result.twin_target)
            logger.Info("Model validation: against the data as twinned by {} - fraction {:.2f} (scanned on the "
                        "working set) - R-work {:.4f}, R-free {:.4f}; untwinned {:.4f} / {:.4f}",
                        twin_law->as_hkl().triplet('h'), result.twin_fraction, result.r_work_twin,
                        result.r_free_twin, result.r_work, result.r_free);
    }

    // --- CC(model, data) by resolution shell ---
    // The correlation of the merged intensities with |F_model|^2, binned on the merge table's own
    // shells so the two tables line up row for row. Nearly free: the scaled Fmodel is already here,
    // fitted with the eleven parameters above and nothing more, and this is the statistic it is best
    // suited to. See the note on cc_model_shells in ModelValidation.h for what it can and cannot
    // decide - it is a one-sided test, and it only ever argues for MORE resolution.
    if (!report_shell_d_min.empty()) {
        // Shells run coarse to fine and each is labelled by the resolution it reaches, so a reflection
        // belongs to the first shell whose bound it has not passed.
        auto shell_of = [&](float d) {
            for (size_t i = 0; i < report_shell_d_min.size(); i++)
                if (d > report_shell_d_min[i])
                    return i;
            return report_shell_d_min.size();
        };
        // The correlation is formed on I/epsilon and |F_model|^2/epsilon: a reflection on a symmetry
        // element is enhanced by epsilon in the data and in the model alike, and that shared factor
        // is a correlation that any model in this group has, right or wrong.
        //
        // How far it sits above zero is NOT read off Fisher's transform alone. That transform treats
        // the reflections of a shell as independent pairs, and they are not: the data and the model
        // share the falloff across the shell, the anisotropic B (fitted to these very data) and the
        // bulk solvent, so an unrelated model correlates with them well above what N independent
        // pairs allow (measured: a wrong model of another protein reaches 10-15 sigma by Fisher's
        // transform in most shells). The null is therefore made empirically, on the same data and the
        // same model: the data at h against the model at h + d, for each of the 26 nearest lattice
        // offsets d. Everything smooth in reciprocal space - the radial falloff, the anisotropy, the
        // solvent - is the same at h and at h + d and stays in those correlations; what the model
        // knows of the structure factor at h itself does not. The shell's score is how far its
        // correlation sits above the mean of those 26, in units of their spread, never narrower than
        // Fisher's 1/sqrt(N - 3).
        struct OffsetSums {
            CorrelationCoefficient cc;
            int n = 0;
        };
        constexpr int OFFSETS = 26;
        std::vector<gemmi::Miller> offsets;
        for (int a = -1; a <= 1; a++)
            for (int b = -1; b <= 1; b++)
                for (int c = -1; c <= 1; c++)
                    if (a != 0 || b != 0 || c != 0)
                        offsets.push_back({a, b, c});
        std::unordered_map<long, double> model_i;   // |F_model|^2 / epsilon, keyed in the model's ASU
        model_i.reserve(fmodel.v.size());
        for (const auto &hv : fmodel.v)
            model_i[hkl_key(hv.hkl)] = std::norm(hv.value) / gops.epsilon_factor(hv.hkl);
        std::vector<CorrelationCoefficient> shell_cc(report_shell_d_min.size());
        std::vector<std::array<OffsetSums, OFFSETS>> shell_offset(report_shell_d_min.size());
        std::vector<int> shell_n(report_shell_d_min.size(), 0);
        // Sums for the radial mismatch: the shell's mean observed intensity against the mean
        // intensity of the already-scaled model. See ModelDataCCShell::i_over_model.
        std::vector<double> shell_sum_I(report_shell_d_min.size(), 0.0);
        std::vector<double> shell_sum_Im(report_shell_d_min.size(), 0.0);
        CorrelationCoefficient overall_cc;
        int overall_n = 0;
        for (const auto &hv : fmodel.v) {
            const auto it = obs_by_hkl.find(hkl_key(hv.hkl));
            if (it == obs_by_hkl.end() || !std::isfinite(it->second.I))
                continue;
            const size_t bin = shell_of(it->second.d);
            if (bin >= shell_cc.size())   // finer than the finest shell the merge reported
                continue;
            const double Ic = std::norm(hv.value);   // |F_model|^2
            const double eps = gops.epsilon_factor(hv.hkl);
            const double I = it->second.I / eps;
            shell_cc[bin].Add(I, Ic / eps);
            for (int o = 0; o < OFFSETS; o++) {
                const gemmi::Miller q{hv.hkl[0] + offsets[o][0], hv.hkl[1] + offsets[o][1], hv.hkl[2] + offsets[o][2]};
                const auto m = model_i.find(hkl_key(asu.to_asu(q, gops).first));
                if (m == model_i.end())
                    continue;
                shell_offset[bin][o].cc.Add(I, m->second);
                ++shell_offset[bin][o].n;
            }
            shell_sum_I[bin] += it->second.I;
            shell_sum_Im[bin] += Ic;
            ++shell_n[bin];
            overall_cc.Add(I, Ic / eps);
            ++overall_n;
        }
        // R-free by shell, on the reflections and the scaled model of r_free above
        std::vector<double> shell_free_num(report_shell_d_min.size(), 0.0), shell_free_den(report_shell_d_min.size(), 0.0);
        std::vector<int> shell_n_free(report_shell_d_min.size(), 0);
        for (const auto &hv : fmodel.v) {
            const auto it = obs_by_hkl.find(hkl_key(hv.hkl));
            if (it == obs_by_hkl.end() || !it->second.free)
                continue;
            const size_t bin = shell_of(it->second.d);
            if (bin >= shell_n_free.size())
                continue;
            shell_free_num[bin] += std::fabs(it->second.F - std::abs(hv.value));
            shell_free_den[bin] += it->second.F;
            ++shell_n_free[bin];
        }
        result.cc_model_shells.reserve(report_shell_d_min.size());
        for (size_t i = 0; i < report_shell_d_min.size(); i++) {
            const double cc = shell_cc[i].GetCC();
            std::vector<double> z_null;
            for (const OffsetSums &o : shell_offset[i]) {
                const double c = o.cc.GetCC();
                if (o.n > 3 && std::fabs(c) < 1.0)
                    z_null.push_back(std::atanh(c));
            }
            double sigma = NAN, cc_null = NAN;
            // Below four reflections there is no score to give, and a correlation of exactly +-1 has
            // no finite one.
            if (shell_n[i] > 3 && std::fabs(cc) < 1.0 && z_null.size() >= 2) {
                const auto [z_mean, z_sd] = mean_sd(z_null);
                cc_null = std::tanh(z_mean);
                sigma = (std::atanh(cc) - z_mean) / std::max(z_sd, 1.0 / std::sqrt(shell_n[i] - 3.0));
            }
            result.cc_model_shells.push_back({report_shell_d_min[i], cc, shell_n[i], sigma, cc_null,
                                              shell_sum_Im[i] > 0.0 ? shell_sum_I[i] / shell_sum_Im[i] : NAN,
                                              shell_free_den[i] > 0.0 ? shell_free_num[i] / shell_free_den[i] : NAN,
                                              shell_n_free[i]});
        }
        result.cc_model_overall = overall_cc.GetCC();
        result.cc_model_n = overall_n;
        logger.Info("Model validation: CC(model,data) overall {:.3f} on {} reflections; "
                    "outermost shell {:.2f} A: {:.3f} on {} ({:+.1f} sigma)",
                    result.cc_model_overall, result.cc_model_n,
                    result.cc_model_shells.back().d_min, result.cc_model_shells.back().cc,
                    result.cc_model_shells.back().n, result.cc_model_shells.back().sigma);

        // --- the same R with the radial profile taken out, and how much of it there was ---
        // R above is what the maps are made of and is read WITHIN a run; this is the one to read
        // BETWEEN two. The scale the maps use can only bend as k*exp(-B s^2) (see the note in
        // fit_model, and the reason it stays that way), so where two reductions of one crystal differ
        // in the radial profile of their amplitudes, the part of the difference that shape cannot
        // follow lands in R - measured on this corpus, enough to move R by more than a real change in
        // the data does. Giving the scale one free factor per shell removes the radial profile and
        // only the radial profile: what is left is the agreement inside each shell, which is the
        // question "do these data fit this model better or worse than those did".
        //
        // On ALL the reflections, not the free set. Nothing here is refined - the coordinates, the B
        // factors and the occupancies are the model's own - so work and free estimate the same
        // quantity (measured: the two differ by a median 0.001 over the corpus), and the 5% split
        // therefore buys no cross-validation while costing a factor of sqrt(20) in precision. Read on
        // all of them, the number is worth about +-0.002 per set instead of +-0.010, which is the
        // difference between seeing a real change and seeing the sampling of a free set.
        //
        // Nothing is written from any of this. fmodel, the maps, the MTZ and the R-factors above are
        // untouched; it is a second reading of the fit that has already happened.
        double num = 0, den = 0, plain_num = 0, plain_den = 0;
        int n_scored = 0;
        std::vector<double> sum_oc(report_shell_d_min.size(), 0), sum_cc(report_shell_d_min.size(), 0);
        for (const auto &hv : fmodel.v) {
            const auto it = obs_by_hkl.find(hkl_key(hv.hkl));
            if (it == obs_by_hkl.end()) continue;
            const size_t bin = shell_of(it->second.d);
            if (bin >= sum_oc.size()) continue;
            sum_oc[bin] += it->second.F * std::abs(hv.value);
            sum_cc[bin] += static_cast<double>(std::abs(hv.value)) * std::abs(hv.value);
        }
        // The shell's scale by least squares on its own reflections. One parameter per shell against
        // the thousands of reflections in it, so scoring the same reflections it was fitted on lowers
        // R by far less than the difference it is there to expose.
        std::vector<double> ln_k;
        ln_k.reserve(report_shell_d_min.size());
        for (size_t i = 0; i < sum_oc.size(); i++)
            if (sum_cc[i] > 0 && sum_oc[i] > 0)
                ln_k.push_back(std::log(sum_oc[i] / sum_cc[i]));
        for (const auto &hv : fmodel.v) {
            const auto it = obs_by_hkl.find(hkl_key(hv.hkl));
            if (it == obs_by_hkl.end()) continue;
            const size_t bin = shell_of(it->second.d);
            if (bin >= sum_oc.size()) continue;
            const double Fo = it->second.F, Fc = std::abs(hv.value);
            const double k = (sum_cc[bin] > 0 && sum_oc[bin] > 0) ? sum_oc[bin] / sum_cc[bin] : 1.0;
            num += std::fabs(Fo - k * Fc);
            den += Fo;
            plain_num += std::fabs(Fo - Fc);
            plain_den += Fo;
            ++n_scored;
        }
        if (den > 0 && ln_k.size() >= 2) {
            result.r_model = plain_num / plain_den;
            result.r_model_shell_scaled = num / den;
            result.n_model = n_scored;
            result.shell_scale_bins = static_cast<int>(ln_k.size());
            const double mean_ln_k = std::accumulate(ln_k.begin(), ln_k.end(), 0.0) / ln_k.size();
            double var = 0;
            for (double v : ln_k) var += (v - mean_ln_k) * (v - mean_ln_k);
            result.radial_misfit = std::sqrt(var / ln_k.size());
            logger.Info("Model validation: R(all reflections) {:.4f}, with a per-shell scale {:.4f} "
                        "over {} shells; radial misfit {:.3f}",
                        result.r_model, result.r_model_shell_scaled, result.shell_scale_bins,
                        result.radial_misfit);
        }
        // The radial mismatch, reported on its own because nothing else in the run can see it.
        const double r_out = result.cc_model_shells.back().i_over_model;
        if (std::isfinite(r_out))
            logger.Info("Model validation: <I>/<I_model> after the model's own scale, anisotropic B and "
                        "bulk solvent runs to {:.2f} in the outermost shell ({:.2f} A) - the part of "
                        "this run's resolution dependence the model does not agree with, and the only "
                        "check on it that is not blind to a factor shared by a whole ASU group",
                        r_out, result.cc_model_shells.back().d_min);
    }

    // --- sigma_A weighting: the maps are 2mFo-DFc and mFo-DFc, not 2Fo-Fc and Fo-Fc ---
    // m and D come from a maximum-likelihood sigma_A per resolution shell, so a shell the model
    // describes badly is damped rather than carried into the map at full weight, and the difference
    // map is correspondingly less biased towards the model that made its phases.
    //
    // m and D are estimated on THIS dataset, so two datasets of one crystal form get slightly
    // different weights, and to that extent their maps are no longer scaled identically - the same
    // property the scaling above deliberately protects. It is kept anyway: the difference between two
    // datasets' sigma_A curves is the difference in how well the model explains each of them, which is
    // real and is what a screening campaign is looking for, and a PanDDA-style analysis consumes
    // 2mFo-DFc maps and normalizes each dataset's map against the ensemble before comparing them. The
    // per-reflection FOM is written to the MTZ so the weighting can be undone.
    // Following Read (1986) Acta Cryst. A42, 140-149
    struct MapTerm { gemmi::Miller hkl; double fo, fc, phi; bool free, centric; };
    std::vector<MapTerm> terms;
    std::vector<SigmaAReflection> sa_input;
    for (const auto &hv : fmodel.v) {
        const auto it = obs_by_hkl.find(hkl_key(hv.hkl));
        if (it == obs_by_hkl.end()) continue;
        const double Fo = it->second.F;
        const double Fc = std::abs(hv.value);
        const bool centric = gops.is_reflection_centric(hv.hkl);
        terms.push_back({hv.hkl, Fo, Fc, std::arg(hv.value), it->second.free, centric});
        sa_input.push_back({Fo, Fc, ucell.calculate_1_d2(hv.hkl), gops.epsilon_factor(hv.hkl),
                            centric, it->second.free});
    }
    const SigmaAResult sigma_a = EstimateSigmaA(sa_input, ucell);
    result.mean_fom = sigma_a.mean_fom;
    result.sigma_a_shells = sigma_a.shells;

    gemmi::AsuData<std::complex<float>> map2fofc;
    map2fofc.unit_cell_ = ucell; map2fofc.spacegroup_ = sg;
    std::vector<float> fwt(terms.size()), delfwt(terms.size());
    for (size_t i = 0; i < terms.size(); i++) {
        const double m = sigma_a.weight[i].m, D = sigma_a.weight[i].d;
        // A centric reflection's phase is either exactly right or 180 degrees wrong, never in
        // between, so its bias-free coefficient is mFo and not 2mFo - DFc.
        fwt[i] = static_cast<float>(terms[i].centric ? m * terms[i].fo
                                                     : 2 * m * terms[i].fo - D * terms[i].fc);
        delfwt[i] = static_cast<float>(m * terms[i].fo - D * terms[i].fc);
        const std::complex<float> ph = std::polar(1.0f, static_cast<float>(terms[i].phi));
        map2fofc.v.push_back({terms[i].hkl, fwt[i] * ph});
    }

    // A validation started before the one it follows had decided makes no maps until that one has,
    // and none at all where it decided otherwise.
    if (schedule.maps_gate.valid() && !schedule.maps_gate.get()) {
        result.failure_reason = "superseded before its maps were made";
        return result;
    }
    // Where the validation in the model's setting, started beside this one, is going to be kept, its
    // maps and map coefficients are on the axes the files are written on, and this one's would be
    // thrown away unread: they are not made at all.
    const bool maps_superseded = schedule.maps_superseded && schedule.maps_superseded(result);
    std::shared_ptr<ModelMaps> maps;
    // The anomalous difference map's coefficients, where the merge kept the Bijvoet split: for the maps file too.
    gemmi::AsuData<std::complex<float>> mapanom;

    if (!maps_superseded) {
        maps = std::make_shared<ModelMaps>();
        // --- make the maps and score the 2mFo-DFc map at atom centres (a real map peaks there) ---
        // This map and the anomalous map share nothing but what they read, so the anomalous one is made
        // on a thread of its own beside this one. Nothing here reads the difference map: its coefficients
        // go to the file, the map is not made.

        // --- anomalous difference map, where the merge kept the Bijvoet split ---
        // Coefficients F(+) - F(-) carried on the model phase turned back by 90 degrees. Its peaks sit on
        // the anomalous scatterers, so reading the map at each of the model's own atoms names them,
        // rather than leaving a list of coordinates for someone to look up.
        // Following ANODE, Thorn & Sheldrick (2011) J. Appl. Cryst. 44, 1285-1287
        std::future<void> anomalous_map = std::async(std::launch::async, [&] {
            mapanom = anomalous_coefficients(merged, data_space_group != nullptr ? data_space_group : sg,
                                           result.indexing_op, fmodel);
            result.anomalous_pairs = static_cast<int>(mapanom.v.size());
            if (!mapanom.v.empty()) {
                gemmi::Grid<float> grid = map_from_coefficients(mapanom, sf_gpu);
                read_anomalous_map(grid, map_rms(grid), st, result);
            }
        });

        gemmi::Grid<float> grid2fofc = map_from_coefficients(map2fofc, sf_gpu);
        const double rms2 = map_rms(grid2fofc);
        {
            double s = 0; int n = 0;
            for (gemmi::Model &m : st.models)
                for (gemmi::Chain &ch : m.chains)
                    for (gemmi::Residue &r : ch.residues)
                        for (gemmi::Atom &a : r.atoms) { s += grid2fofc.interpolate_value(a.pos, MAP_INTERPOLATION_ORDER); ++n; }
            result.mean_atom_density_sigma = (n > 0 && rms2 > 0) ? (s / n) / rms2 : 0;
        }
        anomalous_map.get();
    }

    // --- the enantiomorph, now that there is something to decide it on ---
    // Two things have to hold before the model's hand is written on these data. The model has to
    // describe them at all - the label is an assertion about the crystal, and a model that fits no
    // better than its own random placements is in no position to make one. And the anomalous map, the
    // only measurement here that is sensitive to the hand at all, must not contradict it: R-free
    // cannot (measured, inverting the model through the origin moves R-work by less than 1e-4, because
    // |F(h)| of the inverted structure is |F(-h)| = |F(h)| on Friedel-averaged data), so where the
    // anomalous differences do say something they say it alone, and they get a veto.
    // The veto is the hand's: a pair such as I23 and I2(1)3 is one hand, told apart by the screws in the
    // model's structure factors, which the fit has already weighed.
    result.adopted_model_enantiomorph = result.model_enantiomorph_candidate && result.model_fits
                                        && !(sg->is_enantiomorphic() && result.anomalous_hands_disagree);
    if (result.model_enantiomorph_candidate && !result.adopted_model_enantiomorph)
        logger.Warning("Model validation: the model asserts its group {} against the data's {}, "
                       "and that assertion is NOT taken up: {}. The reflections are written in the "
                       "group they were merged in",
                       sg->hm, data_space_group != nullptr ? data_space_group->hm : "?",
                       result.anomalous_hands_disagree
                           ? "the anomalous density at the model's atoms is inverted"
                           : "the model does not fit these data");

    if (!maps_superseded) {
        // --- the map coefficients, so the maps can be re-opened / rebuilt in Coot etc. ---
        MtzTable &mtz = maps->coefficients;
        // The group the REFLECTIONS end up in, which is the model's only where its hand was adopted -
        // AdoptModelFrame decides this the same way a few lines below. An enantiomorphic pair indexes
        // identically, so the coefficients are the same numbers either way and only the label moves;
        // but the two groups have different screw translations, so a reader that expands symmetry out
        // of this file works in the wrong one if the label disagrees with the .mtz beside it.
        mtz.space_group_name = result.adopted_model_enantiomorph
                               ? sg->xhm()
                               // No data group means the caller merged in P1, and P1 is what the
                               // reflection files beside this one carry - not the model's group.
                               : (data_space_group != nullptr ? data_space_group->xhm()
                                                              : gemmi::find_spacegroup_by_number(1)->xhm());
        mtz.unit_cell = UnitCell{static_cast<float>(ucell.a), static_cast<float>(ucell.b),
                                 static_cast<float>(ucell.c), static_cast<float>(ucell.alpha),
                                 static_cast<float>(ucell.beta), static_cast<float>(ucell.gamma)};
        mtz.datasets = {{"HKL_base", "HKL_base", "HKL_base", 0.0f},
                        {"model_validation", "model_validation", "model_validation",
                         static_cast<float>(wavelength_A)}};
        // The figure of merit the coefficients carry, so the weighting can be read off - and undone -
        // from the file rather than having to be taken on trust.
        const std::pair<const char *, char> columns[] = {{"H", 'H'}, {"K", 'H'}, {"L", 'H'}, {"FP", 'F'},
                                                         {"FC", 'F'}, {"PHIC", 'P'}, {"FWT", 'F'}, {"PHWT", 'P'},
                                                         {"FWT_no_fill", 'F'}, {"PHWT_no_fill", 'P'},
                                                         {"DELFWT", 'F'}, {"PHDELWT", 'P'}, {"FOM", 'W'},
                                                         {"FREE", 'I'}};
        for (const auto &[label, type] : columns)
            mtz.columns.push_back({label, type, type == 'H' ? 0 : 1, {}});
        // The anomalous difference map's coefficients, sigma-weighted as the map is read (ANOM/PHANOM, as phenix.maps
        // names them), on the reflections that have a Bijvoet pair; missing (NaN) on the others.
        std::unordered_map<long, std::complex<float>> anom_by_hkl;
        for (const auto &hv : mapanom.v)
            anom_by_hkl[hkl_key(hv.hkl)] = hv.value;
        // The coefficients in the file have the overall anisotropy of the scale divided out, as phenix.refine's
        // are: left in, it stretches every atom along the data's weak direction. The map read above keeps the
        // observed scale.
        const gemmi::SMat33<double> b_aniso = AnisotropicPart(best.b_star, ucell);
        for (size_t i = 0; i < terms.size(); i++) {
            const double k_aniso = std::exp(-0.25 * b_aniso.r_u_r(terms[i].hkl));
            const double fwt_file = fwt[i] / k_aniso, delfwt_file = delfwt[i] / k_aniso;
            // [0, 360), the convention the MTZ 'P' columns carried before sigma_A weighting: std::arg
            // returns (-180, 180] and a P column is not supposed to - nor 360 itself, which the rounding to float
            // can give.
            const double deg = terms[i].phi * 180.0 / PI;
            const auto wrap = [](double d) {
                const auto f = static_cast<float>(d - 360.0 * std::floor(d / 360.0));
                return f < 360.0f ? f : 0.0f;
            };
            const float phi_deg = wrap(deg);
            // A negative coefficient is written as its magnitude on the phase turned by 180 degrees: an MTZ
            // amplitude column is non-negative by convention, and not every reader accepts otherwise.
            const float phwt = wrap(fwt_file < 0 ? deg + 180.0 : deg);
            const float phdelwt = wrap(delfwt_file < 0 ? deg + 180.0 : deg);
            const float row[] = {static_cast<float>(terms[i].hkl[0]), static_cast<float>(terms[i].hkl[1]),
                                 static_cast<float>(terms[i].hkl[2]),
                                 static_cast<float>(terms[i].fo), static_cast<float>(terms[i].fc),
                                 phi_deg,
                                 static_cast<float>(std::abs(fwt_file)), phwt,
                                 static_cast<float>(std::abs(fwt_file)), phwt,
                                 static_cast<float>(std::abs(delfwt_file)), phdelwt,
                                 static_cast<float>(sigma_a.weight[i].m),
                                 terms[i].free ? 0.0f : 1.0f};
            for (size_t c = 0; c < mtz.columns.size(); c++)
                mtz.columns[c].values.push_back(row[c]);
        }
        if (!anom_by_hkl.empty()) {
            MtzTable::Column anom{"ANOM", 'F', 1, {}}, phanom{"PHANOM", 'P', 1, {}};
            for (const auto &t : terms) {
                const auto it = anom_by_hkl.find(hkl_key(t.hkl));
                const float nan = std::numeric_limits<float>::quiet_NaN();
                const double phi = it == anom_by_hkl.end() ? 0.0 : std::arg(it->second) * 180.0 / PI;
                anom.values.push_back(it == anom_by_hkl.end() ? nan : std::abs(it->second));
                phanom.values.push_back(it == anom_by_hkl.end() ? nan : static_cast<float>(phi < 0 ? phi + 360.0 : phi));
            }
            mtz.columns.push_back(std::move(anom));
            mtz.columns.push_back(std::move(phanom));
        }
        // FWT/PHWT filled, after the observed rows, at the reflections of the data's resolution range the data do
        // not have, with D Fc - the reflection's expected value given the model - as the phenix.maps
        // documentation describes its filled map ("missing Fobs filled with DFcalc"), D that of the observed reflection nearest in resolution;
        // FWT_no_fill/PHWT_no_fill, the difference map and every other column missing there.
        std::vector<std::pair<double, double>> d_by_s;   // (1/d^2, D) of the observed reflections, by resolution
        for (size_t i = 0; i < terms.size(); i++)
            d_by_s.emplace_back(sa_input[i].inv_d2, sigma_a.weight[i].d);
        std::sort(d_by_s.begin(), d_by_s.end());
        const float nan = std::numeric_limits<float>::quiet_NaN();
        for (const auto &hv : fmodel.v) {
            const double s = ucell.calculate_1_d2(hv.hkl);
            if (d_by_s.empty() || s < d_by_s.front().first || s > d_by_s.back().first
                || obs_by_hkl.count(hkl_key(hv.hkl)) > 0)
                continue;
            auto it = std::lower_bound(d_by_s.begin(), d_by_s.end(), std::make_pair(s, -1.0));
            if (it == d_by_s.end() || (it != d_by_s.begin() && s - std::prev(it)->first < it->first - s))
                --it;
            const double k_aniso = std::exp(-0.25 * b_aniso.r_u_r(hv.hkl));
            double deg = std::arg(hv.value) * 180.0 / PI;
            deg -= 360.0 * std::floor(deg / 360.0);
            const auto phi_deg = static_cast<float>(deg) < 360.0f ? static_cast<float>(deg) : 0.0f;
            const float row[] = {static_cast<float>(hv.hkl[0]), static_cast<float>(hv.hkl[1]),
                                 static_cast<float>(hv.hkl[2]), nan, std::abs(hv.value), phi_deg,
                                 static_cast<float>(it->second * std::abs(hv.value) / k_aniso), phi_deg};
            for (size_t c = 0; c < mtz.columns.size(); c++)
                mtz.columns[c].values.push_back(c < std::size(row) ? row[c] : nan);
        }
    }

    result.ok = true;
    result.maps = std::move(maps);
    // The placed coordinates, for the caller to write out beside the maps once the frame is settled, with the model's
    // TLS groups moved as its chains were.
    PlaceTlsGroups(placed != nullptr ? *placed : model.structure, st);
    result.placed_model = std::make_shared<gemmi::Structure>(st);
    logger.Info("Model validation: R-work={:.4f} ({} refl)  R-free={:.4f} ({} refl)  "
                "[overall + anisotropic B + bulk solvent, fitted on the working set only]",
                result.r_work, result.n_work, result.r_free, result.n_free);
    logger.Info("Model validation: bulk solvent k_sol={:.3f} b_sol={:.1f}, k_overall={:.3f}",
                result.k_sol, result.b_sol, result.k_overall);
    if (!maps_superseded)
        logger.Info("Model validation: mean 2mFo-DFc density at atom centres = {:.2f} sigma", result.mean_atom_density_sigma);
    logger.Info("Model validation: sigma_A weighting over {} resolution shell(s) (estimated on the {} "
                "free reflections): sigma_A {:.2f} at low resolution, {:.2f} at high, mean FOM {:.3f}",
                sigma_a.shells, sigma_a.free_reflections, sigma_a.sigma_a_lowest_shell,
                sigma_a.sigma_a_highest_shell, sigma_a.mean_fom);
    if (!result.anomalous_sites.empty()) {
        std::string sites;
        for (const auto &s : result.anomalous_sites)
            sites += fmt::format("{}{} {:.1f}", sites.empty() ? "" : ", ", s.label, s.sigma);
        logger.Info("Model validation: sigma-weighted anomalous difference map from {} Bijvoet pairs; strongest "
                    "density at the model's atoms (sigma): {}", result.anomalous_pairs, sites);
    }
    for (const auto &p : result.anomalous_unexplained)
        logger.Info("Model validation: anomalous peak {:.1f} sigma at {:.2f} {:.2f} {:.2f} where the model has no "
                    "anomalous scatterer ({:.2f} A from {})", p.sigma, p.pos.x, p.pos.y, p.pos.z,
                    p.nearest_atom_distance, p.nearest_atom);
    if (result.anomalous_hands_disagree)
        logger.Warning("Model validation: the anomalous density at the model's atoms is inverted "
                       "({} reads {:.1f} sigma, deeper than the highest peak): the data and the model "
                       "are in opposite hands. The reflections have NOT been reindexed to make them "
                       "agree - either the model is the wrong enantiomorph for this crystal, or the "
                       "data were indexed in the wrong hand, and reindexing would hide which",
                       result.anomalous_deepest_site, result.anomalous_deepest_sigma);
    if (maps_superseded)
        logger.Info("Model validation: no maps made here - the validation in the model's setting makes them");
    if (result.fit_tested && !result.model_fits)
        logger.Info("Model validation: the model was rejected, so nothing downstream moved - the "
                    "reflection files are byte for byte the ones a run with no model would have "
                    "written. The R-factors and the maps above still describe this model against "
                    "these data, and are the negative result rather than a failure");
    return result;
}

}  // namespace
