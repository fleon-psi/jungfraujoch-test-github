// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ModelSetting.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <future>
#include <utility>

#include <gemmi/assembly.hpp>   // expand_ncs
#include <gemmi/modify.hpp>     // transform_pos_and_adp
#include <gemmi/it92.hpp>       // IT92 x-ray form factors
#include <gemmi/dencalc.hpp>    // DensityCalculator
#include <gemmi/scaling.hpp>    // Scaling

#include "../../common/HostMemory.h"
#include "../../common/Logger.h"
#include "../scale_merge/ReindexAmbiguity.h"   // ReindexReflections
#include "../scale_merge/CrystalSetting.h"     // CellMappingOperators
#include "ModelFFT.h"
#include "ModelGrid.h"   // PutModelDensityOnGrid
#include "MolecularReplacement.h"   // SameRotationGroups
#include "RigidBodyRefine.h"   // ModelPositions

gemmi::Mat33 CartesianRotation(const gemmi::Op &op, const gemmi::UnitCell &cell) {
    gemmi::Mat33 f;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            f.a[i][j] = static_cast<double>(op.rot[i][j]) / gemmi::Op::DEN;
    return cell.orth.mat.multiply(f).multiply(cell.frac.mat);
}

void RefractionalizeInto(gemmi::Structure &st, const gemmi::UnitCell &target) {
    const gemmi::UnitCell from = st.cell;
    for (gemmi::Model &m : st.models)
        for (gemmi::Chain &ch : m.chains)
            for (gemmi::Residue &r : ch.residues)
                for (gemmi::Atom &a : r.atoms)
                    a.pos = target.orthogonalize(from.fractionalize(a.pos));
    st.cell = target;
}

namespace {

using Table = gemmi::IT92<float>;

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
    images = {CartesianRotation(moved_ops[0], data_cell)};
    for (size_t i = 1; i < model_ops.size(); i++) {
        const bool made = std::any_of(cosets.begin(), cosets.end(), [&](const gemmi::Op &k) {
            return std::any_of(kept.sym_ops.begin(), kept.sym_ops.end(),
                               [&](const gemmi::Op &d) { return d.combine(k).rot == moved_ops[i].rot; });
        });
        if (made)
            continue;
        cosets.push_back(moved_ops[i]);
        images.push_back(CartesianRotation(moved_ops[i], data_cell));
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
                          gemmi::Transform{CartesianRotation(model_ops[i], st.cell), st.cell.orth.mat.multiply(nearest)}});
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

// What frame_probe_r() holds on the host while it scores, against the host's worker pool (HostWorkerPool).
size_t frame_probe_bytes(const gemmi::UnitCell &data_cell, const gemmi::SpaceGroup *sg, double d_min) {
    return MODEL_FACTORS_BYTES_PER_GRID_POINT * ModelGridPoints(data_cell, sg, std::max(d_min, FRAME_PROBE_D_MIN));
}

// Another lattice, where no change of basis of CellMappingOperators (`mapping`) carries the model's cell onto the
// data's AND the two primitive cells differ in volume by more than CellsCorrespond lets three lengths
// differ. The second condition keeps a description of the same lattice that the unimodular set does not
// reach - a centred cell against its primitive one (a C-centred orthorhombic cell and the primitive
// monoclinic one of its twin-subgroup), the hexagonal and rhombohedral settings - on the path it took.
// Returns why the model's cell is not this lattice's; empty where it is.
std::string cell_mismatch(const gemmi::UnitCell &model_cell, const gemmi::SpaceGroup &sg,
                          const gemmi::UnitCell &data_cell, const gemmi::SpaceGroup *data_space_group,
                          const std::vector<gemmi::Op> &mapping) {
    const auto primitive_volume = [](const gemmi::UnitCell &c, const gemmi::SpaceGroup *g) {
        return c.volume / static_cast<double>(g != nullptr ? g->operations().cen_ops.size() : 1);
    };
    const double volume_ratio = primitive_volume(model_cell, &sg) / primitive_volume(data_cell, data_space_group);
    constexpr double SAME_VOLUME = 1.05 * 1.05 * 1.05;   // CellsCorrespond's 5% in each length
    if (!mapping.empty() || !(volume_ratio > SAME_VOLUME || volume_ratio < 1.0 / SAME_VOLUME))
        return "";
    const auto cell_text = [](const gemmi::UnitCell &c) {
        return fmt::format("{:.2f} {:.2f} {:.2f} {:.1f} {:.1f} {:.1f}", c.a, c.b, c.c, c.alpha, c.beta, c.gamma);
    };
    return fmt::format("the model's cell {} ({}) is not this lattice's {} (primitive volume ratio {:.2f}): no change "
                       "of basis carries one onto the other", cell_text(model_cell), sg.xhm(), cell_text(data_cell),
                       volume_ratio);
}

// Every way the model's lattice can be laid onto the data's axes, those apart by a rotation of the model's own
// group once.
std::vector<gemmi::Op> distinct_layings(const gemmi::UnitCell &model_cell, const gemmi::SpaceGroup &sg,
                                        const gemmi::UnitCell &data_cell, const gemmi::SpaceGroup &merged_sg) {
    const gemmi::GroupOps model_gops = sg.operations();
    std::vector<gemmi::Op> layings;
    for (const gemmi::Op &op : LatticeMappingOperators(model_cell, sg, data_cell, merged_sg))
        if (std::none_of(layings.begin(), layings.end(),
                         [&](const gemmi::Op &kept) { return same_frame(kept, op, model_gops); }))
            layings.push_back(op);
    return layings;
}

// Data in a lower group, on axes the model's own group has no setting on: the model is expanded into the
// data's group there (expand_into_data_group). Each of `layings` is scored, and the alternative indexings are
// among them: the model is moved to the data's, and the data are not relabelled. The written files stay as they
// were merged - there is no setting of the model's to take them to. Returns false, the model untouched, where it
// can be expanded by none of them. `images`: those of the laying taken.
bool expand_by_best_laying(gemmi::Structure &st, const gemmi::SpaceGroup *&sg, const std::vector<gemmi::Op> &layings,
                           const std::vector<MergedReflection> &merged, const gemmi::UnitCell &data_cell,
                           const gemmi::SpaceGroup &merged_sg, double d_min, size_t nthreads, Logger &logger,
                           std::vector<gemmi::Mat33> &images) {
    double best_r = INFINITY;
    gemmi::Structure best_st;
    const gemmi::SpaceGroup *best_sg = nullptr;
    std::vector<gemmi::Mat33> trial_images;
    for (const gemmi::Op &op : layings) {
        gemmi::Structure trial = st;
        const gemmi::SpaceGroup *trial_sg = sg;
        if (!expand_into_data_group(trial, trial_sg, op, data_cell, merged_sg, trial_images))
            continue;
        trial.setup_cell_images();
        const HostWorkerPool::Reservation reserved(HostWorkerPool::Instance(),
                                                   frame_probe_bytes(data_cell, trial_sg, d_min));
        const double r = frame_probe_r(trial, trial_sg, {&merged}, d_min, nthreads);
        logger.Info("Model validation:   {:<12} -> {:<12} R {:.4f} on the coarse shell", op.triplet(),
                    trial_sg->xhm(), r);
        if (r < best_r) {
            best_r = r;
            best_st = std::move(trial);
            best_sg = trial_sg;
            images = trial_images;
        }
    }
    if (best_sg == nullptr)
        return false;
    logger.Info("Model validation: the data were merged in {} on a cell the model's {} has no setting "
                "on; the model is put there as {} atoms in {}, from {}", merged_sg.xhm(), sg->xhm(),
                gemmi::count_atom_sites(best_st.models[0]), best_sg->xhm(),
                gemmi::count_atom_sites(st.models[0]));
    st = std::move(best_st);
    sg = best_sg;
    return true;
}

// One description of the lattice the model may be put in.
struct CandidateFrame {
    gemmi::Op op;                            // the change of basis to it, with its origin shift once scored
    const gemmi::SpaceGroup *sg = nullptr;   // the model's group in it; null where it is not a basis we can take
    double r = 0.0;                          // R on the coarse shell, the lowest over the labellings of the data
};

// The changes of basis worth scoring: the identity first, then those of `mapping` that are no rotation of the
// model's own group away from one already there, nor from one of `laws`, the alternative indexings that are left
// to a relabelling of the data.
std::vector<CandidateFrame> candidate_frames(const std::vector<gemmi::Op> &mapping, const std::vector<gemmi::Op> &laws,
                                             const gemmi::GroupOps &model_gops) {
    std::vector<CandidateFrame> frames;
    frames.push_back({gemmi::Op::identity()});
    for (const gemmi::Op &op : mapping) {
        bool seen = false;
        for (const CandidateFrame &kept : frames)
            seen = seen || same_frame(kept.op, op, model_gops);
        for (const gemmi::Op &law : laws)
            seen = seen || same_frame(law, op, model_gops);
        if (!seen)
            frames.push_back({op});
    }
    return frames;
}

// The candidates are scored at the same time, each on its own copy of the model, so the ranking and its
// tie-break, read in their own order afterwards, are those of one after another.
// On threads of their own, not on ParallelFor's pool, so that each one's gridding spreads over
// the pool (a parallel pass reached from a pool worker runs inline, ParallelFor.h).
// Each is scored against the data as merged and in each of `laws`: the alternative indexings are only probed
// further down, so a frame scored against the data in the wrong one reads as random
// as every other and the ranking is noise. Measured on a pseudo-orthorhombic P2
// crystal: every frame read R 0.77-0.81 in the merged indexing, and the frame chosen
// on that noise swapped two axes the model shares with the data.
void score_frames(std::vector<CandidateFrame> &frames, const gemmi::Structure &st, const gemmi::SpaceGroup *sg,
                  const std::vector<MergedReflection> &merged, const std::vector<gemmi::Op> &laws,
                  const gemmi::UnitCell &data_cell, double d_min, size_t nthreads) {
    std::vector<std::vector<MergedReflection>> relabelled;
    for (const gemmi::Op &law : laws)
        relabelled.push_back(ReindexReflections(merged, law));
    std::vector<const std::vector<MergedReflection> *> labellings{&merged};
    for (const auto &v : relabelled)
        labellings.push_back(&v);
    // Each holds its grids against the host's worker pool (HostWorkerPool) while it scores: as many
    // run at once as fit beside what the run holds, and each scores the same either way.
    const auto score = [&](size_t i) {
        gemmi::Structure trial = st;
        const gemmi::SpaceGroup *trial_sg = sg;
        if (i > 0 && !change_model_basis(trial, trial_sg, frames[i].op))
            return;   // no origin shift names the transformed group; not a basis we can take
        const HostWorkerPool::Reservation reserved(HostWorkerPool::Instance(),
                                                   frame_probe_bytes(data_cell, trial_sg, d_min));
        RefractionalizeInto(trial, data_cell);
        trial.setup_cell_images();
        frames[i].r = frame_probe_r(trial, trial_sg, labellings, d_min, nthreads);
        frames[i].sg = trial_sg;
    };
    std::vector<std::future<void>> scored;
    for (size_t i = 0; i < frames.size(); i++)
        scored.push_back(std::async(std::launch::async, score, i));
    for (std::future<void> &f : scored)
        f.get();
}

// Put the model through the change of basis of `mapping` that fits the data best on the coarse shell, or leave it
// where it is.
void take_best_frame(gemmi::Structure &st, const gemmi::SpaceGroup *&sg, const std::vector<gemmi::Op> &mapping,
                     const std::vector<MergedReflection> &merged, const std::vector<gemmi::Op> &laws,
                     const gemmi::UnitCell &data_cell, double d_min, size_t nthreads, Logger &logger,
                     ModelSetting &setting) {
    std::vector<CandidateFrame> frames = candidate_frames(mapping, laws, sg->operations());
    if (frames.size() == 1)
        return;
    logger.Info("Model validation: the model's cell {:.2f} {:.2f} {:.2f} {:.1f} {:.1f} {:.1f} ({}) "
                "is not how the data describe this lattice; scoring {} change(s) of basis",
                st.cell.a, st.cell.b, st.cell.c, st.cell.alpha, st.cell.beta, st.cell.gamma,
                sg->xhm(), frames.size() - 1);
    score_frames(frames, st, sg, merged, laws, data_cell, d_min, nthreads);
    size_t best = 0;
    for (size_t i = 0; i < frames.size(); i++) {
        if (frames[i].sg == nullptr)
            continue;
        logger.Info("Model validation:   {:<12} -> {:<12} R {:.4f} on the coarse shell",
                    frames[i].op.triplet(), frames[i].sg->xhm(), frames[i].r);
        if (frames[i].r < frames[best].r)
            best = i;
    }
    const std::string as_read = sg->xhm();
    if (best > 0 && change_model_basis(st, sg, frames[best].op)) {
        setting.setting_as_read = as_read;
        setting.change_of_basis_op = frames[best].op;
        logger.Info("Model validation: model put through {} into {} - the data's own "
                    "description of the same lattice", frames[best].op.triplet(), sg->xhm());
    }
}

}  // namespace

ModelSetting PutModelInDataSetting(gemmi::Structure &st, const gemmi::SpaceGroup *&sg,
                                   const std::vector<MergedReflection> &merged, const gemmi::UnitCell &data_cell,
                                   const gemmi::SpaceGroup *data_space_group,
                                   const std::vector<gemmi::Op> &reindex_ops, double d_min, size_t nthreads,
                                   Logger &logger) {
    ModelSetting setting;
    const std::vector<gemmi::Op> mapping = CellMappingOperators(st.cell, data_cell);
    setting.cell_mismatch = cell_mismatch(st.cell, *sg, data_cell, data_space_group, mapping);
    if (!setting.cell_mismatch.empty())
        return setting;

    const gemmi::SpaceGroup &merged_sg =
        data_space_group != nullptr ? *data_space_group : *gemmi::find_spacegroup_by_number(1);
    const gemmi::GroupOps merged_gops = merged_sg.operations();
    if (std::none_of(mapping.begin(), mapping.end(),
                     [&](const gemmi::Op &op) { return basis_holds_data_group(sg, op, merged_gops); })) {
        const std::string as_read = sg->xhm();
        const std::vector<gemmi::Op> layings = distinct_layings(st.cell, *sg, data_cell, merged_sg);
        if (expand_by_best_laying(st, sg, layings, merged, data_cell, merged_sg, d_min, nthreads, logger,
                                  setting.images)) {
            setting.expanded = true;
            setting.setting_as_read = as_read;
            return setting;
        }
        if (mapping.empty() && !layings.empty()) {
            // Carried into the data's cell as it is, the model is scored with operators that are no symmetry of
            // these axes, so that even the crystal's own would read as no fit: the R-factors and the maps are
            // made as ever, and no verdict is taken on them.
            setting.fit_not_tested_reason = fmt::format(
                    "the data were merged in {}, which is not a subgroup of the model's {} on their common "
                    "lattice, and the two describe it by different cells", merged_sg.xhm(), as_read);
            return setting;
        }
    }

    const bool same_point_group =
        data_space_group != nullptr && same_rotations(data_space_group->operations(), sg->operations());
    take_best_frame(st, sg, mapping, merged, same_point_group ? reindex_ops : std::vector<gemmi::Op>{}, data_cell,
                    d_min, nthreads, logger, setting);
    return setting;
}
