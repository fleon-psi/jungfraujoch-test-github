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
#include <tuple>
#include <utility>
#include <vector>
#include <limits>
#include <unordered_map>

#include <gemmi/assembly.hpp>   // expand_ncs
#include <gemmi/blob.hpp>       // find_blobs_by_flood_fill (the anomalous peaks)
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
#include "ModelFFT.h"
#include "ModelGrid.h"   // PutModelDensityOnGrid, PutMaskOnGrid
#include "ModelSetting.h"   // PutModelInDataSetting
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

#ifdef JFJOCH_USE_CUDA
// `f()`, where a CUDA failure in it is the device's and ends the whole validation (ValidateAgainstModel).
template <class F>
auto on_gpu(F f) {
    try {
        return f();
    } catch (const JFJochException &e) {
        throw RigidBodyGPUFailure(e.what());
    }
}
#endif

// FFT ASU map coefficients into a real-space map, on `gpu` where the validation has one.
gemmi::Grid<float> map_from_coefficients(gemmi::AsuData<std::complex<float>> &coef, ModelStructureFactorsGPU *gpu) {
#ifdef JFJOCH_USE_CUDA
    if (gpu != nullptr)
        return on_gpu([&] { return gpu->Map(coef); });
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

// The anomalous difference map of `fmodel`'s phases, sigma-weighted, read at the atoms of `st` into `result`.
// Returns its coefficients; none, and nothing read, where the merge kept no Bijvoet split.
gemmi::AsuData<std::complex<float>> score_anomalous_map(const std::vector<MergedReflection> &merged,
                                                        const gemmi::SpaceGroup *data_sg,
                                                        const gemmi::Op &indexing_op,
                                                        const gemmi::AsuData<std::complex<float>> &fmodel,
                                                        ModelStructureFactorsGPU *gpu, gemmi::Structure &st,
                                                        ModelValidationResult &result) {
    gemmi::AsuData<std::complex<float>> mapanom = anomalous_coefficients(merged, data_sg, indexing_op, fmodel);
    result.anomalous_pairs = static_cast<int>(mapanom.v.size());
    if (!mapanom.v.empty()) {
        const gemmi::Grid<float> grid = map_from_coefficients(mapanom, gpu);
        read_anomalous_map(grid, map_rms(grid), st, result);
    }
    return mapanom;
}

#ifdef JFJOCH_USE_CUDA
// An engine for the model's structure factors to d_min (and the maps) on `device`, nothing reserved yet;
// null, logged, where the cell is too small for the GPU's gridding.
std::unique_ptr<ModelStructureFactorsGPU> StructureFactorsEngine(int device, const gemmi::Model &model,
                                                                 const gemmi::UnitCell &cell,
                                                                 const gemmi::SpaceGroup &sg, double d_min,
                                                                 Logger &logger) {
    std::unique_ptr<ModelStructureFactorsGPU> sf =
        on_gpu([&] { return std::make_unique<ModelStructureFactorsGPU>(device, model, cell, sg, d_min); });
    if (!sf->Supported()) {
        logger.Info("Model validation: structure factors to {:.2f} A on the CPU - the cell is too small for the "
                    "GPU's gridding", d_min);
        return nullptr;
    }
    return sf;
}

void Reserve(ModelStructureFactorsGPU &sf) {
    on_gpu([&] { sf.Reserve(); });
}

// The validation's scale fits can use this many engines at once.
constexpr size_t SCALE_GPU_ENGINES = 4;

#endif

std::string GBytes(size_t bytes) {
    return fmt::format("{:.2f} GB", bytes / 1e9);
}

// The resolution of the finest reflection; 0 where none carries one.
double finest_resolution(const std::vector<MergedReflection> &merged) {
    double d_min = 0.0;
    for (const MergedReflection &r : merged)
        if (r.d > 0 && (d_min == 0.0 || r.d < d_min))
            d_min = r.d;
    return d_min;
}

// The grids a model's structure factors are made on, on the CPU: its density, for F_calc, and its bulk-solvent
// mask, for F_mask. Both are gemmi's gridding spread over the threads (ModelGrid.h), the same grids bit for bit at
// any thread count. The mask is on the density's grid, and shares its symmetry's orbits, but where that
// grid is too coarse for the mask's shrink (SolventMaskGrid).
// Refmac radii give a slightly lower R than the Cctbx set on our test cases, at no cost.
struct ModelFactorGrids {
    gemmi::DensityCalculator<Table, float> dc;
    gemmi::Grid<float> mask;
    std::vector<size_t> density_leaders, mask_leaders;   // OrbitLeaders()

    ModelFactorGrids(const gemmi::Structure &st, double d_min, size_t nthreads) {
        dc.d_min = d_min;
        dc.rate = 1.5;
        dc.set_grid_cell_and_spacegroup(st);
        dc.set_refmac_compatible_blur(st.models[0]);
        mask = SolventMaskGrid(dc.grid.unit_cell, *dc.grid.spacegroup, d_min, dc.requested_grid_spacing());
        mask.data.resize(mask.point_count());
        gemmi::Grid<float> sized;
        sized.unit_cell = dc.grid.unit_cell;
        sized.spacegroup = dc.grid.spacegroup;
        sized.set_size_from_spacing(dc.requested_grid_spacing(), gemmi::GridSizeRounding::Up);
        const bool same = sized.nu == mask.nu && sized.nv == mask.nv && sized.nw == mask.nw;
        mask_leaders = OrbitLeaders(mask, nthreads);
        density_leaders = same ? mask_leaders : OrbitLeaders(sized, nthreads);
    }
    gemmi::AsuData<std::complex<float>> Fcalc(const gemmi::Model &model, size_t nthreads) {
        PutModelDensityOnGrid(dc, model, density_leaders, nthreads);
        return MapToFPhi(dc.grid).prepare_asu_data(dc.d_min, dc.blur, false, false, false);
    }
    gemmi::AsuData<std::complex<float>> Fmask(const gemmi::Model &model, size_t nthreads) {
        PutMaskOnGrid(mask, model, mask_leaders, nthreads);
        return MapToFPhi(mask).prepare_asu_data(dc.d_min, 0);
    }
};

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

// ================================================================================================
// ValidateAgainstModel(), step by step; Validate() below puts the steps together.
// ================================================================================================

// --- the atomic model ---

// `model` - or `placed`, where it is given - read into `st` with its strict NCS expanded. Returns its space group;
// null where it cannot be validated, with the reason in `failure_reason`.
const gemmi::SpaceGroup *take_model(const RugnuxModel &model, const gemmi::Structure *placed, gemmi::Structure &st,
                                    std::string &failure_reason) {
    try {
        st = placed != nullptr ? *placed : model.structure;
        ExpandStrictNcs(st);
    } catch (const std::exception &e) {
        failure_reason = fmt::format("cannot read model {}: {}", model.name, e.what());
        return nullptr;
    }
    if (st.models.empty() || !st.cell.is_crystal()) {
        failure_reason = fmt::format("model {} has no atoms or no unit cell", model.name);
        return nullptr;
    }
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    if (!sg)
        failure_reason = fmt::format("model {} has no usable space group", model.name);
    return sg;
}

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
bool is_label_candidate(const gemmi::SpaceGroup *data_space_group, const gemmi::SpaceGroup &sg, Logger &logger) {
    if (!data_space_group || data_space_group->number == sg.number || !SameIntensities(*data_space_group, sg))
        return false;
    logger.Info("Model validation: data space group {} and the model's {} have the same absences; the "
                "model's group is a candidate for the label, pending the fit - a change of label only, "
                "since the two groups index identically",
                data_space_group->short_name(), sg.hm);
    return true;
}

// --- the model on the data's axes, in the data's cell ---

// Puts the model `st` of group `sg` there. Returns false, with the reason in `result`, where its cell is not the
// data's lattice. `placed`: it is already placed in the data's cell (molecular replacement), so on the data's axes.
// `reindex_ops`: the relabellings of the data left to probe, none where the model was moved to the data's indexing
// or cannot be put on their axes. `images`: ModelSetting's.
bool put_in_data_cell(const std::vector<MergedReflection> &merged, const gemmi::UnitCell &data_cell,
                      const gemmi::SpaceGroup *data_space_group, bool placed, double d_min, size_t nthreads,
                      Logger &logger, gemmi::Structure &st, const gemmi::SpaceGroup *&sg,
                      std::vector<gemmi::Op> &reindex_ops, std::vector<gemmi::Mat33> &images,
                      ModelValidationResult &result) {
    ModelSetting setting;
    if (data_cell.is_crystal() && !placed)
        setting = PutModelInDataSetting(st, sg, merged, data_cell, data_space_group, reindex_ops, d_min, nthreads,
                                        logger);
    if (!setting.cell_mismatch.empty()) {
        result.cell_mismatch = true;
        result.failure_reason = setting.cell_mismatch;
        logger.Warning("Model validation: {}", result.failure_reason);
        return false;
    }
    result.change_of_basis_op = setting.change_of_basis_op;
    result.setting_as_read = setting.setting_as_read;
    result.fit_not_tested_reason = setting.fit_not_tested_reason;
    if (setting.expanded) {
        result.model_space_group_number = sg->number;
        if (is_label_candidate(data_space_group, *sg, logger))
            result.model_enantiomorph_candidate = true;
    }
    if (setting.expanded || !setting.fit_not_tested_reason.empty())
        reindex_ops.clear();
    images = setting.images;

    // Re-fractionalize the model into the data cell (rigid cell adjustment; no refinement).
    if (data_cell.is_crystal())
        RefractionalizeInto(st, data_cell);
    st.setup_cell_images();
    return true;
}

// --- what runs on the GPU ---

// The GPU engines of one validation: the structure factors to the data's resolution and the maps, the null's
// structure factors to its coarser limit (where that is not the data's), the rigid body and the scale fits.
// A null engine is a part that runs on the CPU; without CUDA all of them do.
struct ValidationEngines {
#ifdef JFJOCH_USE_CUDA
    std::unique_ptr<ModelStructureFactorsGPU> structure_factors, null_structure_factors;
    std::unique_ptr<RigidBodyGPUPool> rigid_body;
    std::unique_ptr<ModelScaleGPUPool> scale_fits;
#endif
    ModelValidationGPUPlan plan;
    bool may_run_beside = true;   // ModelFrameForecast's

    // The engine that makes structure factors to `d_min`; null: the CPU.
    ModelStructureFactorsGPU *StructureFactorsTo(double d_min) const {
#ifdef JFJOCH_USE_CUDA
        if (structure_factors && d_min == structure_factors->DMin())
            return structure_factors.get();
        if (null_structure_factors && d_min == null_structure_factors->DMin())
            return null_structure_factors.get();
#else
        (void) d_min;
#endif
        return nullptr;
    }
    RigidBodyGPUPool *RigidBody() const {
#ifdef JFJOCH_USE_CUDA
        return rigid_body.get();
#else
        return nullptr;
#endif
    }
};

// The null's replicates run on this many threads at once.
size_t null_threads(size_t nthreads) {
    return std::min<size_t>(std::max<size_t>(nthreads, 1), NULL_REPLICATES);
}

#ifdef JFJOCH_USE_CUDA
// The rigid body's engines are sized for the most observations a fit gives its finest zone,
// counted as the zones count them: by the resolution of the index once it is in the model's
// ASU, under each indexing the data may be placed in. The model's group need not keep the
// data's metric - a wrong model's cubic group on an orthorhombic cell sends h to an index of
// another resolution - so the data's own d can put a reflection on the wrong side of the zone.
size_t finest_zone_observations(const std::vector<MergedReflection> &merged, const std::vector<gemmi::Op> &reindex_ops,
                                const gemmi::UnitCell &cell, const gemmi::SpaceGroup &sg, double d_min) {
    const double finest_zone = RigidBodyLadder(d_min).back();
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::ReciprocalAsu asu(&sg);
    const auto in_finest_zone = [&](const std::vector<MergedReflection> &v) {
        size_t n = 0;
        for (const MergedReflection &r : v)
            if (!std::isnan(r.F) && cell.calculate_d(asu.to_asu({r.h, r.k, r.l}, gops).first) >= finest_zone)
                ++n;
        return n;
    };
    size_t most = in_finest_zone(merged);
    for (const gemmi::Op &law : reindex_ops)
        most = std::max(most, in_finest_zone(ReindexReflections(merged, law)));
    return most;
}

void log_gpu_plan(const ModelValidationGPUPlan &plan, const ModelValidationGPUNeed &need, double d_min,
                  double null_d_min, Logger &logger) {
    std::string parts;
    const auto part = [&](const std::string &what, bool on_card, size_t bytes, size_t engines) {
        if (bytes == 0)
            return;   // no such part, or one the GPU cannot grid (logged where that was found)
        parts += fmt::format("{}{} on the ", parts.empty() ? "" : ", ", what);
        if (!on_card)
            parts += fmt::format("CPU ({} do not fit)", GBytes(bytes));
        else if (engines > 0)
            parts += fmt::format("GPU ({} x {})", engines, GBytes(bytes));
        else
            parts += fmt::format("GPU ({})", GBytes(bytes));
    };
    part(fmt::format("structure factors to {:.2f} A", d_min), plan.structure_factors, need.structure_factors, 0);
    part(fmt::format("the null's to {:.2f} A", null_d_min), plan.null_structure_factors,
         need.null_structure_factors, 0);
    part("rigid body", plan.rigid_body_engines > 0, need.rigid_body, plan.rigid_body_engines);
    if (plan.rigid_body_engines > plan.rigid_body_per_card[0]) {
        std::string per_card;
        for (size_t n : plan.rigid_body_per_card)
            per_card += fmt::format("{}{}", per_card.empty() ? "" : "/", n);
        parts += fmt::format(" - {} on the cards from this one", per_card);
    }
    part("scale fits", plan.scale_fit_engines > 0, need.scale_fit, plan.scale_fit_engines);
    logger.Info("Model validation: {} - {} held of a {} budget, 80% of the card's {}{}{}", parts,
                GBytes(plan.bytes), GBytes(plan.budget), GBytes(need.card),
                need.resident > 0 ? fmt::format(" less {} held by the merge", GBytes(need.resident)) : "",
                need.beside > 0 ? fmt::format("; {} held by a validation beside", GBytes(need.beside)) : "");
}

// What runs on the GPU is decided here, at once, by PlanModelValidationGPU, before any of it is computed, and
// never revisited: nothing is moved to the CPU part way through. Every engine is reserved before it is used - the
// structure factors' here, the others' by reserve_fit_engines() - and kept to the end, the real fit and every
// replicate of the null on the same ones, so that a verdict never depends on how full the card was when a
// replicate started. One card for the structure factors and the scale fits, the current one; the rigid body's
// engines count on from it.
ValidationEngines plan_engines(const gemmi::Model &model, const gemmi::UnitCell &cell, const gemmi::SpaceGroup &sg,
                               const std::vector<MergedReflection> &merged, const std::vector<gemmi::Op> &reindex_ops,
                               double d_min, double null_d_min, const ModelValidationSchedule &schedule,
                               size_t nthreads, Logger &logger) {
    ValidationEngines engines;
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
    engines.structure_factors = StructureFactorsEngine(device, model, cell, sg, d_min, logger);
    if (engines.structure_factors)
        need.structure_factors = engines.structure_factors->DeviceBytes();
    if (null_d_min != d_min) {
        engines.null_structure_factors = StructureFactorsEngine(device, model, cell, sg, null_d_min, logger);
        if (engines.null_structure_factors)
            need.null_structure_factors = engines.null_structure_factors->DeviceBytes();
    }
    engines.rigid_body = RigidBodyGPUPool::Plan(model, cell, sg, d_min,
                                                finest_zone_observations(merged, reindex_ops, cell, sg, d_min), logger);
    if (engines.rigid_body) {
        need.rigid_body = engines.rigid_body->EngineBytes();
        // One for the real model and one for each replicate of the null placed beside it.
        need.rigid_body_engines = null_threads(nthreads) + 1;
    }
    // For as many reflections as the data have.
    need.scale_fit = ModelScaleGPUPool::DeviceBytes(merged.size(), 1);
    need.scale_fit_engines = SCALE_GPU_ENGINES;

    engines.plan = PlanModelValidationGPU(need);
    engines.may_run_beside = engines.plan.may_run_beside;
    log_gpu_plan(engines.plan, need, d_min, null_d_min, logger);

    if (!engines.plan.structure_factors)
        engines.structure_factors.reset();
    if (!engines.plan.null_structure_factors)
        engines.null_structure_factors.reset();
    if (engines.plan.rigid_body_engines == 0)
        engines.rigid_body.reset();
    if (engines.structure_factors)
        Reserve(*engines.structure_factors);
    if (engines.null_structure_factors)
        Reserve(*engines.null_structure_factors);
    return engines;
}

// The rigid body's and the scale fits' engines, as planned, the latter for fits of up to `reflections`.
void reserve_fit_engines(ValidationEngines &engines, size_t reflections) {
    if (engines.rigid_body)
        engines.rigid_body->Reserve(engines.plan.rigid_body_per_card);
    if (engines.plan.scale_fit_engines > 0)
        engines.scale_fits = on_gpu([&] {
            return std::make_unique<ModelScaleGPUPool>(RigidBodyGPUEngine::CurrentDevice(), reflections,
                                                       engines.plan.scale_fit_engines);
        });
}
#endif

// --- a fit of the model to the data ---

// What one observed reflection contributes: the amplitude the R-factors and the maps are built
// from, the intensity CC(model, data) correlates, and the resolution that bins it.
struct Observation {
    double F, I;
    float d;
    bool free;
};

struct ModelFit {
    gemmi::AsuData<std::complex<float>> fmodel;           // the scaled, solvent-corrected model
    gemmi::AsuData<gemmi::ValueSigma<float>> fobs_work;   // what it was fitted to
    std::unordered_map<long, Observation> obs_by_hkl;
    double r_work = 1, r_free = 1, k_sol = 0, b_sol = 0, k_overall = 0;
    gemmi::SMat33<double> b_star{0, 0, 0, 0, 0, 0};   // the overall anisotropic B of the scale
    int n_work = 0, n_free = 0;
};

// A fit and the rigid-body placement it was made at.
struct Placement {
    ModelFit fit;
    bool moved = false;   // the rigid-body step was committed
    double angle_deg = 0, shift_A = 0, r_free_before = 0;
    gemmi::Mat33 rotation;   // the committed rotation about the centroid, identity if none
};

struct IndexingProbe {
    gemmi::Op op = gemmi::Op::identity();   // the lowest-R-free relabelling
    double margin = 0;                      // by how much in R-free it leads the runner-up
    std::optional<ModelFit> identity_fit;   // the fit to the data as given, for PlaceAndFit to reuse
};

// How this validation computes, places and fits a model: the cell and the group, which no placement changes, and
// the engines and threads it is done on. The real model and every replicate of the null go through the same one,
// at the same time, each with a ModelState of its own; nothing in here changes.
struct ModelFitter {
    const gemmi::UnitCell &cell;
    const gemmi::SpaceGroup &sg;
    const ValidationEngines &engines;
    const size_t nthreads;
    Logger &logger;
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::ReciprocalAsu asu{&sg};

    void ComputeFactors(ModelState &ms, double d_min) const;
    void FitScale(gemmi::Scaling<float> &scaling, const gemmi::Model &model) const;
    ModelFit Fit(const ModelState &ms, const std::vector<MergedReflection> &obs) const;
    Placement PlaceAndFit(ModelState &ms, const std::vector<MergedReflection> &obs, std::optional<ModelFit> fitted,
                          double d_min) const;
    IndexingProbe ProbeIndexing(const ModelState &ms, const std::vector<MergedReflection> &obs,
                                const std::vector<gemmi::Op> &reindex_ops) const;
};

// Fcalc (atomic) via electron density on a grid + FFT, plus a flat bulk-solvent mask -> Fmask, to `d_min`.
void ModelFitter::ComputeFactors(ModelState &ms, double d_min) const {
#ifdef JFJOCH_USE_CUDA
    if (ModelStructureFactorsGPU *gpu = engines.StructureFactorsTo(d_min)) {
        on_gpu([&] { gpu->Compute(ms.st.models[0], ms.fcalc, ms.fmask); });
        return;
    }
#endif
    // The mask is made on a thread of its own, beside the density: both only read the model, each
    // fills a grid of its own, and between them they are the whole cost of this step.
    ModelFactorGrids grids(ms.st, d_min, nthreads);
    std::future<gemmi::AsuData<std::complex<float>>> fmask =
        std::async(std::launch::async, [&] { return grids.Fmask(ms.st.models[0], nthreads); });
    ms.fcalc = grids.Fcalc(ms.st.models[0], nthreads);
    ms.fmask = fmask.get();
}

void ModelFitter::FitScale(gemmi::Scaling<float> &scaling, const gemmi::Model &model) const {
#ifdef JFJOCH_USE_CUDA
    if (engines.scale_fits) {
        on_gpu([&] { engines.scale_fits->Fit(scaling, SolventBMax(model), nthreads); });
        return;
    }
#endif
    FitModelScale(scaling, {.b_hi = SolventBMax(model)}, nthreads);
}

// R-work and R-free of the scaled model.
void score_r_factors(ModelFit &fit) {
    double num_w = 0, den_w = 0, num_f = 0, den_f = 0;
    for (const auto &hv : fit.fmodel.v) {
        const auto it = fit.obs_by_hkl.find(hkl_key(hv.hkl));
        if (it == fit.obs_by_hkl.end()) continue;
        const double Fo = it->second.F;
        const double Fc = std::abs(hv.value);
        if (it->second.free) { num_f += std::fabs(Fo - Fc); den_f += Fo; ++fit.n_free; }
        else                 { num_w += std::fabs(Fo - Fc); den_w += Fo; ++fit.n_work; }
    }
    fit.r_work = den_w > 0 ? num_w / den_w : 1;
    fit.r_free = den_f > 0 ? num_f / den_f : 1;
}

// Fit the (scaled, solvent-corrected) model to one observed set and score it.
ModelFit ModelFitter::Fit(const ModelState &ms, const std::vector<MergedReflection> &obs) const {
    ModelFit out;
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
    fobs_work.unit_cell_ = cell;
    fobs_work.spacegroup_ = &sg;
    for (const MergedReflection &r : obs) {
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
    gemmi::Scaling<float> scaling(cell, &sg);
    scaling.use_solvent = true;
    scaling.prepare_points(out.fmodel, fobs_work, &ms.fmask);
    FitScale(scaling, ms.st.models[0]);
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

    score_r_factors(out);
    return out;
}

// The model placed against one observed set: fit, then a rigid-body placement.
// The real model and every null replicate go through this same function, so the two are
// comparable - a null that was not placed would be the null of a weaker procedure than the one it
// is there to judge. It leaves the model where it ends up, and the caller puts it back.
//
// `fitted`: Fit(ms, obs) where the caller already has it - the indexing probe fits the
// identity labelling first, on the same structure factors and the same reflections - so the same
// fit is not made twice in a row.
//
// A rejected placement puts the atoms back but not ms.fcalc/ms.fmask, which are left at the
// rejected placement: nothing reads them afterwards - every later fit on this state is
// preceded by its own ComputeFactors - and recomputing them was a full Fcalc and mask
// for nothing.
Placement ModelFitter::PlaceAndFit(ModelState &ms, const std::vector<MergedReflection> &obs,
                                   std::optional<ModelFit> fitted, double d_min) const {
    Placement out;
    out.fit = fitted ? std::move(*fitted) : Fit(ms, obs);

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
        RefineRigidBody(ms.st.models[0], cell, sg, out.fit.fobs_work, d_min, logger, nthreads, engines.RigidBody());
    if (!rb.converged) {
        // RefineRigidBody leaves the model wherever the solver left it, usable answer or not, so
        // the restore cannot be conditional on the same flag the re-fit is.
        SetModelPositions(ms.st.models[0], before);
        return out;
    }
    ComputeFactors(ms, d_min);
    ModelFit moved = Fit(ms, obs);
    const bool commit = moved.r_free < out.fit.r_free;
    logger.Info("Model validation: rigid body held-out R-free {:.4f} -> {:.4f} => {}",
                out.fit.r_free, moved.r_free, commit ? "committed" : "rejected, model put back");
    if (!commit) {
        SetModelPositions(ms.st.models[0], before);
        return out;
    }
    out.moved = true;
    out.angle_deg = rb.angle_deg;
    out.rotation = rb.rotation;
    out.shift_A = rb.shift_A;
    out.r_free_before = out.fit.r_free;
    out.fit = std::move(moved);
    return out;
}

// The indexing (merohedral) ambiguity: `obs` as given and relabelled by each of `reindex_ops` (at least one),
// fitted to the model where it stands.
IndexingProbe ModelFitter::ProbeIndexing(const ModelState &ms, const std::vector<MergedReflection> &obs,
                                         const std::vector<gemmi::Op> &reindex_ops) const {
    IndexingProbe out;
    // Each relabelling is fitted on a thread of its own: the fits only read the structure factors.
    std::vector<std::future<double>> relabelled;
    for (const gemmi::Op &op : reindex_ops)
        relabelled.push_back(std::async(std::launch::async,
                                        [&, op] { return Fit(ms, ReindexReflections(obs, op)).r_free; }));
    out.identity_fit = Fit(ms, obs);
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
}

// --- does the model fit at all? The null: this model, this data, in random orientations ---

// The merged reflections to a resolution limit.
std::vector<MergedReflection> reflections_to(const std::vector<MergedReflection> &merged, double d_min) {
    std::vector<MergedReflection> out;
    for (const MergedReflection &r : merged)
        if (r.d >= d_min)
            out.push_back(r);
    return out;
}

// The null and the side of the real fit it is compared with are both scored to NULL_D_MIN,
// not to the data's resolution. The placement already stops there (RigidBodyRefine's ladder
// ends at 3.5 A), and whether a model is in the right orientation, or the data in its
// indexing, is decided at low resolution: the finer shells only add reflections to the scale
// fits, which were most of the null's cost. Both sides go through the same fits on the same
// reflections, so the comparison stays like for like. On a small cell 3.5 A leaves too few
// free reflections for a real indexing margin to be told from a random placement's, so the
// limit then moves out to where NULL_MIN_FREE of them are - to the data's own on the
// smallest, which are the cheap ones.
double null_resolution(const std::vector<MergedReflection> &merged, double d_min) {
    std::vector<float> free_d;
    for (const MergedReflection &r : merged)
        if (r.rfree_flag && !std::isnan(r.F))
            free_d.push_back(r.d);
    std::sort(free_d.begin(), free_d.end(), std::greater<>());
    if (free_d.size() < NULL_MIN_FREE)
        return d_min;
    return std::min<double>(std::max(d_min, NULL_D_MIN), free_d[NULL_MIN_FREE - 1]);
}

// The orientations the null's replicates start from.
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
struct NullOrientations {
    std::vector<gemmi::Mat33> equivalent;   // the orientations the crystal cannot tell from the model's
    double reach_deg = 0;                   // the rigid body's (RigidBodyReachDeg)
    std::vector<gemmi::Mat33> rotation;     // of each replicate

    // Whether the rigid body would walk a model at `rot` onto an orientation equivalent to its own.
    bool WithinReach(const gemmi::Mat33 &rot) const { return angle_to_nearest_deg(rot, equivalent) < reach_deg; }
};

// `twin_laws`: those of the lattice the data were merged on. The orientations are drawn here, up front and in
// order, and not by the replicates: those run at the same time, and a draw taken on whichever thread reached the
// generator first would make the answer depend on the scheduling. Replicate i gets rotation i
// on every run, so the sigma reported is a property of the data and not of the machine.
NullOrientations draw_null_orientations(const gemmi::Model &model, const gemmi::UnitCell &cell,
                                        const gemmi::GroupOps &gops, const std::vector<gemmi::Op> &twin_laws,
                                        double d_min, Logger &logger) {
    NullOrientations out;
    std::vector<gemmi::Op> lattice_ops{gemmi::Op::identity()};
    lattice_ops.insert(lattice_ops.end(), twin_laws.begin(), twin_laws.end());
    for (const gemmi::Op &law : lattice_ops)
        for (const gemmi::Op &s : gops.sym_ops) {
            const gemmi::Mat33 rot = CartesianRotation(s.combine(law), cell);
            // One that is no rotation is no orientation either, and would read as near every draw.
            if (is_rotation(rot))
                out.equivalent.push_back(rot);
        }
    out.reach_deg = RigidBodyReachDeg(model, d_min);

    std::mt19937 rng(NULL_SEED);
    int redraws = 0;
    while (static_cast<int>(out.rotation.size()) < NULL_REPLICATES) {
        const gemmi::Mat33 rot = random_rotation(rng);
        if (out.WithinReach(rot) && redraws < NULL_MAX_REDRAWS) {
            redraws++;
            continue;
        }
        out.rotation.push_back(rot);
    }
    if (redraws > 0)
        logger.Info("Model validation: {} random placement(s) fell within the rigid body's reach "
                    "({:.1f} deg) of an orientation equivalent to the model's, and were drawn again",
                    redraws, out.reach_deg);
    return out;
}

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
//
// The replicates start with the constructor and run beside whatever the caller does next. Each works on its own
// copy of the model as read and of its structure factors, and they share nothing else, so nothing a replicate
// reads is moved by the real model's placement, which is made meanwhile. What the constructor is given has to
// outlive this.
class ModelNull {
public:
    // `images`: the rotations of the images the model was expanded into (reorient_about_centroid). `d_min`: what
    // the null is scored to (null_resolution); `reach_d_min`: what the real model is placed to.
    ModelNull(const ModelFitter &fitter, const gemmi::Structure &model, const std::vector<gemmi::Mat33> &images,
              const std::vector<gemmi::Op> &twin_laws, const std::vector<gemmi::Op> &reindex_ops,
              const std::vector<MergedReflection> &merged, double d_min, double reach_d_min);
    ~ModelNull() { Stop(); }

    struct Sample {
        std::vector<double> r_work;
        std::vector<double> indexing_margin;   // zero where there is no indexing to probe
        int redraws;                           // ModelValidationResult::null_redraws
    };
    // Waits for the replicates. Throws what one of them threw.
    Sample Wait();
    // Starts no further replicate and waits for the running ones, whatever became of them.
    void Stop();

    const ModelFitter &fitter;
    const std::vector<gemmi::Op> &reindex_ops;
    const double d_min;
    const std::vector<MergedReflection> obs;   // the data the replicates are fitted to: as merged, to d_min

private:
    void RunReplicate(int i);
    void RunReplicatesOnThread(size_t t);

    const gemmi::Structure model_;   // as read
    const std::vector<gemmi::Mat33> &images_;
    const NullOrientations orientations_;
    size_t replicate_bytes_ = 0;
    std::vector<double> r_work_, indexing_margin_;
    std::atomic<int> placed_redraws_{0};
    std::atomic<int> next_replicate_{0};
    std::vector<std::future<void>> threads_;   // last: they end before anything they use goes
};

ModelNull::ModelNull(const ModelFitter &fitter, const gemmi::Structure &model, const std::vector<gemmi::Mat33> &images,
                     const std::vector<gemmi::Op> &twin_laws, const std::vector<gemmi::Op> &reindex_ops,
                     const std::vector<MergedReflection> &merged, double d_min, double reach_d_min)
    : fitter(fitter), reindex_ops(reindex_ops), d_min(d_min), obs(reflections_to(merged, d_min)), model_(model),
      images_(images),
      orientations_(draw_null_orientations(model.models[0], fitter.cell, fitter.gops, twin_laws, reach_d_min,
                                           fitter.logger)),
      r_work_(NULL_REPLICATES), indexing_margin_(NULL_REPLICATES) {
    // A replicate whose structure factors are made on the CPU holds a gigabyte or more of grids on a large
    // cell, so it reserves them against the host's worker pool (HostWorkerPool) first: as many replicates
    // run at once as it holds, whatever the thread count, and each computes what it computes either way.
    if (fitter.engines.StructureFactorsTo(d_min) == nullptr) {
        replicate_bytes_ = MODEL_FACTORS_BYTES_PER_GRID_POINT
                           * ModelGridPoints(model_.cell, model_.find_spacegroup(), d_min);
        const size_t room = HostWorkerPool::Instance().Size();
        fitter.logger.Info("Model validation: the null's replicates hold {} each on the host, {} of the worker pool "
                           "beside what the run holds - {} at a time", GBytes(replicate_bytes_), GBytes(room),
                           std::clamp<size_t>(room / replicate_bytes_, 1, NULL_REPLICATES));
    }
    // On threads of their own, not on ParallelFor's pool. A parallel pass reached from a pool
    // worker runs inline (ParallelFor.h), so there the scale fits and the rigid-body Jacobian of
    // every replicate but the one on the calling thread ran serially, and the null lasted as long
    // as its slowest serial replicate. From threads outside the pool those passes spread over the
    // pool as the real fit's do. Each pass splits its work the same way wherever it runs, so the
    // numbers are the same.
    for (size_t t = 0; t < null_threads(fitter.nthreads); t++)
        threads_.push_back(std::async(std::launch::async, [this, t] { RunReplicatesOnThread(t); }));
}

void ModelNull::RunReplicatesOnThread(size_t t) {
    // Each on a card in turn from the one after the real fit's, which its engines are
    // spread the same way over (RigidBodyGPUPool::Reserve).
#ifdef JFJOCH_USE_CUDA
    if (const RigidBodyGPUPool *pool = fitter.engines.RigidBody())
        pin_gpu((pool->Device() + 1 + static_cast<int>(t)) % get_gpu_count());
#else
    (void) t;
#endif
    for (int i = next_replicate_++; i < NULL_REPLICATES; i = next_replicate_++)
        RunReplicate(i);
}

// The check of the drawn orientations is only a filter: the rigid body can walk further than its nominal
// reach, and a replicate it carries onto an orientation equivalent to the model's has been
// refined into the model's own solution (measured: 24 deg, R-free 0.56 -> 0.39, which took the
// null's spread from 0.016 to 0.066 and a fitting model below the gate). So where the
// replicate ENDS is checked as well, and one that ended within reach is drawn again and
// placed again - from a generator of its own, so the draws a replicate takes do not depend on
// the order the concurrent replicates finish in.
void ModelNull::RunReplicate(int i) {
    const HostWorkerPool::Reservation reserved(HostWorkerPool::Instance(), replicate_bytes_);
    std::mt19937 rng(NULL_SEED + 1 + i);
    gemmi::Mat33 rot = orientations_.rotation[i];
    for (int redraw = 0;; redraw++) {
        ModelState rep;
        rep.st = model_;
        reorient_about_centroid(rep.st.models[0], rot, images_);
        fitter.ComputeFactors(rep, d_min);
        std::optional<ModelFit> identity_fit;
        if (!reindex_ops.empty()) {
            IndexingProbe probe = fitter.ProbeIndexing(rep, obs, reindex_ops);
            indexing_margin_[i] = probe.margin;
            identity_fit = std::move(probe.identity_fit);   // replicates are placed against obs
        }
        const Placement placed = fitter.PlaceAndFit(rep, obs, std::move(identity_fit), d_min);
        r_work_[i] = placed.fit.r_work;
        if (redraw >= NULL_MAX_PLACED_REDRAWS || !orientations_.WithinReach(placed.rotation.multiply(rot)))
            break;
        ++placed_redraws_;
        rot = random_rotation(rng);
        for (int k = 0; k < NULL_MAX_REDRAWS && orientations_.WithinReach(rot); k++)
            rot = random_rotation(rng);
    }
}

ModelNull::Sample ModelNull::Wait() {
    for (std::future<void> &f : threads_)
        f.get();
    if (placed_redraws_ > 0)
        fitter.logger.Info("Model validation: {} random placement(s) were refined to within the rigid body's reach "
                            "({:.1f} deg) of an orientation equivalent to the model's, and were drawn and placed again",
                            placed_redraws_.load(), orientations_.reach_deg);
    return {r_work_, indexing_margin_, placed_redraws_.load()};
}

void ModelNull::Stop() {
    next_replicate_ = NULL_REPLICATES;
    for (std::future<void> &f : threads_)
        if (f.valid())
            f.wait();
}

// --- the verdict ---

// The model put back where it was read and placed against the data as merged.
Placement place_as_read(const ModelFitter &fitter, ModelState &mdl, const std::vector<gemmi::Position> &as_read,
                        const std::vector<MergedReflection> &merged, double d_min) {
    SetModelPositions(mdl.st.models[0], as_read);
    fitter.ComputeFactors(mdl, d_min);
    return fitter.PlaceAndFit(mdl, merged, std::nullopt, d_min);
}

// The real model's R-work beside a replicate's: the model where its placement left it, scored to the null's
// resolution against the reflections that placement was fitted to.
double coarse_r_work(const ModelFitter &fitter, const gemmi::Structure &placed,
                     const std::vector<MergedReflection> &placed_against, double d_min) {
    ModelState coarse;
    coarse.st = placed;
    fitter.ComputeFactors(coarse, d_min);
    return fitter.Fit(coarse, reflections_to(placed_against, d_min)).r_work;
}

// The real model's indexing margin beside a replicate's: from the model as read, on the same reflections.
double coarse_indexing_margin(const ModelFitter &fitter, const gemmi::Structure &st,
                              const std::vector<gemmi::Position> &as_read, const std::vector<MergedReflection> &obs,
                              const std::vector<gemmi::Op> &reindex_ops, double d_min) {
    ModelState coarse;
    coarse.st = st;
    SetModelPositions(coarse.st.models[0], as_read);
    fitter.ComputeFactors(coarse, d_min);
    return fitter.ProbeIndexing(coarse, obs, reindex_ops).margin;
}

// How far above the null, already in `result`, a fit of `r_work` sits, and whether that says the model fits.
void record_fit(ModelValidationResult &result, double r_work) {
    // The spread is floored, not trusted down to zero: sd == 0 and sd == 1e-7 are one ulp apart
    // and would give sigmas of nothing and of millions. A null with no spread - a model too
    // small or too symmetric for a rotation about its own centroid to move |Fcalc| - fits no
    // better than its own random placements, so it still reads near zero here. The floor is
    // not a gate: a large, well-measured crystal has a null as narrow as 0.0006-0.0010
    // (measured), and a real fit 0.3 below it is hundreds of sigma, not none.
    constexpr double NULL_SD_FLOOR = 1e-3;
    result.r_work_sigma = (result.null_r_work_mean - r_work) / std::max(result.null_r_work_sd, NULL_SD_FLOOR);
    result.model_fits = result.r_work_sigma >= MODEL_FIT_SIGMA;
}

// Whether the probe's winner `op` is taken up, by the `margin` it leads the runner-up by against the margins the
// null's replicates picked a winner by.
// The margin is judged against the margin a random placement produces, not against a value.
// A random model also picks a winner, and on these data it picks one by a comparable lead
// (measured), so the raw margin says nothing on its own.
void decide_indexing(ModelValidationResult &result, const gemmi::Op &op, double margin,
                     const std::vector<double> &null_margins, size_t reindex_ops, double null_d_min, Logger &logger) {
    result.indexing_probed = true;
    result.indexing_margin = margin;
    std::tie(result.indexing_margin_null_mean, result.indexing_margin_null_sd) = mean_sd(null_margins);
    constexpr double MARGIN_SD_FLOOR = 1e-4;
    result.indexing_margin_sigma = (margin - result.indexing_margin_null_mean)
                                   / std::max(result.indexing_margin_null_sd, MARGIN_SD_FLOOR);
    result.indexing_decided = result.model_fits && result.indexing_margin_sigma >= INDEXING_MARGIN_SIGMA;
    if (result.indexing_decided)
        result.indexing_op = op;
    logger.Info("Model validation: probed {} indexing solution(s) against the model; the winner "
                "leads the runner-up by {:.4f} in R-free to {:.2f} A, against {:.4f} +- {:.4f} for a "
                "random placement of the same model ({:+.2f} sigma) => {}",
                reindex_ops + 1, margin, null_d_min, result.indexing_margin_null_mean,
                result.indexing_margin_null_sd, result.indexing_margin_sigma,
                !result.indexing_decided ? "not decided; the data keep the indexing they were merged in"
                                         : (result.indexing_op == gemmi::Op::identity()
                                            ? "kept the current indexing" : "reindexed to the model's"));
}

// Does the model fit, and does it get to decide anything?
// The R-factors, the maps and the rigid-body placement are statements about the MODEL and are
// always computed and always reported, fit or no fit: a model that does not describe these data
// still has an R against them, and that is the negative result. What the gate below controls is
// the two decisions that rewrite the DATA - the space-group label and the indexing - which a
// wrong model must not be able to make.
//
// `real` is the real model `mdl` placed against `obs`: `merged` relabelled by the indexing probe's `probe_op`. Where
// that relabelling is not taken up it is placed again, against the data as merged.
void compare_with_null(ModelNull &null, const gemmi::Op &probe_op, const std::vector<MergedReflection> &merged,
                       const std::vector<MergedReflection> &obs, const std::vector<gemmi::Position> &as_read, double d_min,
                       ModelState &mdl, Placement &real, ModelValidationResult &result) {
    const ModelFitter &fitter = null.fitter;
    const bool probed = !null.reindex_ops.empty();
    double real_margin = 0;
    if (probed)
        real_margin = coarse_indexing_margin(fitter, mdl.st, as_read, null.obs, null.reindex_ops, null.d_min);
    double real_r_work = coarse_r_work(fitter, mdl.st, obs, null.d_min);

    const ModelNull::Sample sample = null.Wait();
    result.fit_tested = true;
    result.null_replicates = NULL_REPLICATES;
    result.null_redraws = sample.redraws;
    std::tie(result.null_r_work_mean, result.null_r_work_sd) = mean_sd(sample.r_work);
    record_fit(result, real_r_work);

    if (probed) {
        decide_indexing(result, probe_op, real_margin, sample.indexing_margin, null.reindex_ops.size(), null.d_min,
                        fitter.logger);
        if (!result.indexing_decided && !(probe_op == gemmi::Op::identity())) {
            // The R-factors and the maps have to describe the reflections the files carry, and those
            // are now the ones the merge produced, so the fit is remade on them.
            real = place_as_read(fitter, mdl, as_read, merged, d_min);
            real_r_work = coarse_r_work(fitter, mdl.st, merged, null.d_min);
            record_fit(result, real_r_work);
        }
    }
    fitter.logger.Info("Model validation: R-work {:.4f} to {:.2f} A against a null of {:.4f} +- {:.4f} = "
                       "{:+.2f} sigma => the model {} these data",
                       real_r_work, null.d_min, result.null_r_work_mean, result.null_r_work_sd, result.r_work_sigma,
                       result.model_fits ? "FITS" : "DOES NOT FIT");
}

// compare_with_null(), or no verdict where the null could not be built.
// A null that cannot be built is a question that could not be put, and this design already has a
// state for that. Without this the run dies here - model validation runs BEFORE the reflection
// files are written, so one failed replicate would take the .mtz, .cif, .hkl and _unmerged.mtz
// with it, after the merge has already been paid for. The replicates are rotated models fed to a
// scaling path that throws on data it cannot pair up, so this is the adversarial input for it.
void judge_fit(ModelNull &null, const gemmi::Op &probe_op, const std::vector<MergedReflection> &merged,
               const std::vector<MergedReflection> &obs, const std::vector<gemmi::Position> &as_read, double d_min,
               ModelState &mdl, Placement &real, ModelValidationResult &result) {
    try {
        ModelValidationResult judged = result;
        compare_with_null(null, probe_op, merged, obs, as_read, d_min, mdl, real, judged);
        result = std::move(judged);
#ifdef JFJOCH_USE_CUDA
    } catch (const RigidBodyGPUFailure &) {
        throw;   // not the null's failure but the device's: it ends the whole validation (ValidateAgainstModel)
#endif
    } catch (const std::exception &e) {
        // The null could not be built, so no decision is licensed and none is taken - which is the
        // NOT_TESTED state `result` is still in, not a failure of the run. If the indexing probe had
        // already won on a relabelling, the fit that survives describes those reflections and the files
        // will not carry them, so it is remade on the data as merged.
        null.fitter.logger.Warning("Model validation: the null could not be built ({}), so the model decides "
                                   "nothing; the reflections keep the group and the indexing they were merged in",
                                   e.what());
        null.Stop();
        real = place_as_read(null.fitter, mdl, as_read, merged, d_min);
    }
}

// --- reading the fit ---

// One reflection of the scaled model that was observed, in the order of ModelFit::fmodel.
struct MatchedReflection {
    gemmi::Miller hkl;
    std::complex<float> f_model;
    const Observation *obs;   // in ModelFit::obs_by_hkl
};

std::vector<MatchedReflection> matched_reflections(const ModelFit &fit) {
    std::vector<MatchedReflection> out;
    for (const auto &hv : fit.fmodel.v) {
        const auto it = fit.obs_by_hkl.find(hkl_key(hv.hkl));
        if (it != fit.obs_by_hkl.end())
            out.push_back({hv.hkl, hv.value, &it->second});
    }
    return out;
}

void record_placement(const Placement &real, ModelValidationResult &result) {
    result.rigid_body_applied = real.moved;
    result.rigid_body_angle_deg = real.angle_deg;
    result.rigid_body_shift_A = real.shift_A;
    result.r_free_before_rigid_body = real.r_free_before;
    result.r_work = real.fit.r_work;
    result.r_free = real.fit.r_free;
    result.n_work = real.fit.n_work;
    result.n_free = real.fit.n_free;
    result.k_sol = real.fit.k_sol;
    result.b_sol = real.fit.b_sol;
    result.k_overall = real.fit.k_overall;
}

// The twin target, for the twin law given.
// The intensity a twinned crystal records at h is (1-a) I(h) + a I(Th), so the model is compared
// against the data as twinned: |F_twin(h)|^2 = (1-a)|F_model(h)|^2 + a|F_model(Th)|^2 from the
// placed, scaled model, with one overall scale refitted at each a. The fraction is scanned in steps
// of 0.01 and chosen on the working set; R-free is read at it. Nothing else is refitted against the
// twinned target - the placement, the anisotropic B and the bulk solvent are those of the untwinned
// fit - so this is the same few-parameter comparison as R above, not a twin refinement.
// Following Yeates (1997) Methods Enzymol. 276, 344-358
void score_twin_target(const gemmi::Op &twin_law, const ModelFitter &fitter,
                       const gemmi::AsuData<std::complex<float>> &fmodel,
                       const std::vector<MatchedReflection> &matched, ModelValidationResult &result) {
    std::unordered_map<long, double> model_i;
    model_i.reserve(fmodel.v.size());
    for (const auto &hv : fmodel.v)
        model_i[hkl_key(hv.hkl)] = std::norm(hv.value);
    struct TwinTerm { double fo, i1, i2; bool free; };
    std::vector<TwinTerm> twin_terms;
    for (const MatchedReflection &r : matched) {
        const gemmi::Miller mate = fitter.asu.to_asu(twin_law.apply_to_hkl(r.hkl), fitter.gops).first;
        const auto m = model_i.find(hkl_key(mate));
        if (m == model_i.end()) continue;
        twin_terms.push_back({r.obs->F, std::norm(r.f_model), m->second, r.obs->free});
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
        fitter.logger.Info("Model validation: against the data as twinned by {} - fraction {:.2f} (scanned on the "
                           "working set) - R-work {:.4f}, R-free {:.4f}; untwinned {:.4f} / {:.4f}",
                           twin_law.as_hkl().triplet('h'), result.twin_fraction, result.r_work_twin,
                           result.r_free_twin, result.r_work, result.r_free);
}

// Shells run coarse to fine and each is labelled by the resolution it reaches, so a reflection
// belongs to the first shell whose bound it has not passed. shell_d_min.size(): finer than the finest shell the
// merge reported.
size_t shell_of(const std::vector<float> &shell_d_min, float d) {
    for (size_t i = 0; i < shell_d_min.size(); i++)
        if (d > shell_d_min[i])
            return i;
    return shell_d_min.size();
}

// The 26 nearest lattice offsets, which the null of CC(model, data) is made at.
constexpr int OFFSETS = 26;
std::vector<gemmi::Miller> nearest_offsets() {
    std::vector<gemmi::Miller> offsets;
    for (int a = -1; a <= 1; a++)
        for (int b = -1; b <= 1; b++)
            for (int c = -1; c <= 1; c++)
                if (a != 0 || b != 0 || c != 0)
                    offsets.push_back({a, b, c});
    return offsets;
}

// What the reflections of one shell add up to for CC(model, data).
struct ShellSums {
    CorrelationCoefficient cc;
    int n = 0;
    struct Offset {
        CorrelationCoefficient cc;
        int n = 0;
    };
    std::array<Offset, OFFSETS> offset;
    // For the radial mismatch: the shell's mean observed intensity against the mean
    // intensity of the already-scaled model. See ModelDataCCShell::i_over_model.
    double sum_I = 0, sum_I_model = 0;
    // R-free by shell, on the reflections and the scaled model of the overall r_free
    double free_num = 0, free_den = 0;
    int n_free = 0;
};

ModelValidationResult::ModelDataCCShell cc_shell(float d_min, const ShellSums &s) {
    const double cc = s.cc.GetCC();
    std::vector<double> z_null;
    for (const ShellSums::Offset &o : s.offset) {
        const double c = o.cc.GetCC();
        if (o.n > 3 && std::fabs(c) < 1.0)
            z_null.push_back(std::atanh(c));
    }
    double sigma = NAN, cc_null = NAN;
    // Below four reflections there is no score to give, and a correlation of exactly +-1 has
    // no finite one.
    if (s.n > 3 && std::fabs(cc) < 1.0 && z_null.size() >= 2) {
        const auto [z_mean, z_sd] = mean_sd(z_null);
        cc_null = std::tanh(z_mean);
        sigma = (std::atanh(cc) - z_mean) / std::max(z_sd, 1.0 / std::sqrt(s.n - 3.0));
    }
    return {d_min, cc, s.n, sigma, cc_null, s.sum_I_model > 0.0 ? s.sum_I / s.sum_I_model : NAN,
            s.free_den > 0.0 ? s.free_num / s.free_den : NAN, s.n_free};
}

// CC(model, data) by resolution shell.
// The correlation of the merged intensities with |F_model|^2, binned on the merge table's own
// shells so the two tables line up row for row. Nearly free: the scaled Fmodel is already here,
// fitted with the eleven parameters above and nothing more, and this is the statistic it is best
// suited to. See the note on cc_model_shells in ModelValidation.h for what it can and cannot
// decide - it is a one-sided test, and it only ever argues for MORE resolution.
//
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
void score_cc_by_shell(const ModelFitter &fitter, const gemmi::AsuData<std::complex<float>> &fmodel,
                       const std::vector<MatchedReflection> &matched, const std::vector<float> &shell_d_min,
                       ModelValidationResult &result) {
    const std::vector<gemmi::Miller> offsets = nearest_offsets();
    std::unordered_map<long, double> model_i;   // |F_model|^2 / epsilon, keyed in the model's ASU
    model_i.reserve(fmodel.v.size());
    for (const auto &hv : fmodel.v)
        model_i[hkl_key(hv.hkl)] = std::norm(hv.value) / fitter.gops.epsilon_factor(hv.hkl);
    std::vector<ShellSums> shells(shell_d_min.size());
    CorrelationCoefficient overall_cc;
    for (const MatchedReflection &r : matched) {
        const size_t bin = shell_of(shell_d_min, r.obs->d);
        if (bin >= shells.size())
            continue;
        ShellSums &s = shells[bin];
        if (r.obs->free) {
            s.free_num += std::fabs(r.obs->F - std::abs(r.f_model));
            s.free_den += r.obs->F;
            ++s.n_free;
        }
        if (!std::isfinite(r.obs->I))
            continue;
        const double Ic = std::norm(r.f_model);   // |F_model|^2
        const double eps = fitter.gops.epsilon_factor(r.hkl);
        const double I = r.obs->I / eps;
        s.cc.Add(I, Ic / eps);
        for (int o = 0; o < OFFSETS; o++) {
            const gemmi::Miller q{r.hkl[0] + offsets[o][0], r.hkl[1] + offsets[o][1], r.hkl[2] + offsets[o][2]};
            const auto m = model_i.find(hkl_key(fitter.asu.to_asu(q, fitter.gops).first));
            if (m == model_i.end())
                continue;
            s.offset[o].cc.Add(I, m->second);
            ++s.offset[o].n;
        }
        s.sum_I += r.obs->I;
        s.sum_I_model += Ic;
        ++s.n;
        overall_cc.Add(I, Ic / eps);
        ++result.cc_model_n;
    }
    for (size_t i = 0; i < shells.size(); i++)
        result.cc_model_shells.push_back(cc_shell(shell_d_min[i], shells[i]));
    result.cc_model_overall = overall_cc.GetCC();
    const ModelValidationResult::ModelDataCCShell &outermost = result.cc_model_shells.back();
    fitter.logger.Info("Model validation: CC(model,data) overall {:.3f} on {} reflections; "
                       "outermost shell {:.2f} A: {:.3f} on {} ({:+.1f} sigma)",
                       result.cc_model_overall, result.cc_model_n, outermost.d_min, outermost.cc, outermost.n,
                       outermost.sigma);
}

// The same R with the radial profile taken out, and how much of it there was.
// R of the fit is what the maps are made of and is read WITHIN a run; this is the one to read
// BETWEEN two. The scale the maps use can only bend as k*exp(-B s^2) (see the note in
// ModelFitter::Fit, and the reason it stays that way), so where two reductions of one crystal differ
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
void score_shell_scaled_r(const std::vector<MatchedReflection> &matched, const std::vector<float> &shell_d_min,
                          ModelValidationResult &result, Logger &logger) {
    std::vector<double> sum_oc(shell_d_min.size(), 0), sum_cc(shell_d_min.size(), 0);
    for (const MatchedReflection &r : matched) {
        const size_t bin = shell_of(shell_d_min, r.obs->d);
        if (bin >= sum_oc.size()) continue;
        sum_oc[bin] += r.obs->F * std::abs(r.f_model);
        sum_cc[bin] += static_cast<double>(std::abs(r.f_model)) * std::abs(r.f_model);
    }
    // The shell's scale by least squares on its own reflections. One parameter per shell against
    // the thousands of reflections in it, so scoring the same reflections it was fitted on lowers
    // R by far less than the difference it is there to expose.
    std::vector<double> ln_k;
    for (size_t i = 0; i < sum_oc.size(); i++)
        if (sum_cc[i] > 0 && sum_oc[i] > 0)
            ln_k.push_back(std::log(sum_oc[i] / sum_cc[i]));
    double num = 0, den = 0, plain_num = 0, plain_den = 0;
    int n_scored = 0;
    for (const MatchedReflection &r : matched) {
        const size_t bin = shell_of(shell_d_min, r.obs->d);
        if (bin >= sum_oc.size()) continue;
        const double Fo = r.obs->F, Fc = std::abs(r.f_model);
        const double k = (sum_cc[bin] > 0 && sum_oc[bin] > 0) ? sum_oc[bin] / sum_cc[bin] : 1.0;
        num += std::fabs(Fo - k * Fc);
        den += Fo;
        plain_num += std::fabs(Fo - Fc);
        plain_den += Fo;
        ++n_scored;
    }
    if (!(den > 0) || ln_k.size() < 2)
        return;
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
void log_radial_mismatch(const ModelValidationResult::ModelDataCCShell &outermost, Logger &logger) {
    if (std::isfinite(outermost.i_over_model))
        logger.Info("Model validation: <I>/<I_model> after the model's own scale, anisotropic B and "
                    "bulk solvent runs to {:.2f} in the outermost shell ({:.2f} A) - the part of "
                    "this run's resolution dependence the model does not agree with, and the only "
                    "check on it that is not blind to a factor shared by a whole ASU group",
                    outermost.i_over_model, outermost.d_min);
}

// --- the maps ---

// One observed reflection of the maps.
struct MapTerm {
    gemmi::Miller hkl;
    double fo, fc, phi;
    bool free;
    double inv_d2;
    double m, d;          // SigmaAWeight
    float fwt, delfwt;    // 2mFo-DFc and mFo-DFc
};

// sigma_A weighting: the maps are 2mFo-DFc and mFo-DFc, not 2Fo-Fc and Fo-Fc.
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
std::vector<MapTerm> weight_map_terms(const std::vector<MatchedReflection> &matched, const ModelFitter &fitter,
                                      SigmaAResult &sigma_a) {
    std::vector<SigmaAReflection> refl;
    for (const MatchedReflection &r : matched)
        refl.push_back({r.obs->F, std::abs(r.f_model), fitter.cell.calculate_1_d2(r.hkl),
                        fitter.gops.epsilon_factor(r.hkl), fitter.gops.is_reflection_centric(r.hkl), r.obs->free});
    sigma_a = EstimateSigmaA(refl, fitter.cell);

    std::vector<MapTerm> terms;
    for (size_t i = 0; i < matched.size(); i++) {
        const double fo = refl[i].f_obs, fc = refl[i].f_calc;
        const double m = sigma_a.weight[i].m, D = sigma_a.weight[i].d;
        // A centric reflection's phase is either exactly right or 180 degrees wrong, never in
        // between, so its bias-free coefficient is mFo and not 2mFo - DFc.
        const auto fwt = static_cast<float>(refl[i].centric ? m * fo : 2 * m * fo - D * fc);
        const auto delfwt = static_cast<float>(m * fo - D * fc);
        terms.push_back({matched[i].hkl, fo, fc, std::arg(matched[i].f_model), refl[i].free, refl[i].inv_d2, m, D,
                         fwt, delfwt});
    }
    return terms;
}

// The mean height of a map at the atoms of `st`, in units of its RMS (a real map peaks there).
double mean_density_at_atoms(const gemmi::Grid<float> &map, const gemmi::Structure &st) {
    const double rms = map_rms(map);
    double s = 0;
    int n = 0;
    for (const gemmi::Model &m : st.models)
        for (const gemmi::Chain &ch : m.chains)
            for (const gemmi::Residue &r : ch.residues)
                for (const gemmi::Atom &a : r.atoms) {
                    s += map.interpolate_value(a.pos, MAP_INTERPOLATION_ORDER);
                    ++n;
                }
    return (n > 0 && rms > 0) ? (s / n) / rms : 0;
}

// Make the 2mFo-DFc and the anomalous map and read both at the atoms of `st`. Returns the anomalous map's
// coefficients, for the maps file. Nothing here reads the difference map: its coefficients go to the file, the
// map is not made.
gemmi::AsuData<std::complex<float>> score_maps(const std::vector<MapTerm> &terms, const ModelFit &fit,
                                               const std::vector<MergedReflection> &merged,
                                               const gemmi::SpaceGroup *data_sg, ModelStructureFactorsGPU *gpu,
                                               gemmi::Structure &st, ModelValidationResult &result) {
    // --- anomalous difference map, where the merge kept the Bijvoet split ---
    // Coefficients F(+) - F(-) carried on the model phase turned back by 90 degrees. Its peaks sit on
    // the anomalous scatterers, so reading the map at each of the model's own atoms names them,
    // rather than leaving a list of coordinates for someone to look up.
    // Following ANODE, Thorn & Sheldrick (2011) J. Appl. Cryst. 44, 1285-1287
    // It shares nothing with the 2mFo-DFc map but what they read, so it is made on a thread of its own beside it.
    std::future<gemmi::AsuData<std::complex<float>>> anomalous = std::async(std::launch::async, [&] {
        return score_anomalous_map(merged, data_sg, result.indexing_op, fit.fmodel, gpu, st, result);
    });

    gemmi::AsuData<std::complex<float>> map2fofc;
    map2fofc.unit_cell_ = fit.fmodel.unit_cell_;
    map2fofc.spacegroup_ = fit.fmodel.spacegroup_;
    for (const MapTerm &t : terms)
        map2fofc.v.push_back({t.hkl, t.fwt * std::polar(1.0f, static_cast<float>(t.phi))});
    result.mean_atom_density_sigma = mean_density_at_atoms(map_from_coefficients(map2fofc, gpu), st);
    return anomalous.get();
}

// The enantiomorph, now that there is something to decide it on.
// Two things have to hold before the model's hand is written on these data. The model has to
// describe them at all - the label is an assertion about the crystal, and a model that fits no
// better than its own random placements is in no position to make one. And the anomalous map, the
// only measurement here that is sensitive to the hand at all, must not contradict it: R-free
// cannot (measured, inverting the model through the origin moves R-work by less than 1e-4, because
// |F(h)| of the inverted structure is |F(-h)| = |F(h)| on Friedel-averaged data), so where the
// anomalous differences do say something they say it alone, and they get a veto.
// The veto is the hand's: a pair such as I23 and I2(1)3 is one hand, told apart by the screws in the
// model's structure factors, which the fit has already weighed.
void decide_enantiomorph(const gemmi::SpaceGroup &sg, const gemmi::SpaceGroup *data_space_group,
                         ModelValidationResult &result, Logger &logger) {
    result.adopted_model_enantiomorph = result.model_enantiomorph_candidate && result.model_fits
                                        && !(sg.is_enantiomorphic() && result.anomalous_hands_disagree);
    if (result.model_enantiomorph_candidate && !result.adopted_model_enantiomorph)
        logger.Warning("Model validation: the model asserts its group {} against the data's {}, "
                       "and that assertion is NOT taken up: {}. The reflections are written in the "
                       "group they were merged in",
                       sg.hm, data_space_group != nullptr ? data_space_group->hm : "?",
                       result.anomalous_hands_disagree
                           ? "the anomalous density at the model's atoms is inverted"
                           : "the model does not fit these data");
}

// The group the REFLECTIONS end up in, which is the model's only where its hand was adopted -
// AdoptModelFrame decides this the same way. An enantiomorphic pair indexes
// identically, so the coefficients are the same numbers either way and only the label moves;
// but the two groups have different screw translations, so a reader that expands symmetry out
// of this file works in the wrong one if the label disagrees with the .mtz beside it.
const gemmi::SpaceGroup *written_group(const ModelValidationResult &result, const gemmi::SpaceGroup *sg,
                                       const gemmi::SpaceGroup *data_space_group) {
    if (result.adopted_model_enantiomorph)
        return sg;
    // No data group means the caller merged in P1, and P1 is what the
    // reflection files beside this one carry - not the model's group.
    return data_space_group != nullptr ? data_space_group : gemmi::find_spacegroup_by_number(1);
}

// --- the map coefficients, so the maps can be re-opened / rebuilt in Coot etc. ---

// A phase in degrees as an MTZ 'P' column carries it: [0, 360), the convention those columns carried before
// sigma_A weighting: std::arg returns (-180, 180] and a P column is not supposed to - nor 360 itself, which the
// rounding to float can give.
float mtz_phase(double deg) {
    const auto f = static_cast<float>(deg - 360.0 * std::floor(deg / 360.0));
    return f < 360.0f ? f : 0.0f;
}

// The factor by which the overall anisotropy `b_aniso` of the scale (AnisotropicPart) scales a reflection. The
// coefficients in the file have it divided out, as phenix.refine's are: left in, it stretches every atom along
// the data's weak direction. The map the validation reads keeps the observed scale.
double anisotropic_scale(const gemmi::SMat33<double> &b_aniso, const gemmi::Miller &hkl) {
    return std::exp(-0.25 * b_aniso.r_u_r(hkl));
}

void add_observed_rows(MtzTable &mtz, const std::vector<MapTerm> &terms, const gemmi::SMat33<double> &b_aniso) {
    for (const MapTerm &t : terms) {
        const double k_aniso = anisotropic_scale(b_aniso, t.hkl);
        const double fwt = t.fwt / k_aniso, delfwt = t.delfwt / k_aniso;
        const double deg = t.phi * 180.0 / PI;
        // A negative coefficient is written as its magnitude on the phase turned by 180 degrees: an MTZ
        // amplitude column is non-negative by convention, and not every reader accepts otherwise.
        const float phwt = mtz_phase(fwt < 0 ? deg + 180.0 : deg);
        const float phdelwt = mtz_phase(delfwt < 0 ? deg + 180.0 : deg);
        const float row[] = {static_cast<float>(t.hkl[0]), static_cast<float>(t.hkl[1]), static_cast<float>(t.hkl[2]),
                             static_cast<float>(t.fo), static_cast<float>(t.fc), mtz_phase(deg),
                             static_cast<float>(std::abs(fwt)), phwt,
                             static_cast<float>(std::abs(fwt)), phwt,
                             static_cast<float>(std::abs(delfwt)), phdelwt,
                             static_cast<float>(t.m),
                             t.free ? 0.0f : 1.0f};
        for (size_t c = 0; c < mtz.columns.size(); c++)
            mtz.columns[c].values.push_back(row[c]);
    }
}

// The anomalous difference map's coefficients, sigma-weighted as the map is read (ANOM/PHANOM, as phenix.maps
// names them), on the reflections that have a Bijvoet pair; missing (NaN) on the others. No columns where there
// are no pairs.
void add_anomalous_columns(MtzTable &mtz, const std::vector<MapTerm> &terms,
                           const gemmi::AsuData<std::complex<float>> &anomalous) {
    if (anomalous.v.empty())
        return;
    std::unordered_map<long, std::complex<float>> anom_by_hkl;
    for (const auto &hv : anomalous.v)
        anom_by_hkl[hkl_key(hv.hkl)] = hv.value;
    MtzTable::Column anom{"ANOM", 'F', 1, {}}, phanom{"PHANOM", 'P', 1, {}};
    for (const auto &t : terms) {
        const auto it = anom_by_hkl.find(hkl_key(t.hkl));
        const float nan = std::numeric_limits<float>::quiet_NaN();
        anom.values.push_back(it == anom_by_hkl.end() ? nan : std::abs(it->second));
        phanom.values.push_back(it == anom_by_hkl.end() ? nan : mtz_phase(std::arg(it->second) * 180.0 / PI));
    }
    mtz.columns.push_back(std::move(anom));
    mtz.columns.push_back(std::move(phanom));
}

// FWT/PHWT filled, after the observed rows, at the reflections of the data's resolution range the data do
// not have, with D Fc - the reflection's expected value given the model - as the phenix.maps
// documentation describes its filled map ("missing Fobs filled with DFcalc"), D that of the observed reflection nearest in resolution;
// FWT_no_fill/PHWT_no_fill, the difference map and every other column missing there.
void add_filled_rows(MtzTable &mtz, const std::vector<MapTerm> &terms, const ModelFit &fit,
                     const gemmi::UnitCell &cell, const gemmi::SMat33<double> &b_aniso) {
    std::vector<std::pair<double, double>> d_by_s;   // (1/d^2, D) of the observed reflections, by resolution
    for (const MapTerm &t : terms)
        d_by_s.emplace_back(t.inv_d2, t.d);
    std::sort(d_by_s.begin(), d_by_s.end());
    const float nan = std::numeric_limits<float>::quiet_NaN();
    for (const auto &hv : fit.fmodel.v) {
        const double s = cell.calculate_1_d2(hv.hkl);
        if (d_by_s.empty() || s < d_by_s.front().first || s > d_by_s.back().first
            || fit.obs_by_hkl.count(hkl_key(hv.hkl)) > 0)
            continue;
        auto it = std::lower_bound(d_by_s.begin(), d_by_s.end(), std::make_pair(s, -1.0));
        if (it == d_by_s.end() || (it != d_by_s.begin() && s - std::prev(it)->first < it->first - s))
            --it;
        const float phi_deg = mtz_phase(std::arg(hv.value) * 180.0 / PI);
        const float row[] = {static_cast<float>(hv.hkl[0]), static_cast<float>(hv.hkl[1]),
                             static_cast<float>(hv.hkl[2]), nan, std::abs(hv.value), phi_deg,
                             static_cast<float>(it->second * std::abs(hv.value)
                                                / anisotropic_scale(b_aniso, hv.hkl)), phi_deg};
        for (size_t c = 0; c < mtz.columns.size(); c++)
            mtz.columns[c].values.push_back(c < std::size(row) ? row[c] : nan);
    }
}

// `space_group`: the group the REFLECTIONS end up in.
MtzTable map_coefficients_table(const std::vector<MapTerm> &terms,
                                const gemmi::AsuData<std::complex<float>> &anomalous, const ModelFit &fit,
                                const gemmi::UnitCell &cell, const gemmi::SpaceGroup &space_group,
                                double wavelength_A) {
    MtzTable mtz;
    mtz.space_group_name = space_group.xhm();
    mtz.unit_cell = UnitCell{static_cast<float>(cell.a), static_cast<float>(cell.b), static_cast<float>(cell.c),
                             static_cast<float>(cell.alpha), static_cast<float>(cell.beta),
                             static_cast<float>(cell.gamma)};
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

    const gemmi::SMat33<double> b_aniso = AnisotropicPart(fit.b_star, cell);
    add_observed_rows(mtz, terms, b_aniso);
    add_anomalous_columns(mtz, terms, anomalous);
    add_filled_rows(mtz, terms, fit, cell, b_aniso);
    return mtz;
}

// --- the log's account of it ---

void log_result(const ModelValidationResult &result, const SigmaAResult &sigma_a, bool maps_superseded,
                Logger &logger) {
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
}

// ValidateAgainstModel() with the rigid body, the structure factors and the maps on the GPU where there is a card
// to take them (plan_engines), on the CPU otherwise - for the whole validation either way.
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
                               const gemmi::Structure *placed) {
    ModelValidationResult result;
    result.model_name = model.name;

    ModelState mdl;   // the real model, the one the maps and the report describe
    const gemmi::SpaceGroup *sg = take_model(model, placed, mdl.st, result.failure_reason);
    if (sg == nullptr) {
        logger.Error("Model validation: {}", result.failure_reason);
        return result;
    }
    result.model_space_group_number = sg->number;
    result.model_enantiomorph_candidate = is_label_candidate(data_space_group, *sg, logger);

    // Resolution limit from the data (the merged set is already resolution-trimmed).
    const double d_min = finest_resolution(merged);
    if (d_min <= 0.0) {
        result.failure_reason = "the merged reflections carry no resolution";
        logger.Error("Model validation: {}", result.failure_reason);
        return result;
    }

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
    const std::vector<gemmi::Op> twin_laws =
        ReindexAmbiguityOperators(cell, data_space_group != nullptr ? *data_space_group : *sg);
    std::vector<gemmi::Op> reindex_ops = probe_indexing_ambiguity ? twin_laws : std::vector<gemmi::Op>{};

    // --- same lattice, whose description of it? ---
    std::vector<gemmi::Mat33> images;
    if (!put_in_data_cell(merged, cell, data_space_group, placed != nullptr, d_min, nthreads, logger, mdl.st, sg,
                          reindex_ops, images, result))
        return result;
    const gemmi::UnitCell &ucell = mdl.st.cell;
    logger.Info("Model validation: {} atoms, cell a={:.2f} b={:.2f} c={:.2f}, sg {}, to {:.2f} A",
                gemmi::count_atom_sites(mdl.st.models[0]), ucell.a, ucell.b, ucell.c, sg->hm, d_min);

    // Whether the model is asked to fit at all, and the resolution its null is scored to, which the null's
    // structure-factor engine is sized for.
    const bool decision_pending = schedule.fit_test && result.fit_not_tested_reason.empty();
    const double null_d_min = decision_pending ? null_resolution(merged, d_min) : d_min;

    ValidationEngines engines;
#ifdef JFJOCH_USE_CUDA
    if (get_gpu_count() > 0)
        engines = plan_engines(mdl.st.models[0], ucell, *sg, merged, reindex_ops, d_min, null_d_min, schedule,
                               nthreads, logger);
#endif
    // The real model's grids, where its structure factors are made on the CPU, are held for as long as the
    // validation runs, beside the run's own bytes (HostWorkerPool::Held): the null's replicates below, and any
    // other worker, take only what the two leave of the host budget.
    ModelStructureFactorsGPU *sf_gpu = engines.StructureFactorsTo(d_min);
    const HostWorkerPool::Held model_grids(
            HostWorkerPool::Instance(),
            sf_gpu == nullptr ? MODEL_FACTORS_BYTES_PER_GRID_POINT * ModelGridPoints(ucell, sg, d_min) : 0);

    const ModelFitter fitter{ucell, *sg, engines, nthreads, logger};
    // The model's structure factors are made beside the reservation of the rigid body's and the scale
    // fits' engines, which does not need them.
    std::future<void> model_factors = std::async(std::launch::async, [&] { fitter.ComputeFactors(mdl, d_min); });
#ifdef JFJOCH_USE_CUDA
    reserve_fit_engines(engines, merged.size());
#endif
    model_factors.get();

    // --- indexing (merohedral) ambiguity: the probe over the candidates ---
    const std::vector<gemmi::Position> as_read = ModelPositions(mdl.st.models[0]);
    IndexingProbe indexing;
    if (!reindex_ops.empty())
        indexing = fitter.ProbeIndexing(mdl, merged, reindex_ops);
    const bool relabelled = !(indexing.op == gemmi::Op::identity());
    const std::vector<MergedReflection> reindexed =
        relabelled ? ReindexReflections(merged, indexing.op) : std::vector<MergedReflection>{};
    const std::vector<MergedReflection> &obs = relabelled ? reindexed : merged;
    // The probe's identity fit is the fit to `obs` exactly when the identity won: same structure factors
    // (nothing has moved the model since), same reflections.
    if (relabelled)
        indexing.identity_fit.reset();

    // A second validation is allowed beside this one where PlanModelValidationGPU says it fits.
    if (schedule.on_forecast)
        schedule.on_forecast({result.change_of_basis_op, indexing.op, result.model_enantiomorph_candidate,
                              engines.may_run_beside, engines.plan.most_on_a_card});

    // --- does the model fit at all? ---
    // Asked of every model, whether or not it claims anything about the written reflections: the
    // answer is also what says whether the model was placed at all, and a model the rigid body could
    // not place is searched for by molecular replacement instead (Rugnux). Only a validation whose
    // verdict is taken from another one (KeepModelVerdict), or that is not wanted (a placement already
    // judged elsewhere, scored for its maps), skips it.
    std::optional<ModelNull> null;
    if (decision_pending) {
        logger.Info("Model validation: scoring the fit against a null of {} random placements of the same "
                    "model", NULL_REPLICATES);
        null.emplace(fitter, mdl.st, images, twin_laws, reindex_ops, merged, null_d_min, d_min);
    }
    // The real model is placed while they run; what is compared with them is read off it below.
    Placement real = fitter.PlaceAndFit(mdl, obs, std::move(indexing.identity_fit), d_min);
    if (null) {
        judge_fit(*null, indexing.op, merged, obs, as_read, d_min, mdl, real, result);
    } else if (!result.fit_not_tested_reason.empty()) {
        logger.Warning("Model validation: whether the model fits was not tested: {}", result.fit_not_tested_reason);
    } else {
        logger.Info("Model validation: no null here - the verdict is another validation's; R-work {:.4f}, "
                    "R-free {:.4f}", real.fit.r_work, real.fit.r_free);
    }

    // --- what the fit says ---
    record_placement(real, result);
    const ModelFit &fit = real.fit;
    const std::vector<MatchedReflection> matched = matched_reflections(fit);
    if (twin_law != nullptr)
        score_twin_target(*twin_law, fitter, fit.fmodel, matched, result);
    if (!report_shell_d_min.empty()) {
        score_cc_by_shell(fitter, fit.fmodel, matched, report_shell_d_min, result);
        score_shell_scaled_r(matched, report_shell_d_min, result, logger);
        log_radial_mismatch(result.cc_model_shells.back(), logger);
    }
    SigmaAResult sigma_a;
    const std::vector<MapTerm> terms = weight_map_terms(matched, fitter, sigma_a);
    result.mean_fom = sigma_a.mean_fom;
    result.sigma_a_shells = sigma_a.shells;

    // --- the maps ---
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
    gemmi::AsuData<std::complex<float>> anomalous;
    if (!maps_superseded)
        anomalous = score_maps(terms, fit, merged, data_space_group != nullptr ? data_space_group : sg, sf_gpu,
                               mdl.st, result);

    decide_enantiomorph(*sg, data_space_group, result, logger);

    if (!maps_superseded) {
        result.maps = std::make_shared<ModelMaps>();
        result.maps->coefficients = map_coefficients_table(terms, anomalous, fit, ucell,
                                                            *written_group(result, sg, data_space_group), wavelength_A);
    }

    result.ok = true;
    // The placed coordinates, for the caller to write out beside the maps once the frame is settled, with the model's
    // TLS groups moved as its chains were.
    PlaceTlsGroups(placed != nullptr ? *placed : model.structure, mdl.st);
    result.placed_model = std::make_shared<gemmi::Structure>(mdl.st);
    log_result(result, sigma_a, maps_superseded, logger);
    return result;
}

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
                        placed);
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
                    nthreads, wavelength_A, report_shell_d_min, schedule, twin_law, placed);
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
                                       placed_elsewhere, nullptr, w.placed.get()).failure_reason;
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
            failure = Validate(fake, cell, *model, quiet, nullptr, true, nthreads, 0.0, {}, {}, nullptr,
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
    const double d_min = finest_resolution(merged);
    if (sg == nullptr || d_min <= 0.0) {
        result.failure_reason = "no space group or no resolution";
        return result;
    }

    // F_calc and F_mask to the data's resolution, as the validation computes them (ModelFitter::ComputeFactors).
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
    if (gpu != nullptr)
        on_gpu([&] { gpu->Compute(st.models[0], fcalc, fmask); });
#else
    (void) logger;
    (void) gpu_resident_bytes;
#endif
    if (gpu == nullptr) {
        ModelFactorGrids grids(st, d_min, nthreads);
        fmask = grids.Fmask(st.models[0], nthreads);
        fcalc = grids.Fcalc(st.models[0], nthreads);
    }

    // With the bulk solvent the placement was scored with: the overall scale and the anisotropic B are
    // real and positive and leave the phases where they are, so the solvent is all of ModelFitter::Fit's scaling
    // that the map's phases see.
    gemmi::AsuData<std::complex<float>> fmodel = fcalc;
    gemmi::Scaling<float> scaling(st.cell, sg);
    scaling.use_solvent = true;
    scaling.k_sol = k_sol;
    scaling.b_sol = b_sol;
    scaling.scale_data(fmodel, &fmask);

    score_anomalous_map(merged, &data_space_group, gemmi::Op::identity(), fmodel, gpu, st, result);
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
        if (target.is_crystal())
            RefractionalizeInto(st, target);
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
