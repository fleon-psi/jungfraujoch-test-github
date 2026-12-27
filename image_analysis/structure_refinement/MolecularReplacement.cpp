// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "MolecularReplacement.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cmath>
#include <future>
#include <functional>
#include <numeric>
#include <optional>
#include <map>
#include <mutex>
#include <tuple>
#include <random>
#include <unordered_map>


#include <gemmi/modify.hpp>      // remove_hydrogens, remove_alternative_conformations
#include <gemmi/polyheur.hpp>    // setup_entities, remove_ligands_and_waters
#include <gemmi/dencalc.hpp>     // DensityCalculator
#include <gemmi/it92.hpp>        // IT92 x-ray form factors
#include <gemmi/scaling.hpp>     // Scaling (bulk solvent + anisotropic B)
#include <gemmi/twin.hpp>        // find_twin_laws
#include <gemmi/asudata.hpp>     // ReciprocalAsu

#include "../../common/JFJochMath.h"   // PI
#include "../../common/Logger.h"
#include "../../common/CUDAWrapper.h"   // get_gpu_count, get_gpu, set_gpu
#include "../../common/HostMemory.h"
#include "../../common/ParallelFor.h"
#include "ModelFFT.h"
#include "ModelGrid.h"
#include "ModelScaling.h"
#include "ModelValidation.h"
#include "PortableRandom.h"
#include "RigidBodyRefine.h"
#include "RefinementADP.h"   // PlaceTlsGroups
#include "MolecularReplacementGPU.h"
#ifdef __APPLE__
#include "MolecularReplacementMetal.h"
#endif
#ifdef JFJOCH_USE_CUDA
#include "RigidBodyGPU.h"
#include "RigidBodyGPUEngine.h"
#include "ModelStructureFactorsGPU.h"
#include "ModelScaleGPU.h"
#include "../../common/JFJochException.h"
#include "../indexing/CUDAMemHelpers.h"   // cuda_trim_allocation_pool
#endif

namespace {

using Table = gemmi::IT92<float>;

// The search's resolution range: the low-resolution end is where the bulk solvent, which the search
// does not model, stops dominating; the high-resolution end is where a predicted model still agrees
// with the crystal's structure in its details.
constexpr double SEARCH_D_MIN = 4.0;
constexpr double SEARCH_D_MAX = 12.0;
constexpr int SEARCH_BINS = 10;
constexpr double ROTATION_STEP_DEG = 6.0;
// How many reflections ahead the rotation function prefetches the transform (4 to 8 are equally fast), and
// from what size of the transform on: a smaller one is mostly in the caches, where prefetching only costs
// (on an Apple M6: 30% slower at 50 MB, even at ~150 MB, 1.75x faster at 835 MB).
constexpr size_t ROTATION_PREFETCH_AHEAD = 4;
constexpr size_t ROTATION_PREFETCH_MIN_BYTES = 256 * 1024 * 1024;
// Orientations the translation function is run for, per merge, and placements per space group taken
// through the rigid body.
constexpr int TRANSLATION_ROTATIONS = 50;
constexpr int RESCORED_PER_GROUP = 3;
// Hill-climbing steps per step size of a rotation-function peak's refinement.
constexpr int PEAK_REFINE_ITERATIONS = 4;
// The resolution the placements are refined and scored to: whether a model sits in the right place
// is a low-resolution question, the rigid body's ladder ends at 3.5 A anyway, and every R-factor of
// the comparison is made to the same limit.
constexpr double SCORE_D_MIN = 3.0;
// The likelihood a placement is judged by is summed over the reflections to LLG_D_MIN - finer than the
// search, where the information a small cell's few reflections hold is - or over as many as LLG_TERMS.
constexpr double LLG_D_MIN = 2.5;
constexpr size_t LLG_TERMS = 20000;

// The decision. A translation-function peak this many standard deviations above the function's mean
// is a solution, where the model packs and one copy fits the cell; the McCoy et al. (2007) J. Appl.
// Cryst. 40, 658-674 convention for a single-copy search, taken over to this Z-score's own null on
// the Crowther & Blow function (measured: the highest peak of a wrong orientation reads 4-6).
constexpr double TF_Z_PLACED = 8.0;
constexpr double CLASH_MAX = 0.05;
// Matthews (1968) J. Mol. Biol. 33, 491-497: protein crystals have Vm of about 1.7 to 3.5 A^3/Da.
// Below VM_MIN one copy does not fit the cell.
constexpr double VM_MIN = 1.5;
// Copies are searched for one after another up to the largest copy number at least this probable
// (MatthewsProbabilities); a copy is kept where its translation function stands out beside the copies
// already placed, it packs, and the R-free of all of them drops by at least COPY_R_FREE_GAIN.
constexpr double MATTHEWS_P_MIN = 0.01;
constexpr double COPY_R_FREE_GAIN = 0.01;
// The translation-function peaks of a further copy its assembly correlation is computed for.
constexpr size_t COPY_TRIALS = 10;
constexpr double DALTON_PER_RESIDUE = 110.0;
// How far below every other candidate of its merge the chosen one's R-free must be.
constexpr double R_FREE_MARGIN = 0.03;
// The null (as in model validation): the same model refitted from random orientations about its
// centroid, at a coarse limit, and how far above that the real placement's R-work has to sit.
constexpr int NULL_REPLICATES = 9;
constexpr unsigned NULL_SEED = 20261011;
constexpr double NULL_D_MIN = 3.5;
// 3 sd of the null, one-sided, allowing for its mean and sd being estimated from NULL_REPLICATES draws:
// a new draw lies t(n-1) sqrt(1 + 1/n) sample sds above their mean at that probability, 4.28 x 1.054 for
// n = 9 - the gate model validation's fit is read at (ModelValidation.cpp, MODEL_FIT_SIGMA).
constexpr double NULL_SIGMA_MIN = 4.51;
// A model whose expected log-likelihood gain (ExpectedLogLikelihoodGain) is below this is not searched for. The
// lowest of a model the search did place, over 193 survey sets: 26; every PAE domain below 24 placed nowhere.
constexpr double ELLG_MIN = 10.0;
// tNCS by half a lattice vector v: copies v apart make the reflections with h.v half-integral weak, and a
// placement moved by (v + o) / 2, o an origin shift of the group, fits the strong ones as well as the right one
// does; only the weak ones tell them apart. A placement is compared with every such move of itself, each refined,
// on those reflections (R_tncs_weak), and the best is taken where it fits them better than every other by
// PAIRED_Z_MIN standard errors of the paired difference (paired_z); where it does not, the placement is not
// decided on. A vector is taken as half-integral within TNCS_HALF_TOLERANCE.
// The modulation of the intensities by tNCS following Read, Adams & McCoy (2013) Acta Cryst. D69, 176-183
constexpr double TNCS_HALF_TOLERANCE = 0.05;
// The chosen copies carried into a group with tNCS rule it out only where they fit the data themselves: a
// placement at R-free CARRY_R_FREE_MAX or above, little better than a model at random, is not the crystal, and
// how it reads in another group says nothing about that group.
constexpr double CARRY_R_FREE_MAX = 0.50;
// Two placements with as many copies within R_FREE_MARGIN of each other: the one that fits every reflection
// better by this many standard errors of the paired difference (paired_r_z) is taken; the same for a placement
// and its moves by half a tNCS vector, on the reflections the vector weakens.
constexpr double PAIRED_Z_MIN = 3.0;

double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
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

// A rotation by `deg` about Cartesian axis 0, 1 or 2.
gemmi::Mat33 axis_rotation(int axis, double deg) {
    const double c = std::cos(deg * PI / 180.0), s = std::sin(deg * PI / 180.0);
    if (axis == 0)
        return {1, 0, 0, 0, c, -s, 0, s, c};
    if (axis == 1)
        return {c, 0, s, 0, 1, 0, -s, 0, c};
    return {c, -s, 0, s, c, 0, 0, 0, 1};
}

double trace(const gemmi::Mat33 &m) {
    return m.a[0][0] + m.a[1][1] + m.a[2][2];
}

gemmi::Vec3 miller_vec(const std::array<int, 3> &h) {
    return {static_cast<double>(h[0]), static_cast<double>(h[1]), static_cast<double>(h[2])};
}

// h R for a symmetry operator's rotation: the index the operator takes h to.
gemmi::Miller rotated_index(const gemmi::Op &op, const gemmi::Miller &h) {
    const auto k = op.apply_to_hkl_without_division(h);
    return {{k[0] / gemmi::Op::DEN, k[1] / gemmi::Op::DEN, k[2] / gemmi::Op::DEN}};
}

long hkl_key(const gemmi::Miller &h) {
    return (static_cast<long>(h[0]) + 512) * 1048576L + (static_cast<long>(h[1]) + 512) * 1024L + (h[2] + 512);
}

int good_even_size(int n) {
    while (n % 2 != 0 || !gemmi::has_small_factorization(n))
        ++n;
    return n;
}

// --- placements scored against the data: R-work / R-free after the bulk solvent and the scale ---

struct PlacementScore {
    double r_work = 1, r_free = 1;
    double k_sol = NAN, b_sol = NAN;
    // Against the data as twinned by a law (score_placement's `law`): at the fraction that gives the lowest
    // R-work.
    double r_work_twin = NAN, r_free_twin = NAN, twin_fraction = NAN;
    // Over the reflections a tNCS vector v weakens - h.v half-integral - work and free together (score_placement's
    // `tncs`).
    double r_tncs_weak = NAN;
};

gemmi::AsuData<gemmi::ValueSigma<float>> working_amplitudes(const std::vector<MergedReflection> &merged,
                                                            const gemmi::UnitCell &cell, const gemmi::SpaceGroup &sg,
                                                            double d_min) {
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::ReciprocalAsu asu(&sg);
    gemmi::AsuData<gemmi::ValueSigma<float>> fobs;
    fobs.unit_cell_ = cell;
    fobs.spacegroup_ = &sg;
    for (const MergedReflection &r : merged) {
        if (std::isnan(r.F) || r.rfree_flag || r.d < d_min)
            continue;
        gemmi::Miller h{{r.h, r.k, r.l}};
        if (!asu.is_in(h))
            h = asu.to_asu(h, gops).first;
        fobs.v.push_back({h, {r.F, 1.0f}});
    }
    fobs.ensure_asu();
    fobs.ensure_sorted();
    return fobs;
}

// The model's Fcalc and bulk-solvent mask to d_min on the CPU, as model validation makes them.
void model_factors(const gemmi::Structure &st, double d_min, gemmi::AsuData<std::complex<float>> &fmodel,
                   gemmi::AsuData<std::complex<float>> &fmask, size_t nthreads) {
    gemmi::DensityCalculator<Table, float> dc;
    dc.d_min = d_min;
    dc.rate = 1.5;
    dc.set_grid_cell_and_spacegroup(st);
    dc.set_refmac_compatible_blur(st.models[0]);
    gemmi::Grid<float> mask;
    mask.unit_cell = dc.grid.unit_cell;
    mask.spacegroup = dc.grid.spacegroup;
    mask.set_size_from_spacing(dc.requested_grid_spacing(), gemmi::GridSizeRounding::Up);
    const std::vector<size_t> leaders = OrbitLeaders(mask, nthreads);
    PutMaskOnGrid(mask, st.models[0], leaders, nthreads);
    fmask = MapToFPhi(mask).prepare_asu_data(d_min, 0);
    PutModelDensityOnGrid(dc, st.models[0], leaders, nthreads);
    fmodel = MapToFPhi(dc.grid).prepare_asu_data(d_min, dc.blur, false, false, false);
}

// R-work and R-free of the scaled Fcalc over the reflections to d_min.
PlacementScore r_factors(const gemmi::AsuData<std::complex<float>> &fmodel, const gemmi::Scaling<float> &scaling,
                         const gemmi::SpaceGroup &sg, const std::vector<MergedReflection> &merged, double d_min,
                         const gemmi::Fractional *tncs = nullptr,
                         std::unordered_map<long, std::pair<double, double>> *residuals = nullptr) {
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::ReciprocalAsu asu(&sg);
    struct Obs {
        double f;
        bool free;
        bool weak;   // h.v half-integral
    };
    std::unordered_map<long, Obs> obs;
    for (const MergedReflection &r : merged) {
        if (std::isnan(r.F) || r.d < d_min)
            continue;
        gemmi::Miller h{{r.h, r.k, r.l}};
        if (!asu.is_in(h))
            h = asu.to_asu(h, gops).first;
        bool weak = false;
        if (tncs != nullptr) {
            const double hv = h[0] * tncs->x + h[1] * tncs->y + h[2] * tncs->z;
            weak = std::fabs(hv - std::round(hv)) > 0.25;
        }
        obs[hkl_key(h)] = {r.F, r.rfree_flag, weak};
    }
    double num_w = 0, den_w = 0, num_f = 0, den_f = 0, num_t = 0, den_t = 0;
    for (const auto &hv : fmodel.v) {
        const auto it = obs.find(hkl_key(hv.hkl));
        if (it == obs.end())
            continue;
        const double fo = it->second.f, fc = std::abs(hv.value);
        // With a tNCS vector, of the reflections it weakens only.
        if (residuals != nullptr && (tncs == nullptr || it->second.weak))
            (*residuals)[hkl_key(hv.hkl)] = {fo, std::fabs(fo - fc)};
        if (it->second.free) {
            num_f += std::fabs(fo - fc);
            den_f += fo;
        } else {
            num_w += std::fabs(fo - fc);
            den_w += fo;
        }
        if (it->second.weak) {
            num_t += std::fabs(fo - fc);
            den_t += fo;
        }
    }
    PlacementScore out;
    out.k_sol = scaling.k_sol;
    out.b_sol = scaling.b_sol;
    out.r_work = den_w > 0 ? num_w / den_w : 1;
    out.r_free = den_f > 0 ? num_f / den_f : 1;
    if (tncs != nullptr)
        out.r_tncs_weak = den_t > 0 ? num_t / den_t : 1;
    return out;
}

// Model validation's structure-factor engines on the GPU, one per group, copy count and resolution, made
// where the first placement of that kind is scored, each with the scale fit on the GPU beside it - or none,
// where there is no GPU, the cell is too small for its gridding or the two do not fit the room the search's
// plan leaves them (PlanMolecularReplacementGPU). Decided on the engine's size, so the same input always takes
// the same path.
//
// Together they keep within that room, which the rotation and translation functions' working buffers share
// (Hold). A search asks for one per group, copy count and resolution, and kept to the end of the search they
// summed to well over the card on a large cell (seven of 1.4 GB beside the rigid-body engines). So an engine,
// or a function's buffers, that do not fit beside what is held take the place of the least recently used
// engine no score is using, and wait for a score or a function to finish where every one is in use; an engine
// taken out is made again where it is next asked for. Every engine computes the same numbers whenever it is
// made, so this changes when the card holds them, not what a score gives.
#ifdef JFJOCH_USE_CUDA
std::string in_gb(size_t bytes) {
    return fmt::format("{:.2f} GB", bytes / 1e9);
}

class ScoreEngines {
public:
    struct Engine {
        std::unique_ptr<ModelStructureFactorsGPU> sf;
        // The scale fit of the reflections the engine's F_calc are matched to, on its card: FitModelScale and
        // gemmi's fit at a held solvent as ModelScaleGPU makes them - the same fits, equal to rounding.
        std::mutex scale_m;
        std::unique_ptr<CudaStream> stream;
        std::unique_ptr<ModelScaleGPU> scale;
        CudaDevicePtr<std::complex<float>> fcalc, fmask;
    };

    // The room of a merge's plan on each card, set before its placements are scored; the score engines go on
    // `card`, the search's own, and `scores`: whether they go on the GPU at all.
    void SetRoom(const std::map<int, size_t> &room, int card, bool scores) {
        std::lock_guard lock(m_);
        room_ = room;
        card_ = card;
        scores_ = scores;
    }

    bool Fits(int card, size_t bytes) {
        std::lock_guard lock(m_);
        return bytes <= Room(card);
    }

    // The engine for this kind of placement, kept on the card for as long as the returned pointer lives.
    std::shared_ptr<Engine> get(const gemmi::Structure &st, const gemmi::SpaceGroup &sg, double d_min) {
        if (get_gpu_count() == 0)
            return nullptr;
        std::unique_lock lock(m_);
        if (!scores_)
            return nullptr;
        Entry &e = engines_[{sg.xhm(), gemmi::count_atom_sites(st.models[0]), d_min}];
        e.last_use = ++clock_;
        // Made by the first to ask for it, without holding up those asking for other ones.
        cv_.wait(lock, [&] { return !e.making; });
        if (e.engine || e.refused)
            return Lease(e);
        e.making = true;
        const int card = card_;
        const size_t room = Room(card);
        lock.unlock();

        std::unique_ptr<ModelStructureFactorsGPU> sf;
        size_t points = 0, bytes = 0;
        try {
            sf = std::make_unique<ModelStructureFactorsGPU>(card, st.models[0], st.cell, sg, d_min);
            points = sf->Reflections();
            bytes = Bytes(*sf);
        } catch (const std::exception &) {
            cuda_clear_error();
            sf.reset();
        }
        lock.lock();
        if (!sf || !sf->Supported() || bytes > room) {
            e.refused = true;
            e.making = false;
            cv_.notify_all();
            return nullptr;
        }
        cv_.wait(lock, [&] { return MakeRoom(card, bytes); });
        resident_[card] += bytes;
        lock.unlock();

        std::shared_ptr<Engine> engine;
        try {
            // The functions' buffers come from the stream-ordered pool, which keeps what they gave back; the
            // structure factors are allocated outside it, and could not use it.
            cuda_trim_allocation_pool();
            sf->Reserve();
            const int device = RigidBodyGPUEngine::CurrentDevice();
            set_gpu(card);
            engine = std::make_shared<Engine>();
            engine->stream = std::make_unique<CudaStream>();
            engine->scale = std::make_unique<ModelScaleGPU>(*engine->stream, points);
            engine->fcalc = CudaDevicePtr<std::complex<float>>(points);
            engine->fmask = CudaDevicePtr<std::complex<float>>(points);
            engine->sf = std::move(sf);
            set_gpu(device);
        } catch (const std::exception &) {
            engine.reset();
            cuda_clear_error();
        }
        lock.lock();
        e.making = false;
        if (engine) {
            e.engine = std::move(engine);
            e.card = card;
            e.bytes = bytes;
        } else {
            resident_[card] -= bytes;
            e.refused = true;
        }
        cv_.notify_all();
        return Lease(e);
    }

    // What a score engine for `sf` takes: its structure factors, the scale fit and the two arrays between them.
    static size_t Bytes(const ModelStructureFactorsGPU &sf) {
        const size_t points = sf.Reflections();
        return sf.DeviceBytes() + ModelScaleGPU::DeviceBytes(points) + 2 * points * sizeof(std::complex<float>);
    }

    // `bytes` of the room on `card` for a function's working buffers, held for as long as the result lives.
    class Held {
    public:
        Held(ScoreEngines &owner, int card, size_t bytes) : owner_(owner), card_(card), bytes_(bytes) {}
        ~Held() {
            {
                std::lock_guard lock(owner_.m_);
                owner_.resident_[card_] -= bytes_;
            }
            owner_.cv_.notify_all();
        }
        Held(const Held &) = delete;
        Held &operator=(const Held &) = delete;
    private:
        ScoreEngines &owner_;
        int card_;
        size_t bytes_;
    };
    std::unique_ptr<Held> Hold(int card, size_t bytes) {
        std::unique_lock lock(m_);
        cv_.wait(lock, [&] { return MakeRoom(card, bytes); });
        resident_[card] += bytes;
        return std::make_unique<Held>(*this, card, bytes);
    }

private:
    struct Entry {
        std::shared_ptr<Engine> engine;
        bool making = false, refused = false;
        int card = 0;
        size_t bytes = 0;
        uint64_t last_use = 0;
    };

    // The entry's engine for a score: the copy it holds is what marks the engine in use, and handing it back
    // is what may let an engine or a function waiting for room in.
    std::shared_ptr<Engine> Lease(Entry &e) {
        if (!e.engine)
            return nullptr;
        return std::shared_ptr<Engine>(e.engine.get(), [this, held = e.engine](Engine *) mutable {
            {
                std::lock_guard lock(m_);
                held.reset();
            }
            cv_.notify_all();
        });
    }

    // Whether `bytes` more fit the room on the card beside what is held there, once the least recently used
    // engines no score is using have been taken out. Under m_.
    bool MakeRoom(int card, size_t bytes) {
        while (resident_[card] + bytes > Room(card)) {
            Entry *oldest = nullptr;
            for (auto &[key, entry] : engines_)
                if (entry.engine && entry.card == card && entry.engine.use_count() == 1
                    && (oldest == nullptr || entry.last_use < oldest->last_use))
                    oldest = &entry;
            if (oldest == nullptr)
                return false;
            resident_[card] -= oldest->bytes;
            oldest->engine.reset();
        }
        return true;
    }

    // Under m_.
    size_t Room(int card) const {
        const auto it = room_.find(card);
        return it == room_.end() ? 0 : it->second;
    }

    std::map<std::tuple<std::string, size_t, double>, Entry> engines_;
    std::map<int, size_t> resident_;
    std::map<int, size_t> room_;
    int card_ = 0;
    bool scores_ = false;
    uint64_t clock_ = 0;
    std::mutex m_;
    std::condition_variable cv_;
};

// The scale of `scaling`'s points fitted on the engine's card: FitModelScale's grid over the solvent box, or
// with `solvent`, the overall scale and anisotropic B at its k_sol and b_sol held.
void fit_scale_gpu(ScoreEngines::Engine &e, gemmi::Scaling<float> &scaling, const PlacementScore *solvent,
                   double b_hi, size_t nthreads) {
    const size_t n = scaling.points.size();
    std::vector<std::array<int, 3>> hkl(n);
    std::vector<double> stol2(n);
    std::vector<float> fobs(n), sigma(n);
    std::vector<std::complex<float>> fc(n), fm(n);
    for (size_t i = 0; i < n; i++) {
        const auto &p = scaling.points[i];
        hkl[i] = {p.hkl[0], p.hkl[1], p.hkl[2]};
        stol2[i] = p.stol2;
        fobs[i] = p.fobs;
        sigma[i] = p.sigma;
        fc[i] = p.fcmol;
        fm[i] = p.fmask;
    }
    std::vector<std::array<double, 6>> constraints;
    for (const gemmi::Vec6 &c : scaling.constraint_matrix)
        constraints.push_back(c);
    double frac[9];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            frac[3 * i + j] = scaling.cell.frac.mat[i][j];

    std::unique_lock lock(e.scale_m);
    const int device = RigidBodyGPUEngine::CurrentDevice();
    set_gpu(e.sf->Device());
    e.scale->SetPoints(hkl, stol2, fobs, sigma, constraints, frac);
    if (cudaMemcpyAsync(e.fcalc.get(), fc.data(), n * sizeof(std::complex<float>), cudaMemcpyHostToDevice,
                        *e.stream) != cudaSuccess
        || cudaMemcpyAsync(e.fmask.get(), fm.data(), n * sizeof(std::complex<float>), cudaMemcpyHostToDevice,
                           *e.stream) != cudaSuccess)
        throw JFJochException(JFJochExceptionCategory::GPUCUDAError, "Molecular replacement: the scale fit's upload failed");
    const auto *d_fc = reinterpret_cast<const float2 *>(e.fcalc.get());
    const auto *d_fm = reinterpret_cast<const float2 *>(e.fmask.get());
    ModelScaleParams p;
    if (solvent != nullptr) {
        scaling.k_sol = solvent->k_sol;
        scaling.b_sol = solvent->b_sol;
        p = e.scale->Fit(d_fc, d_fm, solvent->k_sol, solvent->b_sol);
    } else {
        try {
            const ModelSolventFit fit = e.scale->FitSolvent(d_fc, d_fm, b_hi);
            scaling.k_sol = fit.k_sol;
            scaling.b_sol = fit.b_sol;
            p = fit.scale;
        } catch (const ModelScaleGPUTooFewReflections &) {
            // FitModelScale walks such a grid in order, each point from where the last ended.
            set_gpu(device);
            lock.unlock();
            FitModelScale(scaling, {.b_hi = b_hi}, nthreads);
            return;
        }
    }
    set_gpu(device);
    scaling.k_overall = p.k_overall;
    scaling.b_star = {p.b_star[0], p.b_star[1], p.b_star[2], p.b_star[3], p.b_star[4], p.b_star[5]};
}
#else
class ScoreEngines {};
#endif

// The model's Fcalc and bulk-solvent mask to d_min - on the GPU where `engines` has one - scaled to the
// working amplitudes as model validation scales them (ModelValidation.cpp, fit_model), and the R-factors
// over the reflections to d_min. `solvent`: k_sol and b_sol held at its, not fitted.
// R-work and R-free against the data as twinned by `law`: |F_twin(h)|^2 = (1-a)|F(h)|^2 + a|F(law h)|^2 of the
// scaled Fcalc, one overall scale refitted at each fraction a, a scanned from 0 to 0.5 in steps of 0.01 and
// chosen on the working set.
// Following Yeates (1997) Methods Enzymol. 276, 344-358
void twin_r_factors(const gemmi::AsuData<std::complex<float>> &fmodel, const gemmi::SpaceGroup &sg,
                    const std::vector<MergedReflection> &merged, double d_min, const gemmi::Op &law,
                    PlacementScore &out) {
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::ReciprocalAsu asu(&sg);
    std::unordered_map<long, double> model_i;
    for (const auto &hv : fmodel.v)
        model_i[hkl_key(hv.hkl)] = std::norm(hv.value);
    struct Term { double fo, i1, i2; bool free; };
    std::vector<Term> terms;
    for (const MergedReflection &r : merged) {
        if (std::isnan(r.F) || r.d < d_min)
            continue;
        gemmi::Miller h{{r.h, r.k, r.l}};
        if (!asu.is_in(h))
            h = asu.to_asu(h, gops).first;
        const auto a = model_i.find(hkl_key(h));
        const auto b = model_i.find(hkl_key(asu.to_asu(law.apply_to_hkl(h), gops).first));
        if (a != model_i.end() && b != model_i.end())
            terms.push_back({r.F, a->second, b->second, r.rfree_flag});
    }
    double best = INFINITY;
    for (int step = 0; step <= 50; step++) {
        const double a = 0.01 * step;
        double fo_fc = 0, fc_fc = 0;
        for (const Term &t : terms)
            if (!t.free) {
                const double fc = std::sqrt((1 - a) * t.i1 + a * t.i2);
                fo_fc += t.fo * fc;
                fc_fc += fc * fc;
            }
        const double k = fc_fc > 0 ? fo_fc / fc_fc : 1.0;
        double num_w = 0, den_w = 0, num_f = 0, den_f = 0;
        for (const Term &t : terms) {
            const double d = std::fabs(t.fo - k * std::sqrt((1 - a) * t.i1 + a * t.i2));
            (t.free ? num_f : num_w) += d;
            (t.free ? den_f : den_w) += t.fo;
        }
        if (den_w > 0 && den_f > 0 && num_w / den_w < best) {
            best = num_w / den_w;
            out.r_work_twin = best;
            out.r_free_twin = num_f / den_f;
            out.twin_fraction = a;
        }
    }
}

PlacementScore score_placement(const gemmi::Structure &st, const gemmi::SpaceGroup &sg,
                               const std::vector<MergedReflection> &merged, double d_min, size_t nthreads,
                               ScoreEngines *engines = nullptr, const PlacementScore *solvent = nullptr,
                               const gemmi::Op *law = nullptr, const gemmi::Fractional *tncs = nullptr,
                               std::unordered_map<long, std::pair<double, double>> *residuals = nullptr) {
    gemmi::AsuData<std::complex<float>> fmask, fmodel;
#ifdef JFJOCH_USE_CUDA
    const std::shared_ptr<ScoreEngines::Engine> gpu = engines != nullptr ? engines->get(st, sg, d_min) : nullptr;
    if (gpu)
        gpu->sf->Compute(st.models[0], fmodel, fmask);
    else
#endif
        model_factors(st, d_min, fmodel, fmask, nthreads);

    gemmi::AsuData<gemmi::ValueSigma<float>> fobs = working_amplitudes(merged, st.cell, sg, d_min);
    gemmi::Scaling<float> scaling(st.cell, &sg);
    scaling.use_solvent = true;
    scaling.prepare_points(fmodel, fobs, &fmask);
#ifdef JFJOCH_USE_CUDA
    if (gpu)
        fit_scale_gpu(*gpu, scaling, solvent, SolventBMax(st.models[0]), nthreads);
    else
#endif
    if (solvent != nullptr) {
        // The bulk solvent of an earlier fit of the same crystal, held, as the rigid body holds it.
        scaling.k_sol = solvent->k_sol;
        scaling.b_sol = solvent->b_sol;
        scaling.fix_k_sol = true;
        scaling.fix_b_sol = true;
        scaling.fit_isotropic_b_approximately();
        scaling.fit_parameters();
    } else {
        FitModelScale(scaling, {.b_hi = SolventBMax(st.models[0])}, nthreads);
    }
    scaling.scale_data(fmodel, &fmask);
    PlacementScore out = r_factors(fmodel, scaling, sg, merged, d_min, tncs, residuals);
    if (law != nullptr)
        twin_r_factors(fmodel, sg, merged, d_min, *law, out);
    return out;
}

// The placement through the rigid body, and its R-factors where the rigid body left it. A search
// placement is a few degrees and a grid step from its answer, well inside the rigid body's reach, so
// the step is taken without the R-free check model validation makes before committing one.
// `moved`: where given, the rotation the rigid body turned the model by about its centroid. `fixed`: the
// other copies, held where they are.
void refine_rigid_body(gemmi::Structure &st, const gemmi::SpaceGroup &sg, const std::vector<MergedReflection> &merged,
                       double d_min, RigidBodyGPUPool *pool, size_t nthreads, gemmi::Mat33 *moved = nullptr,
                       const gemmi::Model *fixed = nullptr) {
    const std::vector<gemmi::Position> start = ModelPositions(st.models[0]);
    Logger quiet = Logger::Buffered();
    const RigidBodyRefineResult rb = RefineRigidBody(st.models[0], st.cell, sg,
                                                     working_amplitudes(merged, st.cell, sg, d_min), d_min, quiet,
                                                     nthreads, pool, fixed);
    if (!rb.converged)
        SetModelPositions(st.models[0], start);
    if (moved != nullptr)
        *moved = rb.converged ? rb.rotation : gemmi::Mat33();
}

PlacementScore refine_placement(gemmi::Structure &st, const gemmi::SpaceGroup &sg,
                                const std::vector<MergedReflection> &merged, double d_min, RigidBodyGPUPool *pool,
                                size_t nthreads, ScoreEngines *engines, gemmi::Mat33 *moved = nullptr) {
    refine_rigid_body(st, sg, merged, d_min, pool, nthreads, moved);
    return score_placement(st, sg, merged, d_min, nthreads, engines);
}

// The copies of `assembly` (its chains split evenly, in order) as a crystal of group `sg`, each refined beside
// the others, and scored.
PlacementScore carry_copies(const gemmi::Structure &assembly, int copies, const gemmi::SpaceGroup &sg,
                            const std::vector<MergedReflection> &merged, double d_min, RigidBodyGPUPool *pool,
                            size_t nthreads, ScoreEngines *scorers) {
    std::vector<gemmi::Structure> body = SplitCopies(assembly, copies);
    for (gemmi::Structure &b : body) {
        b.spacegroup_hm = sg.xhm();
        b.setup_cell_images();
    }
    for (int k = 0; k < copies; k++) {
        std::vector<gemmi::Structure> rest;
        for (int o = 0; o < copies; o++)
            if (o != k)
                rest.push_back(body[o]);
        const gemmi::Structure fixed = AssembleCopies(rest);
        refine_rigid_body(body[k], sg, merged, d_min, pool, nthreads, nullptr, &fixed.models[0]);
    }
    return score_placement(AssembleCopies(body), sg, merged, d_min, nthreads, scorers);
}

// How far the residuals |F_obs - F_calc| of b lie below those of a (score_placement's `residuals`), over the
// reflections both have, in standard errors of their paired difference.
double paired_z(const std::unordered_map<long, std::pair<double, double>> &ra,
                const std::unordered_map<long, std::pair<double, double>> &rb) {
    double sum_fo = 0, sum = 0, sum2 = 0;
    size_t n = 0;
    for (const auto &[key, x] : ra) {
        const auto it = rb.find(key);
        if (it == rb.end())
            continue;
        const double d = x.second - it->second.second;
        sum_fo += x.first;
        sum += d;
        sum2 += d * d;
        n++;
    }
    if (n < 2 || !(sum_fo > 0))
        return NAN;
    const double mean = sum / static_cast<double>(n);
    const double var = sum2 / static_cast<double>(n) - mean * mean;
    return sum / std::sqrt(var * static_cast<double>(n));
}

// Two placements of one merge compared on every reflection to d_min, work and free together: how far b's
// R lies below a's, in standard errors of that difference, the reflections paired.
double paired_r_z(const gemmi::Structure &a, const gemmi::SpaceGroup &a_sg, const gemmi::Structure &b,
                  const gemmi::SpaceGroup &b_sg, const std::vector<MergedReflection> &merged, double d_min,
                  size_t nthreads, ScoreEngines *scorers) {
    std::unordered_map<long, std::pair<double, double>> ra, rb;
    score_placement(a, a_sg, merged, d_min, nthreads, scorers, nullptr, nullptr, nullptr, &ra);
    score_placement(b, b_sg, merged, d_min, nthreads, scorers, nullptr, nullptr, nullptr, &rb);
    return paired_z(ra, rb);
}

// The fractional position of the model's centroid.
gemmi::Fractional centroid(const gemmi::Structure &st) {
    const std::vector<gemmi::Position> pos = ModelPositions(st.models[0]);
    gemmi::Vec3 c;
    for (const gemmi::Position &p : pos)
        c += p;
    return st.cell.fractionalize(gemmi::Position(c * (1.0 / static_cast<double>(pos.size()))));
}

// The placed model's R-work at NULL_D_MIN against the same model refitted from random orientations
// about its centroid, in standard deviations of the latter: the null model validation builds for a
// model that claims something (ModelValidation.cpp). An orientation the crystal cannot tell from the
// placement's - within the rigid body's reach of one of its symmetry classes - is drawn again.
// With several copies each is turned about its own centroid, all by the same rotation: the copies keep
// their arrangement, and with it the fit that tNCS gives any model placed parallel at its vector, so that
// only the model's own orientation is random.
// `translate`: where given, each replicate is placed where the translation function puts the model in its
// orientation (the centroids, fractional, of the model in each of the orientations given), as the search
// placed the real one, instead of at the real placement's centroid; the search chose that position among
// all others for the real orientation, and a null that is not given the same choice reads high.
double null_sigma(const gemmi::Structure &placed, int copies, const gemmi::Mat33 &orientation, const gemmi::SpaceGroup &sg,
                  const std::vector<MergedReflection> &merged, double d_min, RigidBodyGPUPool *pool,
                  size_t nthreads, ScoreEngines *scorers,
                  const std::function<std::vector<gemmi::Fractional>(const std::vector<gemmi::Mat33> &)> &translate) {
    const double null_d_min = std::max(d_min, NULL_D_MIN);
    std::vector<MergedReflection> coarse;
    for (const MergedReflection &r : merged)
        if (r.d >= null_d_min)
            coarse.push_back(r);
    const double real = score_placement(placed, sg, coarse, null_d_min, nthreads, scorers).r_work;

    const std::vector<gemmi::Mat33> pg = CartesianPointGroup(sg, placed.cell);
    const double reach = RigidBodyReachDeg(placed.models[0], null_d_min);
    std::vector<gemmi::Mat33> draws;
    std::mt19937 rng(NULL_SEED);
    while (static_cast<int>(draws.size()) < NULL_REPLICATES) {
        const gemmi::Mat33 r = random_rotation(rng);
        if (RotationDistanceDeg(r.multiply(orientation), orientation, pg) >= reach)
            draws.push_back(r);
    }
    std::vector<gemmi::Fractional> where;
    if (translate) {
        std::vector<gemmi::Mat33> turned;
        for (const gemmi::Mat33 &r : draws)
            turned.push_back(r.multiply(orientation));
        where = translate(turned);
    }
    std::vector<double> r_work(NULL_REPLICATES);
    // Without a GPU each replicate's structure factors are made on the CPU, a gigabyte or more of grids on a
    // large cell, so it reserves them against the host's worker pool (HostWorkerPool) first: as many run at
    // once as it holds - with the nulls of other candidates beside it - and each computes the same either way.
    const size_t replicate_bytes = get_gpu_count() == 0
            ? MODEL_FACTORS_BYTES_PER_GRID_POINT * ModelGridPoints(placed.cell, placed.find_spacegroup(), null_d_min)
            : 0;
    std::atomic<int> next{0};
    std::vector<std::future<void>> workers;
    for (size_t t = 0; t < std::min<size_t>(std::max<size_t>(nthreads, 1), NULL_REPLICATES); t++)
        workers.push_back(std::async(std::launch::async, [&] {
            for (int i = next++; i < NULL_REPLICATES; i = next++) {
                const HostWorkerPool::Reservation reserved(HostWorkerPool::Instance(), replicate_bytes);
                gemmi::Structure rep = placed;
                std::vector<gemmi::Chain> &chains = rep.models[0].chains;
                for (int k = 0; k < copies; k++) {
                    // Copy k: the chains SplitCopies gives it.
                    std::vector<gemmi::Atom *> atoms;
                    for (size_t ch = 0; ch < chains.size(); ch++)
                        if (static_cast<int>(ch * copies / chains.size()) == k)
                            for (gemmi::Residue &r : chains[ch].residues)
                                for (gemmi::Atom &a : r.atoms)
                                    atoms.push_back(&a);
                    gemmi::Vec3 c;
                    for (const gemmi::Atom *a : atoms)
                        c += a->pos;
                    c *= 1.0 / static_cast<double>(atoms.size());
                    const gemmi::Vec3 to = translate ? gemmi::Vec3(placed.cell.orthogonalize(where[i])) : c;
                    for (gemmi::Atom *a : atoms)
                        a->pos = gemmi::Position(draws[i].multiply(gemmi::Vec3(a->pos) - c) + to);
                }
                r_work[i] = refine_placement(rep, sg, coarse, null_d_min, pool, nthreads, scorers).r_work;
            }
        }));
    for (auto &w : workers)
        w.get();
    const double mean = std::accumulate(r_work.begin(), r_work.end(), 0.0) / NULL_REPLICATES;
    double s2 = 0;
    for (double x : r_work)
        s2 += (x - mean) * (x - mean);
    const double sd = std::sqrt(s2 / (NULL_REPLICATES - 1));
    return sd > 0 ? (mean - real) / sd : 0.0;
}

bool same_rotations_and_centring(const gemmi::GroupOps &a, const gemmi::GroupOps &b) {
    if (a.sym_ops.size() != b.sym_ops.size() || a.cen_ops.size() != b.cen_ops.size())
        return false;
    for (const gemmi::Op &op : a.sym_ops)
        if (b.find_by_rotation(op.rot) == nullptr)
            return false;
    for (const gemmi::Op::Tran &c : a.cen_ops)
        if (std::find(b.cen_ops.begin(), b.cen_ops.end(), c) == b.cen_ops.end())
            return false;
    return true;
}

// Whether b is a on a shifted origin, the shift on the twelfths every crystallographic one lies on.
bool same_up_to_origin(const gemmi::SpaceGroup &a, const gemmi::SpaceGroup &b) {
    if (a.number != b.number)
        return false;
    const gemmi::GroupOps bops = b.operations();
    for (int i = 0; i < 12; i++)
        for (int j = 0; j < 12; j++)
            for (int k = 0; k < 12; k++) {
                gemmi::Op shift = gemmi::Op::identity();
                shift.tran = {i * gemmi::Op::DEN / 12, j * gemmi::Op::DEN / 12, k * gemmi::Op::DEN / 12};
                gemmi::GroupOps aops = a.operations();
                aops.change_basis_forward(shift);
                if (aops.is_same_as(bops))
                    return true;
            }
    return false;
}

bool enantiomorphs(const gemmi::SpaceGroup &a, const gemmi::SpaceGroup &b) {
    if (!a.is_enantiomorphic())
        return false;
    gemmi::GroupOps e = a.operations();
    e.change_basis_forward(a.change_of_hand_op());
    const gemmi::SpaceGroup *other = gemmi::find_spacegroup_by_ops(e);
    return other != nullptr && other->number == b.number;
}

// The tNCS vector where it is half a lattice vector - every component within TNCS_HALF_TOLERANCE of 0 or 1/2 -
// on those halves; empty otherwise.
std::optional<gemmi::Fractional> half_tncs_vector(const TranslationalNcs &tncs) {
    if (!tncs.present)
        return std::nullopt;
    double v[3] = {tncs.vector.x, tncs.vector.y, tncs.vector.z};
    for (double &x : v) {
        const double h = std::round(2 * x) / 2;
        if (std::fabs(x - h) > TNCS_HALF_TOLERANCE)
            return std::nullopt;
        x = h - std::floor(h);
    }
    return gemmi::Fractional(v[0], v[1], v[2]);
}

// Whether moving the origin by `s` (a multiple of 1/24 in each component) leaves `sg`'s operators as they are:
// a placement moved by s is then the same crystal.
bool is_origin_shift(const gemmi::SpaceGroup &sg, const gemmi::Fractional &s) {
    gemmi::Op shift = gemmi::Op::identity();
    const double x[3] = {s.x, s.y, s.z};
    for (int a = 0; a < 3; a++)
        shift.tran[a] = static_cast<int>(std::lround(x[a] * gemmi::Op::DEN)) % gemmi::Op::DEN;
    gemmi::GroupOps ops = sg.operations();
    ops.change_basis_forward(shift);
    return ops.is_same_as(sg.operations());
}

}  // namespace

// --- the model ---

namespace {

// The atoms' centroid moved to the origin, and the radius, mass and coordinate error of what is left.
void finish_search_model(SearchModel &m) {
    std::vector<gemmi::Position> pos = ModelPositions(m.st.models[0]);
    double error2 = 0;
    for (const gemmi::Chain &ch : m.st.models[0].chains)
        for (const gemmi::Residue &r : ch.residues)
            for (const gemmi::Atom &a : r.atoms)
                error2 += 3.0 * a.b_iso / (8.0 * PI * PI);   // the B from pLDDT, back to its rmsd^2
    m.error_A = std::sqrt(error2 / static_cast<double>(pos.size()));
    gemmi::Vec3 c;
    for (const gemmi::Position &p : pos)
        c += p;
    c *= 1.0 / static_cast<double>(pos.size());
    m.radius_A = 0;
    for (gemmi::Position &p : pos) {
        p = gemmi::Position(gemmi::Vec3(p) - c);
        m.radius_A = std::max(m.radius_A, p.length());
    }
    SetModelPositions(m.st.models[0], pos);
    m.mass_da = DALTON_PER_RESIDUE * m.residues_kept;
}

}  // namespace

SearchModel PrepareSearchModel(const RugnuxModel &model_in) {
    SearchModel out;
    const bool modelcif = model_in.modelcif;
    out.st = model_in.structure;
    if (out.st.models.empty()) {
        out.failure_reason = "the model has no atoms";
        return out;
    }
    out.st.models.resize(1);
    gemmi::remove_hydrogens(out.st);
    gemmi::Model &model = out.st.models[0];
    // A prediction: a pLDDT per residue in the B column, no crystal it was refined in.
    bool per_residue = true;
    for (const gemmi::Chain &ch : model.chains)
        for (const gemmi::Residue &r : ch.residues)
            for (const gemmi::Atom &a : r.atoms)
                if (a.b_iso != r.atoms[0].b_iso || a.b_iso < 0.0f || a.b_iso > 100.0f)
                    per_residue = false;
    out.predicted = modelcif || (!out.st.cell.is_crystal() && per_residue);
    if (!out.predicted) {
        // An experimental structure: its polymer, first conformer, B-factors as refined; the coordinate error
        // a prediction confident to pLDDT 90 has (the conversion below: 0.67 A).
        gemmi::setup_entities(out.st);
        gemmi::remove_ligands_and_waters(out.st);
        gemmi::remove_alternative_conformations(out.st);
        for (gemmi::Chain &ch : model.chains) {
            for (gemmi::Residue &r : ch.residues)
                for (gemmi::Atom &a : r.atoms) {
                    a.aniso = {0, 0, 0, 0, 0, 0};
                    a.occ = 1.0f;
                }
            out.residues_read += static_cast<int>(ch.residues.size());
        }
        std::erase_if(model.chains, [](const gemmi::Chain &ch) { return ch.residues.empty(); });
        out.residues_kept = out.residues_read;
        if (out.residues_kept == 0) {
            out.failure_reason = "the model has no polymer residues";
            return out;
        }
        finish_search_model(out);
        out.error_A = 1.5 * std::exp(4.0 * (0.7 - 0.9));
        return out;
    }
    for (gemmi::Chain &ch : model.chains) {
        std::vector<gemmi::Residue> kept;
        for (gemmi::Residue &r : ch.residues) {
            // The residues a prediction is confident of: pLDDT 70 and above, as Oeffner et al. (2022)
            // Acta Cryst. D78, 1303-1314 trim an AlphaFold model for molecular replacement. Each kept with
            // its position in the whole prediction, which its predicted aligned error is indexed by.
            if (!r.atoms.empty() && r.atoms[0].b_iso >= 70.0f) {
                kept.push_back(std::move(r));
                out.residue_index.push_back(out.residues_read);
            }
            out.residues_read++;
        }
        ch.residues = std::move(kept);
        out.residues_kept += static_cast<int>(ch.residues.size());
    }
    std::erase_if(model.chains, [](const gemmi::Chain &ch) { return ch.residues.empty(); });
    if (out.residues_kept == 0) {
        out.failure_reason = "no residue of the model has a pLDDT of 70 or more";
        return out;
    }
    // B from pLDDT through the coordinate error it predicts: rmsd = 1.5 exp(4 (0.7 - pLDDT/100)) A
    // and B = 8 pi^2 rmsd^2 / 3. Following Oeffner et al. (2022) Acta Cryst. D78, 1303-1314
    for (gemmi::Chain &ch : model.chains)
        for (gemmi::Residue &r : ch.residues)
            for (gemmi::Atom &a : r.atoms) {
                const double rmsd = 1.5 * std::exp(4.0 * (0.7 - a.b_iso / 100.0));
                a.b_iso = static_cast<float>(8.0 * PI * PI * rmsd * rmsd / 3.0);
            }
    finish_search_model(out);
    return out;
}

// --- domains from the predicted aligned error ---

// A prediction cut into domains by its predicted aligned error before molecular replacement, as Oeffner et
// al. (2022) Acta Cryst. D78, 1303-1314 do; here by average linkage.
std::vector<std::vector<int>> PaeDomains(const std::vector<std::vector<double>> &pae, const SearchModel &model) {
    // Two domains a prediction does not place relative to each other with confidence are this far apart in
    // mean PAE (within one domain it is a few angstroms); a domain is at least this many residues.
    constexpr double PAE_DOMAIN_A = 10.0;
    constexpr int DOMAIN_MIN_RESIDUES = 40;
    // The clustering starts from runs of this many consecutive residues kept.
    constexpr int PIECE = 5;
    const size_t n = pae.size();
    if (n != static_cast<size_t>(model.residues_read)
        || std::any_of(pae.begin(), pae.end(), [n](const std::vector<double> &r) { return r.size() != n; }))
        return {};
    // The pieces: runs of consecutive kept residues, at most PIECE long.
    std::vector<std::vector<int>> members;
    for (size_t i = 0; i < model.residue_index.size(); i++) {
        const int r = model.residue_index[i];
        if (members.empty() || static_cast<int>(members.back().size()) == PIECE || members.back().back() != r - 1)
            members.push_back({});
        members.back().push_back(r);
    }
    // Average linkage on the symmetrised PAE: the two clusters with the lowest mean PAE between them merged
    // until that is PAE_DOMAIN_A or more.
    const size_t m = members.size();
    std::vector<double> sum(m * m, 0.0);
    for (size_t a = 0; a < m; a++)
        for (size_t b = 0; b < m; b++)
            for (int i : members[a])
                for (int k : members[b])
                    sum[a * m + b] += (pae[i][k] + pae[k][i]) / 2.0;
    std::vector<char> active(m, 1);
    while (true) {
        double best = PAE_DOMAIN_A;
        size_t ba = 0, bb = 0;
        for (size_t a = 0; a < m; a++)
            for (size_t b = a + 1; b < m; b++)
                if (active[a] && active[b]) {
                    const double mean = sum[a * m + b] / static_cast<double>(members[a].size() * members[b].size());
                    if (mean < best) {
                        best = mean;
                        ba = a;
                        bb = b;
                    }
                }
        if (!(best < PAE_DOMAIN_A))
            break;
        for (size_t c = 0; c < m; c++) {
            sum[ba * m + c] += sum[bb * m + c];
            sum[c * m + ba] += sum[c * m + bb];
        }
        members[ba].insert(members[ba].end(), members[bb].begin(), members[bb].end());
        active[bb] = 0;
    }
    std::vector<std::vector<int>> out;
    for (size_t a = 0; a < m; a++)
        if (active[a] && static_cast<int>(members[a].size()) >= DOMAIN_MIN_RESIDUES) {
            std::sort(members[a].begin(), members[a].end());
            out.push_back(members[a]);
        }
    std::stable_sort(out.begin(), out.end(), [](const std::vector<int> &a, const std::vector<int> &b) {
        return a.size() > b.size();
    });
    return out;
}

SearchModel DomainModel(const SearchModel &model, const std::vector<int> &residues) {
    SearchModel out = model;
    out.residue_index.clear();
    out.residues_kept = 0;
    size_t i = 0;
    for (gemmi::Chain &ch : out.st.models[0].chains) {
        std::vector<gemmi::Residue> kept;
        for (gemmi::Residue &r : ch.residues) {
            const int index = model.residue_index[i++];
            if (std::binary_search(residues.begin(), residues.end(), index)) {
                kept.push_back(std::move(r));
                out.residue_index.push_back(index);
            }
        }
        ch.residues = std::move(kept);
        out.residues_kept += static_cast<int>(ch.residues.size());
    }
    std::erase_if(out.st.models[0].chains, [](const gemmi::Chain &ch) { return ch.residues.empty(); });
    finish_search_model(out);
    // The domain's residues as ranges of the prediction's numbering, from 1.
    std::string ranges;
    for (size_t k = 0; k < residues.size(); k++) {
        if (k > 0 && residues[k] == residues[k - 1] + 1 && k + 1 < residues.size() && residues[k + 1] == residues[k] + 1)
            continue;
        if (k > 0 && residues[k] == residues[k - 1] + 1)
            ranges += fmt::format("-{}", residues[k] + 1);
        else
            ranges += fmt::format("{}{}", ranges.empty() ? "" : ",", residues[k] + 1);
    }
    out.description = fmt::format("PAE domain of {} residues ({})", out.residues_kept, ranges);
    return out;
}

// --- the chains of a model of several ---

namespace {

// Whether two chains are copies of one molecule: the same residue at every number both have, and those at least
// half of the shorter chain's.
bool same_molecule(const gemmi::Chain &a, const gemmi::Chain &b) {
    std::map<std::string, std::string> names;
    for (const gemmi::Residue &r : a.residues)
        names[r.seqid.str()] = r.name;
    size_t shared = 0;
    for (const gemmi::Residue &r : b.residues) {
        const auto it = names.find(r.seqid.str());
        if (it == names.end())
            continue;
        if (it->second != r.name)
            return false;
        shared++;
    }
    return 2 * shared >= std::min(a.residues.size(), b.residues.size());
}

}  // namespace

std::vector<SearchModel> ChainModels(const SearchModel &model) {
    const std::vector<gemmi::Chain> &chains = model.st.models[0].chains;
    if (chains.size() < 2)
        return {};
    // The chains grouped into molecules, each group in model order.
    std::vector<std::vector<size_t>> molecules;
    for (size_t c = 0; c < chains.size(); c++) {
        auto it = std::find_if(molecules.begin(), molecules.end(), [&](const std::vector<size_t> &m) {
            return same_molecule(chains[m[0]], chains[c]);
        });
        if (it == molecules.end())
            molecules.push_back({c});
        else
            it->push_back(c);
    }
    std::vector<SearchModel> out;
    for (const std::vector<size_t> &m : molecules) {
        // The most complete chain of the molecule.
        size_t keep = m[0];
        for (size_t c : m)
            if (chains[c].residues.size() > chains[keep].residues.size())
                keep = c;
        SearchModel one = model;
        one.residue_index.clear();
        one.residues_kept = 0;
        std::vector<gemmi::Chain> kept;
        size_t i = 0;
        for (size_t c = 0; c < chains.size(); c++) {
            const size_t n = chains[c].residues.size();
            if (c == keep) {
                kept.push_back(chains[c]);
                one.residues_kept = static_cast<int>(n);
                if (model.predicted)
                    one.residue_index.assign(model.residue_index.begin() + i, model.residue_index.begin() + i + n);
            }
            i += n;
        }
        one.st.models[0].chains = std::move(kept);
        finish_search_model(one);
        if (!model.predicted)
            one.error_A = model.error_A;   // not from the B-factors (PrepareSearchModel)
        one.description = m.size() > 1 ? fmt::format("chain {}, one of {} alike", chains[keep].name, m.size())
                                       : fmt::format("chain {}", chains[keep].name);
        out.push_back(std::move(one));
    }
    return out;
}

// --- rotations ---

std::vector<gemmi::Mat33> UniformRotations(double step_deg) {
    const double step = step_deg * PI / 180.0;
    const double golden = PI * (3.0 - std::sqrt(5.0));
    const int shells = std::max(1, static_cast<int>(std::lround(PI / step)));
    std::vector<gemmi::Mat33> out{gemmi::Mat33()};
    for (int i = 1; i <= shells; i++) {
        const double kappa = PI * i / shells;
        const double reach = step / (2.0 * std::sin(kappa / 2.0));   // the axis spacing this shell needs
        int n = std::max(1, static_cast<int>(std::lround(4.0 * PI / (reach * reach))));
        // At 180 deg an axis and its opposite are the same rotation: one hemisphere.
        const bool half = i == shells;
        if (half)
            n = (n + 1) / 2;
        for (int k = 0; k < n; k++) {
            const double z = half ? 1.0 - (k + 0.5) / n : 1.0 - (2.0 * k + 1.0) / n;
            const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
            const double x = r * std::cos(golden * k), y = r * std::sin(golden * k);
            const double s = std::sin(kappa), c1 = 1.0 - std::cos(kappa);
            out.push_back({1 + c1 * (x * x - 1), -s * z + c1 * x * y, s * y + c1 * x * z,
                           s * z + c1 * x * y, 1 + c1 * (y * y - 1), -s * x + c1 * y * z,
                           -s * y + c1 * x * z, s * x + c1 * y * z, 1 + c1 * (z * z - 1)});
        }
    }
    return out;
}

std::vector<gemmi::Mat33> CartesianPointGroup(const gemmi::SpaceGroup &sg, const gemmi::UnitCell &cell) {
    std::vector<gemmi::Mat33> out;
    for (const gemmi::Op &op : sg.operations().sym_ops) {
        gemmi::Mat33 f;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                f.a[i][j] = static_cast<double>(op.rot[i][j]) / gemmi::Op::DEN;
        out.push_back(cell.orth.mat.multiply(f).multiply(cell.frac.mat));
    }
    return out;
}

std::vector<gemmi::Mat33> RotationAsu(const std::vector<gemmi::Mat33> &all,
                                      const std::vector<gemmi::Mat33> &point_group) {
    std::vector<gemmi::Mat33> out;
    for (const gemmi::Mat33 &r : all) {
        const double t = trace(r);
        if (std::all_of(point_group.begin(), point_group.end(),
                        [&](const gemmi::Mat33 &s) { return t >= trace(s.multiply(r)) - 1e-9; }))
            out.push_back(r);
    }
    return out;
}

double RotationDistanceDeg(const gemmi::Mat33 &a, const gemmi::Mat33 &b,
                           const std::vector<gemmi::Mat33> &point_group) {
    double best = -1.0;
    for (const gemmi::Mat33 &s : point_group)
        best = std::max(best, trace(a.multiply(s.multiply(b).transpose())));
    return std::acos(std::clamp((best - 1.0) / 2.0, -1.0, 1.0)) * 180.0 / PI;
}

// --- the molecular transform ---

MolecularTransform::MolecularTransform(const SearchModel &model, double d_min, size_t nthreads,
                                       [[maybe_unused]] size_t gpu_budget) {
    // On a P1 box six times the model's radius: the transform of a body of radius r turns its phase
    // by pi r / box per grid step, and trilinear interpolation reads it to a few percent at pi/6.
    // Interpolating the molecular transform of one model in place of a Fourier summation per
    // orientation, following Navaza (1994) Acta Cryst. A50, 157-163
    box_ = std::max(6.0 * model.radius_A, 120.0);
    gemmi::Structure st = model.st;
    st.cell = gemmi::UnitCell(box_, box_, box_, 90, 90, 90);
    st.spacegroup_hm = "P 1";
    st.setup_cell_images();
    gemmi::DensityCalculator<Table, float> dc;
    dc.d_min = d_min;
    dc.rate = 1.5;
    dc.set_grid_cell_and_spacegroup(st);
    dc.set_refmac_compatible_blur(st.models[0]);
    PutModelDensityOnGrid(dc, st.models[0], {}, nthreads);
    // The transform is read at |s| <= 1 / d_min only - the search's reflections, turned - and interpolation
    // reads one step further out: of the grid the FFT makes, under half, which is all that is kept, here and
    // on the GPU. The 2% are for a reflection's resolution taken in a cell slightly different from its search's.
    const int reach = static_cast<int>(std::ceil(1.02 * box_ / d_min)) + 1;
#ifdef JFJOCH_USE_CUDA
    // On the GPU where its buffers fit the budget - the search holds nothing else yet.
    if (get_gpu_count() > 0 && MapToFPhiGPUBytes(dc.grid, reach) <= gpu_budget) {
        grid_ = MapToFPhiGPU(dc.grid, reach);
        cuda_trim_allocation_pool();   // its buffers, which the engines allocated outside the pool cannot use
    } else
#endif
        grid_ = MapToFPhiInParallel(dc.grid, reach, nthreads);
    d_min_ = d_min;
    blur_ = dc.blur;
}

std::complex<double> MolecularTransform::At(const gemmi::Vec3 &s) const {
    const double u[3] = {s.x * box_, s.y * box_, s.z * box_};
    const int i0[3] = {static_cast<int>(std::floor(u[0])), static_cast<int>(std::floor(u[1])),
                       static_cast<int>(std::floor(u[2]))};
    const double f[3] = {u[0] - i0[0], u[1] - i0[1], u[2] - i0[2]};
    const auto get = [&](int i, int j, int l) {
        bool conj = false;
        if (l < 0) {   // the half-l grid holds l >= 0; F(-h) = conj F(h)
            i = -i; j = -j; l = -l;
            conj = true;
        }
        // Wrapped into the grid; the division only for an index outside it.
        if (i < 0 || i >= grid_.nu) { i %= grid_.nu; if (i < 0) i += grid_.nu; }
        if (j < 0 || j >= grid_.nv) { j %= grid_.nv; if (j < 0) j += grid_.nv; }
        const std::complex<float> v = grid_.data[i + static_cast<size_t>(grid_.nu) * (j + static_cast<size_t>(grid_.nv) * l)];
        return conj ? std::conj(std::complex<double>(v)) : std::complex<double>(v);
    };
    std::complex<double> out = 0;
    for (int dx = 0; dx < 2; dx++)
        for (int dy = 0; dy < 2; dy++)
            for (int dz = 0; dz < 2; dz++) {
                const double w = (dx ? f[0] : 1 - f[0]) * (dy ? f[1] : 1 - f[1]) * (dz ? f[2] : 1 - f[2]);
                out += w * get(i0[0] + dx, i0[1] + dy, i0[2] + dz);
            }
    return out * std::exp(blur_ * s.length_sq() / 4.0);
}

namespace {

// A hint that the memory at p is read soon; a no-op where the compiler has no such builtin.
inline void PrefetchRead(const void *p) {
#if defined(__GNUC__) || defined(__clang__)
    __builtin_prefetch(p);
#else
    (void) p;
#endif
}

}  // namespace

void MolecularTransform::Prefetch(const gemmi::Vec3 &s) const {
    const int i0[3] = {static_cast<int>(std::floor(s.x * box_)), static_cast<int>(std::floor(s.y * box_)),
                       static_cast<int>(std::floor(s.z * box_))};
    // At()'s corners lie on four rows of the grid (a corner and its neighbour along u share one).
    for (int dy = 0; dy < 2; dy++)
        for (int dz = 0; dz < 2; dz++) {
            int i = i0[0], j = i0[1] + dy, l = i0[2] + dz;
            if (l < 0) {
                i = -i; j = -j; l = -l;
            }
            if (i < 0 || i >= grid_.nu) { i %= grid_.nu; if (i < 0) i += grid_.nu; }
            if (j < 0 || j >= grid_.nv) { j %= grid_.nv; if (j < 0) j += grid_.nv; }
            PrefetchRead(&grid_.data[i + static_cast<size_t>(grid_.nu) * (j + static_cast<size_t>(grid_.nv) * l)]);
        }
}

// --- the observations ---

SearchReflections MakeSearchReflections(const std::vector<MergedReflection> &merged, const gemmi::UnitCell &cell,
                                        const gemmi::SpaceGroup &sg, double d_min, double d_max) {
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::ReciprocalAsu asu(&sg);
    struct Row { gemmi::Miller h; double i_eps; double s2; double mult; };
    std::vector<Row> rows;
    for (const MergedReflection &r : merged) {
        if (!std::isfinite(r.I) || r.d < d_min || r.d > d_max)
            continue;
        gemmi::Miller h{{r.h, r.k, r.l}};
        if (!asu.is_in(h))
            h = asu.to_asu(h, gops).first;
        if (gops.is_systematically_absent(h))
            continue;
        // The reflections the whole sphere holds for this one: its images under the point group and
        // their Friedel mates, each counted once.
        std::vector<gemmi::Miller> images;
        for (const gemmi::Op &op : gops.sym_ops)
            for (int sign : {1, -1}) {
                gemmi::Miller k = rotated_index(op, h);
                for (int &x : k)
                    x *= sign;
                if (std::find(images.begin(), images.end(), k) == images.end())
                    images.push_back(k);
            }
        rows.push_back({h, r.I / gops.epsilon_factor_without_centering(h), cell.calculate_1_d2(h),
                        static_cast<double>(images.size())});
    }
    std::stable_sort(rows.begin(), rows.end(), [](const Row &a, const Row &b) { return a.s2 < b.s2; });
    SearchReflections out;
    const size_t n = rows.size();
    out.bins = static_cast<int>(std::min<size_t>(SEARCH_BINS, std::max<size_t>(n / 100, 1)));
    std::vector<double> sum(out.bins, 0.0);
    std::vector<int> count(out.bins, 0);
    for (size_t i = 0; i < n; i++) {
        const int b = static_cast<int>(i * out.bins / n);
        out.hkl.push_back(rows[i].h);
        out.multiplicity.push_back(rows[i].mult);
        out.bin.push_back(b);
        sum[b] += rows[i].i_eps;
        count[b]++;
    }
    for (size_t i = 0; i < n; i++) {
        const double mean = sum[out.bin[i]] / count[out.bin[i]];
        out.e2.push_back(mean > 0 ? rows[i].i_eps / mean : 0.0);
    }
    return out;
}

// --- the rotation function ---

std::vector<gemmi::Vec3> CopyVectors(const SearchReflections &refl, const gemmi::UnitCell &cell,
                                     const gemmi::SpaceGroup &sg) {
    const gemmi::GroupOps gops = sg.operations();
    const size_t nops = gops.sym_ops.size();
    const gemmi::Mat33 frac_t = cell.frac.mat.transpose();
    std::vector<gemmi::Vec3> s(refl.hkl.size() * nops);
    for (size_t i = 0; i < refl.hkl.size(); i++)
        for (size_t j = 0; j < nops; j++)
            s[i * nops + j] = frac_t.multiply(miller_vec(rotated_index(gops.sym_ops[j], refl.hkl[i])));
    return s;
}

std::vector<double> RotationFunction(const MolecularTransform &ft, const SearchReflections &refl,
                                     const gemmi::UnitCell &cell, const gemmi::SpaceGroup &sg,
                                     const std::vector<gemmi::Mat33> &rotations, size_t nthreads) {
    const size_t n = refl.hkl.size();
    const std::vector<gemmi::Vec3> s = CopyVectors(refl, cell, sg);
    const size_t nops = s.size() / n;
    double w_mean = 0;
    for (double e2 : refl.e2)
        w_mean += e2;
    w_mean /= static_cast<double>(n);
    double w_ss = 0;
    for (double e2 : refl.e2)
        w_ss += (e2 - w_mean) * (e2 - w_mean);

    const bool prefetch = ft.Grid().data.size() * sizeof(ft.Grid().data[0]) >= ROTATION_PREFETCH_MIN_BYTES;
    std::vector<double> out(rotations.size(), 0.0);
    ParallelFor(static_cast<int>(rotations.size()), nthreads, [&](int r) {
        // The model turned by R has F_R(s) = F_model(R^T s).
        const gemmi::Mat33 rt = rotations[r].transpose();
        std::vector<double> ic(n, 0.0), bin_sum(refl.bins, 0.0);
        std::vector<int> bin_n(refl.bins, 0);
        for (size_t i = 0; i < n; i++) {
            // The transform is read at points scattered over a grid far larger than the caches, so this loop
            // waits on memory: the points of a reflection a few ahead are fetched while this one is computed.
            if (prefetch && i + ROTATION_PREFETCH_AHEAD < n)
                for (size_t j = 0; j < nops; j++)
                    ft.Prefetch(rt.multiply(s[(i + ROTATION_PREFETCH_AHEAD) * nops + j]));
            for (size_t j = 0; j < nops; j++)
                ic[i] += std::norm(ft.At(rt.multiply(s[i * nops + j])));
            bin_sum[refl.bin[i]] += ic[i];
            bin_n[refl.bin[i]]++;
        }
        double x_sum = 0, x_ss = 0, xy = 0;
        for (size_t i = 0; i < n; i++) {
            const double x = ic[i] / (bin_sum[refl.bin[i]] / bin_n[refl.bin[i]]);
            x_sum += x;
            x_ss += x * x;
            xy += x * (refl.e2[i] - w_mean);
        }
        const double sxx = x_ss - x_sum * x_sum / static_cast<double>(n);
        out[r] = sxx > 0 && w_ss > 0 ? xy / std::sqrt(sxx * w_ss) : 0.0;
    });
    return out;
}

// --- the translation function ---
//
// The full-symmetry translation function as one Fourier synthesis, following Crowther & Blow (1967)
// Acta Cryst. 23, 544-548: with the model at t, copy j adds G_j(h) exp(2 pi i (h R_j).t) exp(2 pi i h.t_j)
// to F(h), so |F(h)|^2 summed against E^2 - 1 over the sphere is, for each pair of copies j != k, a
// Fourier series in t with coefficient (E^2 - 1) g_j conj(g_k), g_j = G_j(h) exp(2 pi i h.t_j), at the
// index h R_j - h R_k. Every pair's terms go on one grid, and one FFT gives the function at every t.
// The pairs j = k are the rotation function's, constant in t.

TranslationSetup MakeTranslationSetup(const SearchReflections &refl, const gemmi::UnitCell &cell,
                                      const gemmi::SpaceGroup &sg, bool known_part) {
    const gemmi::GroupOps gops = sg.operations();
    const int nops = static_cast<int>(gops.sym_ops.size());
    const gemmi::Mat33 frac_t = cell.frac.mat.transpose();
    TranslationSetup out;
    out.ops = nops;
    out.bins = refl.bins;
    for (int j = 0; j < nops; j++)
        for (int k = 0; k < nops; k++)
            if (j != k) {
                out.pair_j.push_back(j);
                out.pair_k.push_back(k);
            }
    std::vector<gemmi::Miller> rotated;   // terms x ops
    for (size_t i = 0; i < refl.hkl.size(); i++) {
        const gemmi::Miller &h = refl.hkl[i];
        if (gops.is_systematically_absent(h))
            continue;
        for (const gemmi::Op &op : gops.sym_ops) {
            rotated.push_back(rotated_index(op, h));
            out.s.push_back(frac_t.multiply(miller_vec(rotated.back())));
            const double ht = (h[0] * op.tran[0] + h[1] * op.tran[1] + h[2] * op.tran[2])
                              / static_cast<double>(gemmi::Op::DEN);
            out.phase.push_back(std::polar(1.0, 2.0 * PI * ht));
        }
        out.weight.push_back(refl.multiplicity[i] * (refl.e2[i] - 1.0));
        out.e2.push_back(refl.e2[i]);
        out.multiplicity.push_back(refl.multiplicity[i]);
        out.bin.push_back(refl.bin[i]);
    }
    int max_m[3] = {0, 0, 0};
    for (size_t t = 0; t < out.Terms(); t++)
        for (size_t p = 0; p < out.pair_j.size(); p++)
            for (int a = 0; a < 3; a++)
                max_m[a] = std::max(max_m[a], std::abs(rotated[t * nops + out.pair_j[p]][a]
                                                       - rotated[t * nops + out.pair_k[p]][a]));
    if (known_part)
        for (const gemmi::Miller &k : rotated)
            for (int a = 0; a < 3; a++)
                max_m[a] = std::max(max_m[a], std::abs(k[a]));
    out.nu = good_even_size(2 * max_m[0] + 2);
    out.nv = good_even_size(2 * max_m[1] + 2);
    out.nw = good_even_size(2 * max_m[2] + 2);
    for (size_t t = 0; t < out.Terms(); t++)
        for (size_t p = 0; p < out.pair_j.size(); p++) {
            const gemmi::Miller &kj = rotated[t * nops + out.pair_j[p]], &kk = rotated[t * nops + out.pair_k[p]];
            const int l = kj[2] - kk[2];
            out.target_u.push_back(l < 0 ? -1 : ((kj[0] - kk[0]) % out.nu + out.nu) % out.nu);
            out.target_v.push_back(((kj[1] - kk[1]) % out.nv + out.nv) % out.nv);
            out.target_l.push_back(l);
        }
    if (known_part)
        for (size_t t = 0; t < out.Terms(); t++)
            for (int j = 0; j < nops; j++) {
                const gemmi::Miller &k = rotated[t * nops + j];
                const auto add = [&](int sign) {
                    out.cross_term.push_back(static_cast<int>(t));
                    out.cross_op.push_back(j);
                    out.cross_u.push_back(((sign * k[0]) % out.nu + out.nu) % out.nu);
                    out.cross_v.push_back(((sign * k[1]) % out.nv + out.nv) % out.nv);
                    out.cross_l.push_back(sign * k[2]);
                    out.cross_conj.push_back(sign < 0);
                };
                if (k[2] >= 0)
                    add(1);
                if (k[2] <= 0)
                    add(-1);
            }
    return out;
}

std::vector<std::complex<double>> KnownStructureFactors(const MolecularTransform &ft, const TranslationSetup &setup,
                                                        const gemmi::UnitCell &cell,
                                                        const std::vector<gemmi::Mat33> &rotations,
                                                        const std::vector<gemmi::Fractional> &positions,
                                                        size_t nthreads) {
    const size_t terms = setup.Terms(), nops = setup.ops;
    std::vector<gemmi::Mat33> rt;
    std::vector<gemmi::Position> x;
    for (size_t c = 0; c < rotations.size(); c++) {
        rt.push_back(rotations[c].transpose());
        x.push_back(cell.orthogonalize(positions[c]));
    }
    std::vector<std::complex<double>> out(terms, 0.0);
    ParallelChunks(static_cast<int>(terms), ThreadsForWork(terms * nops * rotations.size(), nthreads),
                   [&](int lo, int hi) {
        for (int t = lo; t < hi; t++)
            for (size_t c = 0; c < rotations.size(); c++)
                for (size_t j = 0; j < nops; j++) {
                    const gemmi::Vec3 &sj = setup.s[t * nops + j];
                    // (h R_j).t = s_j.x for the Cartesian s_j and x
                    out[t] += ft.At(rt[c].multiply(sj)) * setup.phase[t * nops + j]
                              * std::polar(1.0, 2.0 * PI * sj.dot(x[c]));
                }
    });
    return out;
}

namespace {

// Where each coefficient of a translation function goes: for every point of the half grid, (l nv + v) nu + u as
// MapFromFPhi takes it, the entries landing on it, in entry order - the (term, pair) entries of setup.target_*,
// then the cross terms with a known partial structure.
struct TranslationGather {
    std::vector<int> offset, entry, cross_offset, cross_entry;
};

void gather_lists(size_t cells, size_t n, const auto &cell_of, std::vector<int> &offset, std::vector<int> &entry) {
    offset.assign(cells + 1, 0);
    for (size_t e = 0; e < n; e++)
        if (const long c = cell_of(e); c >= 0)
            offset[c + 1]++;
    for (size_t c = 0; c < cells; c++)
        offset[c + 1] += offset[c];
    entry.resize(offset[cells]);
    std::vector<int> fill(offset.begin(), offset.end() - 1);
    for (size_t e = 0; e < n; e++)
        if (const long c = cell_of(e); c >= 0)
            entry[fill[c]++] = static_cast<int>(e);
}

TranslationGather make_gather(const TranslationSetup &setup, bool known) {
    TranslationGather out;
    const size_t nu = setup.nu, nv = setup.nv, cells = nu * nv * (setup.nw / 2 + 1);
    gather_lists(cells, setup.target_u.size(), [&](size_t e) -> long {
        return setup.target_u[e] < 0 ? -1 : setup.target_u[e] + nu * (setup.target_v[e] + nv * setup.target_l[e]);
    }, out.offset, out.entry);
    if (known)
        gather_lists(cells, setup.cross_term.size(), [&](size_t e) -> long {
            return setup.cross_u[e] + nu * (setup.cross_v[e] + nv * setup.cross_l[e]);
        }, out.cross_offset, out.cross_entry);
    return out;
}

// The function at one orientation. Each point's coefficient is summed over its entries in the order the terms
// and the pairs come, the cross terms after, as the series is written out term by term, and goes straight into
// the transform's input conjugated, as MapFromFPhi takes it.
TranslationPeak translation_function(const MolecularTransform &ft, const TranslationSetup &setup,
                                     const TranslationGather &gather, const gemmi::Mat33 &rotation,
                                     const std::vector<std::complex<double>> *known) {
    TranslationPeak out;
    const size_t terms = setup.Terms(), nops = setup.ops, npairs = setup.pair_j.size();
    if (terms == 0 || (nops < 2 && known == nullptr))
        return out;   // one copy in P1: every position is the same
    const gemmi::Mat33 rt = rotation.transpose();
    std::vector<std::complex<double>> g(terms * nops);
    std::vector<double> bin_sum(setup.bins, 0.0);
    std::vector<int> bin_n(setup.bins, 0);
    for (size_t t = 0; t < terms; t++) {
        double sum = 0;
        for (size_t j = 0; j < nops; j++) {
            g[t * nops + j] = ft.At(rt.multiply(setup.s[t * nops + j])) * setup.phase[t * nops + j];
            sum += std::norm(g[t * nops + j]);
        }
        bin_sum[setup.bin[t]] += sum;
        bin_n[setup.bin[t]]++;
    }
    std::vector<double> w(terms);
    for (size_t t = 0; t < terms; t++)
        w[t] = setup.weight[t] / (bin_sum[setup.bin[t]] / bin_n[setup.bin[t]]);
    const int nu = setup.nu, nv = setup.nv, nw = setup.nw;
    const size_t cells = static_cast<size_t>(nu) * nv * (nw / 2 + 1), points = static_cast<size_t>(nu) * nv * nw;
    std::vector<std::complex<float>> in(cells);
    std::vector<float> map(points);
    for (size_t c = 0; c < cells; c++) {
        std::complex<double> v = 0.0;
        for (int k = gather.offset[c]; k < gather.offset[c + 1]; k++) {
            const size_t e = gather.entry[k], t = e / npairs, p = e % npairs;
            v += w[t] * g[t * nops + setup.pair_j[p]] * std::conj(g[t * nops + setup.pair_k[p]]);
        }
        if (known != nullptr)
            for (int k = gather.cross_offset[c]; k < gather.cross_offset[c + 1]; k++) {
                const size_t e = gather.cross_entry[k], t = setup.cross_term[e];
                const std::complex<double> x = std::conj((*known)[t]) * g[t * nops + setup.cross_op[e]];
                v += w[t] * (setup.cross_conj[e] ? std::conj(x) : x);
            }
        // MapFromFPhi sums F exp(-2 pi i m.x): with F = conj(C) that is the conjugate of the series, which
        // is real.
        const std::complex<float> f(std::conj(v));
        in[c] = std::isnan(f.imag()) ? std::complex<float>(0.0f, 0.0f) : std::complex<float>(f.real(), -f.imag());
    }
    MapFromFPhiExecute(nu, nv, nw, in.data(), map.data());
    const float norm = static_cast<float>(1.0 / ft.Grid().unit_cell.volume);
    double sum = 0, sum2 = 0;
    size_t best = 0;
    for (size_t i = 0; i < points; i++) {
        const float x = map[i] * norm;
        sum += x;
        sum2 += static_cast<double>(x) * x;
        if (x > map[best] * norm)
            best = i;
    }
    const double count = static_cast<double>(points);
    const double mean = sum / count, sd = std::sqrt(std::max(0.0, sum2 / count - mean * mean));
    out.z = sd > 0 ? (map[best] * norm - mean) / sd : 0.0;
    const size_t u = best % nu, v = (best / nu) % nv, l = best / (static_cast<size_t>(nu) * nv);
    out.t = gemmi::Fractional(static_cast<double>(u) / nu, static_cast<double>(v) / nv, static_cast<double>(l) / nw);
    return out;
}

}  // namespace

TranslationPeak TranslationFunction(const MolecularTransform &ft, const TranslationSetup &setup,
                                    const gemmi::Mat33 &rotation, const std::vector<std::complex<double>> *known) {
    return translation_function(ft, setup, make_gather(setup, known != nullptr), rotation, known);
}

std::vector<TranslationPeak> TranslationFunction(const MolecularTransform &ft, const TranslationSetup &setup,
                                                 const std::vector<gemmi::Mat33> &rotations,
                                                 const std::vector<std::complex<double>> *known, size_t nthreads) {
    const TranslationGather gather = make_gather(setup, known != nullptr);
    std::vector<TranslationPeak> out(rotations.size());
    // A rotation's buffers - the grid's coefficients and the function, its terms' factors - are hundreds of
    // megabytes on a large cell, so as many rotations run at once as the host's worker pool holds
    // (HostWorkerPool), at most nthreads. Counted here rather than reserved in each: the rotations run on
    // ParallelFor's pool, whose workers must not wait on one another's memory.
    const size_t nu = setup.nu, nv = setup.nv, nw = setup.nw;
    const size_t bytes = nu * nv * (nw / 2 + 1) * sizeof(std::complex<float>) + nu * nv * nw * sizeof(float)
                         + setup.Terms() * (setup.ops * sizeof(std::complex<double>) + sizeof(double));
    const size_t workers = std::clamp<size_t>(HostWorkerPool::Instance().Size() / std::max<size_t>(bytes, 1), 1,
                                              std::max<size_t>(nthreads, 1));
    ParallelFor(static_cast<int>(rotations.size()), workers, [&](int i) {
        out[i] = translation_function(ft, setup, gather, rotations[i], known);
    });
    return out;
}

// --- the likelihood ---
//
// The log-likelihood gain of a placement over a random structure, from the Rice (acentric) and Woolfson
// (centric) distributions of E_obs given E_calc with sigma_A, and sigma_A from the model's expected
// coordinate error, following Read (2001) Acta Cryst. D57, 1373-1382; the gain judged as a Z-score over
// the same orientation at other positions, as the likelihood-enhanced translation function's Z-score of
// McCoy et al. (2005) Acta Cryst. D61, 458-464.

namespace {

// ln I0(x), x >= 0. Following Abramowitz & Stegun (1964) 9.8.1-9.8.2
double log_bessel_i0(double x) {
    if (x < 3.75) {
        const double t = (x / 3.75) * (x / 3.75);
        return std::log(1.0 + t * (3.5156229 + t * (3.0899424 + t * (1.2067492 + t * (0.2659732
                        + t * (0.0360768 + t * 0.0045813))))));
    }
    const double u = 3.75 / x;
    return x - 0.5 * std::log(x) + std::log(0.39894228 + u * (0.01328592 + u * (0.00225319 + u * (-0.00157565
                    + u * (0.00916281 + u * (-0.02057706 + u * (0.02635537 + u * (-0.01647633 + u * 0.00392377))))))));
}

double log_cosh(double x) {
    x = std::fabs(x);
    return x + std::log1p(std::exp(-2.0 * x)) - std::log(2.0);
}

constexpr int LIKELIHOOD_NULL_POSITIONS = 100;
constexpr unsigned LIKELIHOOD_SEED = 20261012;

}  // namespace

LikelihoodSetup MakeLikelihoodSetup(const SearchReflections &refl, const gemmi::UnitCell &cell,
                                    const gemmi::SpaceGroup &sg) {
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::Mat33 frac_t = cell.frac.mat.transpose();
    LikelihoodSetup out;
    out.ops = static_cast<int>(gops.sym_ops.size());
    out.bins = refl.bins;
    for (size_t i = 0; i < refl.hkl.size(); i++) {
        const gemmi::Miller &h = refl.hkl[i];
        if (gops.is_systematically_absent(h))
            continue;
        for (const gemmi::Op &op : gops.sym_ops) {
            const gemmi::Miller k = rotated_index(op, h);
            out.k.push_back(k);
            out.s.push_back(frac_t.multiply(miller_vec(k)));
            const double ht = (h[0] * op.tran[0] + h[1] * op.tran[1] + h[2] * op.tran[2])
                              / static_cast<double>(gemmi::Op::DEN);
            out.phase.push_back(std::polar(1.0, 2.0 * PI * ht));
            for (int a = 0; a < 3; a++)
                out.max_k[a] = std::max(out.max_k[a], std::abs(k[a]));
        }
        out.eo.push_back(std::sqrt(std::max(refl.e2[i], 0.0)));
        out.epsilon.push_back(gops.epsilon_factor_without_centering(h));
        out.s2.push_back(cell.calculate_1_d2(h));
        out.centric.push_back(gops.is_reflection_centric(h));
        out.bin.push_back(refl.bin[i]);
    }
    return out;
}

std::vector<std::complex<double>> CopyFactors(const SearchModel &model, const LikelihoodSetup &setup,
                                              const gemmi::UnitCell &cell, const gemmi::Mat33 &rotation,
                                              double d_min, size_t nthreads, const MolecularTransform *ft) {
    std::vector<std::complex<double>> g(setup.s.size());
    if (ft != nullptr && d_min >= ft->DMin()) {
        const gemmi::Mat33 rt = rotation.transpose();
        ParallelChunks(static_cast<int>(g.size()), ThreadsForWork(g.size(), nthreads), [&](int lo, int hi) {
            for (int e = lo; e < hi; e++)
                g[e] = ft->At(rt.multiply(setup.s[e])) * setup.phase[e];
        });
        return g;
    }
    gemmi::Structure st = model.st;
    std::vector<gemmi::Position> pos = ModelPositions(st.models[0]);
    for (gemmi::Position &p : pos)
        p = gemmi::Position(rotation.multiply(p));
    SetModelPositions(st.models[0], pos);
    st.cell = cell;
    st.spacegroup_hm = "P 1";
    st.setup_cell_images();
    gemmi::DensityCalculator<Table, float> dc;
    dc.d_min = d_min;
    dc.rate = 1.5;
    dc.set_grid_cell_and_spacegroup(st);
    dc.set_refmac_compatible_blur(st.models[0]);
    PutModelDensityOnGrid(dc, st.models[0], {}, nthreads);
    const gemmi::FPhiGrid<float> f1 = MapToFPhi(dc.grid);
    for (size_t e = 0; e < g.size(); e++) {
        int i = setup.k[e][0], j = setup.k[e][1], l = setup.k[e][2];
        bool conj = false;
        if (l < 0) {   // the half-l grid holds l >= 0; F(-h) = conj F(h)
            i = -i; j = -j; l = -l;
            conj = true;
        }
        i %= f1.nu; if (i < 0) i += f1.nu;
        j %= f1.nv; if (j < 0) j += f1.nv;
        const std::complex<double> v = f1.data[i + static_cast<size_t>(f1.nu) * (j + static_cast<size_t>(f1.nv) * l)];
        g[e] = (conj ? std::conj(v) : v) * std::exp(dc.blur * setup.s[e].length_sq() / 4.0) * setup.phase[e];
    }
    return g;
}

void AddCopy(const LikelihoodSetup &setup, const std::vector<std::complex<double>> &g, const gemmi::Fractional &t,
             std::vector<std::complex<double>> &f) {
    // exp(2 pi i m t_a) for every index m an axis needs, so that each term is three products.
    std::array<std::vector<std::complex<double>>, 3> table;
    const double ta[3] = {t.x, t.y, t.z};
    for (int a = 0; a < 3; a++) {
        const int m = setup.max_k[a];
        table[a].resize(2 * m + 1);
        for (int i = -m; i <= m; i++)
            table[a][i + m] = std::polar(1.0, 2.0 * PI * i * ta[a]);
    }
    const size_t nops = setup.ops;
    for (size_t i = 0; i < setup.Terms(); i++)
        for (size_t j = 0; j < nops; j++) {
            const size_t e = i * nops + j;
            const gemmi::Miller &k = setup.k[e];
            f[i] += g[e] * table[0][k[0] + setup.max_k[0]] * table[1][k[1] + setup.max_k[1]]
                    * table[2][k[2] + setup.max_k[2]];
        }
}

namespace {

// E_calc^2 of each term: |f|^2 / epsilon over its bin's mean (0 where the bin has none).
std::vector<double> calc_e2(const LikelihoodSetup &setup, const std::vector<std::complex<double>> &f) {
    const size_t n = setup.Terms();
    std::vector<double> bin_sum(setup.bins, 0.0);
    std::vector<int> bin_n(setup.bins, 0);
    std::vector<double> e2(n);
    for (size_t i = 0; i < n; i++) {
        e2[i] = std::norm(f[i]) / setup.epsilon[i];
        bin_sum[setup.bin[i]] += e2[i];
        bin_n[setup.bin[i]]++;
    }
    for (size_t i = 0; i < n; i++) {
        const double mean = bin_sum[setup.bin[i]] / bin_n[setup.bin[i]];
        e2[i] = mean > 0 ? e2[i] / mean : 0.0;
    }
    return e2;
}

// sigma_A's fall-off with resolution for the model's coordinate error, Luzzati's D, at each term.
std::vector<double> error_factor(const LikelihoodSetup &setup, double error_A) {
    std::vector<double> out(setup.Terms());
    for (size_t i = 0; i < out.size(); i++)
        out[i] = std::exp(-2.0 * PI * PI * error_A * error_A * setup.s2[i] / 3.0);
    return out;
}

double llg_sum(const LikelihoodSetup &setup, const std::vector<double> &ec2, const std::vector<double> &d,
               double scale) {
    double llg = 0;
    for (size_t i = 0; i < setup.Terms(); i++) {
        const double eo = setup.eo[i];
        const double sa = scale * d[i];
        const double v = 1.0 - sa * sa;
        const double x = 2.0 * sa * eo * std::sqrt(ec2[i]) / v;
        if (setup.centric[i])
            llg += -0.5 * std::log(v) - sa * sa * (eo * eo + ec2[i]) / (2.0 * v) + log_cosh(x / 2.0);
        else
            llg += -std::log(v) - sa * sa * (eo * eo + ec2[i]) / v + log_bessel_i0(x);
    }
    return llg;
}

}  // namespace

double LogLikelihoodGain(const LikelihoodSetup &setup, const std::vector<std::complex<double>> &f, double error_A,
                         double scale) {
    return llg_sum(setup, calc_e2(setup, f), error_factor(setup, error_A), scale);
}

double RefinedLogLikelihoodGain(const LikelihoodSetup &setup, const std::vector<std::complex<double>> &f,
                                double error_A, double *scale) {
    // Golden-section search for the scale in (0, 0.99), to a thousandth: the gain is 0 at 0 and has one
    // maximum.
    const std::vector<double> ec2 = calc_e2(setup, f), d_error = error_factor(setup, error_A);
    const double golden = (std::sqrt(5.0) - 1.0) / 2.0;
    double a = 0.0, b = 0.99;
    double c = b - golden * (b - a), d = a + golden * (b - a);
    double fc = llg_sum(setup, ec2, d_error, c), fd = llg_sum(setup, ec2, d_error, d);
    for (int iter = 0; iter < 14; iter++) {
        if (fc > fd) {
            b = d; d = c; fd = fc;
            c = b - golden * (b - a);
            fc = llg_sum(setup, ec2, d_error, c);
        } else {
            a = c; c = d; fc = fd;
            d = a + golden * (b - a);
            fd = llg_sum(setup, ec2, d_error, d);
        }
    }
    if (scale != nullptr)
        *scale = fc > fd ? c : d;
    return std::max(fc, fd);
}

double LikelihoodGain(const LikelihoodSetup &setup, const std::vector<std::complex<double>> &known, double known_llg,
                      const std::vector<std::complex<double>> &g, const gemmi::Fractional &t, double error_A,
                      double *llg, double *scale) {
    std::vector<std::complex<double>> f = known;
    AddCopy(setup, g, t, f);
    const double all = RefinedLogLikelihoodGain(setup, f, error_A, scale);
    if (llg != nullptr)
        *llg = all;
    return all - known_llg;
}

LikelihoodPeak LikelihoodTranslationZ(const LikelihoodSetup &setup, const std::vector<std::complex<double>> &known,
                                      double known_llg, const std::vector<std::complex<double>> &g,
                                      const gemmi::Fractional &t, double error_A, size_t nthreads) {
    LikelihoodPeak out;
    out.gain = LikelihoodGain(setup, known, known_llg, g, t, error_A, &out.llg, &out.scale);
    // The positions drawn from the raw 32-bit stream, which every standard library makes the same.
    std::mt19937 rng(LIKELIHOOD_SEED);
    std::vector<gemmi::Fractional> where(LIKELIHOOD_NULL_POSITIONS);
    for (gemmi::Fractional &w : where) {
        const double x = rng() / 4294967296.0, y = rng() / 4294967296.0, z = rng() / 4294967296.0;
        w = gemmi::Fractional(x, y, z);
    }
    std::vector<double> null(where.size());
    const std::vector<double> d_error = error_factor(setup, error_A);
    ParallelFor(static_cast<int>(where.size()), nthreads, [&](int i) {
        std::vector<std::complex<double>> fr = known;
        AddCopy(setup, g, where[i], fr);
        null[i] = llg_sum(setup, calc_e2(setup, fr), d_error, out.scale);
    });
    double mean = 0, s2 = 0;
    for (double x : null)
        mean += x;
    mean /= static_cast<double>(null.size());
    for (double x : null)
        s2 += (x - mean) * (x - mean);
    const double sd = std::sqrt(s2 / static_cast<double>(null.size() - 1));
    out.z = sd > 0 ? (out.llg - mean) / sd : 0.0;
    return out;
}

// --- translational NCS ---

// Following Read, Adams & McCoy (2013) Acta Cryst. D69, 176-183
TranslationalNcs DetectTranslationalNcs(const std::vector<MergedReflection> &merged, const gemmi::UnitCell &cell,
                                        const gemmi::SpaceGroup &sg) {
    constexpr double D_MIN = 5.0, D_MAX = 10.0, MIN_DISTANCE_A = 15.0, MIN_HEIGHT = 0.2;
    TranslationalNcs out;
    const SearchReflections refl = MakeSearchReflections(merged, cell, sg, D_MIN, D_MAX);
    const gemmi::GroupOps gops = sg.operations();
    int max_m[3] = {0, 0, 0};
    std::vector<std::pair<gemmi::Miller, double>> terms;   // the whole sphere, l >= 0
    for (size_t i = 0; i < refl.hkl.size(); i++)
        for (const gemmi::Op &op : gops.sym_ops)
            for (int sign : {1, -1}) {
                gemmi::Miller k = rotated_index(op, refl.hkl[i]);
                for (int &x : k)
                    x *= sign;
                if (k[2] < 0)
                    continue;
                terms.push_back({k, refl.e2[i]});
                for (int a = 0; a < 3; a++)
                    max_m[a] = std::max(max_m[a], std::abs(k[a]));
            }
    if (terms.empty())
        return out;
    // Sampled at a third of D_MIN at least.
    gemmi::FPhiGrid<float> hkl;
    hkl.unit_cell = cell;
    hkl.spacegroup = &gemmi::get_spacegroup_p1();
    hkl.axis_order = gemmi::AxisOrder::XYZ;
    hkl.half_l = true;
    const int nu = good_even_size(std::max(2 * max_m[0] + 2, static_cast<int>(std::ceil(3 * cell.a / D_MIN))));
    const int nv = good_even_size(std::max(2 * max_m[1] + 2, static_cast<int>(std::ceil(3 * cell.b / D_MIN))));
    const int nw = good_even_size(std::max(2 * max_m[2] + 2, static_cast<int>(std::ceil(3 * cell.c / D_MIN))));
    hkl.set_size_without_checking(nu, nv, nw / 2 + 1);
    for (const auto &[k, e2] : terms) {
        const size_t idx = ((k[0] % nu + nu) % nu) + static_cast<size_t>(nu) * (((k[1] % nv + nv) % nv)
                                                                               + static_cast<size_t>(nv) * k[2]);
        hkl.data[idx] = std::complex<float>(static_cast<float>(e2), 0.0f);
    }
    const gemmi::Grid<float> map = MapFromFPhi(hkl);
    const double origin = map.data[0];
    for (int w = 0; w < map.nw; w++)
        for (int v = 0; v < map.nv; v++)
            for (int u = 0; u < map.nu; u++) {
                const double value = map.data[u + static_cast<size_t>(map.nu) * (v + static_cast<size_t>(map.nv) * w)];
                if (!(value > out.height * origin))
                    continue;
                const gemmi::Fractional f(static_cast<double>(u) / map.nu, static_cast<double>(v) / map.nv,
                                          static_cast<double>(w) / map.nw);
                bool near_lattice = false;
                for (const gemmi::Op::Tran &c : gops.cen_ops) {
                    gemmi::Fractional d(f.x - static_cast<double>(c[0]) / gemmi::Op::DEN,
                                        f.y - static_cast<double>(c[1]) / gemmi::Op::DEN,
                                        f.z - static_cast<double>(c[2]) / gemmi::Op::DEN);
                    d = gemmi::Fractional(d.x - std::round(d.x), d.y - std::round(d.y), d.z - std::round(d.z));
                    if (cell.orthogonalize_difference(d).length() < MIN_DISTANCE_A)
                        near_lattice = true;
                }
                if (near_lattice)
                    continue;
                out.height = value / origin;
                out.vector = f;
            }
    out.present = out.height >= MIN_HEIGHT;
    return out;
}

bool TncsRelatesGroups(const gemmi::SpaceGroup &a, const gemmi::SpaceGroup &b, const gemmi::Fractional &v) {
    constexpr double TOLERANCE = 0.05;
    const auto mod1 = [](double x) { return x - std::round(x); };
    const gemmi::GroupOps bops = b.operations();
    for (const gemmi::Op &op : a.operations().sym_ops) {
        const gemmi::Op *other = bops.find_by_rotation(op.rot);
        if (other == nullptr)
            return false;
        // The screw parts, (1/n) sum over k of R^k t, and the same of v.
        double wa[3] = {0, 0, 0}, wb[3] = {0, 0, 0}, wv[3] = {0, 0, 0};
        gemmi::Op power = gemmi::Op::identity();
        int n = 0;
        do {
            for (int i = 0; i < 3; i++) {
                double ta = 0, tb = 0, tv = 0;
                for (int j = 0; j < 3; j++) {
                    const double r = static_cast<double>(power.rot[i][j]) / gemmi::Op::DEN;
                    ta += r * op.tran[j] / gemmi::Op::DEN;
                    tb += r * other->tran[j] / gemmi::Op::DEN;
                    tv += r * (j == 0 ? v.x : j == 1 ? v.y : v.z);
                }
                wa[i] += ta;
                wb[i] += tb;
                wv[i] += tv;
            }
            power = power.combine(gemmi::Op{op.rot, {0, 0, 0}, 'x'});
            n++;
        } while (!(power.rot == gemmi::Op::identity().rot) && n < 6);
        bool bridged = false;
        for (int m = 0; m < n && !bridged; m++) {
            bridged = true;
            for (int i = 0; i < 3; i++)
                if (std::fabs(mod1((wa[i] - wb[i] - m * wv[i]) / n)) > TOLERANCE)
                    bridged = false;
        }
        if (!bridged)
            return false;
    }
    return true;
}

// --- placements ---

gemmi::Structure PlaceSearchModel(const SearchModel &model, const gemmi::Mat33 &rotation, const gemmi::Fractional &t,
                                  const gemmi::UnitCell &cell, const gemmi::SpaceGroup &sg) {
    gemmi::Structure st = model.st;
    const gemmi::Position shift = cell.orthogonalize(t);
    std::vector<gemmi::Position> pos = ModelPositions(st.models[0]);
    for (gemmi::Position &p : pos)
        p = gemmi::Position(rotation.multiply(p) + shift);
    SetModelPositions(st.models[0], pos);
    st.cell = cell;
    st.spacegroup_hm = sg.xhm();
    st.setup_cell_images();
    return st;
}

double ClashFraction(const gemmi::Structure &placed, size_t copies) {
    const gemmi::UnitCell &cell = placed.cell;
    const gemmi::SpaceGroup *sg = placed.find_spacegroup();
    const size_t chains = placed.models[0].chains.size();
    copies = std::max<size_t>(1, std::min(copies, chains));
    // Each copy's C-alpha atoms, fractional, its centroid and its radius.
    struct Copy {
        std::vector<gemmi::Fractional> ca;
        gemmi::Fractional c0;
        double radius = 0;
    };
    std::vector<Copy> body(copies);
    for (size_t i = 0; i < chains; i++)
        for (const gemmi::Residue &r : placed.models[0].chains[i].residues)
            for (const gemmi::Atom &a : r.atoms)
                if (a.name == "CA")
                    body[i * copies / chains].ca.push_back(cell.fractionalize(a.pos));
    size_t total = 0;
    for (Copy &b : body) {
        total += b.ca.size();
        for (const gemmi::Fractional &f : b.ca)
            b.c0 = b.c0 + f;
        if (!b.ca.empty())
            b.c0 = gemmi::Fractional(b.c0 * (1.0 / static_cast<double>(b.ca.size())));
        for (const gemmi::Fractional &f : b.ca)
            b.radius = std::max(b.radius, cell.orthogonalize_difference(f - b.c0).length());
    }
    if (total == 0 || sg == nullptr)
        return 0.0;
    constexpr double CLASH_A = 3.0;
    // Every C-alpha of every image that can reach a copy - each copy under each operator and the lattice
    // shifts about it - binned in CLASH_A cubes, sorted by cube; a C-alpha clashes where one of another
    // image (not its own copy unmoved) sits within CLASH_A of it in its own cube or a neighbouring one.
    struct Image {
        long key;
        gemmi::Position x;
        int copy;
        bool unmoved;
    };
    const auto cube = [](const gemmi::Position &x, int dx, int dy, int dz) {
        return (static_cast<long>(std::floor(x.x / CLASH_A)) + dx + 4096) * 67108864L
               + (static_cast<long>(std::floor(x.y / CLASH_A)) + dy + 4096) * 8192L
               + (static_cast<long>(std::floor(x.z / CLASH_A)) + dz + 4096);
    };
    std::vector<Image> images;
    for (size_t b = 0; b < copies; b++)
        for (const gemmi::Op &op : sg->operations().all_ops_sorted()) {
            std::vector<gemmi::Fractional> mate;
            for (const gemmi::Fractional &f : body[b].ca) {
                const std::array<double, 3> x = op.apply_to_xyz({{f.x, f.y, f.z}});
                mate.push_back(gemmi::Fractional(x[0], x[1], x[2]));
            }
            gemmi::Fractional cm;
            for (const gemmi::Fractional &f : mate)
                cm = cm + f;
            cm = gemmi::Fractional(cm * (1.0 / static_cast<double>(mate.size())));
            // The lattice shifts that bring this image within reach of some copy.
            std::vector<gemmi::Fractional> shifts;
            for (size_t a = 0; a < copies; a++) {
                const gemmi::Fractional nearest(std::round(body[a].c0.x - cm.x), std::round(body[a].c0.y - cm.y),
                                                std::round(body[a].c0.z - cm.z));
                for (int dx = -1; dx <= 1; dx++)
                    for (int dy = -1; dy <= 1; dy++)
                        for (int dz = -1; dz <= 1; dz++) {
                            const gemmi::Fractional shift(nearest.x + dx, nearest.y + dy, nearest.z + dz);
                            if (cell.orthogonalize_difference(cm + shift - body[a].c0).length()
                                    <= body[a].radius + body[b].radius + CLASH_A
                                && std::none_of(shifts.begin(), shifts.end(), [&](const gemmi::Fractional &o) {
                                       return o.x == shift.x && o.y == shift.y && o.z == shift.z;
                                   }))
                                shifts.push_back(shift);
                        }
            }
            for (const gemmi::Fractional &shift : shifts) {
                const bool unmoved = op == gemmi::Op::identity() && shift.x == 0 && shift.y == 0 && shift.z == 0;
                for (const gemmi::Fractional &m : mate) {
                    const gemmi::Position x = cell.orthogonalize(m + shift);
                    images.push_back({cube(x, 0, 0, 0), x, static_cast<int>(b), unmoved});
                }
            }
        }
    std::sort(images.begin(), images.end(), [](const Image &p, const Image &q) { return p.key < q.key; });
    size_t clashing = 0;
    for (size_t a = 0; a < copies; a++)
        for (const gemmi::Fractional &f : body[a].ca) {
            const gemmi::Position x = cell.orthogonalize(f);
            bool clash = false;
            for (int ex = -1; ex <= 1 && !clash; ex++)
                for (int ey = -1; ey <= 1 && !clash; ey++)
                    for (int ez = -1; ez <= 1 && !clash; ez++) {
                        const long k = cube(x, ex, ey, ez);
                        auto it = std::lower_bound(images.begin(), images.end(), k,
                                                   [](const Image &p, long v) { return p.key < v; });
                        for (; it != images.end() && it->key == k; ++it)
                            if (!(it->unmoved && it->copy == static_cast<int>(a)) && x.dist_sq(it->x) < CLASH_A * CLASH_A) {
                                clash = true;
                                break;
                            }
                    }
            clashing += clash;
        }
    return static_cast<double>(clashing) / static_cast<double>(total);
}

gemmi::Structure AssembleCopies(const std::vector<gemmi::Structure> &copies) {
    static const std::string names = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";
    gemmi::Structure out = copies.at(0);
    out.models[0].chains.clear();
    size_t n = 0;
    for (const gemmi::Structure &c : copies)
        for (gemmi::Chain ch : c.models[0].chains) {
            ch.name = names[n % names.size()] + (n < names.size() ? std::string() : std::to_string(n / names.size()));
            out.models[0].chains.push_back(std::move(ch));
            n++;
        }
    return out;
}

std::vector<gemmi::Structure> SplitCopies(const gemmi::Structure &assembly, int copies) {
    std::vector<gemmi::Structure> body(copies, assembly);
    const size_t chains = assembly.models[0].chains.size();
    for (int k = 0; k < copies; k++) {
        body[k].models[0].chains.clear();
        for (size_t i = 0; i < chains; i++)
            if (static_cast<int>(i * copies / chains) == k)
                body[k].models[0].chains.push_back(assembly.models[0].chains[i]);
    }
    return body;
}

void CompactCopies(gemmi::Structure &placed, int copies) {
    const gemmi::UnitCell &cell = placed.cell;
    const std::vector<gemmi::Op> ops = placed.find_spacegroup()->operations().all_ops_sorted();
    const auto apply = [](const gemmi::Op &op, const gemmi::Fractional &f, const gemmi::Fractional &shift) {
        const std::array<double, 3> x = op.apply_to_xyz({{f.x, f.y, f.z}});
        return gemmi::Fractional(x[0] + shift.x, x[1] + shift.y, x[2] + shift.z);
    };
    // Each copy in turn: the image of it - an operator and a lattice shift - whose centroid is nearest the mean
    // centroid of the copies before it.
    std::vector<gemmi::Op> op(copies, gemmi::Op::identity());
    std::vector<gemmi::Fractional> shift(copies);
    const std::vector<gemmi::Structure> body = SplitCopies(placed, copies);
    gemmi::Fractional sum;
    for (int k = 0; k < copies; k++) {
        const gemmi::Fractional c = centroid(body[k]);
        gemmi::Fractional centre = c;
        if (k > 0) {
            const gemmi::Fractional target(sum * (1.0 / k));
            double nearest = INFINITY;
            for (const gemmi::Op &o : ops) {
                const gemmi::Fractional m = apply(o, c, gemmi::Fractional(0, 0, 0));
                for (int dx = -1; dx <= 1; dx++)
                    for (int dy = -1; dy <= 1; dy++)
                        for (int dz = -1; dz <= 1; dz++) {
                            const gemmi::Fractional s(std::round(target.x - m.x) + dx, std::round(target.y - m.y) + dy,
                                                      std::round(target.z - m.z) + dz);
                            const double d = cell.orthogonalize_difference(m + s - target).length();
                            if (d < nearest) {
                                nearest = d;
                                op[k] = o;
                                shift[k] = s;
                                centre = m + s;
                            }
                        }
            }
        }
        sum = sum + centre;
    }
    // The whole assembly then by one lattice shift, the mean of the centroids in the unit cell.
    const gemmi::Fractional mean(sum * (1.0 / copies));
    const gemmi::Fractional to_cell(-std::floor(mean.x), -std::floor(mean.y), -std::floor(mean.z));
    const size_t chains = placed.models[0].chains.size();
    for (size_t i = 0; i < chains; i++) {
        const size_t k = i * copies / chains;
        for (gemmi::Residue &r : placed.models[0].chains[i].residues)
            for (gemmi::Atom &a : r.atoms)
                a.pos = cell.orthogonalize(apply(op[k], cell.fractionalize(a.pos), shift[k] + to_cell));
    }
}

std::optional<SubgroupSetting> SubgroupBasis(const gemmi::UnitCell &g, const gemmi::SpaceGroup &g_sg,
                                             const gemmi::UnitCell &h, const gemmi::SpaceGroup &h_sg) {
    constexpr double TOLERANCE = 0.01;   // relative, on lengths, and on the cosines of the angles
    const gemmi::GroupOps gops = g_sg.operations();
    const auto lattice = [&](const gemmi::Vec3 &v) {
        for (const gemmi::Op::Tran &c : gops.cen_ops) {
            const double d[3] = {v.x - static_cast<double>(c[0]) / gemmi::Op::DEN,
                                 v.y - static_cast<double>(c[1]) / gemmi::Op::DEN,
                                 v.z - static_cast<double>(c[2]) / gemmi::Op::DEN};
            if (std::all_of(d, d + 3, [](double x) { return std::fabs(x - std::round(x)) < 1e-9; }))
                return true;
        }
        return false;
    };
    const double length[3] = {h.a, h.b, h.c};
    // Lattice vectors of g, in g's fractional coordinates, as long as each axis of h.
    std::array<std::vector<gemmi::Vec3>, 3> axes;
    for (int i = -4; i <= 4; i++)
        for (int j = -4; j <= 4; j++)
            for (int k = -4; k <= 4; k++) {
                const gemmi::Vec3 v(i / 2.0, j / 2.0, k / 2.0);
                if (!lattice(v))
                    continue;
                const double len = g.orthogonalize_difference(gemmi::Fractional(v)).length();
                for (int a = 0; a < 3; a++)
                    if (std::fabs(len - length[a]) < TOLERANCE * length[a])
                        axes[a].push_back(v);
            }
    const double cosine[3] = {std::cos(h.alpha * PI / 180), std::cos(h.beta * PI / 180), std::cos(h.gamma * PI / 180)};
    const auto cos_between = [&](const gemmi::Vec3 &u, const gemmi::Vec3 &v) {
        const gemmi::Position x = g.orthogonalize_difference(gemmi::Fractional(u));
        const gemmi::Position y = g.orthogonalize_difference(gemmi::Fractional(v));
        return x.dot(y) / (x.length() * y.length());
    };
    // The origin of h's setting in it: g's operators carried into h's axes, those of them h has shifted by o
    // onto h's own - each translation t' + (1 - R) o the same as h's, modulo the lattice.
    const gemmi::GroupOps hops = h_sg.operations();
    const auto origin = [&](const gemmi::Mat33 &m) -> std::optional<gemmi::Vec3> {
        const gemmi::Mat33 inv = m.inverse();
        struct Pair { gemmi::Mat33 r; gemmi::Vec3 t, t_h; };
        std::vector<Pair> pairs;
        for (const gemmi::Op &op : gops.all_ops_sorted()) {
            gemmi::Mat33 r;
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    r.a[i][j] = static_cast<double>(op.rot[i][j]) / gemmi::Op::DEN;
            const gemmi::Mat33 rh = inv.multiply(r).multiply(m);
            const gemmi::Vec3 th = inv.multiply(gemmi::Vec3(op.tran[0], op.tran[1], op.tran[2]) / gemmi::Op::DEN);
            for (const gemmi::Op &hop : hops.all_ops_sorted()) {
                bool same = true;
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 3; j++)
                        same = same && std::fabs(rh.a[i][j] - static_cast<double>(hop.rot[i][j]) / gemmi::Op::DEN) < 1e-6;
                if (same)
                    pairs.push_back({rh, th, gemmi::Vec3(hop.tran[0], hop.tran[1], hop.tran[2]) / gemmi::Op::DEN});
            }
        }
        for (int i = 0; i < 24; i++)
            for (int j = 0; j < 24; j++)
                for (int k = 0; k < 24; k++) {
                    const gemmi::Vec3 o(i / 24.0, j / 24.0, k / 24.0);
                    const bool all = std::all_of(pairs.begin(), pairs.end(), [&](const Pair &p) {
                        // Each of g's operators that lands on h's rotations has to land on one of h's operators.
                        const gemmi::Vec3 t = p.t + o - p.r.multiply(o);
                        for (const gemmi::Op &hop : hops.all_ops_sorted()) {
                            gemmi::Mat33 hr;
                            for (int a = 0; a < 3; a++)
                                for (int b = 0; b < 3; b++)
                                    hr.a[a][b] = static_cast<double>(hop.rot[a][b]) / gemmi::Op::DEN;
                            if (!hr.approx(p.r, 1e-6))
                                continue;
                            const gemmi::Vec3 d = t - gemmi::Vec3(hop.tran[0], hop.tran[1], hop.tran[2]) / gemmi::Op::DEN;
                            if (std::fabs(d.x - std::round(d.x)) < 1e-6 && std::fabs(d.y - std::round(d.y)) < 1e-6
                                && std::fabs(d.z - std::round(d.z)) < 1e-6)
                                return true;
                        }
                        return false;
                    });
                    if (all)
                        return o;
                }
        return std::nullopt;
    };
    std::optional<SubgroupSetting> best;
    double best_error = INFINITY;
    for (const gemmi::Vec3 &a : axes[0])
        for (const gemmi::Vec3 &b : axes[1])
            for (const gemmi::Vec3 &c : axes[2]) {
                const double error = std::fabs(cos_between(b, c) - cosine[0]) + std::fabs(cos_between(a, c) - cosine[1])
                                     + std::fabs(cos_between(a, b) - cosine[2]);
                const gemmi::Mat33 m(a.x, b.x, c.x, a.y, b.y, c.y, a.z, b.z, c.z);
                if (error < 3 * TOLERANCE && m.determinant() > 0 && error < best_error)
                    if (const auto o = origin(m)) {
                        best_error = error;
                        best = SubgroupSetting{m, *o};
                    }
            }
    return best;
}

gemmi::Structure ExpandIntoSubgroup(const gemmi::Structure &placed, int copies, const gemmi::SpaceGroup &g_sg,
                                    const SubgroupSetting &setting, const gemmi::UnitCell &h,
                                    const gemmi::SpaceGroup &h_sg, int *copies_out) {
    constexpr double SAME = 0.01;   // fractional, between the centroids of two images
    const gemmi::Mat33 to_h = setting.basis.inverse();
    const gemmi::GroupOps hops = h_sg.operations();
    std::vector<gemmi::Structure> out;
    std::vector<gemmi::Fractional> centroids;
    for (const gemmi::Structure &copy : SplitCopies(placed, copies))
        for (const gemmi::Op &op : g_sg.operations().all_ops_sorted()) {
            gemmi::Structure image = copy;
            std::vector<gemmi::Position> pos = ModelPositions(image.models[0]);
            std::vector<gemmi::Vec3> f;
            gemmi::Vec3 c;
            for (const gemmi::Position &p : pos) {
                const gemmi::Fractional x = placed.cell.fractionalize(p);
                const std::array<double, 3> y = op.apply_to_xyz({{x.x, x.y, x.z}});
                f.push_back(to_h.multiply(gemmi::Vec3(y[0], y[1], y[2])) + setting.origin);
                c += f.back();
            }
            c *= 1.0 / static_cast<double>(f.size());
            const gemmi::Vec3 shift(-std::floor(c.x), -std::floor(c.y), -std::floor(c.z));
            const gemmi::Fractional centre(c + shift);
            // An image the subgroup's own symmetry makes of one already kept is the same copy.
            const bool seen = std::any_of(centroids.begin(), centroids.end(), [&](const gemmi::Fractional &k) {
                for (const gemmi::Op &hop : hops.all_ops_sorted()) {
                    const std::array<double, 3> y = hop.apply_to_xyz({{k.x, k.y, k.z}});
                    const double d[3] = {y[0] - centre.x, y[1] - centre.y, y[2] - centre.z};
                    if (std::all_of(d, d + 3, [](double x) { return std::fabs(x - std::round(x)) < SAME; }))
                        return true;
                }
                return false;
            });
            if (seen)
                continue;
            centroids.push_back(centre);
            for (size_t i = 0; i < pos.size(); i++)
                pos[i] = h.orthogonalize(gemmi::Fractional(f[i] + shift));
            SetModelPositions(image.models[0], pos);
            out.push_back(std::move(image));
        }
    gemmi::Structure st = AssembleCopies(out);
    st.cell = h;
    st.spacegroup_hm = h_sg.xhm();
    st.setup_cell_images();
    if (copies_out != nullptr)
        *copies_out = static_cast<int>(out.size());
    return st;
}

// The density of the Matthews coefficient over protein crystals: a Gumbel (extreme-value) distribution
// - the family Kantardjieff & Rupp fit to this highly skewed peak - with their mode (2.34 A^3/Da) and
// mean (2.69 A^3/Da) for 10471 protein crystal forms, which make its scale (mean - mode) / Euler's
// constant; without their resolution dependence.
// Following Kantardjieff & Rupp (2003) Protein Sci. 12, 1865-1871
std::vector<double> MatthewsProbabilities(double asu_volume, double mass_da) {
    constexpr double MODE = 2.34, MEAN = 2.69, EULER_GAMMA = 0.5772156649;
    constexpr double SCALE = (MEAN - MODE) / EULER_GAMMA;
    std::vector<double> p;
    for (int n = 1; asu_volume / (n * mass_da) >= VM_MIN; n++) {
        const double z = (asu_volume / (n * mass_da) - MODE) / SCALE;
        p.push_back(std::exp(-z - std::exp(-z)));
    }
    const double sum = std::accumulate(p.begin(), p.end(), 0.0);
    for (double &x : p)
        x /= sum;
    return p;
}

std::vector<gemmi::SpaceGroup> SameRotationGroups(const gemmi::SpaceGroup &sg) {
    const gemmi::GroupOps ops = sg.operations();
    std::vector<gemmi::SpaceGroup> out{sg};
    for (const gemmi::SpaceGroup &g : gemmi::spacegroup_tables::main) {
        const gemmi::GroupOps gops = g.operations();
        if (!same_rotations_and_centring(ops, gops) || gemmi::find_spacegroup_by_ops(gops) != &g)
            continue;
        // The table lists some groups a second time on another origin (P 21 21 2 and "P 21212(a)",
        // I 2 2 2 and "I 2 2 2a"): the same crystal, which would tie with itself in the choice.
        if (std::none_of(out.begin(), out.end(), [&](const gemmi::SpaceGroup &k) { return same_up_to_origin(k, g); }))
            out.push_back(g);
    }
    return out;
}

// --- the search and the decision ---

namespace {

// The expected log-likelihood gain of one copy of the model on the reflections of `merge` the search is made
// on: sum sigma_A^4 / 2, with sigma_A^2 the part of the scattering the copy is - one over the copy number the
// cell most probably holds, by Matthews - times Luzzati's D^2 for the coordinate error the pLDDTs predict.
// Following McCoy et al. (2017) Proc. Natl. Acad. Sci. USA 114, 3637-3641
double ExpectedLogLikelihoodGain(const SearchModel &model, const MRMerge &merge, double d_min, double d_max) {
    const gemmi::UnitCell cell(merge.cell);
    const SearchReflections refl = MakeSearchReflections(*merge.merged, cell, merge.space_group, d_min, d_max);
    const double asu_volume = cell.volume / static_cast<double>(merge.space_group.operations().order());
    const std::vector<double> pm = MatthewsProbabilities(asu_volume, model.mass_da);
    size_t likely = 0;
    for (size_t n = 0; n < pm.size(); n++)
        if (pm[n] > pm[likely])
            likely = n;
    const double fraction = 1.0 / static_cast<double>(likely + 1);
    double ellg = 0;
    for (const gemmi::Miller &h : refl.hkl) {
        const double d = std::exp(-2.0 * PI * PI * model.error_A * model.error_A * cell.calculate_1_d2(h) / 3.0);
        ellg += fraction * fraction * d * d * d * d / 2.0;
    }
    return ellg;
}

#ifdef JFJOCH_USE_CUDA
// What one merge's placements need of the GPU, worked out on the CPU: the rigid body's pool - one for every fit
// of the merge, sized for the largest, the most copies the cell holds (Matthews) in any of its groups, planned
// but without engines; null where the GPU cannot grid them - and the largest score engine.
struct MergeGPUSize {
    std::unique_ptr<RigidBodyGPUPool> pool;
    size_t rigid_body = 0;
    size_t rigid_body_engines = 0;
    size_t structure_factors = 0;
};

MergeGPUSize size_merge_gpu(const SearchModel &model, const MRMerge &merge, double d_min, int device) {
    set_gpu(device);
    MergeGPUSize out;
    const gemmi::UnitCell cell(merge.cell);
    const std::vector<gemmi::SpaceGroup> groups = SameRotationGroups(merge.space_group);
    const std::vector<double> pm = MatthewsProbabilities(cell.volume / static_cast<double>(merge.space_group.operations().order()),
                                                         model.mass_da);
    int copies_max = 1;
    for (size_t n = 0; n < pm.size(); n++)
        if (pm[n] >= MATTHEWS_P_MIN)
            copies_max = static_cast<int>(n) + 1;
    // Every fit is given the reflections of its finest zone.
    size_t observations = 0;
    for (const MergedReflection &r : *merge.merged)
        if (!std::isnan(r.F) && r.d >= RigidBodyLadder(d_min).back())
            ++observations;
    // As many fits as run at once: a group's first copies side by side, the groups side by side, or a null's
    // replicates.
    out.rigid_body_engines = std::max<size_t>(groups.size() * RESCORED_PER_GROUP, NULL_REPLICATES);
    Logger quiet = Logger::Buffered();
    bool rigid_body_gpu = true;   // every group's fits can be gridded
    for (const gemmi::SpaceGroup &sg : groups) {
        const gemmi::Structure one = PlaceSearchModel(model, gemmi::Mat33(), gemmi::Fractional(0, 0, 0), cell, sg);
        const gemmi::Structure most = AssembleCopies(std::vector<gemmi::Structure>(copies_max, one));
        for (const gemmi::Structure *st : {&one, &most}) {
            if (!out.pool)
                out.pool = RigidBodyGPUPool::Plan(st->models[0], cell, sg, d_min, observations, quiet);
            rigid_body_gpu = rigid_body_gpu && out.pool && out.pool->Cover(st->models[0], sg, quiet);
        }
        try {   // as ScoreEngines::get() makes it, which leaves the scores on the CPU where it cannot
            const ModelStructureFactorsGPU sf(device, most.models[0], cell, sg, d_min);
            if (sf.Supported())
                out.structure_factors = std::max(out.structure_factors, ScoreEngines::Bytes(sf));
        } catch (const std::exception &) {
            cuda_clear_error();
        }
    }
    if (rigid_body_gpu)
        out.rigid_body = out.pool->EngineBytes();
    return out;
}
#endif

// The search and the decision for one search model.
// `gpu_budget`: what the search may hold on its card (PlanMolecularReplacementGPU); `other_budgets`: on each other
// card, in the order from it.
MolecularReplacementResult search_model(const SearchModel &model, const std::vector<MRMerge> &merges, Logger &logger,
                                        size_t nthreads, size_t gpu_budget, const std::vector<size_t> &other_budgets) {
    MolecularReplacementResult result;
    result.residues_read = model.residues_read;
    result.residues_kept = model.residues_kept;
    result.mass_da = model.mass_da;
    result.search_model = model.description;
    result.predicted_model = model.predicted;
    auto t0 = std::chrono::steady_clock::now();
    if (merges.empty() || merges[0].merged == nullptr) {
        result.failure_reason = "no merge to search";
        return result;
    }
    double data_d_min = 1e9;
    for (const MergedReflection &r : *merges[0].merged)
        if (r.d > 0)
            data_d_min = std::min<double>(data_d_min, r.d);
    result.d_min_search = std::max(SEARCH_D_MIN, data_d_min);
    result.d_max_search = SEARCH_D_MAX;
    result.d_min_score = std::max(SCORE_D_MIN, data_d_min);
    if (model.predicted)
        logger.Info("Molecular replacement: {}: {} of {} residues kept at pLDDT >= 70 ({:.1f} kDa, radius {:.1f} A)",
                    model.description, model.residues_kept, model.residues_read, model.mass_da / 1000.0,
                    model.radius_A);
    else
        logger.Info("Molecular replacement: {}: an experimental structure, {} polymer residues ({:.1f} kDa, radius {:.1f} A)",
                    model.description, model.residues_kept, model.mass_da / 1000.0, model.radius_A);
    // What a placement of the model can gain at best: a model too small a part of the cell, or too far from
    // it, for its placement to stand out is not searched for.
    const double ellg = ExpectedLogLikelihoodGain(model, merges[0], result.d_min_search, result.d_max_search);
    logger.Info("Molecular replacement: {}: expected LLG {:.1f}", model.description, ellg);
    if (ellg < ELLG_MIN) {
        result.ok = true;
        result.decision = fmt::format("NOT_PLACED: an expected LLG of {:.1f}, below {:.0f}", ellg, ELLG_MIN);
        return result;
    }

#ifdef JFJOCH_USE_CUDA
    // Each merge's GPU sizes; the answer merge's found on the CPU while the transform is made.
    std::vector<std::future<MergeGPUSize>> sized(merges.size());
    if (get_gpu_count() > 0)
        sized[0] = std::async(std::launch::async, size_merge_gpu, std::cref(model), std::cref(merges[0]),
                              result.d_min_score, RigidBodyGPUEngine::CurrentDevice());
#endif
    t0 = std::chrono::steady_clock::now();
    std::optional<MolecularTransform> ft_made;
    try {
        ft_made.emplace(model, result.d_min_search, nthreads, gpu_budget);
    } catch (const std::exception &e) {   // the GPU's FFT
        result.failure_reason = std::string("the molecular transform: ") + e.what();
        return result;
    }
    const MolecularTransform &ft = *ft_made;
    const std::vector<gemmi::Mat33> sphere = UniformRotations(ROTATION_STEP_DEG);
    [[maybe_unused]] size_t transform_bytes = ft.Grid().data.size() * sizeof(std::complex<float>);
#ifdef JFJOCH_USE_CUDA
    // The rotation and translation functions on the GPU where the transform fits the budget (the plan's first
    // part, PlanMolecularReplacementGPU); the rest of the search is the same either way.
    std::unique_ptr<MolecularReplacementGPU> gpu;
    const int device = get_gpu_count() > 0 ? RigidBodyGPUEngine::CurrentDevice() : 0;
    bool packed = false;
    if (get_gpu_count() > 0 && transform_bytes <= gpu_budget) {
        // Packed - here and in every copy on the other cards - where the answer merge's plan holds as much beside
        // it on every card (PackMolecularTransformGPU), decided on that merge's sizes, which its plan then takes
        // as they are.
        MergeGPUSize size = sized[0].get();
        MolecularReplacementGPUNeed need;
        need.budget = gpu_budget;
        need.other_budgets = other_budgets;
        need.transform = transform_bytes;
        need.rigid_body = size.rigid_body;
        need.rigid_body_engines = size.rigid_body_engines;
        need.structure_factors = size.structure_factors;
        // The answer merge's rotation function, as search_merge() makes it.
        const gemmi::UnitCell cell0(merges[0].cell);
        const gemmi::SpaceGroup &sg0 = merges[0].space_group;
        const size_t orientations = RotationAsu(sphere, CartesianPointGroup(sg0, cell0)).size();
        const size_t reflections = MakeSearchReflections(*merges[0].merged, cell0, sg0, result.d_min_search,
                                                         result.d_max_search).hkl.size();
        need.rotation_interpolations = static_cast<double>(orientations) * static_cast<double>(reflections)
                                       * static_cast<double>(sg0.operations().sym_ops.size());
        const size_t packed_bytes = MolecularReplacementGPU::TransformBytes(ft, true);
        packed = PackMolecularTransformGPU(need, packed_bytes);
        sized[0] = std::async(std::launch::deferred, [size = std::move(size)]() mutable { return std::move(size); });
        MolecularReplacementGPUNeed with_packed = need;
        with_packed.transform = packed_bytes;
        const double s_plain = MolecularReplacementGPUSeconds(need, PlanMolecularReplacementGPU(need), false);
        const double s_packed = MolecularReplacementGPUSeconds(with_packed, PlanMolecularReplacementGPU(with_packed), true);
        logger.Info("Molecular replacement: the transform on the GPU {}{} - expected rotation function and rigid body "
                    "{:.1f} s packed, {:.1f} s plain ({} orientations x {} reflections)",
                    packed ? fmt::format("packed, {} in place of {}", in_gb(packed_bytes), in_gb(transform_bytes))
                           : fmt::format("plain, {} (packed, {})", in_gb(transform_bytes), in_gb(packed_bytes)),
                    other_budgets.empty() ? "" : ", the same in each copy on the other cards", s_packed, s_plain,
                    orientations, reflections);
        try {
            gpu = std::make_unique<MolecularReplacementGPU>(ft, packed);
        } catch (const JFJochException &e) {
            result.failure_reason = std::string("GPU: ") + e.what();
            return result;
        }
        transform_bytes = MolecularReplacementGPU::TransformBytes(ft, packed);
    }
    result.gpu_search = gpu != nullptr;
    // The transform's copies on the other cards the plan gives one (made by the first merge's plan, the same for
    // every merge), and the cards that score a function's orientations: this one first.
    std::vector<std::unique_ptr<MolecularReplacementGPU>> copies;
    std::vector<MolecularReplacementGPUOnCard> search_cards;
    if (gpu)
        search_cards.push_back({device, gpu.get()});
#endif
    result.t_transform = seconds_since(t0);
    result.tncs = DetectTranslationalNcs(*merges[0].merged, gemmi::UnitCell(merges[0].cell), merges[0].space_group);
    logger.Info("Molecular replacement: native Patterson's highest peak off the lattice {:.2f} of the origin at {:.3f} {:.3f} {:.3f}{}",
                result.tncs.height, result.tncs.vector.x, result.tncs.vector.y, result.tncs.vector.z,
                result.tncs.present ? " - tNCS" : "");
    ScoreEngines scorers;
#ifdef JFJOCH_USE_CUDA
    // Each merge's rigid-body engines, reserved by its plan and kept until its choice is made (choose_in).
    std::vector<std::unique_ptr<RigidBodyGPUPool>> rigid_body(merges.size());
#endif
    const auto rigid_body_pool = [&](size_t m) -> RigidBodyGPUPool * {
#ifdef JFJOCH_USE_CUDA
        return rigid_body[m].get();
#else
        (void) m;
        return nullptr;
#endif
    };
    // What merge m's search and placements put on the GPU, decided at once before its search starts
    // (PlanMolecularReplacementGPU), on the sizes size_merge_gpu() found - for the answer's merge while the
    // transform was made.
    const auto plan_gpu = [&](size_t m) {
#ifdef JFJOCH_USE_CUDA
        if (get_gpu_count() == 0)
            return;
        for (auto &pool : rigid_body)
            pool.reset();   // the other merge's choice is made
        if (!sized[m].valid())
            sized[m] = std::async(std::launch::deferred, size_merge_gpu, std::cref(model), std::cref(merges[m]),
                                  result.d_min_score, RigidBodyGPUEngine::CurrentDevice());
        MergeGPUSize size = sized[m].get();
        MolecularReplacementGPUNeed need;
        need.budget = gpu_budget;
        need.other_budgets = other_budgets;
        need.transform = transform_bytes;
        need.rigid_body = size.rigid_body;
        // Engines for the fits the choice runs at once besides: a null's replicates, beside them a carry and a group
        // searched again (search_merge's work ahead of the choice). The layout of the transform was decided on the
        // search's own fits.
        need.rigid_body_engines = std::max<size_t>(size.rigid_body_engines, NULL_REPLICATES + 1 + RESCORED_PER_GROUP);
        need.structure_factors = size.structure_factors;
        const MolecularReplacementGPUPlan plan = PlanMolecularReplacementGPU(need);
        const int cards = get_gpu_count();
        std::map<int, size_t> room;
        std::vector<size_t> engines;
        for (size_t k = 0; k < plan.cards.size(); k++) {
            room[(device + static_cast<int>(k)) % cards] = plan.cards[k].room;
            engines.push_back(plan.cards[k].rigid_body_engines);
        }
        scorers.SetRoom(room, device, plan.structure_factors);
        if (plan.rigid_body_engines > 0) {
            size.pool->Reserve(engines);
            rigid_body[m] = std::move(size.pool);
        }
        if (gpu && search_cards.size() == 1) {
            std::vector<int> on;
            for (size_t k = 1; k < plan.cards.size(); k++)
                if (plan.cards[k].transform)
                    on.push_back((device + static_cast<int>(k)) % cards);
            copies.resize(on.size());
            std::vector<std::future<void>> uploading;
            for (size_t i = 0; i < on.size(); i++)
                uploading.push_back(std::async(std::launch::async, [&, i] {
                    const ScopedGpuPin pin(on[i]);
                    copies[i] = std::make_unique<MolecularReplacementGPU>(ft, packed);
                }));
            for (auto &u : uploading)
                u.get();
            for (size_t i = 0; i < on.size(); i++)
                search_cards.push_back({on[i], copies[i].get()});
        }
        logger.Info("Molecular replacement: {} on the GPU: transform {}, rigid body {}, scores {} - {} held of a {} "
                    "budget, {} left for the score engines and the functions' buffers",
                    merges[m].name, plan.search ? in_gb(need.transform) : "on the CPU",
                    plan.rigid_body_engines > 0 ? fmt::format("{} x {}", plan.rigid_body_engines, in_gb(need.rigid_body))
                                                : "on the CPU",
                    plan.structure_factors ? "up to " + in_gb(need.structure_factors) + " each" : "on the CPU",
                    in_gb(plan.bytes), in_gb(gpu_budget), in_gb(plan.room));
        if (plan.cards.size() > 1) {
            std::string per_card;
            for (const MolecularReplacementGPUCard &c : plan.cards)
                per_card += fmt::format("{}{}{}", per_card.empty() ? "" : "/", c.transform ? "T+" : "",
                                        c.rigid_body_engines);
            logger.Info("Molecular replacement: {} on the cards from this one: {} (T: a copy of the transform, then "
                        "the rigid-body engines); the functions split over {} card(s)",
                        merges[m].name, per_card, search_cards.size());
        }
#else
        (void) m;
#endif
    };
#ifdef JFJOCH_USE_CUDA
    // The cards whose room holds the buffers of a whole call of `bytes`, which a slice of it never needs more
    // than - this one always, as the call is made on the GPU only where it fits there - and the room a slice
    // holds on its card while it runs.
    const auto fitting = [&](size_t bytes) {
        std::vector<MolecularReplacementGPUOnCard> out{search_cards[0]};
        for (size_t k = 1; k < search_cards.size(); k++)
            if (scorers.Fits(search_cards[k].device, bytes))
                out.push_back(search_cards[k]);
        return out;
    };
    const MolecularReplacementGPUHold hold = [&](int card, size_t bytes) -> std::shared_ptr<void> {
        return scorers.Hold(card, bytes);
    };
#endif
    // A rotation or a translation function on the GPU where the search is there and the call's working buffers
    // fit the room on this card, on the CPU otherwise - the same function, equal to rounding. On the GPU its
    // orientations are split over the cards with a copy of the transform and room for them, each slice holding
    // its buffers' room on its card while it runs; the result is the same on any number of cards.
    const auto rotation_function = [&](const SearchReflections &refl, const gemmi::UnitCell &cell,
                                       const gemmi::SpaceGroup &sg, const std::vector<gemmi::Mat33> &rotations) {
#ifdef JFJOCH_USE_CUDA
        // The bytes only where the search is on the GPU: sizing a call asks the CUDA runtime, which a machine
        // without a usable GPU does not answer.
        if (gpu) {
            const size_t bytes = MolecularReplacementGPU::RotationBytes(refl, sg, rotations.size());
            if (scorers.Fits(device, bytes))
                return SplitRotationFunction(fitting(bytes), refl, cell, sg, rotations, hold);
        }
#endif
        return RotationFunction(ft, refl, cell, sg, rotations, nthreads);
    };
    const auto translation_function = [&](const TranslationSetup &setup, const std::vector<gemmi::Mat33> &rotations,
                                          const std::vector<std::complex<double>> *known,
                                          TranslationSetupGPU *prepared) {
#ifdef JFJOCH_USE_CUDA
        if (gpu) {
            const size_t bytes = MolecularReplacementGPU::TranslationBytes(setup, rotations.size(), known != nullptr);
            if (scorers.Fits(device, bytes))
                return SplitTranslationFunction(fitting(bytes), setup, rotations, known, prepared, hold);
        }
#else
        (void) prepared;
#endif
        return TranslationFunction(ft, setup, rotations, known, nthreads);
    };

    // The null of a candidate (null_sigma) placed in the orientation `orientation` before the rigid body.
    const auto null_of = [&](const MRCandidate &c, const gemmi::Mat33 &orientation) {
        const int merge = c.merge;
        // One copy: its replicates placed by the translation function, as it was.
        std::function<std::vector<gemmi::Fractional>(const std::vector<gemmi::Mat33> &)> translate;
        if (c.copies == 1)
            translate = [&](const std::vector<gemmi::Mat33> &turned) {
                const SearchReflections refl = MakeSearchReflections(*merges[merge].merged,
                                                                     gemmi::UnitCell(merges[merge].cell),
                                                                     merges[merge].space_group,
                                                                     result.d_min_search, result.d_max_search);
                const std::vector<TranslationPeak> tf = translation_function(
                        MakeTranslationSetup(refl, gemmi::UnitCell(merges[merge].cell), c.space_group), turned,
                        nullptr, nullptr);
                std::vector<gemmi::Fractional> out;
                for (const TranslationPeak &p : tf)
                    out.push_back(p.t);
                return out;
            };
        return null_sigma(*c.placed, c.copies, orientation, c.space_group, *merges[merge].merged,
                          result.d_min_score, rigid_body_pool(merge), nthreads, &scorers, translate);
    };
    // The comparisons of a candidate `b` the choice falls on with another of its merge, `c`, as choose_in() makes
    // them: b's copies carried into c's group, where c placed fewer beside tNCS, and the paired R, where the two are
    // within the R-free margin with as many copies.
    const auto needs_carry = [&](const MRCandidate &c, const MRCandidate &b) {
        return result.tncs.present && c.copies < b.copies
               && (TncsRelatesGroups(c.space_group, b.space_group, result.tncs.vector)
                   || enantiomorphs(c.space_group, b.space_group));
    };
    const auto needs_paired = [&](const MRCandidate &c, const MRCandidate &b) {
        return !(c.r_free - b.r_free >= R_FREE_MARGIN) && c.copies == b.copies;
    };
    const auto carry_of = [&](const MRCandidate &c, const MRCandidate &b) {
        return carry_copies(*b.placed, b.copies, c.space_group, *merges[b.merge].merged, result.d_min_score,
                            rigid_body_pool(b.merge), nthreads, &scorers);
    };
    const auto paired_of = [&](const MRCandidate &c, const MRCandidate &b) {
        return paired_r_z(*c.placed, c.space_group, *b.placed, b.space_group, *merges[b.merge].merged,
                          result.d_min_score, nthreads, &scorers);
    };
    // The work of the choice started before the choice comes to it, beside what decides where it falls: the null of
    // the placement it is expected to fall on, and that placement's comparisons with the others. Each is taken where
    // the choice comes to the same placements; a null or a comparison is the same number whenever it is computed, so
    // this changes when they run, never what they give. All are waited for before a merge's rigid-body engines are
    // given back.
    struct Ahead {
        std::shared_ptr<gemmi::Structure> placed;   // the one the choice falls on
        std::shared_ptr<gemmi::Structure> other;    // the one it is compared with; none for its null
        std::shared_future<double> null_sigma, paired_z;
        std::shared_future<PlacementScore> carried;
    };
    std::vector<Ahead> ahead;
    const auto find_ahead = [&](const MRCandidate &b, const MRCandidate *c) -> const Ahead * {
        for (const Ahead &a : ahead)
            if (a.placed == b.placed && a.other == (c != nullptr ? c->placed : nullptr))
                return &a;
        return nullptr;
    };
    // `b`'s null (with its orientation before the rigid body), where it is not already started, and its comparisons
    // with `others` - those of its merge that pack.
    const auto start_ahead = [&](const MRCandidate &b, const gemmi::Mat33 *orientation,
                                 const std::vector<MRCandidate> &others) {
        if (orientation != nullptr && find_ahead(b, nullptr) == nullptr)
            ahead.push_back({b.placed, nullptr,
                             std::async(std::launch::async, [&, b, o = *orientation] { return null_of(b, o); }).share(),
                             {}, {}});
        for (const MRCandidate &c : others) {
            if (c.placed == b.placed || c.clash_fraction > CLASH_MAX || find_ahead(b, &c) != nullptr)
                continue;
            Ahead a{b.placed, c.placed, {}, {}, {}};
            if (needs_carry(c, b))
                a.carried = std::async(std::launch::async, [&, b, c] { return carry_of(c, b); }).share();
            if (needs_paired(c, b))
                a.paired_z = std::async(std::launch::async, [&, b, c] { return paired_of(c, b); }).share();
            if (a.carried.valid() || a.paired_z.valid())
                ahead.push_back(std::move(a));
        }
    };
    const auto wait_ahead = [&] {
        for (Ahead &a : ahead)
            for (const std::shared_future<double> *f : {&a.null_sigma, &a.paired_z})
                if (f->valid())
                    f->wait();
        for (Ahead &a : ahead)
            if (a.carried.valid())
                a.carried.wait();
        ahead.clear();
    };

    std::vector<gemmi::Mat33> orientations;   // of each candidate's placement, before the rigid body
    // One merge: the rotation function over its point group, then for each of its groups the
    // translation function and the best placements through packing, the rigid body and R-free.
    const auto search_merge = [&](size_t m) {
        wait_ahead();   // before plan_gpu() gives the last merge's engines back
        const MRMerge &merge = merges[m];
        const gemmi::UnitCell cell(merge.cell);
        const double d_min = result.d_min_score;
        // --- rotation ---
        t0 = std::chrono::steady_clock::now();
        const SearchReflections refl = MakeSearchReflections(*merge.merged, cell, merge.space_group,
                                                             result.d_min_search, result.d_max_search);
        const std::vector<gemmi::Mat33> pg = CartesianPointGroup(merge.space_group, cell);
        const std::vector<gemmi::Mat33> rotations = RotationAsu(sphere, pg);
        // The likelihood's reflections: down to LLG_D_MIN, or as far as the lowest-resolution LLG_TERMS of
        // them reach where there are more - at least the search's own.
        std::vector<double> ds;
        for (const MergedReflection &r : *merge.merged)
            if (std::isfinite(r.I) && r.d <= result.d_max_search)
                ds.push_back(r.d);
        std::sort(ds.begin(), ds.end(), std::greater<>());
        double d_llg = std::max(LLG_D_MIN, data_d_min);
        if (ds.size() > LLG_TERMS)
            d_llg = std::max(d_llg, std::min(result.d_min_search, ds[LLG_TERMS - 1]));
        const SearchReflections lrefl = MakeSearchReflections(*merge.merged, cell, merge.space_group, d_llg,
                                                              result.d_max_search);
        plan_gpu(m);
#ifdef __APPLE__
        // On the Apple GPU where there is one, from its copy of the transform, made for this stage and given back
        // before the translation function: the seeds' few orientations later on are scored on the CPU. Where the
        // GPU fails, on the CPU from there on - a Mac has no other GPU to try.
        std::unique_ptr<MolecularReplacementMetal> metal;
        const auto metal_failed = [&](const JFJochException &e) {
            logger.Warning("Molecular replacement: the rotation function on the Apple GPU failed, on the CPU instead: {}",
                           e.what());
            metal.reset();
        };
        try {
            if (MolecularReplacementMetal::Available(ft))
                metal = std::make_unique<MolecularReplacementMetal>(ft, nthreads);
        } catch (const JFJochException &e) {
            metal_failed(e);
        }
#endif
        const auto rotation_stage = [&](const std::vector<gemmi::Mat33> &r) {
#ifdef __APPLE__
            if (metal) {
                try {
                    return metal->RotationFunction(refl, cell, merge.space_group, r);
                } catch (const JFJochException &e) {
                    metal_failed(e);
                }
            }
#endif
            return rotation_function(refl, cell, merge.space_group, r);
        };
        const std::vector<double> rf = rotation_stage(rotations);
        double rf_mean = 0, rf_sd = 0;
        for (double x : rf)
            rf_mean += x;
        rf_mean /= static_cast<double>(rf.size());
        for (double x : rf)
            rf_sd += (x - rf_mean) * (x - rf_mean);
        rf_sd = std::sqrt(rf_sd / static_cast<double>(rf.size()));
        // The highest orientations, one per peak: a rotation within two steps of one already taken
        // (in any of its symmetry classes) belongs to that one's peak.
        std::vector<size_t> order(rf.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return rf[a] > rf[b]; });
        std::vector<size_t> peaks;
        for (size_t i : order) {
            if (std::none_of(peaks.begin(), peaks.end(), [&](size_t p) {
                    return RotationDistanceDeg(rotations[i], rotations[p], pg) < 2 * ROTATION_STEP_DEG;
                }))
                peaks.push_back(i);
            if (static_cast<int>(peaks.size()) == TRANSLATION_ROTATIONS)
                break;
        }
        // Each peak refined to the function's local maximum, off the sampling: a large model turned by
        // half a sampling step is a few angstroms out at its surface, which costs the translation
        // function much of its peak. Hill climbing about the three axes, the step halved from half the
        // sampling to an eighth.
        std::vector<gemmi::Mat33> peak_rotations;
        std::vector<double> peak_rf;
        for (size_t p : peaks) {
            peak_rotations.push_back(rotations[p]);
            peak_rf.push_back(rf[p]);
        }
        for (double step = ROTATION_STEP_DEG / 2; step >= ROTATION_STEP_DEG / 8 - 1e-9; step /= 2) {
            std::vector<char> active(peaks.size(), 1);
            for (int iter = 0; iter < PEAK_REFINE_ITERATIONS
                               && std::find(active.begin(), active.end(), 1) != active.end(); iter++) {
                std::vector<gemmi::Mat33> trial;
                for (size_t k = 0; k < peaks.size(); k++)
                    if (active[k])
                        for (int axis = 0; axis < 3; axis++)
                            for (double sign : {1.0, -1.0})
                                trial.push_back(axis_rotation(axis, sign * step).multiply(peak_rotations[k]));
                const std::vector<double> v = rotation_stage(trial);
                size_t next = 0;
                for (size_t k = 0; k < peaks.size(); k++) {
                    if (!active[k])
                        continue;
                    size_t best = next;
                    for (size_t j = next; j < next + 6; j++)
                        if (v[j] > v[best])
                            best = j;
                    if (v[best] > peak_rf[k]) {
                        peak_rf[k] = v[best];
                        peak_rotations[k] = trial[best];
                    } else {
                        active[k] = 0;
                    }
                    next += 6;
                }
            }
        }
#ifdef __APPLE__
        const bool on_metal = metal != nullptr;
        metal.reset();
#else
        const bool on_metal = false;
#endif
        result.t_rotation += seconds_since(t0);
        logger.Info("Molecular replacement: {} in {}: {} reflections {:.1f}-{:.1f} A, {} orientations{}, best RF Z {:.1f}",
                    merge.name, merge.space_group.xhm(), refl.hkl.size(), result.d_max_search, result.d_min_search,
                    rotations.size(), on_metal ? " (rotation function on the Apple GPU)" : "",
                    rf_sd > 0 ? (peak_rf.front() - rf_mean) / rf_sd : 0.0);

        // --- translation, for every group and every peak orientation ---
        t0 = std::chrono::steady_clock::now();
        const std::vector<gemmi::SpaceGroup> groups = SameRotationGroups(merge.space_group);
        // Each group's on a thread of its own.
        std::vector<std::future<std::vector<TranslationPeak>>> tf_running;
        for (const gemmi::SpaceGroup &sg : groups)
            tf_running.push_back(std::async(std::launch::async, [&, sg] {
                return translation_function(MakeTranslationSetup(refl, cell, sg), peak_rotations, nullptr, nullptr);
            }));
        std::vector<TranslationPeak> tf_all;
        for (auto &r : tf_running) {
            const std::vector<TranslationPeak> tf = r.get();
            tf_all.insert(tf_all.end(), tf.begin(), tf.end());
        }
        result.t_translation += seconds_since(t0);

        // Each group searched on a thread of its own - they share nothing but the read-only search and the
        // score engines - its log kept and replayed in order.
        struct GroupResult {
            MRCandidate cand;
            gemmi::Mat33 orientation;
            std::vector<gemmi::Mat33> copy_rotation;   // of every copy placed
            Logger log = Logger::Buffered();
        };
        const auto search_group = [&](size_t g, const std::vector<gemmi::Mat33> &seeds) {
            GroupResult out;
            Logger &glog = out.log;
            const gemmi::SpaceGroup &sg = groups[g];
            MRCandidate cand;
            cand.merge = static_cast<int>(m);
            cand.space_group = sg;
            const gemmi::GroupOps gops = sg.operations();
            const double asu_volume = cell.volume / static_cast<double>(gops.order());
            cand.vm = asu_volume / model.mass_da;
            const std::vector<double> pm = MatthewsProbabilities(asu_volume, model.mass_da);
            for (size_t n = 0; n < pm.size(); n++) {
                if (pm[n] > pm[cand.copies_likely - 1])
                    cand.copies_likely = static_cast<int>(n) + 1;
                if (pm[n] >= MATTHEWS_P_MIN)
                    cand.copies_max = static_cast<int>(n) + 1;
            }
            // The orientations searched: the rotation function's peaks and the seeds, which are tried first.
            std::vector<gemmi::Mat33> rots = peak_rotations;
            std::vector<double> rfs = peak_rf;
            std::vector<TranslationPeak> tfs(tf_all.begin() + g * peaks.size(), tf_all.begin() + (g + 1) * peaks.size());
            std::vector<size_t> by_tf(peaks.size());
            std::iota(by_tf.begin(), by_tf.end(), 0);
            std::stable_sort(by_tf.begin(), by_tf.end(), [&](size_t a, size_t b) { return tfs[a].z > tfs[b].z; });
            if (!seeds.empty()) {
                const std::vector<double> rf_seed = rotation_function(refl, cell, merge.space_group, seeds);
                const std::vector<TranslationPeak> tf_seed = translation_function(MakeTranslationSetup(refl, cell, sg),
                                                                                  seeds, nullptr, nullptr);
                std::vector<size_t> first;
                for (size_t k = 0; k < seeds.size(); k++) {
                    first.push_back(rots.size());
                    rots.push_back(seeds[k]);
                    rfs.push_back(rf_seed[k]);
                    tfs.push_back(tf_seed[k]);
                }
                by_tf.insert(by_tf.begin(), first.begin(), first.end());
            }
            const TranslationPeak *tf = tfs.data();
            // The further copies' peaks are ranked by the likelihood on the search's own reflections, read off
            // the molecular transform. Each made where it is first needed; where the likelihood's reflections are
            // the search's own, one serves both.
            std::optional<LikelihoodSetup> lsetup_made, rsetup_made;
            const auto lsetup = [&]() -> const LikelihoodSetup & {
                if (!lsetup_made)
                    lsetup_made.emplace(MakeLikelihoodSetup(lrefl, cell, sg));
                return *lsetup_made;
            };
            const auto rsetup = [&]() -> const LikelihoodSetup & {
                if (d_llg == result.d_min_search)
                    return lsetup();
                if (!rsetup_made)
                    rsetup_made.emplace(MakeLikelihoodSetup(refl, cell, sg));
                return *rsetup_made;
            };

            // --- the first copy: the best few through packing, the rigid body and R-free ---
            RigidBodyGPUPool *const engines = rigid_body_pool(m);
            bool have = false;
            gemmi::Mat33 orientation;
            // Where not even one copy fits the cell, only the best translation-function placement is
            // checked for packing.
            const bool fits = cand.vm >= VM_MIN;
            // Each copy placed: its orientation and its centroid, where the rigid body left them.
            std::vector<gemmi::Structure> copies;
            std::vector<gemmi::Mat33> copy_rotation;
            std::vector<gemmi::Fractional> copy_position;
            // CopyFactors of each, for the likelihood and for ranking (rsetup), as they are needed.
            std::vector<std::vector<std::complex<double>>> copy_g, copy_rg;
            // CopyFactors of the orientations searched, as they are needed.
            std::vector<std::vector<std::complex<double>>> rot_g(rots.size());
            // Down the list until RESCORED_PER_GROUP placements that pack have been refined: a placement
            // clashing with its own mates over twice the limit is not refined - the rigid body moves a
            // search placement by a few degrees and a fraction of an angstrom, and the clash fraction moves
            // by a percent or two with it - and does not count, so that a group is CLASH only where no
            // orientation the rotation function offers packs in it.
            // The placements that go through it are known before any does, so they run through it side by side,
            // on an engine each, and are then taken in order.
            struct First {
                size_t i = 0;
                std::shared_ptr<gemmi::Structure> placed;
                double clash = 1;
                bool refine = false;
                PlacementScore score{NAN, NAN, NAN, NAN};
                gemmi::Mat33 moved;
            };
            std::vector<First> first;
            int refined = 0;
            for (size_t k = 0; k < by_tf.size() && refined < (fits ? RESCORED_PER_GROUP : 1); k++) {
                First f;
                f.i = by_tf[k];
                f.placed = std::make_shared<gemmi::Structure>(PlaceSearchModel(model, rots[f.i], tf[f.i].t, cell, sg));
                f.clash = ClashFraction(*f.placed);
                f.refine = fits && f.clash <= 2 * CLASH_MAX;
                if (f.refine || !fits)
                    refined++;
                first.push_back(std::move(f));
            }
            // The further copies' translation function, made while the first copy is refined.
            std::future<TranslationSetup> setup2_made;
            if (fits && cand.copies_max > 1)
                setup2_made = std::async(std::launch::async, [&] { return MakeTranslationSetup(refl, cell, sg, true); });
            std::vector<First *> to_refine;
            for (First &f : first)
                if (f.refine)
                    to_refine.push_back(&f);
            if (!to_refine.empty()) {
                std::vector<std::future<void>> running;
                // Without a GPU each placement's structure factors and rigid body are made on the CPU, a
                // gigabyte or more of grids on a large cell, so each reserves them against the host's worker
                // pool first (HostWorkerPool), as a null replicate does.
                const size_t placement_bytes = get_gpu_count() == 0
                        ? MODEL_PLACEMENT_BYTES_PER_GRID_POINT * ModelGridPoints(cell, &sg, d_min)
                        : 0;
                for (First *f : to_refine)
                    running.push_back(std::async(std::launch::async, [&, f] {
                        const HostWorkerPool::Reservation reserved(HostWorkerPool::Instance(), placement_bytes);
                        f->score = refine_placement(*f->placed, sg, *merge.merged, d_min, engines, nthreads,
                                                    &scorers, &f->moved);
                        f->clash = ClashFraction(*f->placed);
                    }));
                for (auto &r : running)
                    r.get();
            }
            for (const First &f : first) {
                if (!f.refine && fits && have)
                    continue;
                const size_t i = f.i;
                const PlacementScore &score = f.score;
                // The refined placement with the lowest R-free; the best translation-function one where
                // none was refined.
                if (!have || (std::isfinite(score.r_free) && !(cand.r_free <= score.r_free))) {
                    have = true;
                    cand.rf_z = rf_sd > 0 ? (rfs[i] - rf_mean) / rf_sd : 0.0;
                    cand.tf_z = tf[i].z;
                    cand.copy_tf_z = {tf[i].z};
                    cand.clash_fraction = f.clash;
                    cand.r_work = score.r_work;
                    cand.r_free = score.r_free;
                    cand.k_sol = score.k_sol;
                    cand.b_sol = score.b_sol;
                    cand.placed = f.placed;
                    cand.copies = 1;
                    orientation = rots[i];
                    copies = {*f.placed};
                    copy_rotation = {f.moved.multiply(rots[i])};
                    copy_position = {centroid(*f.placed)};
                    copy_g = {{}};
                    copy_rg = {{}};
                }
                // a placement that clashes too much to be one is not refined, and has no R-factors
                glog.Info("Molecular replacement:   {:<12} RF Z {:5.1f} TF Z {:5.1f} clash {:4.1f}%  {}",
                            sg.xhm(), rf_sd > 0 ? (rfs[i] - rf_mean) / rf_sd : 0.0, tf[i].z, 100 * f.clash,
                            std::isfinite(score.r_free)
                                ? fmt::format("R-work {:.3f} R-free {:.3f}", score.r_work, score.r_free)
                                : std::string("not refined"));
            }
            // The likelihood of the placement kept, judged against the same orientation elsewhere - only where
            // its translation function's Z-score does not already stand out.
            if (have && std::isfinite(cand.r_free) && cand.tf_z < TF_Z_PLACED) {
                copy_g[0] = CopyFactors(model, lsetup(), cell, copy_rotation[0], d_llg, nthreads, &ft);
                const std::vector<std::complex<double>> no_known(lsetup().Terms(), 0.0);
                const LikelihoodPeak lk = LikelihoodTranslationZ(lsetup(), no_known, 0.0, copy_g[0], copy_position[0],
                                                                 model.error_A, nthreads);
                cand.llg = lk.llg;
                cand.llg_z = lk.z;
                cand.copy_llg_z = {lk.z};
                glog.Info("Molecular replacement:   {:<12} the placement kept: LLG {:.1f}, Z {:.1f} over its orientation elsewhere",
                          sg.xhm(), lk.llg, lk.z);
            }

            // --- further copies, one at a time, with the copies placed as a known partial structure ---
            // Each copy is refined on its own and all of them scored together.
            std::optional<TranslationSetup> setup2;
            std::unique_ptr<TranslationSetupGPU, void (*)(TranslationSetupGPU *)> setup2_gpu{nullptr, nullptr};
            // The first `count` copies refined in turn, each with all the others fixed, and the assembly scored.
            const auto refine_beside_others = [&](int count) {
                for (int c = 0; c < count; c++) {
                    std::vector<gemmi::Structure> rest;
                    for (size_t o = 0; o < copies.size(); o++)
                        if (static_cast<int>(o) != c)
                            rest.push_back(copies[o]);
                    const gemmi::Structure fixed = AssembleCopies(rest);
                    gemmi::Mat33 moved;
                    refine_rigid_body(copies[c], sg, *merge.merged, d_min, engines, nthreads, &moved,
                                      &fixed.models[0]);
                    copy_rotation[c] = moved.multiply(copy_rotation[c]);
                    copy_position[c] = centroid(copies[c]);
                    copy_g[c].clear();
                    copy_rg[c].clear();
                }
                const gemmi::Structure assembly = AssembleCopies(copies);
                const PlacementScore held{NAN, NAN, cand.k_sol, cand.b_sol};
                const PlacementScore score = score_placement(assembly, sg, *merge.merged, d_min, nthreads, &scorers,
                                                             &held);
                cand.clash_fraction = ClashFraction(assembly, cand.copies);
                cand.r_work = score.r_work;
                cand.r_free = score.r_free;
                cand.k_sol = score.k_sol;
                cand.b_sol = score.b_sol;
                cand.placed = std::make_shared<gemmi::Structure>(assembly);
                glog.Info("Molecular replacement:   {:<12} {} copies, refined beside each other: R-work {:.3f} R-free {:.3f}",
                            sg.xhm(), cand.copies, score.r_work, score.r_free);
            };
            while (fits && cand.copies < cand.copies_max && cand.clash_fraction <= CLASH_MAX
                   && std::isfinite(cand.r_free)) {
                // The copies placed are searched for again in their own orientations: copies related by a
                // translation alone (tNCS) share one.
                std::vector<gemmi::Mat33> rots2 = rots;
                rots2.insert(rots2.end(), copy_rotation.begin(), copy_rotation.end());
                if (!setup2)
                    setup2 = setup2_made.get();
                const std::vector<std::complex<double>> known = KnownStructureFactors(ft, *setup2, cell, copy_rotation,
                                                                                      copy_position, nthreads);
                // The known copies' likelihood, which ranks the peaks below, while the translation function runs.
                rsetup();
                std::vector<std::complex<double>> rknown(rsetup().Terms(), 0.0);
                double known_scale = 0, rknown_llg = 0;
                std::future<void> known_likelihood = std::async(std::launch::async, [&] {
                    for (size_t c = 0; c < copies.size(); c++) {
                        if (copy_rg[c].empty())
                            copy_rg[c] = CopyFactors(model, rsetup(), cell, copy_rotation[c], result.d_min_search,
                                                     nthreads, &ft);
                        AddCopy(rsetup(), copy_rg[c], copy_position[c], rknown);
                    }
                    rknown_llg = RefinedLogLikelihoodGain(rsetup(), rknown, model.error_A, &known_scale);
                });
#ifdef JFJOCH_USE_CUDA
                if (gpu && !setup2_gpu)
                    setup2_gpu = gpu->Prepare(*setup2, true);
#endif
                const std::vector<TranslationPeak> tf2 = translation_function(*setup2, rots2, &known, setup2_gpu.get());
                std::vector<size_t> by_tf2(rots2.size());
                std::iota(by_tf2.begin(), by_tf2.end(), 0);
                std::stable_sort(by_tf2.begin(), by_tf2.end(), [&](size_t a, size_t b) { return tf2[a].z > tf2[b].z; });

                struct Trial {
                    size_t i = 0;
                    double clash = 1;
                    double gain = 0;
                    LikelihoodPeak refined;
                    std::vector<std::complex<double>> g;
                    PlacementScore score{NAN, NAN, NAN, NAN};
                    gemmi::Structure copy, assembly;
                    gemmi::Mat33 rotation;
                };
                std::optional<Trial> best;
                const int n = cand.copies + 1;
                // The highest peaks that do not sit on a copy already placed (or a mate of one), ranked by the
                // likelihood gain of the copy beside the known ones, and the best few of those through the
                // rigid body. A copy that only repeats a known one - moved by one of the group's origin shifts,
                // it doubles F on half the reflections and cancels it on the other half - gains nothing.
                known_likelihood.get();
                // Down the highest peaks until COPY_TRIALS that gain likelihood - a copy that lowers it is not
                // one, and a peak on a copy already placed (or a mate of one) does - and pack. The gain that
                // ranks them is taken at the known copies' sigma_A.
                std::vector<Trial> trials;
                // The CopyFactors the walk down the peaks may need, all made at once.
                const auto factors_of = [&](size_t i) -> std::vector<std::complex<double>> & {
                    return i < rots.size() ? rot_g[i] : copy_rg[i - rots.size()];
                };
                std::vector<size_t> missing;
                for (size_t k = 0; k < by_tf2.size() && k < 2 * COPY_TRIALS; k++)
                    if (factors_of(by_tf2[k]).empty())
                        missing.push_back(by_tf2[k]);
                rsetup();
                ParallelFor(static_cast<int>(missing.size()), nthreads, [&](int m) {
                    factors_of(missing[m]) = CopyFactors(model, rsetup(), cell, rots2[missing[m]],
                                                         result.d_min_search, nthreads, &ft);
                });
                // Their gains, all taken at once.
                std::vector<double> gains(std::min(by_tf2.size(), 2 * COPY_TRIALS));
                ParallelFor(static_cast<int>(gains.size()), nthreads, [&](int k) {
                    std::vector<std::complex<double>> f = rknown;
                    AddCopy(rsetup(), factors_of(by_tf2[k]), tf2[by_tf2[k]].t, f);
                    gains[k] = LogLikelihoodGain(rsetup(), f, model.error_A, known_scale) - rknown_llg;
                });
                for (size_t k = 0; k < by_tf2.size() && k < 2 * COPY_TRIALS && trials.size() < COPY_TRIALS; k++) {
                    Trial trial;
                    trial.i = by_tf2[k];
                    trial.gain = gains[k];
                    if (!(trial.gain > 0))
                        continue;
                    trial.copy = PlaceSearchModel(model, rots2[trial.i], tf2[trial.i].t, cell, sg);
                    std::vector<gemmi::Structure> all = copies;
                    all.push_back(trial.copy);
                    trial.clash = ClashFraction(AssembleCopies(all), n);
                    if (trial.clash > 2 * CLASH_MAX)
                        continue;
                    trials.push_back(std::move(trial));
                }
                std::stable_sort(trials.begin(), trials.end(),
                                 [](const Trial &a, const Trial &b) { return a.gain > b.gain; });
                if (trials.size() > RESCORED_PER_GROUP)
                    trials.resize(RESCORED_PER_GROUP);
                const gemmi::Structure others = AssembleCopies(copies);
                // The known copies on the likelihood's own reflections, made where a trial needs its Z-score.
                std::optional<std::vector<std::complex<double>>> lknown;
                double known_llg = 0;
                for (Trial &trial : trials) {
                    std::vector<gemmi::Structure> all = copies;
                    gemmi::Mat33 moved;
                    refine_rigid_body(trial.copy, sg, *merge.merged, d_min, engines, nthreads, &moved,
                                      &others.models[0]);
                    all.push_back(trial.copy);
                    trial.assembly = AssembleCopies(all);
                    trial.clash = ClashFraction(trial.assembly, n);
                    const PlacementScore held{NAN, NAN, cand.k_sol, cand.b_sol};
                    trial.score = score_placement(trial.assembly, sg, *merge.merged, d_min, nthreads, &scorers, &held);
                    trial.rotation = moved.multiply(rots2[trial.i]);
                    trial.refined.gain = trial.refined.llg = trial.refined.z = NAN;
                    if (tf2[trial.i].z < TF_Z_PLACED) {
                        if (!lknown) {
                            lknown.emplace(lsetup().Terms(), 0.0);
                            for (size_t c = 0; c < copies.size(); c++) {
                                if (copy_g[c].empty())
                                    copy_g[c] = CopyFactors(model, lsetup(), cell, copy_rotation[c], d_llg, nthreads, &ft);
                                AddCopy(lsetup(), copy_g[c], copy_position[c], *lknown);
                            }
                            known_llg = RefinedLogLikelihoodGain(lsetup(), *lknown, model.error_A);
                        }
                        trial.g = CopyFactors(model, lsetup(), cell, trial.rotation, d_llg, nthreads, &ft);
                        trial.refined = LikelihoodTranslationZ(lsetup(), *lknown, known_llg, trial.g, centroid(trial.copy),
                                                               model.error_A, nthreads);
                    }
                    // the likelihood's own Z only where the translation function's does not already stand out
                    glog.Info("Molecular replacement:   {:<12} copy {} TF Z {:5.1f} LLG gain {:7.1f}, {} clash {:4.1f}%  R-work {:.3f} R-free {:.3f}",
                                sg.xhm(), n, tf2[trial.i].z, trial.gain,
                                std::isfinite(trial.refined.z)
                                    ? fmt::format("refined {:7.1f} Z {:5.1f}", trial.refined.gain, trial.refined.z)
                                    : std::string("likelihood Z not needed"),
                                100 * trial.clash, trial.score.r_work, trial.score.r_free);
                    // The first, in that order, that stands out, packs and lowers R-free.
                    if ((tf2[trial.i].z >= TF_Z_PLACED || trial.refined.z >= TF_Z_PLACED) && trial.clash <= CLASH_MAX
                        && trial.score.r_free <= cand.r_free - COPY_R_FREE_GAIN) {
                        best = trial;
                        break;
                    }
                }
                if (!best) {
                    glog.Info("Molecular replacement:   {:<12} copy {}: none of {} trials stands out, packs and lowers "
                              "R-free by {:.3f}; {} {} kept", sg.xhm(), n, trials.size(), COPY_R_FREE_GAIN,
                              cand.copies, cand.copies == 1 ? "copy" : "copies");
                    break;
                }
                copies.push_back(best->copy);
                copy_rotation.push_back(best->rotation);
                copy_position.push_back(centroid(best->copy));
                copy_g.push_back(best->g);
                copy_rg.push_back({});
                cand.copies = n;
                cand.copy_tf_z.push_back(tf2[best->i].z);
                cand.tf_z = std::max(cand.tf_z, tf2[best->i].z);
                cand.copy_llg_z.push_back(best->refined.z);
                cand.llg_z = std::fmax(cand.llg_z, best->refined.z);
                cand.llg = best->refined.llg;   // NaN where the translation function stood out
                cand.clash_fraction = best->clash;
                cand.r_work = best->score.r_work;
                cand.r_free = best->score.r_free;
                cand.k_sol = best->score.k_sol;
                cand.b_sol = best->score.b_sol;
                cand.placed = std::make_shared<gemmi::Structure>(best->assembly);
                // The first copy, refined alone, refined again beside the second: next to a copy related to it
                // by a translation alone, one copy by itself fits the data no better than at random.
                if (n == 2)
                    refine_beside_others(1);
            }
            // Every copy but the last refined again beside all the others, which each was refined beside
            // only some of.
            if (cand.copies >= 3)
                refine_beside_others(cand.copies - 1);
            // The copies' R-factors were taken with the bulk solvent of the first copy alone held; all of
            // them scored with the solvent fitted to them.
            if (cand.copies >= 2) {
                const PlacementScore score = score_placement(*cand.placed, sg, *merge.merged, d_min, nthreads, &scorers);
                cand.r_work = score.r_work;
                cand.r_free = score.r_free;
                cand.k_sol = score.k_sol;
                cand.b_sol = score.b_sol;
            }
                        
            if (cand.vm < VM_MIN)
                cand.verdict = "MATTHEWS";
            else if (cand.clash_fraction > CLASH_MAX)
                cand.verdict = "CLASH";
            // The likelihood's Z-score stands in for the translation function's only where the copies placed
            // are as many as the cell most probably holds: beside content the search has not found, a copy's
            // likelihood over random positions of its own is no measure of the placement. In P1 the first copy sits
            // at the origin, which is arbitrary there and which no function of its position can single out: one copy
            // stands out by its orientation alone, where the rotation function's Z-score reaches the same 8.
            else if (!(cand.tf_z >= TF_Z_PLACED || (cand.llg_z >= TF_Z_PLACED && cand.copies >= cand.copies_likely)
                       || (gops.order() == 1 && cand.copies == 1 && cand.rf_z >= TF_Z_PLACED)))
                cand.verdict = "NOT_PLACED";
            else
                cand.verdict = "PLACED";
            out.copy_rotation = copy_rotation;
            out.cand = std::move(cand);
            out.orientation = orientation;
            return out;
        };
        // Their time in wall-clock seconds, counted as rescoring (the further copies' translation functions
        // included).
        const auto t_groups = std::chrono::steady_clock::now();
        std::vector<std::future<GroupResult>> running;
        for (size_t g = 0; g < groups.size(); g++)
            running.push_back(std::async(std::launch::async, search_group, g, std::vector<gemmi::Mat33>()));
        std::vector<GroupResult> found;
        for (auto &r : running)
            found.push_back(r.get());
        // With tNCS, every group that placed fewer copies than the best one searched again with the best one's
        // copies' orientations tried first: the groups share the rotations, so a copy the search placed in one is in
        // the same orientation in the others, and one group's search failing - next to copies related by a
        // translation, the first copy alone fits no better than at random, and the copy the search keeps
        // can be the wrong one - is then not taken for evidence against it. The better of the two searches
        // is kept.
        int lead = -1;
        for (size_t g = 0; g < found.size(); g++)
            if (found[g].cand.verdict == "PLACED" && (lead < 0 || found[g].cand.r_free < found[lead].cand.r_free))
                lead = static_cast<int>(g);
        // The choice falls first on the placed candidate of lowest R-free (choose_in), which is this one unless a
        // search again below finds a better: its null and its comparisons with the others are started now, beside
        // those searches.
        if (lead >= 0) {
            std::vector<MRCandidate> others;
            for (const GroupResult &gr : found)
                others.push_back(gr.cand);
            start_ahead(found[lead].cand, &found[lead].orientation, others);
        }
        if (lead >= 0 && result.tncs.present) {
            std::vector<std::future<GroupResult>> again(found.size());
            for (size_t g = 0; g < found.size(); g++)
                if (static_cast<int>(g) != lead && found[g].cand.vm >= VM_MIN
                    && found[g].cand.copies < found[lead].cand.copies)
                    again[g] = std::async(std::launch::async, search_group, g, found[lead].copy_rotation);
            for (size_t g = 0; g < found.size(); g++)
                if (again[g].valid()) {
                    GroupResult r = again[g].get();
                    found[g].log.Info("Molecular replacement:   {:<12} searched again from {}'s copies: {} copies, R-free {:.3f}, was {:.3f}",
                                      groups[g].xhm(), groups[lead].xhm(), r.cand.copies, r.cand.r_free,
                                      found[g].cand.r_free);
                    if (std::isfinite(r.cand.r_free) && !(found[g].cand.r_free <= r.cand.r_free)) {
                        r.log.ReplayInto(found[g].log);
                        r.log = found[g].log;
                        found[g] = std::move(r);
                    }
                }
        }
        result.t_rescore += seconds_since(t_groups);
        for (GroupResult &gr : found) {
            gr.log.ReplayInto(logger);
            orientations.push_back(gr.orientation);
            result.candidates.push_back(std::move(gr.cand));
        }
    };

    // --- the decision ---
    // Within one merge the candidates are scored on the same reflections, so their R-free values can
    // be compared directly: the placed candidate with the lowest R-free is chosen where it leads every
    // other candidate of that merge that packs by R_FREE_MARGIN.
    // The null is built for the candidate the choice would fall on, and only for it: a placed candidate
    // that does not beat its own null is set aside, and the choice falls on the next.
    const auto choose_in = [&](int merge) -> int {
        // The first candidate's null alone; where it fails, the nulls of all the other placed candidates side
        // by side, each taken where the choice comes to it.
        std::vector<double> nulls(result.candidates.size(), NAN);
        bool first = true;
        // With tNCS by half a lattice vector, candidate i against its moves by half that vector (TNCS_HALF_TOLERANCE):
        // the best taken into it, and whether it cannot be told from the others.
        // The tNCS vector is the answer's merge's, in its cell.
        const std::optional<gemmi::Fractional> half = merge == 0 ? half_tncs_vector(result.tncs) : std::nullopt;
        std::vector<char> shift_checked(result.candidates.size(), 0);
        const auto check_shifts = [&](int i) -> bool {
            MRCandidate &c = result.candidates[i];
            const gemmi::Fractional v = *half;
            const std::vector<MergedReflection> &merged = *merges[merge].merged;
            const double d_min = result.d_min_score;
            struct Option {
                gemmi::Fractional shift;
                std::shared_ptr<gemmi::Structure> placed;
                PlacementScore score;
                double clash = 0;
                std::unordered_map<long, std::pair<double, double>> residuals;   // on the weak reflections
            };
            std::vector<Option> options(1);
            options[0].placed = c.placed;
            options[0].clash = c.clash_fraction;
            options[0].score = score_placement(*c.placed, c.space_group, merged, d_min, nthreads, &scorers, nullptr,
                                               nullptr, &v, &options[0].residuals);
            for (int o = 0; o < 8; o++) {
                const gemmi::Fractional shift((v.x + 0.5 * (o & 1)) / 2, (v.y + 0.5 * ((o >> 1) & 1)) / 2,
                                              (v.z + 0.5 * ((o >> 2) & 1)) / 2);
                // The same crystal as one already tried, or as no move at all.
                if (std::any_of(options.begin(), options.end(), [&](const Option &p) {
                        return is_origin_shift(c.space_group, gemmi::Fractional(shift.x - p.shift.x, shift.y - p.shift.y,
                                                                                 shift.z - p.shift.z));
                    }))
                    continue;
                auto moved = std::make_shared<gemmi::Structure>(*c.placed);
                const gemmi::Position by = moved->cell.orthogonalize(shift);
                std::vector<gemmi::Position> pos = ModelPositions(moved->models[0]);
                for (gemmi::Position &p : pos)
                    p = gemmi::Position(p + by);
                SetModelPositions(moved->models[0], pos);
                Option opt{shift, moved, {}, ClashFraction(*moved, c.copies), {}};
                if (opt.clash <= 2 * CLASH_MAX) {
                    refine_rigid_body(*moved, c.space_group, merged, d_min, rigid_body_pool(merge), nthreads);
                    opt.clash = ClashFraction(*moved, c.copies);
                    opt.score = score_placement(*moved, c.space_group, merged, d_min, nthreads, &scorers, nullptr,
                                                nullptr, &v, &opt.residuals);
                }
                logger.Info("Molecular replacement: {} moved by {:.2f} {:.2f} {:.2f}: clash {:.1f}%, R-free {:.3f}, R on the "
                            "reflections tNCS weakens {:.3f} against {:.3f}", c.space_group.xhm(), shift.x, shift.y,
                            shift.z, 100 * opt.clash, opt.score.r_free, opt.score.r_tncs_weak,
                            options[0].score.r_tncs_weak);
                options.push_back(std::move(opt));
            }
            std::vector<const Option *> packing;
            for (const Option &p : options)
                if (p.clash <= CLASH_MAX && std::isfinite(p.score.r_tncs_weak))
                    packing.push_back(&p);
            std::stable_sort(packing.begin(), packing.end(), [](const Option *a, const Option *b) {
                return a->score.r_tncs_weak < b->score.r_tncs_weak;
            });
            if (packing.empty())
                return false;
            // The best on the weak reflections is taken where it fits them better than every other that packs by
            // PAIRED_Z_MIN standard errors of the paired difference: the moves differ on those reflections alone, and
            // with thousands of them a difference too small to read in R is still measured.
            const Option &b = *packing[0];
            double z = INFINITY;
            for (size_t k = 1; k < packing.size(); k++)
                z = std::fmin(z, paired_z(packing[k]->residuals, b.residuals));
            if (packing.size() > 1)
                logger.Info("Molecular replacement: {} on the reflections tNCS weakens: {} fits them better than the {} "
                            "other(s) that pack by {:.1f} standard errors or more", c.space_group.xhm(),
                            &b == &options[0] ? std::string("the placement")
                                              : fmt::format("the move by {:.2f} {:.2f} {:.2f}", b.shift.x, b.shift.y,
                                                            b.shift.z),
                            packing.size() - 1, z);
            if (!(z >= PAIRED_Z_MIN))
                return true;
            if (&b == &options[0])
                return false;
            logger.Info("Molecular replacement: {} taken moved by {:.2f} {:.2f} {:.2f}", c.space_group.xhm(), b.shift.x,
                        b.shift.y, b.shift.z);
            c.placed = b.placed;
            c.clash_fraction = b.clash;
            c.r_work = b.score.r_work;
            c.r_free = b.score.r_free;
            c.k_sol = b.score.k_sol;
            c.b_sol = b.score.b_sol;
            return false;
        };
        int best = -1;
        while (true) {
            best = -1;
            for (size_t i = 0; i < result.candidates.size(); i++) {
                const MRCandidate &c = result.candidates[i];
                if (c.merge == merge && c.verdict == "PLACED"
                    && (best < 0 || c.r_free < result.candidates[best].r_free))
                    best = static_cast<int>(i);
            }
            if (best < 0)
                return -1;
            MRCandidate &c = result.candidates[best];
            if (half && !shift_checked[best]) {
                shift_checked[best] = 1;
                if (check_shifts(best)) {
                    result.decision = fmt::format("UNDECIDED: {}'s placement and its move by half the tNCS vector fit "
                                                  "alike", c.space_group.xhm());
                    return -2;
                }
                continue;   // its R-free may have changed
            }
            if (std::isnan(nulls[best])) {
                const auto t_null = std::chrono::steady_clock::now();
                std::vector<int> todo{best};
                if (!first)
                    for (size_t i = 0; i < result.candidates.size(); i++)
                        if (static_cast<int>(i) != best && result.candidates[i].merge == merge
                            && result.candidates[i].verdict == "PLACED")
                            todo.push_back(static_cast<int>(i));
                std::vector<std::shared_future<double>> running;
                for (int i : todo) {
                    const MRCandidate &ci = result.candidates[i];
                    const Ahead *a = find_ahead(ci, nullptr);
                    running.push_back(a != nullptr ? a->null_sigma
                                                   : std::async(std::launch::async, null_of, std::cref(ci),
                                                                std::cref(orientations[i])).share());
                }
                // Its comparisons, beside its null, where they were not started before.
                std::vector<MRCandidate> others;
                for (const MRCandidate &o : result.candidates)
                    if (o.merge == merge)
                        others.push_back(o);
                start_ahead(c, nullptr, others);
                for (size_t k = 0; k < todo.size(); k++)
                    nulls[todo[k]] = running[k].get();
                result.t_null += seconds_since(t_null);
                first = false;
            }
            c.null_sigma = nulls[best];
            if (c.null_sigma >= NULL_SIGMA_MIN)
                break;
            c.verdict = "NULL";
        }
        for (size_t i = 0; i < result.candidates.size(); i++) {
            const MRCandidate &c = result.candidates[i];
            if (static_cast<int>(i) == best || c.merge != merge || c.clash_fraction > CLASH_MAX)
                continue;
            // With tNCS one copy alone fits no better than at random, so a group whose search stopped at
            // fewer copies than the chosen one's has not been shown unable to hold them - where the tNCS
            // vector makes up the groups' screw translations, or where they are each other's enantiomorph.
            const Ahead *a = find_ahead(result.candidates[best], &c);
            if (needs_carry(c, result.candidates[best])) {
                // Unless the chosen copies, carried into this group as they are and refined, build a crystal
                // that fits clearly worse: where the tNCS vector does make up the difference between the groups,
                // they build the same one.
                const MRCandidate &b = result.candidates[best];
                const PlacementScore carried = a != nullptr && a->carried.valid() ? a->carried.get()
                                                                                : carry_of(c, b);
                logger.Info("Molecular replacement: {}'s {} copies carried into {}: R-free {:.3f} against {:.3f}",
                            b.space_group.xhm(), b.copies, c.space_group.xhm(), carried.r_free, b.r_free);
                if (!(carried.r_free - b.r_free >= R_FREE_MARGIN) || !(b.r_free < CARRY_R_FREE_MAX)) {
                    result.decision = fmt::format("UNDECIDED: {} placed fewer copies than {} beside tNCS",
                                                  c.space_group.xhm(), b.space_group.xhm());
                    return -2;
                }
            }
            if (!(c.r_free - result.candidates[best].r_free >= R_FREE_MARGIN)) {
                // As many copies, as many parameters: the working reflections then compare the two as fairly as
                // the free ones do, and there are twenty times as many of them. The other group is ruled out where
                // the chosen placement fits every reflection better by PAIRED_Z_MIN standard errors.
                const MRCandidate &b = result.candidates[best];
                if (c.copies == b.copies) {
                    const double z = a != nullptr && a->paired_z.valid() ? a->paired_z.get() : paired_of(c, b);
                    logger.Info("Molecular replacement: {} and {} within {:.2f} in R-free, {} copies each: {} fits every "
                                "reflection better by {:.1f} standard errors", b.space_group.xhm(), c.space_group.xhm(),
                                R_FREE_MARGIN, b.copies, b.space_group.xhm(), z);
                    if (z >= PAIRED_Z_MIN)
                        continue;
                }
                result.decision = fmt::format("UNDECIDED: {} and {} within {:.2f} in R-free",
                                              result.candidates[best].space_group.xhm(), c.space_group.xhm(),
                                              R_FREE_MARGIN);
                return -2;
            }
        }
        return best;
    };
    // A merge whose every group the model cannot be in at all - one copy does not fit the cell, or
    // every placement clashes with its own symmetry mates.
    const auto cannot_hold = [&](int merge) {
        bool any = false;
        for (const MRCandidate &c : result.candidates)
            if (c.merge == merge) {
                any = true;
                if (c.verdict != "MATTHEWS" && c.verdict != "CLASH")
                    return false;
            }
        return any;
    };
    // The twin hypothesis' merge is searched only where it can decide something: where the answer's
    // merge cannot hold the model in any of its groups.
    search_merge(0);
    const int answer = choose_in(0);
    // A sibling hypothesis' merge (MRMerge::sibling): the same merged intensities as the answer's could come from
    // either, so it is searched whatever the answer's merge holds, and chosen where its own placement fits its data
    // as twinned by its law better by R_FREE_MARGIN in R-free than the answer's choice fits the answer's merge - or
    // where the answer's merge chose nothing - and passes the same choice as any merge's.
    const bool siblings = merges.size() > 1 && merges[1].sibling;
    if (siblings) {
        result.chosen = answer >= 0 ? answer : -1;
        const std::string decision = result.decision;
        double answer_r_free = INFINITY;   // the answer's merge's best placement, chosen or not
        for (const MRCandidate &o : result.candidates)
            if (o.merge == 0 && o.verdict == "PLACED" && o.r_free < answer_r_free)
                answer_r_free = o.r_free;
        int best = -1;
        bool any_placed = false;
        for (size_t m = 1; m < merges.size(); m++) {
            if (!merges[m].sibling || !merges[m].twin_law)
                continue;
            search_merge(m);
            const int h = choose_in(static_cast<int>(m));
            any_placed = any_placed || h != -1;
            if (h < 0)
                continue;
            MRCandidate &c = result.candidates[h];
            const PlacementScore t = score_placement(*c.placed, c.space_group, *merges[m].merged, result.d_min_score,
                                                     nthreads, &scorers, nullptr, &*merges[m].twin_law);
            c.r_work_twin = t.r_work_twin;
            c.r_free_twin = t.r_free_twin;
            c.twin_fraction = t.twin_fraction;
            logger.Info("Molecular replacement: sibling hypothesis {} twinned by {}: {} copies, R-free {:.3f} at a "
                        "fraction {:.2f}, against {:.3f} in the answer's merge",
                        c.space_group.xhm(), merges[m].twin_law->as_hkl().triplet('h'), c.copies, t.r_free_twin,
                        t.twin_fraction, answer_r_free);
            if (best < 0 || t.r_free_twin < result.candidates[best].r_free_twin)
                best = h;
        }
        if (best >= 0 && result.candidates[best].r_free_twin <= answer_r_free - R_FREE_MARGIN)
            result.chosen = best;
        if (result.chosen >= 0 || answer == -2)
            result.decision = decision;
        else if (answer == -1 && !any_placed)
            result.decision = "NOT_PLACED: no group of any merge holds a placed model";
    } else if (answer >= 0) {
        result.chosen = answer;
    } else if (answer == -1 && merges.size() > 1 && cannot_hold(0)) {
        search_merge(1);
        const int twin = choose_in(1);
        if (twin >= 0)
            result.chosen = twin;
        else if (twin == -1)
            result.decision = "NOT_PLACED: no group of either merge holds a placed model";
    } else if (answer == -1) {
        result.decision = "NOT_PLACED: no group of the answer's merge holds a placed model";
    }
    // The twin comparison, where the answer's merge chose and the twin hypothesis' merge is there: on that
    // merge, against its data as twinned by its law, the chosen placement with all its symmetry images - the
    // group's crystal - and the model searched for afresh in the subgroup, as a crystal of the subgroup. A
    // crystal of the group twinned by the law reads like one of the subgroup, and its placement read in the
    // subgroup fits as well as it fits in the group; a crystal of the subgroup has copies the group's
    // symmetry does not relate, which only a search in the subgroup places. The subgroup is chosen where its
    // own placement fits the twinned data better by R_FREE_MARGIN in R-free - on reflections none of the
    // copies, nor the fraction, was fitted to - and passes the same choice as any merge's (its null, and a
    // lead over the subgroup's other groups).
    if (result.chosen >= 0 && result.candidates[result.chosen].merge == 0 && merges.size() > 1
        && merges[1].twin_law && !siblings) {
        const MRCandidate g = result.candidates[result.chosen];
        const MRMerge &tm = merges[1];
        const gemmi::UnitCell h_cell(tm.cell);
        if (const auto setting = SubgroupBasis(gemmi::UnitCell(merges[0].cell), g.space_group, h_cell, tm.space_group)) {
            const gemmi::Op &law = *tm.twin_law;
            int n = 0;
            const gemmi::Structure expanded = ExpandIntoSubgroup(*g.placed, g.copies, g.space_group, *setting, h_cell,
                                                                 tm.space_group, &n);
            const PlacementScore as_group = score_placement(expanded, tm.space_group, *tm.merged, result.d_min_score,
                                                            nthreads, &scorers, nullptr, &law);
            result.candidates[result.chosen].r_free_twin = as_group.r_free_twin;
            const std::string decision = result.decision;
            search_merge(1);
            const int h = choose_in(1);
            if (h >= 0) {
                MRCandidate &c = result.candidates[h];
                const PlacementScore t = score_placement(*c.placed, c.space_group, *tm.merged, result.d_min_score,
                                                         nthreads, &scorers, nullptr, &law);
                c.r_work_twin = t.r_work_twin;
                c.r_free_twin = t.r_free_twin;
                c.twin_fraction = t.twin_fraction;
                logger.Info("Molecular replacement: twin comparison on the {} merge, twinned by {}: {} read as its {} copies "
                            "there R-free {:.3f}; searched for in {}, {} copies, R-free {:.3f} at a fraction {:.2f}",
                            tm.space_group.xhm(), law.as_hkl().triplet('h'), g.space_group.xhm(), n,
                            as_group.r_free_twin, c.space_group.xhm(), c.copies, t.r_free_twin, t.twin_fraction);
                if (t.r_free_twin <= as_group.r_free_twin - R_FREE_MARGIN)
                    result.chosen = h;
            }
            result.decision = decision;
        }
    }
    if (result.chosen >= 0) {
        const MRCandidate &c = result.candidates[result.chosen];
        const gemmi::SpaceGroup &data = merges[0].space_group;
        if (c.merge == 0 && c.space_group.xhm() == data.xhm())
            result.decision = "AGREES";
        else if (c.merge == 0 && enantiomorphs(data, c.space_group))
            result.decision = "ENANTIOMORPH";
        else if (c.merge == 0)
            result.decision = "SPACE_GROUP";
        else
            result.decision = "TWIN_SUBGROUP";
    }
    result.ok = true;
    logger.Info("Molecular replacement: {} (model {:.1f} s, transform {:.2f} s, rotation {:.2f} s, translation {:.2f} s, "
                "rescoring {:.2f} s, null {:.2f} s)",
                result.chosen >= 0 ? result.decision + " - " + result.candidates[result.chosen].space_group.xhm()
                                   : result.decision,
                result.t_model, result.t_transform, result.t_rotation, result.t_translation, result.t_rescore,
                result.t_null);
    return result;
}

}  // namespace

MolecularReplacementGPUPlan PlanMolecularReplacementGPU(const MolecularReplacementGPUNeed &need) {
    MolecularReplacementGPUPlan plan;
    auto take = [&](size_t bytes, size_t limit) {
        if (bytes == 0 || plan.bytes + bytes > limit)
            return false;
        plan.bytes += bytes;
        return true;
    };
    plan.search = take(need.transform, need.budget);
    plan.rigid_body_engines = need.rigid_body_engines > 0 && take(need.rigid_body, need.budget) ? 1 : 0;
    plan.structure_factors = take(need.structure_factors, need.budget);
    plan.cards.push_back({plan.search, plan.rigid_body_engines, 0});

    // The other cards: a copy of the transform each, within half of the card's budget.
    std::vector<size_t> held;
    for (size_t budget : need.other_budgets) {
        MolecularReplacementGPUCard card;
        card.transform = plan.search && need.transform <= budget / 2;
        held.push_back(card.transform ? need.transform : 0);
        plan.cards.push_back(card);
    }
    // More engines one card after the other in turn, from the card after this one, each within half of its budget
    // (see the declaration): the fits run side by side on as many cards as there are, however much room this one has.
    for (bool added = plan.rigid_body_engines > 0; added;) {
        added = false;
        for (size_t i = 1; i <= held.size() + 1 && plan.rigid_body_engines < need.rigid_body_engines; i++) {
            const size_t k = i % (held.size() + 1);   // this card last in each turn
            const bool fits = k == 0 ? take(need.rigid_body, need.budget / 2)
                                     : held[k - 1] + need.rigid_body <= need.other_budgets[k - 1] / 2;
            if (!fits)
                continue;
            if (k > 0)
                held[k - 1] += need.rigid_body;
            plan.cards[k].rigid_body_engines++;
            plan.rigid_body_engines++;
            added = true;
        }
    }
    plan.room = need.budget - (plan.search ? need.transform : 0) - plan.cards[0].rigid_body_engines * need.rigid_body;
    plan.cards[0].room = plan.room;
    for (size_t k = 0; k < held.size(); k++)
        plan.cards[k + 1].room = need.other_budgets[k] - held[k];
    return plan;
}

namespace {

// The cost model of the transform's layout (MolecularReplacementGPUSeconds), measured on 4nwv on Tesla T4 cards:
// - the rotation function, 17255 orientations x 244183 reflections x 4 operators, took 75.8 s plain and 15.1 s
//   packed on one card;
// - rescoring and the null took 28.5 s with one rigid-body engine and 11.6 s with seven, nine fits at once of
//   2.10 GB engines: 19.7 s of it is shared among the engines (a + b / engines).
constexpr double ROTATION_SECONDS_PLAIN = 75.8 / (17255.0 * 244183.0 * 4.0);    // per interpolation
constexpr double ROTATION_SECONDS_PACKED = 15.1 / (17255.0 * 244183.0 * 4.0);
constexpr double RIGID_BODY_SECONDS = 19.7 / (9 * 2.101);                       // per fit and engine GB

}  // namespace

double MolecularReplacementGPUSeconds(const MolecularReplacementGPUNeed &need, const MolecularReplacementGPUPlan &plan,
                                      bool packed) {
    const size_t cards = std::count_if(plan.cards.begin(), plan.cards.end(),
                                       [](const MolecularReplacementGPUCard &c) { return c.transform; });
    if (cards == 0)
        return INFINITY;
    const double rotation = (packed ? ROTATION_SECONDS_PACKED : ROTATION_SECONDS_PLAIN) * need.rotation_interpolations
                            / static_cast<double>(cards);
    const size_t engines = std::min(plan.rigid_body_engines, need.rigid_body_engines);
    if (engines == 0)
        return rotation;   // the rigid body on the CPU
    const double rigid_body = RIGID_BODY_SECONDS * (need.rigid_body / 1e9) * static_cast<double>(need.rigid_body_engines)
                              / static_cast<double>(engines);
    return rotation + rigid_body;
}

bool PackMolecularTransformGPU(const MolecularReplacementGPUNeed &need, size_t packed) {
    MolecularReplacementGPUNeed with_packed = need;
    with_packed.transform = packed;
    const MolecularReplacementGPUPlan plain = PlanMolecularReplacementGPU(need);
    const MolecularReplacementGPUPlan plan = PlanMolecularReplacementGPU(with_packed);
    // Packed only where it keeps the search and the scores on the GPU, and the rigid body where the plain plan has it
    // there (a part on the CPU is not traded for speed), and where the budget holds both grids while the packed one
    // is made from the plain one; then where the two layouts' expected seconds say so.
    if (!plan.search || plan.structure_factors != plain.structure_factors
        || (plan.rigid_body_engines == 0) != (plain.rigid_body_engines == 0) || need.transform + packed > need.budget)
        return false;
    return MolecularReplacementGPUSeconds(with_packed, plan, true) < MolecularReplacementGPUSeconds(need, plain, false);
}

#ifdef JFJOCH_USE_CUDA
namespace {

// slice(k, first, last) for the k-th of `parts` contiguous slices [first, last) of `n` items, each on a thread of
// its own; returns when every slice is done.
void on_slices(size_t n, size_t parts, const std::function<void(size_t, size_t, size_t)> &slice) {
    const size_t per = (n + parts - 1) / parts;
    std::vector<std::future<void>> running;
    for (size_t k = 0; k < parts; k++)
        running.push_back(std::async(std::launch::async, [&, k] {
            const size_t first = std::min(k * per, n);
            slice(k, first, std::min(first + per, n));
        }));
    for (auto &r : running)
        r.get();
}

}  // namespace

std::vector<double> SplitRotationFunction(const std::vector<MolecularReplacementGPUOnCard> &cards,
                                          const SearchReflections &refl, const gemmi::UnitCell &cell,
                                          const gemmi::SpaceGroup &sg, const std::vector<gemmi::Mat33> &rotations,
                                          const MolecularReplacementGPUHold &hold) {
    std::vector<double> out(rotations.size());
    on_slices(rotations.size(), cards.size(), [&](size_t k, size_t first, size_t last) {
        if (first == last)
            return;
        const std::vector<gemmi::Mat33> slice(rotations.begin() + first, rotations.begin() + last);
        const ScopedGpuPin pin(cards[k].device);
        const std::shared_ptr<void> held =
                hold ? hold(cards[k].device, MolecularReplacementGPU::RotationBytes(refl, sg, slice.size())) : nullptr;
        const std::vector<double> v = cards[k].gpu->RotationFunction(refl, cell, sg, slice);
        std::copy(v.begin(), v.end(), out.begin() + first);
    });
    return out;
}

std::vector<TranslationPeak> SplitTranslationFunction(const std::vector<MolecularReplacementGPUOnCard> &cards,
                                                      const TranslationSetup &setup,
                                                      const std::vector<gemmi::Mat33> &rotations,
                                                      const std::vector<std::complex<double>> *known,
                                                      TranslationSetupGPU *prepared,
                                                      const MolecularReplacementGPUHold &hold) {
    // What every card's slice needs of the setup, worked out once.
    std::unique_ptr<TranslationSetupGPU, void (*)(TranslationSetupGPU *)> made{nullptr, nullptr};
    if (prepared == nullptr && cards.size() > 1 && rotations.size() > 1) {
        made = cards[0].gpu->Prepare(setup, known != nullptr);
        prepared = made.get();
    }
    std::vector<TranslationPeak> out(rotations.size());
    on_slices(rotations.size(), cards.size(), [&](size_t k, size_t first, size_t last) {
        if (first == last)
            return;
        const std::vector<gemmi::Mat33> slice(rotations.begin() + first, rotations.begin() + last);
        const ScopedGpuPin pin(cards[k].device);
        const std::shared_ptr<void> held =
                hold ? hold(cards[k].device, MolecularReplacementGPU::TranslationBytes(setup, slice.size(), known != nullptr))
                     : nullptr;
        const std::vector<TranslationPeak> v = cards[k].gpu->TranslationFunction(setup, slice, known, prepared);
        std::copy(v.begin(), v.end(), out.begin() + first);
    });
    return out;
}
#endif

namespace {

MolecularReplacementResult run_molecular_replacement(const RugnuxModel &input, const std::vector<MRMerge> &merges,
                                                     Logger &logger, size_t nthreads, size_t gpu_resident_bytes) {
    const auto t0 = std::chrono::steady_clock::now();
    // What the search may hold on the card: the budget model validation keeps to. What the stream-ordered pool
    // holds with no buffer in it - freed by the steps before - goes back to the driver first, as before a
    // validation: the engines are allocated outside the pool and cannot use it.
    // The same on every other card, counting what is resident as held on each.
    size_t gpu_budget = 0;
    std::vector<size_t> other_budgets;
#ifdef JFJOCH_USE_CUDA
    if (get_gpu_count() > 0) {
        cuda_trim_allocation_pool();
        const int device = RigidBodyGPUEngine::CurrentDevice();
        gpu_budget = ModelGPUBudget(get_gpu_total_memory(device), gpu_resident_bytes);
        for (size_t total : OtherCardsTotalMemory(device))
            other_budgets.push_back(ModelGPUBudget(total, gpu_resident_bytes));
    }
#else
    (void) gpu_resident_bytes;
#endif
    SearchModel model = PrepareSearchModel(input);
    if (!model.failure_reason.empty()) {
        MolecularReplacementResult result;
        result.model_name = input.name;
        result.residues_read = model.residues_read;
        result.failure_reason = model.failure_reason;
        return result;
    }
    model.description = "the whole model";
    // Only a prediction has a predicted aligned error.
    const bool pae = model.predicted && input.pae.has_value();
    const std::vector<std::vector<int>> domains = pae ? PaeDomains(*input.pae, model) : std::vector<std::vector<int>>();
    const double t_model = seconds_since(t0);
    if (pae)
        logger.Info("Molecular replacement: {} rigid domain(s) in the predicted aligned error", domains.size());

    MolecularReplacementResult result = search_model(model, merges, logger, nthreads, gpu_budget, other_budgets);
    result.model_name = input.name;
    result.pae_domains = static_cast<int>(domains.size());
    result.t_model += t_model;
    // Search models besides the whole one, each on a thread of its own, its log kept and replayed in order, and with
    // an equal share of the budget on every card.
    const auto side_by_side = [&](const std::vector<SearchModel> &parts) {
        std::vector<size_t> other_shares;
        for (size_t b : other_budgets)
            other_shares.push_back(b / parts.size());
        std::vector<Logger> logs;
        for (size_t i = 0; i < parts.size(); i++)
            logs.push_back(Logger::Buffered());
        std::vector<std::future<MolecularReplacementResult>> running;
        for (size_t i = 0; i < parts.size(); i++)
            running.push_back(std::async(std::launch::async, [&, i, device = get_gpu()] {
                set_gpu(device);    // the card the budgets were made for, not the new thread's device 0
                return search_model(parts[i], merges, logs[i], nthreads, gpu_budget / parts.size(), other_shares);
            }));
        std::vector<MolecularReplacementResult> out;
        for (size_t i = 0; i < parts.size(); i++) {
            out.push_back(running[i].get());
            logs[i].ReplayInto(logger);
        }
        return out;
    };
    // The search model the decision was made with taken over from another search, the whole model's times kept.
    const auto take = [&](MolecularReplacementResult chosen, double seconds) {
        chosen.model_name = input.name;
        chosen.pae_domains = result.pae_domains;
        chosen.t_model = result.t_model;
        chosen.t_transform = result.t_transform;
        chosen.t_rotation = result.t_rotation;
        chosen.t_translation = result.t_translation;
        chosen.t_rescore = result.t_rescore;
        chosen.t_null = result.t_null;
        chosen.t_domains = result.t_domains + seconds;
        result = std::move(chosen);
    };
    // A model of several chains: one chain of each molecule in it searched by itself as well, beside the whole - the
    // crystal may hold the molecules in another arrangement than the model has them in (another crystal form, a tNCS
    // that is not the model's). The whole model's choice stands unless a chain's search chose a placement that fits
    // better by R_FREE_MARGIN in R-free, or the whole model chose none; the chains that chose have to agree on the
    // space group, and the one with the lowest R-free is taken.
    const std::vector<SearchModel> chains = result.ok ? ChainModels(model) : std::vector<SearchModel>();
    if (!chains.empty()) {
        const auto t_chains = std::chrono::steady_clock::now();
        logger.Info("Molecular replacement: {} chains in the model, {} molecule(s): each searched by itself as well",
                    model.st.models[0].chains.size(), chains.size());
        std::vector<MolecularReplacementResult> found = side_by_side(chains);
        const double chain_seconds = seconds_since(t_chains);
        const auto summary = [](const MolecularReplacementResult &r) {
            if (r.chosen < 0)
                return r.ok ? r.decision : r.failure_reason;
            const MRCandidate &c = r.candidates[r.chosen];
            return fmt::format("{} {}, {} {}, R-free {:.3f}", r.decision, c.space_group.xhm(), c.copies,
                               c.copies == 1 ? "copy" : "copies", c.r_free);
        };
        logger.Info("Molecular replacement:   {}: {}", result.search_model, summary(result));
        int best = -1;
        bool agree = true;
        for (size_t i = 0; i < found.size(); i++) {
            logger.Info("Molecular replacement:   {}: {}", found[i].search_model, summary(found[i]));
            if (!found[i].ok || found[i].chosen < 0)
                continue;
            const MRCandidate &c = found[i].candidates[found[i].chosen];
            if (best >= 0 && c.space_group.xhm() != found[best].candidates[found[best].chosen].space_group.xhm())
                agree = false;
            if (best < 0 || c.r_free < found[best].candidates[found[best].chosen].r_free)
                best = static_cast<int>(i);
        }
        const double whole_r_free = result.chosen >= 0 ? result.candidates[result.chosen].r_free : INFINITY;
        if (best >= 0 && agree && found[best].candidates[found[best].chosen].r_free <= whole_r_free - R_FREE_MARGIN) {
            take(std::move(found[best]), chain_seconds);
        } else {
            result.t_domains += chain_seconds;
        }
        logger.Info("Molecular replacement: decided with {}{}", result.search_model,
                    best >= 0 && !agree ? " (the chains that chose disagree on the space group)" : "");
    }
    // Where the whole model is placed nowhere and its prediction falls apart into domains whose relative
    // placement it is not confident of, each domain is searched by itself; the domains that are placed have
    // to agree on the space group, and the one with the lowest R-free is taken where that is the answer's
    // own.
    if (result.ok && result.chosen < 0 && result.decision.starts_with("NOT_PLACED") && domains.size() >= 2) {
        const auto t_domains = std::chrono::steady_clock::now();
        std::vector<SearchModel> parts;
        for (const std::vector<int> &d : domains)
            parts.push_back(DomainModel(model, d));
        std::vector<MolecularReplacementResult> found;
        for (MolecularReplacementResult &r : side_by_side(parts))
            if (r.ok && (r.chosen >= 0 || r.decision.starts_with("UNDECIDED")))
                found.push_back(std::move(r));
        const double domain_seconds = seconds_since(t_domains);
        int best = -1;
        bool agree = true;
        for (size_t i = 0; i < found.size(); i++) {
            if (found[i].chosen < 0) {
                agree = false;
                continue;
            }
            if (best >= 0 && found[i].candidates[found[i].chosen].space_group.xhm()
                             != found[best].candidates[found[best].chosen].space_group.xhm())
                agree = false;
            if (best < 0 || found[i].candidates[found[i].chosen].r_free < found[best].candidates[found[best].chosen].r_free)
                best = static_cast<int>(i);
        }
        // A domain is part of the model: it may confirm the answer's group, not change it.
        if (best >= 0 && agree && found[best].decision != "AGREES") {
            result.decision = fmt::format("UNDECIDED: a PAE domain alone chooses {}",
                                          found[best].candidates[found[best].chosen].space_group.xhm());
        } else if (best >= 0 && agree) {
            take(std::move(found[best]), domain_seconds);
        } else {
            result.t_domains += domain_seconds;
            if (!found.empty())
                result.decision = "UNDECIDED: the PAE domains placed disagree";
        }
        logger.Info("Molecular replacement: with the PAE domains searched by themselves: {}{}", result.decision,
                    result.chosen >= 0 ? " - " + result.candidates[result.chosen].space_group.xhm() + ", "
                                         + result.search_model : "");
    }
    return result;
}

} // namespace

MolecularReplacementResult RunMolecularReplacement(const RugnuxModel &model, const std::vector<MRMerge> &merges,
                                                   Logger &logger, size_t nthreads, size_t gpu_resident_bytes) {
    WaitForModelWarmUp();
    MolecularReplacementResult result = run_molecular_replacement(model, merges, logger, nthreads, gpu_resident_bytes);
    // Each placement's copies brought together once the decision is taken: the same crystal in its own group, but
    // the copies carried into another group (carry_copies) are read as they stand, so not before.
    for (MRCandidate &c : result.candidates)
        if (c.placed && c.copies >= 1) {
            auto compact = std::make_shared<gemmi::Structure>(*c.placed);
            CompactCopies(*compact, c.copies);
            PlaceTlsGroups(model.structure, *compact);
            c.placed = compact;
        }
    return result;
}

// The operator of the lattice's indexing ambiguity (the identity among them) that takes the reflections of `searched`
// onto those of `merge`, by the correlation of their intensities: the two passes of a run index the sweep each on
// its own, and a lattice with an ambiguity can come out in either hand of it.
static gemmi::Op AmbiguityBetween(const MRMerge &searched, const MRMerge &merge, const gemmi::SpaceGroup &sg) {
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::ReciprocalAsu asu(&sg);
    std::unordered_map<int64_t, float> intensity;
    const auto key = [&](const gemmi::Miller &h) {
        const gemmi::Miller a = asu.to_asu(h, gops).first;
        return (static_cast<int64_t>(a[0] + 512) << 20) | (static_cast<int64_t>(a[1] + 512) << 10) | (a[2] + 512);
    };
    for (const MergedReflection &r : *merge.merged)
        if (std::isfinite(r.I))
            intensity[key({{r.h, r.k, r.l}})] = r.I;
    gemmi::Op best = gemmi::Op::identity();
    double best_cc = -2.0;
    std::vector<gemmi::Op> ops{gemmi::Op::identity()};
    for (const gemmi::Op &op : gemmi::find_twin_laws(gemmi::UnitCell(merge.cell), &sg, 3.0, false))
        ops.push_back(op);
    for (const gemmi::Op &op : ops) {
        double n = 0, sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
        for (const MergedReflection &r : *searched.merged) {
            if (!std::isfinite(r.I))
                continue;
            const auto it = intensity.find(key(op.apply_to_hkl({{r.h, r.k, r.l}})));
            if (it == intensity.end())
                continue;
            n += 1;
            sx += r.I; sy += it->second;
            sxx += r.I * r.I; syy += it->second * it->second; sxy += r.I * it->second;
        }
        const double cc = n > 1 ? (sxy - sx * sy / n) / std::sqrt((sxx - sx * sx / n) * (syy - sy * sy / n)) : -1.0;
        if (cc > best_cc) {
            best_cc = cc;
            best = op;
        }
    }
    return best;
}

std::optional<MolecularReplacementResult> CarryMolecularReplacement(const MolecularReplacementResult &early,
                                                                    const MRMerge &searched, const MRMerge &merge,
                                                                    Logger &logger, size_t nthreads,
                                                                    size_t gpu_resident_bytes) {
    if (!early.ok || early.chosen < 0 || early.candidates[early.chosen].merge != 0) {
        logger.Info("Molecular replacement: the search on the {} placed nothing ({}) - searched again",
                    searched.name, early.ok ? early.decision : early.failure_reason);
        return std::nullopt;
    }
    if (searched.space_group.xhm() != merge.space_group.xhm() || !merge.cell.is_close(searched.cell, 0.01, 1.0)) {
        logger.Info("Molecular replacement: the search on the {} was made in {} ({:.2f} {:.2f} {:.2f}), this merge is in "
                    "{} ({:.2f} {:.2f} {:.2f}) - searched again", searched.name, searched.space_group.xhm(),
                    searched.cell.a, searched.cell.b, searched.cell.c, merge.space_group.xhm(), merge.cell.a,
                    merge.cell.b, merge.cell.c);
        return std::nullopt;
    }
    const auto t0 = std::chrono::steady_clock::now();
    const MRCandidate &c = early.candidates[early.chosen];
    const gemmi::UnitCell cell(merge.cell);
    const gemmi::SpaceGroup &sg = c.space_group;   // the group it was placed in, one of the merge's (SameRotationGroups)
    double data_d_min = 1e9;
    for (const MergedReflection &r : *merge.merged)
        if (r.d > 0)
            data_d_min = std::min<double>(data_d_min, r.d);
    const double d_min = std::max(SCORE_D_MIN, data_d_min);
    // Every copy at its fractional position in this cell, turned by the indexing ambiguity between the two merges:
    // a reflection h of `searched` is op(h) here, so a position x there is op^-1 x here.
    const gemmi::Op op = AmbiguityBetween(searched, merge, sg);
    const gemmi::Op to_here = op.inverse();
    std::vector<gemmi::Structure> body = SplitCopies(*c.placed, c.copies);
    for (gemmi::Structure &b : body) {
        std::vector<gemmi::Position> pos = ModelPositions(b.models[0]);
        for (gemmi::Position &x : pos) {
            const gemmi::Fractional f = b.cell.fractionalize(x);
            const std::array<double, 3> t = to_here.apply_to_xyz({f.x, f.y, f.z});
            x = cell.orthogonalize(gemmi::Fractional(t[0], t[1], t[2]));
        }
        SetModelPositions(b.models[0], pos);
        b.cell = cell;
        b.spacegroup_hm = sg.xhm();
        b.setup_cell_images();
    }
    RigidBodyGPUPool *pool = nullptr;
    ScoreEngines scorers;
#ifdef JFJOCH_USE_CUDA
    // One rigid-body engine and the score engine, on this card, as a search's own (size_merge_gpu).
    std::unique_ptr<RigidBodyGPUPool> engines;
    if (get_gpu_count() > 0) {
        const int device = RigidBodyGPUEngine::CurrentDevice();
        const size_t budget = ModelGPUBudget(get_gpu_total_memory(device), gpu_resident_bytes);
        size_t observations = 0;
        for (const MergedReflection &r : *merge.merged)
            if (!std::isnan(r.F) && r.d >= RigidBodyLadder(d_min).back())
                ++observations;
        Logger quiet = Logger::Buffered();
        const gemmi::Structure all = AssembleCopies(body);
        engines = RigidBodyGPUPool::Plan(body[0].models[0], cell, sg, d_min, observations, quiet);
        if (engines && engines->Cover(all.models[0], sg, quiet) && engines->EngineBytes() <= budget / 2) {
            engines->Reserve({1});
            pool = engines.get();
        }
        scorers.SetRoom({{device, budget - (pool != nullptr ? engines->EngineBytes() : 0)}}, device, true);
    }
#endif
    for (size_t k = 0; k < body.size(); k++) {
        std::vector<gemmi::Structure> rest;
        for (size_t o = 0; o < body.size(); o++)
            if (o != k)
                rest.push_back(body[o]);
        if (rest.empty()) {
            refine_rigid_body(body[k], sg, *merge.merged, d_min, pool, nthreads);
        } else {
            const gemmi::Structure fixed = AssembleCopies(rest);
            refine_rigid_body(body[k], sg, *merge.merged, d_min, pool, nthreads, nullptr, &fixed.models[0]);
        }
    }
    auto placed = std::make_shared<gemmi::Structure>(AssembleCopies(body));
    PlaceTlsGroups(*c.placed, *placed);
    const PlacementScore score = score_placement(*placed, sg, *merge.merged, d_min, nthreads, &scorers);
    const bool holds = score.r_free <= c.r_free + R_FREE_MARGIN;
    logger.Info("Molecular replacement: the search on the {} ({}): its placement in {} ({} copies, R-free {:.3f} there){} "
                "refined against this merge: R-work {:.3f} R-free {:.3f} ({:.2f} s) - {}", searched.name,
                early.decision, sg.xhm(), c.copies, c.r_free,
                op == gemmi::Op::identity() ? std::string() : ", indexed there as " + op.as_hkl().triplet('h') + " here,",
                score.r_work, score.r_free,
                seconds_since(t0), holds ? "it holds, not searched again" : "it does not hold, searched again");
    if (!holds)
        return std::nullopt;
    MolecularReplacementResult out = early;
    MRCandidate &chosen = out.candidates[out.chosen];
    out.r_free_searched = chosen.r_free;
    chosen.placed = placed;
    chosen.r_work = score.r_work;
    chosen.r_free = score.r_free;
    chosen.k_sol = score.k_sol;
    chosen.b_sol = score.b_sol;
    out.d_min_score = d_min;
    return out;
}

MolecularReplacementWarmUp WarmUpMolecularReplacement(const RugnuxModel &model, size_t nthreads) {
    MolecularReplacementWarmUp out;
    const SearchModel search = PrepareSearchModel(model);
    if (!search.failure_reason.empty()) {
        out.failure_reason = search.failure_reason;
        return out;
    }
    const double edge = 4.0 * search.radius_A;
    out.cell = UnitCell{static_cast<float>(edge), static_cast<float>(edge + 2.0), static_cast<float>(edge + 4.0),
                        90.0f, 100.0f, 90.0f};
    out.space_group = *gemmi::find_spacegroup_by_name("P 1 21 1");
    RugnuxModel crystal;
    crystal.name = model.name;
    crystal.structure = PlaceSearchModel(search, gemmi::Mat33(), gemmi::Fractional(0.1, 0.2, 0.3),
                                         gemmi::UnitCell(out.cell), out.space_group);
    Logger quiet = Logger::Buffered();
    out.merged = ModelReferenceIntensities(crystal, std::nullopt, nullptr, 2.5, quiet);
    for (size_t i = 0; i < out.merged.size(); i++) {
        out.merged[i].F = std::sqrt(out.merged[i].I);
        out.merged[i].rfree_flag = i % 20 == 0;
    }
    const MolecularReplacementResult mr = run_molecular_replacement(
            model, {{"MERGE", &out.merged, out.cell, out.space_group}}, quiet, nthreads, 0);
    if (mr.chosen >= 0)
        out.placed = mr.candidates[mr.chosen].placed;
    else
        out.failure_reason = mr.ok ? mr.decision : mr.failure_reason;
    return out;
}

void CheckEnantiomorphHand(MolecularReplacementResult &result, const std::vector<MergedReflection> &merged,
                           const gemmi::SpaceGroup &data_space_group, Logger &logger, size_t nthreads,
                           size_t gpu_resident_bytes) {
    const MRCandidate &c = result.candidates[result.chosen];
    const auto t0 = std::chrono::steady_clock::now();
    Logger quiet = Logger::Buffered();
    ModelValidationResult v;
    try {
        v = ReadModelAnomalousMap(merged, *c.placed, data_space_group, c.k_sol, c.b_sol, quiet, nthreads,
                                  gpu_resident_bytes);
    } catch (const std::runtime_error &e) {   // a GPU failure: no reading, so no relabelling
        logger.Warning("Molecular replacement: the anomalous map could not be read ({})", e.what());
    }
    auto &h = result.hand_check;
    h.performed = true;
    h.model_fits = c.null_sigma >= NULL_SIGMA_MIN;
    h.fit_sigma = c.null_sigma;
    h.adopted = v.ok && h.model_fits && !v.anomalous_hands_disagree;
    h.anomalous_inverted = v.anomalous_hands_disagree;
    h.anomalous_pairs = v.anomalous_pairs;
    h.anomalous_scatterer_mean_sigma = v.anomalous_scatterer_mean_sigma;
    h.deepest_site = v.anomalous_deepest_site;
    h.deepest_sigma = v.anomalous_deepest_sigma;
    h.seconds = seconds_since(t0);
    if (!h.adopted) {
        result.decision = "ENANTIOMORPH_VETOED";
        logger.Info("Molecular replacement: the enantiomorph {} is not taken into the answer - {} ({:.3f} s)",
                    c.space_group.xhm(),
                    h.anomalous_inverted ? fmt::format("the anomalous density at the placed model's atoms is "
                                                       "inverted ({} at {:.1f} sigma)", h.deepest_site, h.deepest_sigma)
                                         : fmt::format("the placed model does not fit against its null ({:+.1f} sd)",
                                                       h.fit_sigma),
                    h.seconds);
    }
}
