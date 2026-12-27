// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <cstdlib>
#include "Rugnux.h"
#include "../image_analysis/structure_refinement/ModelValidation.h"
#include "../image_analysis/indexing/SpindleCuspLoss.h"
#include "../image_analysis/bragg_integration/SpotWidth.h"
#include "../image_analysis/bragg_integration/SpotFootprint.h"
#include "../image_analysis/bragg_integration/BraggStencil.h"   // BRAGG_FOOTPRINT_NSIGMA
#include "../image_analysis/hot_pixels/HotPixels.h"
#include "../image_analysis/SensorAbsorption.h"
#include "DiagnosticOutput.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <deque>
#include <cstring>
#include <functional>
#include <future>
#include <mutex>
#include <numeric>
#include <map>
#include <set>
#include <sstream>
#include <thread>

#include "../reader/JFJochHDF5Reader.h"
#include "../common/JFJochMath.h"
#include "../common/ParallelFor.h"
#include "../common/Logger.h"
#include "../common/AzimuthalIntegrationMapping.h"
#include "../common/AzimuthalIntegrationProfile.h"
#include "../common/CUDAWrapper.h"
#include "../common/JFJochException.h"
#include "../common/time_utc.h"
#include "../image_analysis/MXAnalysisWithoutFPGA.h"
#include "../image_analysis/beam_stop/ShadowFinder.h"
#include "../image_analysis/IndexAndRefine.h"
#include "../image_analysis/indexing/AnalyzeIndexing.h"
#include "../image_analysis/indexing/HarmonicContamination.h"
#include "../image_analysis/geom_refinement/BeamCenterFFT.h"
#include "../image_analysis/geom_refinement/BeamCenterFromBackground.h"
#include "../image_analysis/geom_refinement/GeometryRefiner.h"
#include "../image_analysis/indexing/IndexerThreadPool.h"
#include "../image_analysis/spot_finding/ImageSpotFinderCPU.h"
#include "../image_analysis/spot_finding/SpotUtils.h"
#include "gemmi/twin.hpp"
#include "../image_analysis/azint/AzIntEngineCPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorCPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorBuffer.h"
#ifdef JFJOCH_USE_CUDA
#include "../image_analysis/image_preprocessing/ImagePreprocessorGPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorBufferGPU.h"
#include "../image_analysis/spot_finding/AdaptiveSpotFinderGPU.h"
#endif
#include "../image_analysis/scale_merge/Merge.h"
#include "../image_analysis/scale_merge/RfreeFlags.h"
#include "../image_analysis/scale_merge/RotationScaleMerge.h"
#include "../image_analysis/scale_merge/ResolutionCutoff.h"
#include "../image_analysis/scale_merge/ReindexAmbiguity.h"
#include "../image_analysis/scale_merge/ScalingResult.h"
#include "../image_analysis/scale_merge/SearchSpaceGroup.h"
#include "../image_analysis/geom_refinement/PostRefine.h"
#include "../image_analysis/lattice_search/LatticeSearch.h"
#include "../image_analysis/lattice_search/LePageLattice.h"
#include "../image_analysis/scale_merge/AnisotropyAnalysis.h"
#include "../image_analysis/scale_merge/FrenchWilson.h"
#include "../image_analysis/scale_merge/TwinningAnalysis.h"
#include "../image_analysis/scale_merge/TranslationalNCS.h"
#include "../image_analysis/scale_merge/HKLKey.h"
#include "../image_analysis/scale_merge/ScaleOnTheFly.h"
#include "../image_analysis/scale_merge/StillsPartialityRefine.h"
#include "../image_analysis/WriteReflections.h"
#include "../image_analysis/bragg_integration/CalcISigma.h"
#include "../common/Definitions.h"
#include "../common/CorrelationCoefficient.h"
#include <array>
#include <map>
#include "RugnuxPipeline.h"
#include "RugnuxFirstPass.h"

using namespace rugnux_internal;

namespace {
    // The spots of one first-pass frame. A frame's spots are a pure function of that frame and the
    // settings - the engine carries nothing from one image to the next - so it does not matter which
    // engine, or which thread, finds them.
    std::vector<SpotToSave> FindFirstPassSpots(JFJochReader &reader, const SpotFindingSettings &settings,
                                               const JFJochReaderDataset &dataset,
                                               MXAnalysisWithoutFPGA &analysis,
                                               AzimuthalIntegrationProfile &profile,
                                               JFJochReaderRawImage &img, int ordinal, int image_idx,
                                               Logger &logger) {
        std::vector<SpotToSave> spots;
        // A frame that cannot be read is skipped without a word: the image pass counts it (IMAGES_UNREADABLE).
        bool read = false;
        try {
            read = reader.ReadRawImage(image_idx, img);
        } catch (const std::exception &e) {
            if (IsFatalResourceError(e)) throw;
        }
        try {
            if (read) {
                DataMessage m{};
                m.number = ordinal;
                m.original_number = image_idx;
                auto first_pass = settings;
                first_pass.indexing = false;
                first_pass.quick_integration = false;
                m.image = img.image;
                if (dataset.efficiency.size() > image_idx)
                    m.image_collection_efficiency = dataset.efficiency[image_idx];
                analysis.Analyze(m, profile, first_pass);
                spots = std::move(m.spots);
            }
        } catch (const std::exception &e) {
            if (IsFatalResourceError(e)) throw;
            logger.Warning("First-pass spot finding failed for image {}: {}", image_idx, e.what());
        }
        return spots;
    }

    // First-pass spot finding on workers of its own, for work that runs beside the first pass: spread
    // over the cards other than card 0, which the first pass itself keeps busy (worker t on card
    // 1 + t % (cards - 1); card 0 only on a one-card machine). Each worker keeps its engine from one
    // call to the next - building one costs far more than a frame - and gives it back on that card.
    class SpotFindingWorkers {
    public:
        SpotFindingWorkers(JFJochReader &reader, const DiffractionExperiment &x,
                           const AzimuthalIntegrationMapping &mapping, const PixelMask &mask,
                           const SpotFindingSettings &settings, const JFJochReaderDataset &dataset,
                           int start_image, int stride, size_t nworkers)
            : reader(reader), x(x), mapping(mapping), mask(mask), settings(settings), dataset(dataset),
              start_image(start_image), stride(stride), engines(std::max<size_t>(nworkers, 1)) {}

        ~SpotFindingWorkers() {
            OnWorkers(engines.size(), [&](size_t t) { engines[t].Release(); });
        }

        // The spots of each ordinal, in the order given.
        std::vector<std::vector<SpotToSave>> Find(const std::vector<int> &ordinals) {
            std::vector<std::vector<SpotToSave>> found(ordinals.size());
            std::atomic<size_t> next{0};
            OnWorkers(std::min(engines.size(), ordinals.size()), [&](size_t t) {
                Engine &e = engines[t];
                if (!e.analysis) {
                    e.indexer = std::make_unique<IndexAndRefine>(x, nullptr, /*retain_outcomes=*/false);
                    e.analysis = std::make_unique<MXAnalysisWithoutFPGA>(x, mapping, mask, *e.indexer,
                                                                          /*enable_fused_adaptive_gpu=*/true);
                    e.profile = std::make_unique<AzimuthalIntegrationProfile>(mapping);
                }
                for (size_t i = next.fetch_add(1); i < ordinals.size(); i = next.fetch_add(1))
                    found[i] = FindFirstPassSpots(reader, settings, dataset, *e.analysis, *e.profile,
                                                  e.raw_image, ordinals[i], start_image + ordinals[i] * stride,
                                                  logger);
            });
            return found;
        }

    private:
        struct Engine {
            // Before the analysis engine, which page-locks these bytes for its uploads.
            JFJochReaderRawImage raw_image;
            std::unique_ptr<IndexAndRefine> indexer;
            std::unique_ptr<MXAnalysisWithoutFPGA> analysis;
            std::unique_ptr<AzimuthalIntegrationProfile> profile;
            // In the order destruction takes, not the order a move-assignment would: see SpotEngine.
            void Release() {
                profile.reset();
                analysis.reset();
                indexer.reset();
                raw_image = {};
            }
        };

        // fn(t) on n threads of its own, thread t on the card its engine lives on.
        template <class Fn> void OnWorkers(size_t n, Fn fn) {
            std::vector<std::future<void>> futures;
            for (size_t t = 0; t < n; t++)
                futures.emplace_back(std::async(std::launch::async, [this, &fn, t] {
                    if (const int32_t gpus = get_gpu_count(); gpus > 1)
                        pin_gpu(1 + static_cast<int32_t>(t) % (gpus - 1));
                    else if (gpus == 1)
                        pin_gpu(0);
                    fn(t);
                }));
            for (auto &f : futures)
                f.get();
        }

        JFJochReader &reader;
        const DiffractionExperiment &x;
        const AzimuthalIntegrationMapping &mapping;
        const PixelMask &mask;
        const SpotFindingSettings settings;
        const JFJochReaderDataset &dataset;
        const int start_image, stride;
        std::vector<Engine> engines;
        Logger logger{"Rugnux"};
    };

    // Field by field, bitwise, for the spot memo's verification.
    bool SameSpots(const std::vector<SpotToSave> &a, const std::vector<SpotToSave> &b) {
        if (a.size() != b.size())
            return false;
        for (size_t i = 0; i < a.size(); i++) {
            const auto &p = a[i], &q = b[i];
            if (std::memcmp(&p.x, &q.x, sizeof(float)) || std::memcmp(&p.y, &q.y, sizeof(float))
                || std::memcmp(&p.phi, &q.phi, sizeof(float)) || std::memcmp(&p.intensity, &q.intensity, sizeof(float))
                || std::memcmp(&p.d_A, &q.d_A, sizeof(float))
                || std::memcmp(&p.dist_ewald_sphere, &q.dist_ewald_sphere, sizeof(float))
                || p.maxc != q.maxc || p.lattice != q.lattice || p.image != q.image || p.h != q.h
                || p.k != q.k || p.l != q.l || p.ice_ring != q.ice_ring || p.indexed != q.indexed)
                return false;
        }
        return true;
    }

    // The spindle angle each spot of a list carries, stamped as DiffractionSpot::Export stamps it. It
    // is the only part of a frame's spot list that depends on the goniometer, so a list found under
    // other angles (see SpotFindingKey) is stamped again for the angles in hand.
    void StampSpotAngles(std::vector<SpotToSave> &spots, const DiffractionGeometry &geometry) {
        const auto rotation = geometry.GetRotation();
        for (auto &s : spots)
            s.phi = rotation ? rotation->GetAngle_deg(s.image) + rotation->GetWedge_deg() / 2.0f : 0.0f;
    }

    // As many frames as the validation set, equally spaced over the rest of the sweep [early, images).
    std::vector<int> LateValidationFrames(int early, int images) {
        std::vector<int> late = select_equally_spaced_image_ordinals(images - early, std::min(images - early, 60));
        for (int &ordinal : late)
            ordinal += early;
        return late;
    }

    // The Miller indices of the spots of `cloud` (reciprocal-space positions) that `latt` indexes
    // within `tol` in fractional Miller units.
    // `kept`, where given, receives the position in `cloud` of each index returned.
    std::vector<std::array<int, 3>> IndexedMillerIndices(const CrystalLattice &latt,
                                                        const std::vector<Coord> &cloud, float tol,
                                                        std::vector<size_t> *kept = nullptr) {
        const Coord a = latt.Vec0(), b = latt.Vec1(), c = latt.Vec2();
        const float tol_sq = tol * tol;
        std::vector<std::array<int, 3>> hkl;
        hkl.reserve(cloud.size());
        for (size_t i = 0; i < cloud.size(); i++) {
            const Coord &s = cloud[i];
            const float fh = a * s, fk = b * s, fl = c * s;   // Coord operator* = dot = Miller index
            const float h = std::rint(fh), k = std::rint(fk), l = std::rint(fl);
            const float dh = fh - h, dk = fk - k, dl = fl - l;
            if (dh * dh + dk * dk + dl * dl < tol_sq) {
                hkl.push_back({static_cast<int>(h), static_cast<int>(k), static_cast<int>(l)});
                if (kept)
                    kept->push_back(i);
            }
        }
        return hkl;
    }

    struct AddedClassEvidence {
        int u = 0, v = 0, w = 0;     // the form (u,v,w) mod n whose kernel is the sub-lattice
    };

    // The index-n sub-lattice the form (u,v,w) describes: the reflections with u h + v k + w l = 0
    // (mod n), i.e. the lattice with the translation (u a + v b + w c) / n added - the cell the larger
    // one would be if the class it adds were empty. One axis i whose coefficient is prime to n is
    // replaced by that translation, scaled so its coefficient becomes 1.
    CrystalLattice SubLattice(const CrystalLattice &latt, const AddedClassEvidence &ev, int n) {
        const int c[3] = {ev.u, ev.v, ev.w};
        const Coord e[3] = {latt.Vec0(), latt.Vec1(), latt.Vec2()};
        for (int i = 0; i < 3; i++) {
            if (std::gcd(c[i], n) != 1)
                continue;
            int k = 1;
            while ((k * c[i]) % n != 1)
                k++;
            Coord t = e[i] / static_cast<float>(n);
            for (int j = 0; j < 3; j++)
                if (j != i)
                    t += e[j] * static_cast<float>((k * c[j]) % n) / static_cast<float>(n);
            Coord v[3] = {e[0], e[1], e[2]};
            v[i] = t;
            return {v[0], v[1], v[2]};
        }
        // No coefficient prime to n (n = 10, form (2,5,0)): the lattice the three axes and the
        // translation span, reduced to a basis by integer row elimination, in units of an axis / n.
        int m[4][3] = {{n, 0, 0}, {0, n, 0}, {0, 0, n}, {c[0], c[1], c[2]}};
        for (int j = 0; j < 3; j++)
            for (bool done = false; !done;) {
                int p = j;
                for (int r = j; r < 4; r++)
                    if (m[r][j] != 0 && (m[p][j] == 0 || std::abs(m[r][j]) < std::abs(m[p][j])))
                        p = r;
                std::swap(m[j], m[p]);
                done = true;
                for (int r = j + 1; r < 4; r++) {
                    const int q = m[r][j] / m[j][j];
                    for (int k = 0; k < 3; k++)
                        m[r][k] -= q * m[j][k];
                    done = done && m[r][j] == 0;
                }
            }
        Coord v[3];
        for (int i = 0; i < 3; i++)
            v[i] = (e[0] * static_cast<float>(m[i][0]) + e[1] * static_cast<float>(m[i][1])
                    + e[2] * static_cast<float>(m[i][2])) / static_cast<float>(n);
        return {v[0], v[1], v[2]};
    }
}

std::optional<TwinCompositeEvidence> TwinCompositeAt(const CrystalLattice &prim,
                                                     const std::vector<std::array<int, 3>> &hkl, int n,
                                                     double chance_share, const std::vector<float> &intensity) {
    const auto mod = [n](int x) { return (x % n + n) % n; };
    // Each index-n sub-lattice once: the forms (u,v,w) mod n whose kernel has index n (no factor
    // shared by all of u, v, w and n), each the least of its multiples by the units mod n.
    std::vector<std::array<int, 3>> forms;
    for (int u = 0; u < n; u++)
        for (int v = 0; v < n; v++)
            for (int w = 0; w < n; w++) {
                if (std::gcd(std::gcd(std::gcd(u, v), w), n) != 1)
                    continue;
                const std::array<int, 3> f = {u, v, w};
                bool least = true;
                for (int k = 2; k < n && least; k++)
                    if (std::gcd(k, n) == 1)
                        least = f <= std::array<int, 3>{mod(k * u), mod(k * v), mod(k * w)};
                if (least)
                    forms.push_back(f);
            }
    const auto on = [&](const std::array<int, 3> &f, const std::array<int, 3> &m) {
        return mod(f[0] * m[0] + f[1] * m[1] + f[2] * m[2]) == 0;
    };
    const auto sub_of = [&](const std::array<int, 3> &f) {
        AddedClassEvidence ev;
        ev.u = f[0]; ev.v = f[1]; ev.w = f[2];
        return SubLattice(prim, ev, n).NiggliReduce();
    };
    std::vector<UnitCell> cells;
    for (const auto &f : forms)
        cells.push_back(sub_of(f).GetUnitCell());
    // Reversing two axes of a cell turns two of its angles into their supplements and leaves the
    // lattice as it was, and a reduced cell with angles near 90 deg can come out either way: one
    // domain's monoclinic cell with beta 100 deg, the other's with 80.
    const auto congruent = [](const UnitCell &u1, const UnitCell &u2) {
        if (std::abs(u1.a - u2.a) >= 0.02 * u1.a || std::abs(u1.b - u2.b) >= 0.02 * u1.b
            || std::abs(u1.c - u2.c) >= 0.02 * u1.c)
            return false;
        const auto close = [](double x, double y, bool supplement) {
            return std::abs(x - (supplement ? 180.0 - y : y)) < 2.0;
        };
        for (const auto &[sa, sb, sg] : {std::array<bool, 3>{false, false, false}, {true, true, false},
                                         {true, false, true}, {false, true, true}})
            if (close(u1.alpha, u2.alpha, sa) && close(u1.beta, u2.beta, sb) && close(u1.gamma, u2.gamma, sg))
                return true;
        return false;
    };
    // Whether a reflection is on a sub-lattice depends only on its indices mod n, so the spots are
    // counted once per class of (h, k, l) mod n, and the forms are asked of the classes.
    const int n_classes = n * n * n;
    const auto class_hkl = [n](int c) { return std::array<int, 3>{c / (n * n), c / n % n, c % n}; };
    std::vector<int> per_class(n_classes, 0);
    for (const auto &m : hkl)
        per_class[(mod(m[0]) * n + mod(m[1])) * n + mod(m[2])]++;
    std::vector<std::vector<int>> classes_on(forms.size());   // the classes on each form's sub-lattice
    std::vector<int> spots_on(forms.size(), 0);
    for (size_t i = 0; i < forms.size(); i++)
        for (int c = 0; c < n_classes; c++)
            if (on(forms[i], class_hkl(c))) {
                classes_on[i].push_back(c);
                spots_on[i] += per_class[c];
            }
    // The congruent pair whose union holds the most spots, the stronger domain first.
    std::optional<TwinCompositeEvidence> best;
    for (size_t i = 0; i < forms.size(); i++)
        for (size_t j = i + 1; j < forms.size(); j++) {
            if (!congruent(cells[i], cells[j]))
                continue;
            TwinCompositeEvidence t{.f1 = forms[i], .f2 = forms[j]};
            for (const int c : classes_on[i])
                if (on(forms[j], class_hkl(c)))
                    t.both += per_class[c];
            t.only1 = spots_on[i] - t.both;
            t.only2 = spots_on[j] - t.both;
            t.neither = static_cast<int>(hkl.size()) - spots_on[i] - spots_on[j] + t.both;
            if (!best || t.neither < best->neither)
                best = t;
        }
    if (!best)
        return best;
    if (best->only2 > best->only1) {
        std::swap(best->f1, best->f2);
        std::swap(best->only1, best->only2);
    }
    best->domain = sub_of(best->f1);
    if (intensity.size() == hkl.size()) {
        double i1 = 0.0, i2 = 0.0;
        for (size_t m = 0; m < hkl.size(); m++) {
            const bool o1 = on(best->f1, hkl[m]), o2 = on(best->f2, hkl[m]);
            if (o1 && !o2)
                i1 += intensity[m];
            else if (o2 && !o1)
                i2 += intensity[m];
        }
        if (i1 + i2 > 0.0)
            best->fraction = i2 / (i1 + i2);
    }
    // The rotation from the stronger domain's reduced basis to the other's, the other's with the pair of
    // axes reversed (or none) that makes it a rotation - the one nearest to orthogonal.
    {
        const CrystalLattice other = sub_of(best->f2);
        const RotMatrix from = RotMatrix(best->domain.Vec0(), best->domain.Vec1(), best->domain.Vec2()).invert();
        double best_err = 0.05;
        for (const auto &[s0, s1, s2] : {std::array<float, 3>{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}}) {
            const RotMatrix r = RotMatrix(other.Vec0() * s0, other.Vec1() * s1, other.Vec2() * s2) * from;
            double err = 0.0;
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    err = std::max(err, std::abs(r.Column(i) * r.Column(j) - (i == j ? 1.0 : 0.0)));
            if (err < best_err) {
                best_err = err;
                best->rotation = r;
            }
        }
    }
    // The share of the nodes on both sub-lattices, counted over one period of the forms: 1/n^2
    // for a prime n, more where the two forms share a factor with n.
    int n_both = 0;
    for (int h = 0; h < n; h++)
        for (int k = 0; k < n; k++)
            for (int l = 0; l < n; l++)
                n_both += on(best->f1, {h, k, l}) && on(best->f2, {h, k, l});
    best->p_both = n_both / static_cast<double>(n * n * n);
    // Spots per node: each domain alone holds 1/n - p_both of the nodes, both p_both, neither
    // 1 - 2/n + p_both. One crystal reads the emptiest of the first three about as dense as
    // neither; two domains read it tens of times denser.
    best->other_density = std::min(best->only2 / (1.0 / n - best->p_both), best->both / best->p_both);
    best->neither_density = best->neither / (1.0 - 2.0 / n + best->p_both);
    // Two domains leave the class on neither with what chance puts there and nothing more: the spots a
    // wrong spindle angle puts on the standing cell, as a share of those it indexes (`chance_share`), on
    // the class's share of the nodes. The per-node densities alone do not decide it: for an n with a
    // factor the two forms share, a single crystal whose lattice is a sub-lattice of the standing cell
    // fills the four classes in proportions that are not their shares of the nodes (measured: an
    // index-6 pair holding 1629/1572/1567/1540 spots read as a composite).
    best->neither_expected = chance_share * static_cast<double>(hkl.size()) * (1.0 - 2.0 / n + best->p_both);
    const bool neither_by_chance = best->neither - best->neither_expected
                                   <= SPOT_BUDGET_SIGNIFICANCE_Z * std::sqrt(std::max(1.0, best->neither_expected));
    best->composite = best->only2 >= 20 && best->other_density > 4.0 * best->neither_density && neither_by_chance;
    return best;
}

// The first pass of a rotation run, as the ordered list of its decisions: index the first part of the
// sweep on two sampling schemes, put the standing lattice through the rescues and the hypotheses that
// may replace it, accept or refuse it on the pooled validation spots, and leave it forced on the
// indexer. Each step is a member of FirstPassRun (RugnuxFirstPass.h); the comment at each says why it
// sits where it does - the order is part of the decision.
bool Rugnux::FirstPassRotationIndexing(PipelineLocals &p) {
    auto &logger = p.logger;
    // An indexing probe over inputs a first pass has already been run on returned above, except
    // under verify_first_pass_memo, which runs the pass and compares.
    const std::vector<double> first_pass_key = FirstPassInputKey();
    first_pass_input_key_ = first_pass_key;
    std::optional<ValidationSpotEvidence> memo_hit;
    const auto memo = std::find_if(first_pass_memo_.begin(), first_pass_memo_.end(),
                                   [&](const FirstPassMemo &m) { return m.key == first_pass_key; });
    if (indexing_probe_only_ && memo != first_pass_memo_.end())
        memo_hit = memo->evidence;

    if (p.observer)
        p.observer->OnPhase("Rotation indexing (first pass)");
    Step(!p.geometry_prepass && prepass_detector_geometry_ ? "Indexing at the refined geometry" : "Indexing");

    near_tie_carried_ = false;
    FirstPassRun run(*this, p);
    using FirstPass = FirstPassRun::FirstPass;
    const int n_validation = static_cast<int>(run.validation.size());

    // The measured-centre arm of a carried beam-centre hypothesis reads each frame as deep as the
    // check found that centre indexing at: the arm is the hypothesis the check measured, not a new
    // search at the same centre that may end somewhere else.
    if (beam_center_alternative_state_) {
        run.committed = *beam_center_alternative_state_;
        beam_center_alternative_state_.reset();
        run.ApplyState(run.committed);
    }

    run.PrefetchCertainFrames();
    FirstPass best = run.IndexSchemes();
    best = run.AxisOpen() ? run.AxisHypotheses(std::move(best)) : run.AxisSignRescue(std::move(best));
    run.StepCheck(best);
    run.StartLongAxisReindex(best);
    bool long_axis_asked = false;
    best = run.BeamCentreCheck(std::move(best), long_axis_asked);
    // The long-axis hypothesis, at the centre the run now stands on.
    if (!long_axis_asked)
        best = run.LongAxisHypothesis(std::move(best));
    // The end wedge, at the geometry the rescues settled on.
    best = run.AddEndWedge(std::move(best), *p.indexer_pool, *p.indexer);
    run.ReleaseSpotEngines();   // no more frames to read; give the cards their memory back
    if (cancelled_)
        return false;

    run.RequireLattice(best);
    best = run.SubLatticeHypothesis(std::move(best));   // and the twin-composite hypothesis
    if (!p.geometry_prepass && prepass_result_.has_value())
        best = run.Pass1Fallback(std::move(best));
    // The last resort, and ONLY on a run that has no usable lattice: the pass-1 fallback above
    // has had its turn, and below this the run stops with an error. A run that indexes must
    // not pay for it - measured, an unguarded call spent 41-76 % of the wall clock on a
    // healthy dataset evaluating rungs that arithmetically could not be adopted (one crystal
    // 41 s guarded against 175 s unguarded, same answer).
    run.NearTieGate("ladder floor", "standing pass", best.score, n_validation / 6);
    if (best.score < n_validation / 6) {
        if (auto rescued = run.FirstPassLadder(best.score, n_validation / 6, 0))
            best = *rescued;
    }

    const FirstPassRun::Verdict verdict = run.MeasureVerdict(best, first_pass_key, memo_hit);
    // What the pass ended on, for the re-check of a near tie it decided early to compare with. The
    // numbers are printed exactly (shortest round trip), so equal means equal.
    {
        const auto vec = [](const Coord &c) { return fmt::format("{} {} {}", c.x, c.y, c.z); };
        const auto centre = [](const std::optional<std::array<float, 2>> &c) {
            return c ? fmt::format("{} {}", (*c)[0], (*c)[1]) : std::string("-");
        };
        const auto state = [](const FirstPassState &st) {
            return fmt::format("{} {} {}", st.rings, st.seed, st.d_min.value_or(0.0f));
        };
        const CrystalLattice &l = best.result->lattice;
        first_pass_outcome_ = fmt::format(
                "'{}' {} | {} | {} | {} {} {} | {} {} {} | {} | {} | {} | {}", best.name, best.score,
                vec(l.Vec0()), vec(l.Vec1()), vec(l.Vec2()), best.result->search_result.centering,
                static_cast<int>(best.result->search_result.system), experiment_.GetBeamX_pxl(),
                experiment_.GetBeamY_pxl(), experiment_.GetDetectorDistance_mm(), state(run.committed),
                centre(beam_center_alternative_), centre(beam_center_same_lattice_alternative_),
                beam_center_alternative_state_ ? state(*beam_center_alternative_state_) : std::string("-"));
    }
    // A pass run only to score a lattice has its score, whatever it is: a lattice that does not
    // beat chance is a result for the comparison that asked, not a reason to stop the run.
    if (indexing_probe_only_) {
        logger.Info("Indexing probe: scheme '{}', {}/{} validation frames, {}/{} validation spots "
                    "= {:.1f}% against {:.1f}% at a wrong spindle angle", best.name, best.score,
                    n_validation, verdict.evidence.on_lattice, verdict.evidence.spots,
                    100.0 * verdict.pooled, 100.0 * verdict.pooled_chance);
        return true;
    }
    if (!stop_at_first_pass_outcome_.empty() && first_pass_outcome_ == stop_at_first_pass_outcome_) {
        logger.Info("First pass: scheme '{}' ends exactly where the promoted class's first pass does, "
                    "so this pass stops before integrating", best.name);
        return true;
    }
    run.RejectChanceLattice(best, verdict);
    run.AdoptLattice(best, verdict);
    if (!p.geometry_prepass && !postrefine_probe_only_)
        run.StartLeftoverCensus(best);
    if (best.result->tilt_walk)
        run.ReportTiltWalk(best);
    if (config_.measure_spot_budget)
        run.MeasureSpotBudget(best);
    if (!p.geometry_prepass && prepass_result_.has_value())
        run.Pass1SupercellGuard(best);
    return false;
}

Rugnux::FirstPassRun::FirstPassRun(Rugnux &rx, PipelineLocals &p)
    : rx(rx), logger(p.logger), result(p.result), geometry_prepass(p.geometry_prepass),
      start_image(p.start_image), early_images(p.prepass_images), dataset(p.dataset), mapping(p.mapping),
      indexer_pool(p.indexer_pool), indexer(p.indexer), indexing_bound_A(p.indexing_bound_A),
      census_future(p.census_future),
      spot_workers(rx.FirstPassSpotWorkers()),
      engines(std::max(spot_workers, 1)),
      late_validation(LateValidationFrames(p.prepass_images, p.images_to_process)),
      validation_settings(rx.config_.spot_finding),
      all_consecutive(early_images),
      spread_ordinals(select_equally_spaced_image_ordinals(early_images,
                                                           rx.config_.rotation_indexing_image_count)),
      first_pass_file_d_min(rx.config_.spot_finding.high_resolution_limit),
      committed{false, 0, first_pass_file_d_min} {
    validation_settings.indexing = true;
    validation_settings.quick_integration = false;
    std::iota(all_consecutive.begin(), all_consecutive.end(), 0);
    schemes = {
        {"spread", spread_ordinals},
        {"wedge",  all_consecutive},
    };
    end_wedge = {
        {"end wedge", {all_consecutive.rbegin(), all_consecutive.rend()}},
    };
}

// Mid-exposure goniometer angle for an image ordinal (matches the per-image path).
std::optional<float> Rugnux::FirstPassRun::RotAngle(int ordinal) const {
    if (const auto g = rx.experiment_.GetGoniometer())
        return g->GetAngle_deg(static_cast<float>(ordinal)) + g->GetWedge_deg() / 2.0f;
    return std::nullopt;
}

// The spots of one frame, found with the caller's own analysis engine. A frame's spots are a
// pure function of that frame and the settings - the engine carries nothing from one image to
// the next, which is why the main image loop can give one to each of its workers - so it does
// not matter which engine, or which thread, finds them.
std::vector<SpotToSave> Rugnux::FirstPassRun::FindSpots(MXAnalysisWithoutFPGA &analysis,
                                                        AzimuthalIntegrationProfile &profile,
                                                        JFJochReaderRawImage &img, int ordinal) {
    return FindFirstPassSpots(rx.reader_, rx.config_.spot_finding, *dataset, analysis, profile, img,
                              ordinal, start_image + ordinal * rx.config_.stride, logger);
}

void Rugnux::FirstPassRun::UseGpuOfWorker(size_t t) {
    if (const int32_t gpus = get_gpu_count(); gpus > 0)
        pin_gpu(static_cast<int32_t>(t) % gpus);
}

// Find the spots of every ordinal in the list that is not cached yet, on several workers, and
// put them in the cache.
//
// The cache ends up holding exactly what a serial loop would have put there: the results are
// collected into a vector indexed by position and inserted afterwards, so neither the spots of
// a frame nor the set of frames in the cache depends on how the workers interleaved.
//
// Worker t keeps its analysis engine for the whole first pass. Building one is a CUDA stream
// and a full set of device buffers - measured at 0.13 s against 4 ms for a frame - and the
// "wedge" scheme only discovers how far into the sweep it has to read as the frames arrive,
// so this is called several times and rebuilding them each time cost a quarter of the pass.
// The engine belongs to a card, not to a thread, so a later call only has to make that card
// current again; workers take a card by index so an engine always meets the one it was
// built on.
void Rugnux::FirstPassRun::PrefetchSpots(const std::vector<int> &ordinals) {
    // What an earlier pass already found under the same key (rx.first_pass_spots_) is taken from
    // there, at this pass's angles.
    const std::vector<double> key = rx.SpotFindingKey(*spot_mapping);
    std::map<int, std::vector<SpotToSave>> kept;
    {
        std::lock_guard lock(rx.first_pass_spots_->m);
        for (const auto &[k, spots] : rx.first_pass_spots_->entries)
            if (k == key)
                for (const int ordinal : ordinals)
                    if (const auto it = spots.find(ordinal); it != spots.end())
                        kept.emplace(ordinal, it->second);
    }
    const DiffractionGeometry spot_geometry = rx.experiment_.GetDiffractionGeometry();
    for (auto &[ordinal, spots] : kept)
        StampSpotAngles(spots, spot_geometry);
    std::vector<int> wanted;
    for (const int ordinal : ordinals)
        if (!spot_cache.contains(ordinal)) {
            if (const auto it = kept.find(ordinal); it != kept.end() && !rx.config_.verify_first_pass_memo)
                spot_cache.emplace(ordinal, it->second);
            else
                wanted.push_back(ordinal);
        }
    if (wanted.empty())
        return;
    const auto prefetch_start = std::chrono::steady_clock::now();
    ++prefetch_batches;

    std::vector<std::vector<SpotToSave>> found(wanted.size());
    std::atomic<size_t> next{0};
    std::vector<std::future<void>> futures;
    const size_t nworkers = std::min<size_t>(engines.size(), wanted.size());
    futures.reserve(nworkers);
    for (size_t t = 0; t < nworkers; t++)
        futures.emplace_back(std::async(std::launch::async, [&, t] {
            UseGpuOfWorker(t);   // must precede engine construction
            SpotEngine &e = engines[t];
            if (!e.analysis) {
                e.analysis = std::make_unique<MXAnalysisWithoutFPGA>(
                        rx.experiment_, *spot_mapping, rx.pixel_mask_, *indexer,
                        /*enable_fused_adaptive_gpu=*/true);
                e.profile = std::make_unique<AzimuthalIntegrationProfile>(*spot_mapping);
            }
            for (size_t i = next.fetch_add(1); i < wanted.size(); i = next.fetch_add(1))
                found[i] = FindSpots(*e.analysis, *e.profile, e.raw_image, wanted[i]);
        }));
    for (auto &f : futures)
        f.get();

    {
        std::lock_guard lock(rx.first_pass_spots_->m);
        auto &entries = rx.first_pass_spots_->entries;
        auto entry = std::find_if(entries.begin(), entries.end(),
                                  [&](const auto &e) { return e.first == key; });
        if (entry == entries.end()) {
            if (entries.size() == MAX_SPOT_KEYS)
                entries.erase(entries.begin());
            entries.emplace_back(key, std::map<int, std::vector<SpotToSave>>());
            entry = entries.end() - 1;
        }
        for (size_t i = 0; i < wanted.size(); i++) {
            if (const auto it = kept.find(wanted[i]); it != kept.end() && !SameSpots(it->second, found[i]))
                throw MemoMismatch(fmt::format("First-pass spot memo differs from a recomputation "
                                               "for image {}", wanted[i]));
            entry->second.emplace(wanted[i], found[i]);
        }
    }
    for (size_t i = 0; i < wanted.size(); i++)
        spot_cache.emplace(wanted[i], std::move(found[i]));
    prefetch_time_s += std::chrono::duration<double>(
            std::chrono::steady_clock::now() - prefetch_start).count();
}

// Release the engines on workers of their own, so a stream and its device buffers are freed
// with the card they were made on current.
void Rugnux::FirstPassRun::ReleaseSpotEngines() {
    std::vector<std::future<void>> futures;
    futures.reserve(engines.size());
    for (size_t t = 0; t < engines.size(); t++)
        futures.emplace_back(std::async(std::launch::async, [&, t] {
            UseGpuOfWorker(t);
            engines[t].Release();
        }));
    for (auto &f : futures)
        f.get();
}

// A beam-centre hypothesis, tried at its own mapping, engines and spot cache (see trial_mapping).
void Rugnux::FirstPassRun::TryBeamCenter(float x, float y) {
    if (trial_mapping)
        spot_cache.clear();
    else
        home_spot_cache.swap(spot_cache);
    rx.experiment_.BeamX_pxl(x).BeamY_pxl(y);
    ReleaseSpotEngines();
    trial_mapping = std::make_unique<AzimuthalIntegrationMapping>(rx.experiment_, rx.pixel_mask_,
                                                                  *rx.azint_geometry_);
    spot_mapping = trial_mapping.get();
}

void Rugnux::FirstPassRun::RestoreBeamCenter(float x, float y) {
    if (!trial_mapping)
        return;
    rx.experiment_.BeamX_pxl(x).BeamY_pxl(y);
    ReleaseSpotEngines();
    trial_mapping.reset();
    spot_mapping = &mapping;
    spot_cache = std::move(home_spot_cache);
    home_spot_cache.clear();
}

// The validation frames' spots in reciprocal space, under a candidate's own refined geometry
// and axis. The same construction the rotation indexer makes on its accumulated frames, but
// over the validation set and over each frame's WHOLE spot list - the arbiter counts spots and
// wants the deep sample, where the first pass wants a bounded one. A superstructure layer is
// faintest exactly where the first pass's accumulation cap cuts.
std::vector<Coord> Rugnux::FirstPassRun::ValidationCloud(const RotationIndexerResult &r) {
    return ValidationCloud(r, validation);
}

std::vector<Coord> Rugnux::FirstPassRun::ValidationCloud(const RotationIndexerResult &r,
                                                         const std::vector<int> &frames) {
    std::vector<Coord> cloud;
    if (!r.axis)
        return cloud;
    for (const int ordinal : frames) {
        const auto it = spot_cache.find(ordinal);
        if (it == spot_cache.end())
            continue;
        const float ang = RotAngle(ordinal).value_or(
                r.axis->GetAngle_deg(static_cast<float>(ordinal)) + r.axis->GetWedge_deg() / 2.0f);
        const auto rot = r.axis->GetTransformationAngle(ang);
        for (const auto &sp : it->second)
            cloud.emplace_back(rot * sp.ReciprocalCoord(r.geom));
    }
    return cloud;
}

// How many validation frames a candidate indexes on the real per-image path (see validation).
int Rugnux::FirstPassRun::CountIndexed(IndexAndRefine &idx, const RotationIndexerResult &r) {
    return CountIndexed(idx, r, validation);
}

int Rugnux::FirstPassRun::CountIndexed(IndexAndRefine &idx, const RotationIndexerResult &r,
                                       const std::vector<int> &frames) {
    idx.ForceRotationIndexerResult(r);
    // Fill the spot cache first. It is a plain map filled on demand, and the loop below runs the
    // frames in parallel, where a lookup racing an insert is not something the map survives.
    // After the first candidate this costs nothing.
    PrefetchSpots(frames);
    // Each frame's verdict is its own - the score is just how many of them index - so they run
    // together. Refining one frame's geometry is a few Ceres solves and no GPU, and it is the
    // same call the main image loop already makes from every one of its workers on this same
    // IndexAndRefine, writing only unit_cells[] under its own mutex. With the candidate forced,
    // GetLattice() returns it and the branch that would advance the indexer's own state is never
    // reached. The offline solver stops on an iteration count rather than a clock
    // (IndexAndRefine::RefineGeometryIfNeeded), so a loaded machine cannot change a verdict.
    std::atomic<int> count = 0;
    ParallelFor(static_cast<int>(frames.size()),
                std::min<size_t>(frames.size(), rx.config_.nthreads), [&](int i) {
        DataMessage m{};
        m.number = frames[i];
        m.spots = spot_cache.at(frames[i]);
        if (idx.IndexFrameOnly(m, validation_settings))
            ++count;
    });
    return count.load();
}

// The run's acceptance test counts SPOTS, not frames. Summing each validation frame's spots
// before any threshold lets a four-spot frame contribute four spots of evidence instead of an
// automatic "no", and removes the spots-per-frame denominator that makes a frame count measure
// how sparse the pattern is rather than how good the lattice is: with 4 spots on an average
// frame no lattice, the true one included, can clear a bar of six indexed spots per frame.
//
// `offset_deg` claims each frame's spots at a spindle angle that much away from their own. The
// lattice, the spots, the geometry and the per-frame orientation polish are all unchanged and
// only the claim under test is removed - that these spots are at these angles - so what a
// displaced run still puts on the lattice is what chance and the polish give for free. That is
// the bar the real count is measured against, and it is measured rather than chosen, so no
// spots-per-frame number survives anywhere in the test.
std::pair<int64_t, int64_t> Rugnux::FirstPassRun::PooledOnLattice(IndexAndRefine &idx,
                                                                  const RotationIndexerResult &r, float offset_deg,
                                                                  const std::vector<int> &frames) {
    idx.ForceRotationIndexerResult(r);
    PrefetchSpots(frames);
    const bool index_ice_rings = rx.experiment_.GetIndexingSettings().GetIndexIceRings();
    std::mutex reflections_mutex;
    std::set<std::array<int64_t, 3>> reflections;
    std::atomic<int64_t> on_lattice = 0;
    ParallelFor(static_cast<int>(frames.size()),
                std::min<size_t>(frames.size(), rx.config_.nthreads), [&](int i) {
        DataMessage m{};
        m.number = frames[i];
        m.spots = spot_cache.at(frames[i]);
        on_lattice += idx.CountSpotsOnLattice(m, validation_settings, offset_deg);
        // The spots the count took are the ones it gave a Miller index (none is 0,0,0).
        std::unique_lock ul(reflections_mutex);
        for (const auto &sp : m.spots)
            if ((index_ice_rings || !sp.ice_ring) && (sp.h != 0 || sp.k != 0 || sp.l != 0))
                reflections.insert({sp.h, sp.k, sp.l});
    });
    return {on_lattice.load(), static_cast<int64_t>(reflections.size())};
}

// To a tenth of an index: a refined lattice's vectors are good to a percent, so an index of 2 or 3 comes
// out within a few hundredths. The reciprocal of the smaller cell reads the indices directly: v . a* is
// the coefficient of a. Read in the smaller cell's reduced basis: containment is a property of the
// lattice, not of its basis, and the primitive basis of a centred cell can be so skewed (three ~55 A
// vectors at angles near 180 deg for a body-centred 5 x 109 x 9 A cell) that it has no usable reciprocal.
bool SubLatticeOf(const CrystalLattice &smaller_basis, const CrystalLattice &larger) {
    const CrystalLattice smaller = smaller_basis.NiggliReduce();
    const Coord r[3] = {smaller.Astar(), smaller.Bstar(), smaller.Cstar()};
    const Coord v[3] = {larger.Vec0(), larger.Vec1(), larger.Vec2()};
    for (const auto &x : v)
        for (const auto &y : r) {
            const float index = x * y;
            if (std::fabs(index - std::round(index)) > 0.1f)
                return false;
        }
    return true;
}

// Displacements are fixed fractions of a turn, so the null is a function of the data alone
// and the same file gives the same verdict every time. Of a turn, not of the sweep: on a
// wedge of a few degrees a fraction of the sweep is a degree or two, which the per-frame polish
// turns straight back onto the spots, so the null took the signal's own score and every lattice
// of a small wedge was refused, the right one included. Sevenths: no crystallographic rotation
// is a seventh of a turn, so a displacement cannot coincide with a symmetry about the spindle
// and hand the null the signal's own score. The median over five of them bounds what one
// unlucky displacement can do.
//
// This crystal's lattice is the one that puts materially more reflections on itself than a
// wrong angle does (ValidationEvidenceBeatsChance): every displaced angle's count is used, so
// the bar carries the null's own noise, and it carries no absolute count; the significance is
// the one-false-positive-in-a-thousand bar the spot-budget measurement is already set at.
//
// Two lattices are COMPARED on the same quantity, ValidationEvidencePrefers: the share of the
// pooled spots each one puts on itself over and above what a wrong spindle angle puts there.
// Each is scored against its own null, which is what makes the comparison fair between a cell
// and its axis harmonic.
auto Rugnux::FirstPassRun::MeasurePooled(IndexAndRefine &idx, const RotationIndexerResult &r) -> PooledEvidence {
    return MeasurePooled(idx, r, validation);
}

auto Rugnux::FirstPassRun::MeasurePooled(IndexAndRefine &idx, const RotationIndexerResult &r,
                                         const std::vector<int> &frames) -> PooledEvidence {
    PooledEvidence e;
    std::tie(e.on_lattice, e.reflections) = PooledOnLattice(idx, r, 0.0f, frames);
    const bool index_ice_rings = rx.experiment_.GetIndexingSettings().GetIndexIceRings();
    for (const int ordinal : frames)
        for (const auto &sp : spot_cache.at(ordinal))
            if (index_ice_rings || !sp.ice_ring)
                e.spots++;
    std::vector<int64_t> chance;
    for (int k = 1; k <= VALIDATION_NULL_DISPLACEMENTS; k++) {
        const auto [spots_on, reflections_on] = PooledOnLattice(idx, r, static_cast<float>(k) * 360.0f / 7.0f, frames);
        chance.push_back(spots_on);
        e.reflections_by_chance += reflections_on;
    }
    std::sort(chance.begin(), chance.end());
    e.by_chance = chance[chance.size() / 2];
    return e;
}

// Of the frames' spots on the standing lattice `r`, as its own per-frame fit indexes them, how many sit
// on the nodes a sub-lattice drops: those whose reflection q has q . t off the integers, t the sub-lattice's
// fractional translation of index p (a vector of the same frame as r's lattice), so q . t a multiple of 1/p. Counted on the standing cell's fit
// alone, so the two lattices are compared on one indexing of the spots - a sub-lattice given its own
// per-frame fit is free to settle on another orientation and hold spots the standing cell does not.
// Returned with the spots on the standing lattice; at a displaced spindle angle (offset_deg), the pair
// is the null's.
std::pair<int64_t, int64_t> Rugnux::FirstPassRun::DroppedNodeSpots(IndexAndRefine &idx, const RotationIndexerResult &r,
                                                                   const Coord &t, int p, const std::vector<int> &frames,
                                                                   float offset_deg) {
    PrefetchSpots(frames);
    const bool index_ice_rings = rx.experiment_.GetIndexingSettings().GetIndexIceRings();
    const float c[3] = {r.lattice.Astar() * t, r.lattice.Bstar() * t, r.lattice.Cstar() * t};
    idx.ForceRotationIndexerResult(r);
    std::atomic<int64_t> on_lattice = 0;
    std::atomic<int64_t> dropped = 0;
    ParallelFor(static_cast<int>(frames.size()),
                std::min<size_t>(frames.size(), rx.config_.nthreads), [&](int i) {
        DataMessage m{};
        m.number = frames[i];
        m.spots = spot_cache.at(frames[i]);
        on_lattice += idx.CountSpotsOnLattice(m, validation_settings, offset_deg);
        // As in PooledOnLattice: the spots the count took are the ones it gave a Miller index.
        for (const auto &sp : m.spots)
            if ((index_ice_rings || !sp.ice_ring) && (sp.h != 0 || sp.k != 0 || sp.l != 0)) {
                const float x = c[0] * sp.h + c[1] * sp.k + c[2] * sp.l;
                if (std::abs(x - std::round(x)) > 0.5f / static_cast<float>(p))
                    ++dropped;
            }
    });
    return {on_lattice.load(), dropped.load()};
}

// How deep into an image's intensity-ordered spot list this lattice is still being seen - the
// measured spot budget. Same frames, same per-image path as CountIndexed above, but scoring the
// spots rather than the frames: each frame's spots are tallied by rank and the run keeps the
// ranks the tally supports (AddSpotBudgetEvidence / SpotBudgetFromEvidence). A budget deeper than
// that admits detections that are not this crystal's reflections, and the frame gate then counts
// them against the frame - which is how a larger budget can integrate FEWER images.
int64_t Rugnux::FirstPassRun::MeasureBudget(IndexAndRefine &idx, const RotationIndexerResult &r) {
    idx.ForceRotationIndexerResult(r);
    PrefetchSpots(validation);
    std::mutex evidence_mutex;
    std::vector<int64_t> indexed(rx.experiment_.GetMaxSpotCount(), 0);
    std::vector<int64_t> counted(indexed.size(), 0);
    const bool index_ice_rings = rx.experiment_.GetIndexingSettings().GetIndexIceRings();
    ParallelFor(static_cast<int>(validation.size()),
                std::min<size_t>(validation.size(), rx.config_.nthreads), [&](int i) {
        DataMessage m{};
        m.number = validation[i];
        m.spots = spot_cache.at(validation[i]);
        if (!idx.IndexFrameOnly(m, validation_settings))
            return;
        std::unique_lock ul(evidence_mutex);
        AddSpotBudgetEvidence(m.spots, index_ice_rings, indexed, counted);
    });
    return SpotBudgetFromEvidence(indexed, counted);
}

// Feed one first-pass scheme (a set of image ordinals) into its own rotation indexer, ready to
// be indexed. Spots are pulled from the cache here; the FFT + refinement runs separately
// (RunIndexing) so the two schemes' indexing can overlap.
//
// The feed itself stays in frame order and stops where it always did, but it keeps the cache a
// chunk of frames ahead of itself so those frames' spots are found on several workers. A chunk
// rather than the whole list because the "wedge" scheme stops on the accumulation cap, and how
// far into the sweep that is only becomes known as the frames arrive.
// x: the experiment the indexer is to read, experiment_ unless given.
std::unique_ptr<RotationIndexer> Rugnux::FirstPassRun::FeedScheme(IndexerThreadPool &pool,
                                                                  const std::vector<int> &ordinals,
                                                                  const DiffractionExperiment *x) {
    auto ri = std::make_unique<RotationIndexer>(x ? *x : rx.experiment_, pool);
    ri->MaxSpotsPerImage(first_pass_spots_per_image);
    ri->VerifyMemo(rx.config_.verify_first_pass_memo);
    for (size_t i = 0; i < ordinals.size(); i++) {
        if (rx.cancelled_ || ri->AccumulationFull())
            break;
        if (!spot_cache.contains(ordinals[i]))
            PrefetchSpots({ordinals.begin() + i,
                            ordinals.begin() + std::min(ordinals.size(), i + SPOT_PREFETCH_CHUNK)});
        ri->ProcessImage(ordinals[i], spot_cache.at(ordinals[i]), RotAngle(ordinals[i]));
    }
    return ri;
}

// Feed every scheme (single-threaded spot cache), ready to be indexed.
auto Rugnux::FirstPassRun::FeedSchemes(IndexerThreadPool &pool, const DiffractionExperiment *x) -> SchemeIndexers {
    SchemeIndexers ris;
    ris.reserve(schemes.size());
    for (const auto &[name, ordinals] : schemes) {
        if (rx.cancelled_)
            break;
        ris.push_back(FeedScheme(pool, ordinals, x));
    }
    return ris;
}

// Run RunIndexing() of every fed scheme in the list at once. Each indexer reads only what it
// was fed and its own experiment, so the answers do not depend on what runs beside them.
void Rugnux::FirstPassRun::RunIndexing(const std::vector<RotationIndexer *> &ris) {
    std::vector<std::future<void>> index_futures;
    index_futures.reserve(ris.size());
    for (RotationIndexer *rp : ris)
        index_futures.push_back(std::async(std::launch::async, [rp, route = Logger::ThreadRoute()] {
            const ScopedLogRoute log_route(route);
            rp->RunIndexing();
        }));
    for (auto &f : index_futures)
        f.get();
}

void Rugnux::FirstPassRun::RunIndexing(const SchemeIndexers &ris) {
    std::vector<RotationIndexer *> rp;
    for (const auto &ri : ris)
        rp.push_back(ri.get());
    RunIndexing(rp);
}

// Keep the lattice of the indexed schemes that indexes the most validation frames on the real
// per-image path. Scored against the spot lists and settings the run stands on now, which must
// be those the schemes were fed under.
// `named` names the indexers (`schemes` unless given) and `bp` is the standing pass they are
// judged against (none unless given).
auto Rugnux::FirstPassRun::ScoreSchemes(const SchemeIndexers &ris, IndexAndRefine &idx, const Schemes *named,
                                        FirstPass bp) -> FirstPass {
    if (!named)
        named = &schemes;
    for (size_t i = 0; i < ris.size(); i++) {
        if (rx.cancelled_)
            break;
        auto found = ris[i]->GetLattice();
        if (!found.has_value())
            continue;
        RotationIndexerResult result = std::move(*found);
        int score = CountIndexed(idx, result);
        std::string name = (*named)[i].first;
        logger.Info("First-pass scheme '{}': indexes {}/{} validation frames", name, score,
                    static_cast<int>(validation.size()));

        // Metric symmetry that costs nearly every frame is not this crystal's symmetry. The
        // Bravais class is decided on the UNREFINED FFT candidate against a fixed angular
        // tolerance, so a lattice that is pseudo-symmetric to a few tenths of a degree gets
        // promoted a class too far; the constraint then snaps a real angle to the ideal one,
        // which throws nearly every reflection of every frame out of tolerance (measured: 2/60
        // frames for a monoclinic lattice promoted to C-orthorhombic, 39/60 for its primitive
        // cell). The indexer's own guard compares the two on the accumulated first-pass cloud,
        // where they differ by less than a factor 2 - far too little to act on.
        // The bar is a clear majority, not a margin: the unconstrained refinement holds NO cell
        // parameter fixed, so it can only index at least as many frames as the constrained one,
        // and on genuine symmetry it does index a few more (measured: 47->54 frames on a real
        // I-centred orthorhombic crystal, 49->58 on an F-cubic one - a 10% margin demotes both).
        // Only a constrained cell that fails outright while its unconstrained cell works is
        // evidence of a false promotion, so demand exactly that. It is the same "fails to index
        // half the frames" test the axis-sign rescue uses, and it leaves genuine symmetry
        // alone; the space group is in any case decided from the intensities later.
        const int majority = static_cast<int>(validation.size()) / 2;
        if (result.unconstrained && score < majority) {
            RotationIndexerResult alt = *result.unconstrained;
            const int alt_score = CountIndexed(idx, alt);
            bool works = alt_score > majority;
            if (NearTieGate("metric-symmetry demotion", fmt::format("scheme '{}' unconstrained", name),
                            alt_score, majority)
                && DecideLate()) {
                const int late = CountIndexed(idx, alt, late_validation);
                const bool early = works;
                works = LateOverGate(alt_score, late, majority);
                LogDecidedLate("metric-symmetry demotion",
                               fmt::format("scheme '{}' unconstrained {}/{} of the later frames, {}", name, late,
                                           late_validation.size(), works ? "demoting" : "keeping the symmetry"),
                               early, works);
            }
            if (works) {
                logger.Info("Scheme '{}': {}-centred {} indexes {}/{} frames but its unconstrained "
                            "cell indexes {}/{} - the metric symmetry is a false promotion, dropping it",
                            name, result.search_result.centering,
                            gemmi::crystal_system_str(result.search_result.system), score,
                            static_cast<int>(validation.size()), alt_score,
                            static_cast<int>(validation.size()));
                result = std::move(alt);
                score = alt_score;
            }
        }
        // The demoted arm of an angle promotion (RunAllPasses): the free refinement instead.
        if (rx.lattice_angles_demoted_ && result.unconstrained
            && (result.search_result.system == gemmi::CrystalSystem::Monoclinic
                || result.search_result.system == gemmi::CrystalSystem::Orthorhombic)) {
            RotationIndexerResult alt = *result.unconstrained;
            result = std::move(alt);
            score = CountIndexed(idx, result);
        }

        // Compare PRIMITIVE volumes: two schemes can find the same lattice in different
        // settings, and a centred setting's cell is an exact integer multiple of its primitive
        // one - a rhombohedral lattice in hexagonal axes is exactly 3x its primitive
        // rhombohedral cell. Comparing the centred volumes makes the supercell test below fire
        // on that pair and "demote" a perfectly good setting to a threefold-smaller merge, which
        // is enough to change the space group the search then picks.
        const CrystalLattice prim = result.lattice.ToPrimitive(result.search_result.centering);
        double vol = std::abs(prim.CalcVolume());

        // A later scheme wins if it indexes clearly more frames (>10%). On a near tie between two
        // lattices, of all the frames: the counts below are then the two over both sets.
        int count = score, bp_count = bp.score;
        if (bp.result.has_value() && !SameLattice(result, *bp.result)
            && NearTieFrames("scheme choice", fmt::format("'{}'", name), score,
                             fmt::format("'{}'", bp.name), bp.score)
            && DecideLate()) {
            const int late = CountIndexed(idx, result, late_validation);
            const int bp_late = CountIndexed(idx, *bp.result, late_validation);
            count += late;
            bp_count += bp_late;
            LogDecidedLate("scheme choice", fmt::format("'{}' {}/{} of the later frames, '{}' {}/{}", name, late,
                                                        late_validation.size(), bp.name, bp_late,
                                                        late_validation.size()),
                           static_cast<float>(score) > bp.score * 1.1f + 0.5f,
                           static_cast<float>(count) > bp_count * 1.1f + 0.5f);
        }
        const bool clearly_more = static_cast<float>(count) > bp_count * 1.1f + 0.5f;

        // Integer-related pair. The validation-frame count saturates - a spurious axis multiple
        // (2x/3x...) indexes every frame its true cell does - and no count of spots can decide the pair
        // either: the larger lattice contains the smaller one, so it fits every spot at least as well.
        // What decides it is the integrated intensity of the reflections the larger cell adds, which
        // the run reads once it integrates (the supercell probe and DoubledCellHypothesis). So the pass
        // keeps the SMALLER cell of a pair that ties on frames, whichever scheme found it, and the
        // larger one is left to that test: integrated on the smaller cell, the class it adds is one of
        // the probe's half-integer classes, measured against the six others as their null. Volumes are
        // primitive (see above), so a pure setting difference is a ratio of 1 and never fires.
        //
        // Nor may the larger cell win the pair on frames. A frame counts as indexed when the lattice takes
        // a share of its spots, and on a crystal with more than one grain in the beam that share is what
        // the larger cell exploits: its denser reciprocal lattice catches the other grains' spots, the
        // true cell's share falls under the bar on the frames those spots crowd, and the harmonic indexes
        // "clearly more" (measured on a multi-grain small-molecule crystal: the true cell 47/60 against
        // its 2x harmonic's 56/60 once weaker spots of the other grains were found, 53 against 57 without
        // them). So where the larger cell indexes more frames, the pair is put to the question the frame
        // count only nominates for: whether the larger cell's extra nodes - the ones the smaller drops -
        // hold spots of their own beyond chance (SubLatticeHypothesis, its dropped-node test). A cell whose
        // extra nodes hold nothing is explained as well by the smaller one, which is kept as on a tie.
        bool take_smaller = false;
        bool frames_decide = true;
        double harmonic_ratio = 0.0;
        if (bp.result.has_value() && vol > 1.0 && bp.vol > 1.0) {
            const bool tied = static_cast<float>(count) >= bp_count * 0.9f - 0.5f;
            const double ratio = (vol < bp.vol) ? bp.vol / vol : vol / bp.vol;
            const double nearest = std::round(ratio);
            // Bounded at 4: the window is absolute in a unit integer spacing, so a ratio between two
            // unrelated lattices passes it about a third of the time whatever n is; the largest n at
            // which a real sub-lattice was ever seen is 3.
            // And the larger has to CONTAIN the smaller: each vector of the larger cell an integer
            // combination of the smaller's. Two unrelated lattices whose volumes happen to differ by a
            // small integer are not a harmonic pair, and keeping the smaller of them on that ground
            // alone put a real crystal on the wrong lattice (a held-out battery's reading).
            const CrystalLattice bp_prim = bp.result->lattice.ToPrimitive(bp.result->search_result.centering);
            const bool contained = vol < bp.vol ? SubLatticeOf(prim, bp_prim) : SubLatticeOf(bp_prim, prim);
            const bool integer_multiple = nearest >= 2.0 && nearest <= 4.0 && std::abs(ratio - nearest) < 0.15
                                          && contained;
            if (integer_multiple) {
                const bool larger_is_result = vol > bp.vol;
                const bool larger_more_frames = larger_is_result ? clearly_more : !tied;
                bool earned = false;
                if (larger_more_frames) {
                    const FirstPass larger = larger_is_result ? FirstPass{result, score, name, vol} : bp;
                    FirstPass asked = SubLatticeHypothesis(larger);
                    earned = asked.result.has_value() && SameLattice(*asked.result, *larger.result);
                    logger.Info("Axis-harmonic pair: '{}' ({:.0f} A^3) indexes more frames than '{}' ({:.0f} A^3), "
                                "but the frame count does not decide a cell against its {:.2f}x multiple - the "
                                "larger cell {} the spots on the nodes the smaller drops, so the {} cell stands",
                                larger.name, larger.vol, larger_is_result ? bp.name : name,
                                larger_is_result ? bp.vol : vol, ratio, earned ? "holds" : "does not hold",
                                earned ? "larger" : "smaller");
                    // What the hypothesis brought the larger cell down to is the larger scheme's own fit on the
                    // smaller lattice, and the two schemes can hold one lattice in orientations of different
                    // quality (measured: 59/60 frames and 36 % of the spots against 49/60 and 24 % on the same
                    // F-cubic cell). Between two fits of ONE lattice the frame count is a fair judge, so the
                    // smaller cell stands in whichever fit indexes more frames.
                    const int smaller_score = larger_is_result ? bp.score : score;
                    if (!earned && asked.result.has_value() && asked.score > smaller_score
                        && SameLattice(*asked.result, larger_is_result ? *bp.result : result)) {
                        logger.Info("Axis-harmonic pair: the larger cell's own fit brought down to the smaller lattice "
                                    "('{}') indexes {}/{} validation frames against the smaller scheme's {}/{} - taking "
                                    "that fit of the cell", asked.name, asked.score, static_cast<int>(validation.size()),
                                    smaller_score, static_cast<int>(validation.size()));
                        if (larger_is_result)
                            bp = std::move(asked);
                        else {
                            result = std::move(*asked.result);
                            score = asked.score;
                            name = asked.name;
                            vol = asked.vol;
                        }
                    }
                }
                frames_decide = earned;
                take_smaller = !earned && vol < bp.vol;
                if (!earned && nearest == 2.0) {
                    const RotationIndexerResult &larger = take_smaller ? *bp.result : result;
                    rx.harmonic_offers_.push_back(larger.lattice.ToPrimitive(larger.search_result.centering)
                                                          .NiggliReduce().GetUnitCell());
                }
                if (!earned)
                    logger.Info("Axis-harmonic pair: '{}' ({:.0f} A^3) and '{}' ({:.0f} A^3) differ by {:.2f}x at "
                                "{}/{} frames - keeping the smaller cell; whether the larger is real is read on "
                                "the integrated intensity of the class it adds{}", name, vol, bp.name, bp.vol, ratio,
                                score, bp.score,
                                nearest == 2.0 ? "" : " (the probe reads index 2 only, so this one is not tested)");
            }
            // sqrt(3) as well as an integer: a hexagonal supercell that lengthens one axis by sqrt(3)
            // is the other harmonic seen on real data. This is a REPORT and not a decision - it is
            // deliberately taken over the whole pair, `clearly_more` included, because the harmonic is
            // often the one that indexes more frames (see below).
            if (integer_multiple || std::abs(ratio - std::sqrt(3.0)) < 0.15)
                harmonic_ratio = ratio;
        }

        // Two candidates whose primitive volumes differ by a small integer or by sqrt(3) are
        // one lattice and its axis harmonic, and what decides between them is the BEAM CENTRE.
        // A centre error along the spindle translates the derotated cloud rigidly, which the
        // FFT amplitude cannot see at all, so the peaks stay sharp and the indexer commits -
        // with confidence - to a sub-multiple. Measured on real data: a 0.12 px change of
        // centre, 0.03x of what the J0 law asks across the spindle, is the whole difference
        // between the deposited cell and a halved axis, and the halved one is the answer that
        // indexed MORE frames (100.00 % against 99.23 %). So the frame count cannot arbitrate
        // this pair, and until this line nothing in the run said what the pair meant.
        if (harmonic_ratio > 0.0)
            logger.Warning("Scheme '{}' (primitive cell volume {:.0f} A^3) and '{}' ({:.0f} A^3) "
                           "differ by {:.2f}x - one is an axis harmonic of the other. Which of "
                           "the two is right is settled by the beam centre to a fraction of a "
                           "pixel, and the harmonic is often the one that indexes MORE frames, "
                           "so the frame counts above cannot decide it. Check the beam centre",
                           name, vol, bp.name, bp.vol, harmonic_ratio);

        if (!bp.result.has_value() || (clearly_more && frames_decide) || take_smaller) {
            bp.score = score;
            bp.vol = vol;
            bp.name = name;
            bp.result = std::move(result);
        }
    }
    return bp;
}

// Feed the schemes, index them concurrently, and keep the best (ScoreSchemes).
// alongside: started once the schemes are fed and their indexing has begun, to run beside it - it
// may wait (StartCentreSpeculation waits for the beam-centre capture), and the indexing goes on.
auto Rugnux::FirstPassRun::PickBest(IndexerThreadPool &pool, IndexAndRefine &idx,
                                    const std::function<void()> &alongside) -> FirstPass {
    const SchemeIndexers ris = FeedSchemes(pool);
    auto indexing = std::async(std::launch::async, [&ris, route = Logger::ThreadRoute()] {
        const ScopedLogRoute log_route(route);
        RunIndexing(ris);
    });
    if (alongside)
        alongside();
    indexing.get();
    return ScoreSchemes(ris, idx);
}

void Rugnux::FirstPassRun::ApplyState(const FirstPassState &st) {
    const std::vector<float> r = st.rings ? rx.powder_.rings_q_recipA : std::vector<float>{};
    rx.config_.spot_finding.measured_ring_q_recipA = r;
    validation_settings.measured_ring_q_recipA = r;
    rx.config_.spot_finding.high_resolution_limit = st.d_min;
    validation_settings.high_resolution_limit = st.d_min;
    first_pass_spots_per_image = st.seed;
    spot_cache.clear();   // the per-image spot budget is spent again under these settings
}

// Powder-ring rescue - and, with it, the lean seed the rotation first pass never had.
//
// The pre-scan has already measured this sample's powder rings (see PreScan): a crystalline
// phase other than the crystal, whose reflections the indexer is otherwise handed as if they
// were this crystal's. Hexagonal ice is the only such phase whose rings can be named in
// advance, and the spot finder flags it from that fixed list; everything else - a shower of
// microcrystals, a salt out of the cryoprotectant, a phase nobody expected - has to be
// measured, and until it is, every one of its spots goes into the FFT. Measured on one such
// crystal: 876 spots a frame against the 80 a clean crystal on the same beamline gives, 70 %
// of them on rings, no scheme indexing a single validation frame, and the FFT taking a 10-30 A
// cell out of the shells.
//
// Setting the rings aside is half of it. The other half is HOW DEEP into each frame's spot
// list the first pass reads. It has always read 200 spots an image; the per-frame indexer, on
// the same problem, escalates 30 -> 80 -> the whole list and keeps the seed a lattice explains
// the largest fraction of (IndexAndRefine::DetermineLatticeAndSymmetry), because on a flooded
// frame a lean high-quality seed finds the lattice where the full list derails the search. The
// rotation pass gets the same escalation here. It is the general statement of what a
// resolution cut would do on this one crystal - the contaminant and the noise sit at the deep
// end of the intensity-ordered list wherever in resolution they happen to lie - and it needs
// nothing measured about where they are.
//
// It runs LAST: after every other rescue and after the pass-1 fallback above, on a run that
// would otherwise stop with no lattice at all. Measured over 100 datasets: placed earlier it
// pre-empted the rescues that already work - a crystal the beam-centre ladder fixes at 59/60
// and one the pass-1 fallback fixes at 60/60 both came out WORSE, because this ladder had
// already replaced the standing pass those rescues start from. A last resort has to be last.
//
// The two compose: FilterSpotsByCount has already ordered each image's spots non-ring first
// and strongest first, so a lean cap takes the crystal's strongest reflections and nothing
// else. Decided late, the way the axis sign above is: index each rung, keep the one that
// indexes the most validation frames. A run that already indexes never reaches here, and one
// that does cannot lose by trying - where the rings are the crystal's own rows, or where the
// crystal needs its deep spots to index at all, the pass that already ran stands.
//
// Called from two places, because the two questions it answers are coupled: a centre that is
// wrong and a spot list that is too deep each hide the other, exactly as the centre and the
// axis sign do above. `score_before` is what the caller's standing pass indexes and `min_gain`
// is what a rung must beat it by; nothing is changed and the settings are put back when no
// rung does.
//
// min_score is an ABSOLUTE bar beside the gain. A caller that takes a rung only when it
// indexes a majority must not be handed a state the ladder committed on a lesser rung:
// measured, the ladder adopted at 29/60, the caller rejected it against a majority of 30, and
// nothing put the settings back - the beam-centre walk that followed then scored every
// hypothesis on the leaked lean spot lists.
auto Rugnux::FirstPassRun::FirstPassLadder(int score_before, int min_gain, int min_score)
        -> std::optional<FirstPass> {
    if (rx.cancelled_)
        return std::nullopt;

    // The seeds, leanest first. The same ladder the per-frame indexer uses, one rung deeper
    // because a rotation cloud pools many frames and can afford more.
    // The last rung is EVERY spot of each frame: SIZE_MAX, not 0 - RotationIndexer reads 0 as
    // "use my default", which is 200, so a 0 here made the deepest rung a duplicate of the
    // 200 one and the log line "the whole spot list" a lie.
    constexpr std::array<size_t, 4> SEEDS = {30, 80, 200, std::numeric_limits<size_t>::max()};
    struct Rung { bool rings; size_t seed; std::optional<float> d_min; };
    // How much of each frame a rung let the first pass see: more spots an image, and further
    // in resolution, is more evidence. Rings set aside is not part of it - that is a
    // measurement of the sample, not a depth.
    const auto Deeper = [](const Rung &a, const Rung &b) {
        if (a.seed != b.seed) return a.seed > b.seed;
        const float da = a.d_min.value_or(0.0f), db = b.d_min.value_or(0.0f);
        return da < db;   // a smaller d_min reaches further; 0 means the detector edge
    };
    // The file's OWN limit, captured before any rung committed anything. Reading it out of
    // rx.config_ here would read back the previous rung's floor once a pass has adopted one, and
    // the restore path would then "put back" that instead of what the file asked for.
    const auto file_limit = first_pass_file_d_min;
    std::vector<Rung> rungs;
    // Where a floor is worth trying at all - the rings merged somewhere inside the measured
    // range, so past that point nothing can be told from the crystal and a pass that reads
    // there is reading the contaminant.
    std::vector<std::optional<float>> floors = {file_limit};
    for (const float d : rx.prescan_spot_quantile_d_A_)
        if (!file_limit || d > *file_limit) floors.emplace_back(d);
    // Floors outer, seeds inner, so rungs that share the finder-facing settings (rings,
    // d_min) sit adjacent: the seed is an indexer-side cap over the SAME found spots
    // (MaxSpotsPerImage over the cached list), so the loop below spot-finds once per floor
    // instead of once per rung. Adoption is decided over all rungs at once, so the visit
    // order carries no meaning.
    for (const auto &d_min : floors)
        for (const size_t seed : SEEDS) {
            if (!rx.powder_.rings_q_recipA.empty())
                rungs.push_back({true, seed, d_min});
            if (rx.powder_.rings_q_recipA.empty() && seed != SEEDS.back())
                rungs.push_back({false, seed, d_min});
        }

    // A new floor (or ring handling) changes what the finder returns, so the spot lists are
    // spent and found again; a new seed alone does not - it caps how much of the SAME lists
    // the indexer reads - and re-finding 60 validation frames per rung was most of what a
    // hopeless run's minutes were spent on.
    const auto enter_rung = [&](size_t i) {
        if (i == 0 || rungs[i].rings != rungs[i - 1].rings || rungs[i].d_min != rungs[i - 1].d_min)
            ApplyState({rungs[i].rings, rungs[i].seed, rungs[i].d_min});
        else
            first_pass_spots_per_image = rungs[i].seed;
    };
    // Every rung is fed first and all of them are indexed at once: the rungs do not depend on
    // one another, and indexing them one after the other left most of the machine idle for
    // most of a hopeless run. They are then scored in order, each under its own settings again.
    std::vector<SchemeIndexers> rung_ris(rungs.size());
    std::vector<RotationIndexer *> all_ris;
    for (size_t i = 0; i < rungs.size() && !rx.cancelled_; i++) {
        enter_rung(i);
        rung_ris[i] = FeedSchemes(*indexer_pool);
        for (const auto &ri : rung_ris[i])
            all_ris.push_back(ri.get());
    }
    RunIndexing(all_ris);

    // Every rung's score, so the choice below can be made on all of them at once.
    std::vector<int> rung_score(rungs.size(), -1);
    std::vector<FirstPass> rung_pass(rungs.size());
    int won = -1;
    for (size_t i = 0; i < rungs.size() && !rx.cancelled_; i++) {
        enter_rung(i);
        FirstPass alt = ScoreSchemes(rung_ris[i], *indexer);
        logger.Info("  first-pass rung: {} spots/image, rings {}, stop at {} -> {}{}",
                    rungs[i].seed == std::numeric_limits<size_t>::max()
                        ? std::string("all") : std::to_string(rungs[i].seed),
                    rungs[i].rings ? "aside" : "kept",
                    rungs[i].d_min ? fmt::format("{:.2f} A", *rungs[i].d_min)
                                   : std::string("the detector edge"),
                    alt.result.has_value() ? Frames(alt.score) + " frames" : Frames(-1),
                    alt.result.has_value()
                        ? fmt::format(", {}{} {:.1f} {:.1f} {:.1f} {:.1f} {:.1f} {:.1f}",
                                      alt.result->search_result.centering,
                                      gemmi::crystal_system_str(alt.result->search_result.system),
                                      alt.result->search_result.conventional.GetUnitCell().a,
                                      alt.result->search_result.conventional.GetUnitCell().b,
                                      alt.result->search_result.conventional.GetUnitCell().c,
                                      alt.result->search_result.conventional.GetUnitCell().alpha,
                                      alt.result->search_result.conventional.GetUnitCell().beta,
                                      alt.result->search_result.conventional.GetUnitCell().gamma)
                        : std::string());
        // A rung has to WIN by the count the run itself keeps a lattice on - a sixth of the
        // validation frames, the bar below - not merely come out ahead. Three frames out of
        // sixty is the count's noise, and adopting on it would hand the rescues that follow
        // (the beam centre, the long axis) a spot list cut for no reason. Measured: a marginal
        // crystal that indexed 26/60 went to 29/60 on a rung and must not take it, where the
        // crystals this exists for go from 0/60 to 24 and to 32/60.
        if (alt.result.has_value()) {
            rung_score[i] = alt.score;
            rung_pass[i] = std::move(alt);
        }
    }

    // The rung to keep. A rung has to WIN by the count the run itself keeps a lattice on - a
    // sixth of the validation frames, the bar below - not merely come out ahead: three frames
    // out of sixty is the count's noise, and adopting on it would hand the rescues that follow
    // (the beam centre, the long axis) a spot list cut for no reason. Measured: a marginal
    // crystal that indexed 26/60 went to 29/60 on a rung and must not take it.
    //
    // Among the rungs that do win it is the highest count that is kept, and an exact tie goes
    // to the rung that saw the MOST of each frame. Ties are common - on a pattern where the
    // contaminant sits past a resolution, every seed behind that resolution returns the same
    // lattice and the same count - and where they happen the rung that read deepest rests on
    // the most evidence. Only an exact tie, not a band: the count is what tells a lattice that
    // works from one that does not, and a rung three frames behind is behind.
    //
    // The absolute bar is a share of the validation frames, and where the rung that indexes the
    // most is a near tie at it, the bar is asked of it on all the frames, at its own settings.
    std::vector<bool> clears_bar(rungs.size());
    for (size_t i = 0; i < rungs.size(); i++)
        clears_bar[i] = rung_score[i] >= min_score;
    int top = -1;
    for (size_t i = 0; i < rungs.size(); i++)
        if (rung_score[i] >= 0 && (top < 0 || rung_score[i] > rung_score[top]))
            top = static_cast<int>(i);
    if (top >= 0) {
        // Near tie (log only) on the gain.
        const double n = static_cast<double>(validation.size());
        const auto var = [n](int k) {
            const double p = (k + 0.5) / (n + 1.0);
            return n * p * (1.0 - p);
        };
        NearTie("ladder adoption", fmt::format("best rung gains {}/{}", rung_score[top] - score_before,
                                               validation.size()),
                fmt::format("min gain {}", min_gain), rung_score[top] - score_before - min_gain,
                std::sqrt(var(rung_score[top]) + var(std::max(0, score_before))),
                "binomial on validation frames");
        if (min_score > 0 && NearTieGate("ladder adoption (bar)", "best rung", rung_score[top], min_score)
            && DecideLate()) {
            ApplyState({rungs[top].rings, rungs[top].seed, rungs[top].d_min});
            const int late = CountIndexed(*indexer, *rung_pass[top].result, late_validation);
            // At least min_score of the validation frames is more than min_score - 1 of them.
            clears_bar[top] = LateOverGate(rung_score[top], late, min_score - 1);
            LogDecidedLate("ladder adoption (bar)", fmt::format("best rung {}/{} of the later frames, {}", late,
                                                                late_validation.size(),
                                                                clears_bar[top] ? "clears it" : "does not clear it"),
                           rung_score[top] >= min_score, clears_bar[top]);
        }
    }
    for (size_t i = 0; i < rungs.size(); i++) {
        if (rung_score[i] < 0 || rung_score[i] - score_before < min_gain || !clears_bar[i])
            continue;
        if (won < 0 || rung_score[i] > rung_score[won]
            || (rung_score[i] == rung_score[won] && Deeper(rungs[i], rungs[won])))
            won = static_cast<int>(i);
    }
    // Near tie (log only): the winner against the best rung that found a different lattice.
    if (won >= 0) {
        int rival = -1;
        for (size_t i = 0; i < rungs.size(); i++)
            if (static_cast<int>(i) != won && rung_score[i] >= 0 && rung_score[i] - score_before >= min_gain
                && clears_bar[i] && !SameLattice(*rung_pass[i].result, *rung_pass[won].result)
                && (rival < 0 || rung_score[i] > rung_score[rival]))
                rival = static_cast<int>(i);
        if (rival >= 0)
            NearTieFrames("ladder rung choice", "winner", rung_score[won], "other lattice", rung_score[rival]);
    }

    // A rung whose cell is an axis multiple or sub-multiple of another rung's is not judged here:
    // no count of spots can tell a cell from its multiple (ScoreSchemes), and the class the larger cell
    // adds is read once the run integrates (DoubledCellHypothesis).
    if (won >= 0) {
        // The rung says which spots let the FFT FIND the lattice; how deep the run then READS each
        // frame is asked of the lattice it found. Which floor's FFT happens to succeed is close to
        // a coin toss on a hard pattern - one crystal took 1.13 A on one sample of frames and
        // 1.60 A on another, at 60/60 either way, and kept that floor for the whole run, half its
        // validation spots cut. So the winning lattice itself is scored at every deeper floor, the
        // deepest first, and the run reads to the deepest at which it still indexes as many frames
        // as it did at its own. A contaminant past a floor costs the lattice frames there and keeps
        // the floor where it was.
        std::optional<float> read_to = rungs[won].d_min;
        {
            std::vector<std::optional<float>> deeper;
            for (const auto &d : floors)
                if (d.value_or(0.0f) < read_to.value_or(0.0f))
                    deeper.push_back(d);
            std::sort(deeper.begin(), deeper.end(), [](const auto &a, const auto &b) {
                return a.value_or(0.0f) < b.value_or(0.0f);
            });
            for (const auto &d : deeper) {
                ApplyState({rungs[won].rings, rungs[won].seed, d});
                const int n = CountIndexed(*indexer, *rung_pass[won].result);
                logger.Info("First-pass depth: the winning rung's lattice indexes {}/{} validation "
                            "frames reading to {}", n, static_cast<int>(validation.size()),
                            d ? fmt::format("{:.2f} A", *d) : std::string("the detector edge"));
                if (n >= rung_score[won]) {
                    read_to = d;
                    break;
                }
            }
        }
        committed = {rungs[won].rings, rungs[won].seed, read_to};
        ApplyState(committed);
        logger.Info("First-pass seed: {}{}{} takes it from {}/{} validation frames to {}/{}",
                    rungs[won].seed == std::numeric_limits<size_t>::max()
                        ? std::string("the whole spot list")
                        : fmt::format("the strongest {} spots an image", rungs[won].seed),
                    rungs[won].rings
                        ? fmt::format(", with this sample's {} measured powder rings set aside "
                                      "for the whole run", rx.powder_.rings_q_recipA.size())
                        : std::string(),
                    read_to && read_to != file_limit
                        ? fmt::format(", stopping spot finding at {:.2f} A", *read_to)
                        : std::string(),
                    score_before, static_cast<int>(validation.size()),
                    rung_pass[won].score, static_cast<int>(validation.size()));
        return rung_pass[won];
    }
    ApplyState(committed);   // back to what this run stands on, not to the defaults
    return std::nullopt;
}

// Find the spots of everything the first pass is certain to want in one go - the schemes'
// opening frames and the validation set. A batch of workers costs an analysis engine each,
// which is far more than a frame is to analyse, so one batch for the lot beats one per scheme.
void Rugnux::FirstPassRun::PrefetchCertainFrames() {
    std::vector<int> upfront = spread_ordinals;
    upfront.insert(upfront.end(), validation.begin(), validation.end());
    for (int i = 0; i < std::min(SPOT_PREFETCH_CHUNK, early_images); i++)
        upfront.push_back(i);
    std::sort(upfront.begin(), upfront.end());
    upfront.erase(std::unique(upfront.begin(), upfront.end()), upfront.end());
    PrefetchSpots(upfront);
}

// The beam-centre check's pass at the measured centre, started beside the file centre's (see
// centre_spec).
void Rugnux::FirstPassRun::StartCentreSpeculation() {
    if (get_gpu_count() < 2)
        return;
    rx.JoinBeamCenterCapture();
    if (rx.cancelled_ || !rx.config_.beam_center_check || !rx.background_center_)
        return;
    auto &cs = centre_spec.emplace();
    cs.experiment = std::make_unique<DiffractionExperiment>(rx.experiment_);
    cs.experiment->BeamX_pxl(rx.background_center_->beam_x_pxl).BeamY_pxl(rx.background_center_->beam_y_pxl);
    cs.mask = std::make_unique<PixelMask>(rx.pixel_mask_);
    cs.mapping = std::make_unique<AzimuthalIntegrationMapping>(*cs.experiment, *cs.mask, *rx.azint_geometry_);
    cs.experiment_key = rx.ExperimentKey(*cs.experiment);
    cs.key = rx.SpotFindingKey(*cs.experiment, *cs.mapping);
    cs.spots_per_image = first_pass_spots_per_image;
    {
        // What an earlier pass already found at this centre under these settings.
        std::lock_guard lock(rx.first_pass_spots_->m);
        for (const auto &[k, spots] : rx.first_pass_spots_->entries)
            if (k == cs.key)
                cs.spots = spots;
    }
    // At this pass's angles, as PrefetchSpots takes them.
    const DiffractionGeometry spot_geometry = cs.experiment->GetDiffractionGeometry();
    for (auto &[ordinal, spots] : cs.spots)
        StampSpotAngles(spots, spot_geometry);
    cs.done = std::async(std::launch::async, [this, &cs, settings = rx.config_.spot_finding, dataset = dataset,
                                              start_image = start_image, nworkers = engines.size(),
                                              route = Logger::ThreadRoute()] {
        const ScopedLogRoute log_route(route);
        SpotFindingWorkers workers(rx.reader_, *cs.experiment, *cs.mapping, *cs.mask, settings, *dataset,
                                   start_image, rx.config_.stride, nworkers);
        const auto find = [&](const std::vector<int> &ordinals) {
            std::vector<int> wanted;
            for (const int o : ordinals)
                if (!cs.spots.contains(o))
                    wanted.push_back(o);
            auto found = workers.Find(wanted);
            for (size_t i = 0; i < wanted.size(); i++)
                cs.spots.emplace(wanted[i], std::move(found[i]));
        };
        // As FeedScheme, at the measured centre.
        const auto gonio = cs.experiment->GetGoniometer();
        for (const auto &[name, ordinals] : schemes) {
            auto ri = std::make_unique<RotationIndexer>(*cs.experiment, *indexer_pool);
            ri->MaxSpotsPerImage(cs.spots_per_image);
            ri->VerifyMemo(rx.config_.verify_first_pass_memo);
            for (size_t i = 0; i < ordinals.size(); i++) {
                if (rx.cancelled_ || ri->AccumulationFull())
                    break;
                if (!cs.spots.contains(ordinals[i]))
                    find({ordinals.begin() + i,
                          ordinals.begin() + std::min(ordinals.size(), i + SPOT_PREFETCH_CHUNK)});
                std::optional<float> angle;
                if (gonio)
                    angle = gonio->GetAngle_deg(static_cast<float>(ordinals[i])) + gonio->GetWedge_deg() / 2.0f;
                ri->ProcessImage(ordinals[i], cs.spots.at(ordinals[i]), angle);
            }
            cs.ris.push_back(std::move(ri));
        }
        find(validation);
        RunIndexing(cs.ris);
    });
}

auto Rugnux::FirstPassRun::IndexSchemes() -> FirstPass {
    return PickBest(*indexer_pool, *indexer, [&] {
        StartCentreSpeculation();   // on the critical path with two or more cards; the coarse search is not
        StartLongAxisCoarse();
    });
}

// Twinning by reticular merohedry: two domains of one lattice whose nodes coincide on a sub-lattice
// of index n (obverse/reverse rhombohedral domains, a cubic crystal twinned about [111], n = 3). The
// cell that indexes BOTH domains is their coincidence lattice, n times the primitive volume of either
// domain's own cell, and it indexes more frames and more spots than a domain's own cell does - so
// neither the frame count nor the occupancy of the classes it adds tells it from a superstructure.
// What does is the class of nodes on neither domain. Two domains put every reflection on the union of
// their own index-n sub-lattices K1 and K2 and leave the nodes on neither empty but for chance
// coincidences, while the nodes on both (the overlap) and on each alone are populated. One crystal
// cannot do that: whatever sub-lattice its reflections favour (a pseudo-translation), the nodes off K1
// that lie on K2 and those that lie on neither are the same cosets of it and as dense in spots, and a
// crystal whose spots avoid one coset of a sub-lattice thins the overlap with the class on neither
// alike. So the class on neither must be far emptier than every other class. The two sub-lattices are
// the same lattice in two orientations, so their cells must also agree, and only such pairs are
// compared. Where all of this holds the stronger domain's own cell is adopted, and the other domain is
// left to the leftover-lattice census, which names it.
//
// The index is not only 2 or 3. A twin by reticular pseudo-merohedry - a monoclinic crystal twinned
// about a reciprocal axis that is nearly a lattice row, the domains coinciding on alternate layers -
// has no exact coincidence lattice, and the FFT then returns whatever multiple of the cell absorbs
// both domains' spots best, measured 5 and 10 times the domain's volume. Every index-n sub-lattice of
// the standing cell is the kernel of a linear form mod n when n has no square factor, so the forms
// mod n cover those indices; n runs to TWIN_COMPOSITE_MAX_INDEX.
// Following Friedel's twin index (Friedel 1926, Lecons de cristallographie) and the obverse/reverse
// reflection classes of Herbst-Irmer & Sheldrick (2002) Acta Cryst. B58, 477-481; twinning by
// reticular pseudo-merohedry after Herbst-Irmer & Sheldrick (1998) Acta Cryst. B54, 443-449
auto Rugnux::FirstPassRun::TwinCompositeHypothesis(FirstPass best) -> FirstPass {
    if (rx.cancelled_ || !best.result.has_value() || best.score <= 0)
        return best;
    // The standing cell is asked, and then each integer supercell of it the indexer carried: where the
    // search offers a domain's own cell, that cell indexes as well as the coincidence lattice and stands,
    // and the coincidence lattice is one of its multiples.
    std::vector<RotationIndexerResult> composites{*best.result};
    for (const auto &m : best.result->multiples)
        composites.push_back(*m);
    for (const auto &composite : composites) {
        const CrystalLattice prim = composite.lattice
                .ToPrimitive(composite.search_result.centering).NiggliReduce();
        const double vol = std::abs(prim.CalcVolume());
        std::vector<size_t> kept;
        const auto hkl = IndexedMillerIndices(prim, ValidationCloud(composite), index_tol, &kept);
        if (hkl.empty())
            continue;
        // The spots' intensities in the cloud's order (ValidationCloud), for the twin fraction.
        std::vector<float> cloud_intensity, intensity;
        for (const int ordinal : validation)
            if (const auto it = spot_cache.find(ordinal); it != spot_cache.end())
                for (const auto &sp : it->second)
                    cloud_intensity.push_back(sp.intensity);
        for (const size_t i : kept)
            if (i < cloud_intensity.size())
                intensity.push_back(cloud_intensity[i]);
        const PooledEvidence at_standing = MeasurePooled(*indexer, composite);
        const double chance_share = static_cast<double>(at_standing.by_chance)
                                    / static_cast<double>(std::max<int64_t>(1, at_standing.on_lattice));
        for (int n = 2; n <= TWIN_COMPOSITE_MAX_INDEX; n++) {
            const auto tc = TwinCompositeAt(prim, hkl, n, chance_share, intensity);
            if (!tc)
                continue;
            logger.Info("Twin-composite hypothesis, index {}: of {} validation spots on the cell "
                        "({:.0f} A^3), the congruent sub-lattices ({},{},{}) and ({},{},{}) hold {} and {} alone, {} "
                        "together and {} on neither ({:.1f} by chance) - per node {:.1f} on the emptiest of the other "
                        "classes against {:.1f} on neither => {}", n, hkl.size(), vol,
                        tc->f1[0], tc->f1[1], tc->f1[2], tc->f2[0], tc->f2[1], tc->f2[2], tc->only1, tc->only2,
                        tc->both, tc->neither, tc->neither_expected, tc->other_density, tc->neither_density,
                        tc->composite ? "two domains on their coincidence lattice" : "one lattice");
            if (!tc->composite)
                continue;
            RotationIndexerResult cand = composite;
            cand.multiples.clear();
            cand.search_result = LatticeSearch(tc->domain);
            cand.lattice = cand.search_result.conventional;
            cand.unconstrained.reset();
            cand.extra_lattices.clear();
            // The overlap, the reflections on both sub-lattices, holds both domains' intensity: the
            // stronger domain's reflections h on the weaker's sub-lattice are those with h . t divisible
            // by n, t the weaker sub-lattice's form taken as a vector of the standing cell.
            cand.twin_overlap = RotationIndexerResult::TwinOverlap{
                .t = tc->f2[0] * prim.Vec0() + tc->f2[1] * prim.Vec1() + tc->f2[2] * prim.Vec2(),
                .n = n,
                .rotation = tc->rotation,
                .fraction = static_cast<float>(tc->fraction)};
            const int score = CountIndexed(*indexer, cand);
            // The composite is the evidence that the domain's cell is this crystal's; what is left to ask
            // of the cell is that it is a lattice at all - that the validation spots it holds beat what a
            // wrong spindle angle puts on it. Not a frame count: on a sparse pattern with two domains in
            // the beam a frame holds a handful of each domain's spots, and a bar on frames is a bar on
            // how sparse the pattern is.
            // And the domain must index a majority of the frames or as many as the standing cell, the bar the
            // sub-lattice hypothesis asks.
            const int majority = static_cast<int>(validation.size()) / 2;
            const bool adopt = (score > majority || score >= best.score)
                               && ValidationEvidenceBeatsChance(MeasurePooled(*indexer, cand));
            const auto uc = cand.lattice.GetUnitCell();
            logger.Info("Twin-composite hypothesis: the stronger domain's cell, {}-centred {} {:.2f} {:.2f} "
                        "{:.2f} {:.1f} {:.1f} {:.1f}, indexes {}/{} validation frames - {} (the {:.0f}% of its "
                        "reflections the other domain overlaps, h.({:.2f},{:.2f},{:.2f}) divisible by {}, is left out "
                        "of integration{}; twin fraction {:.2f} from the intensity of the spots on one domain alone)",
                        cand.search_result.centering, gemmi::crystal_system_str(cand.search_result.system),
                        uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma, score,
                        static_cast<int>(validation.size()), adopt ? "adopting it" : "keeping the standing cell",
                        100.0 * tc->p_both * n, cand.twin_overlap->t * cand.lattice.Astar(),
                        cand.twin_overlap->t * cand.lattice.Bstar(), cand.twin_overlap->t * cand.lattice.Cstar(), n,
                        tc->rotation ? fmt::format(", but for the axial ones whose twin partner is the reflection itself "
                                                   "or its Friedel mate - the twin law a rotation of {:.1f} deg",
                                                   std::acos(std::clamp((tc->rotation->Column(0).x + tc->rotation->Column(1).y
                                                                         + tc->rotation->Column(2).z - 1.0f) / 2.0f, -1.0f, 1.0f))
                                                   * 180.0f / static_cast<float>(PI))
                                     : std::string(), tc->fraction);
            if (adopt)
                return FirstPass{std::move(cand), score, fmt::format("{} (twin domain)", best.name),
                                 std::abs(tc->domain.CalcVolume())};
        }
    }
    return best;
}

// Which first pass a near-tie line comes from: the geometry pre-pass, the canonical pass, or a probe
// that only scores a lattice.
std::string Rugnux::FirstPassRun::PassTag() const {
    const char *pass = geometry_prepass ? "pass 1" : rx.indexing_probe_only_ ? "probe" : "pass 2";
    return rx.near_tie_recheck_ ? std::string(pass) + " re-check" : pass;
}

bool Rugnux::FirstPassRun::NearTie(const std::string &decision, const std::string &a, const std::string &b,
                                   double margin, double noise, const char *model) const {
    if (std::abs(margin) > NEAR_TIE_SIGMA * noise)
        return false;
    logger.Info("near tie: {} {} vs {} margin {:.3g} (noise {:.3g}, {}; {}) - would carry both",
                decision, a, b, margin, noise, model, PassTag());
    return true;
}

std::string Rugnux::FirstPassRun::Frames(int score) const {
    return score < 0 ? std::string("no lattice") : fmt::format("{}/{}", score, validation.size());
}

bool Rugnux::FirstPassRun::NearTieFrames(const std::string &decision, const std::string &a, int ka,
                                         const std::string &b, int kb) const {
    // Two lattices that both index fewer frames than the bar the run keeps a lattice on (a sixth of
    // the validation frames, see FirstPassRotationIndexing) are not two hypotheses about the crystal.
    if (std::max(ka, kb) < static_cast<int>(validation.size()) / 6)
        return false;
    const double n = static_cast<double>(validation.size());
    const auto var = [n](int k) {
        const double p = (std::max(k, 0) + 0.5) / (n + 1.0);
        return n * p * (1.0 - p);
    };
    return NearTie(decision, fmt::format("{} {}", a, Frames(ka)), fmt::format("{} {}", b, Frames(kb)),
                   std::max(ka, 0) - std::max(kb, 0), std::sqrt(var(ka) + var(kb)), "binomial on validation frames");
}

bool Rugnux::FirstPassRun::NearTieGate(const std::string &decision, const std::string &what, int score,
                                       double gate) const {
    const double n = static_cast<double>(validation.size());
    const double p = (std::max(score, 0) + 0.5) / (n + 1.0);
    return NearTie(decision, fmt::format("{} {}", what, Frames(score)),
                   fmt::format("gate {:.1f}", gate), std::max(score, 0) - gate, std::sqrt(n * p * (1.0 - p)),
                   "binomial on validation frames");
}

bool Rugnux::FirstPassRun::NearTieCounts(const std::string &decision, const std::string &a, int64_t na,
                                         const std::string &b, int64_t nb) const {
    return NearTie(decision, fmt::format("{} {}", a, na), fmt::format("{} {}", b, nb),
                   static_cast<double>(na - nb), std::sqrt(static_cast<double>(na + nb)), "Poisson");
}

bool Rugnux::FirstPassRun::NearTiePooled(const std::string &decision, const std::string &a,
                                         const PooledEvidence &ea, const std::string &b,
                                         const PooledEvidence &eb) const {
    const auto excess = [](const PooledEvidence &e) {
        return 100.0 * static_cast<double>(e.on_lattice - e.by_chance)
               / static_cast<double>(std::max<int64_t>(1, e.spots));
    };
    const auto [difference, sigma] = ValidationEvidenceDifference(ea, eb);
    return NearTie(decision, fmt::format("{} {:.1f}%", a, excess(ea)), fmt::format("{} {:.1f}%", b, excess(eb)),
                   -difference, sigma, "binomial on pooled validation spots");
}

bool Rugnux::FirstPassRun::DecideLate() const {
    if (late_validation.empty())
        return false;
    if (rx.decide_late_)
        return true;
    rx.near_tie_carried_ = true;
    rx.near_tie_rechecks_->carried = true;
    return false;
}

std::vector<int> Rugnux::FirstPassRun::AllValidationFrames() const {
    std::vector<int> all = validation;
    all.insert(all.end(), late_validation.begin(), late_validation.end());
    return all;
}

bool Rugnux::FirstPassRun::LateOverGate(int score, int late, double gate) const {
    // A lattice that indexes none of the later frames at all is not judged on them: where the first
    // part indexes, that is a crystal that has left the beam or stopped diffracting, and frames
    // with no crystal on them say nothing about the share of the crystal's frames a cell indexes.
    if (late == 0)
        return score > gate;
    const double n = static_cast<double>(validation.size());
    return score + late > gate * (n + static_cast<double>(late_validation.size())) / n;
}

void Rugnux::FirstPassRun::LogDecidedLate(const std::string &decision, const std::string &what, bool early,
                                          bool late) const {
    logger.Info("near tie decided late: {} - {} ({} validation frames and {} from the rest of the sweep; {}) - {}",
                decision, what, validation.size(), late_validation.size(), PassTag(),
                early == late ? "as on the validation frames alone" : "overturns the validation frames alone");
}
