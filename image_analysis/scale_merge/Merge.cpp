// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "Merge.h"
#include "StillsObservationStore.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <span>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

#include <spdlog/fmt/fmt.h>

#include <gemmi/reciproc.hpp>

#include "../../common/CorrelationCoefficient.h"
#include "../../common/ResolutionShells.h"
#include "../../common/Definitions.h"
#include "../../common/ParallelFor.h"
#include "HKLKey.h"
#include "RfreeFlags.h"
#include "FrenchWilson.h"
#include "OutlierBand.h"
#include "ErrorModel.h"

namespace {
    // Which half-set an observation prefers: a splitmix64 bit-mix of the image's stable index, so the
    // preference is a function of image identity rather than a draw from a shared RNG. The preference
    // is overridden where it would unbalance a reflection's two halves (see AddImage), which makes the
    // half a reflection's observations end up in depend on the order AddImage sees them in - image
    // order, every caller being a serial loop over the images.
    int HalfForImage(int64_t image_id) {
        uint64_t z = static_cast<uint64_t>(image_id) + 0x9e3779b97f4a7c15ULL;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        z = z ^ (z >> 31);
        return static_cast<int>(z & 1ULL);
    }
}

MergeOnTheFly::MergeOnTheFly(const DiffractionExperiment &x)
    : space_group(x.GetSpaceGroupOrP1()),
      scaling_settings(x.GetScalingSettings()),
      indexing_settings(x.GetIndexingSettings()),
      high_resolution_limit(scaling_settings.GetHighResolutionLimit_A()),
      // A min-image-CC of 0 (the default) means "no limit": leave the optional
      // empty so the per-image CC cut is inactive. Otherwise a 0.0 threshold
      // would silently drop every image with a non-positive per-image CC.
      image_cc_limit(scaling_settings.GetMinCCForImage() > 0.0
                         ? std::optional<double>(scaling_settings.GetMinCCForImage())
                         : std::nullopt),
      min_partiality(scaling_settings.GetMinPartiality()),
      existence_min_partiality(std::min(min_partiality, EXISTENCE_MIN_PARTIALITY)),
      capture_coeff(scaling_settings.GetCaptureUncertaintyCoeff()),
      generator(scaling_settings.GetMergeFriedel(), space_group),
      reject_outliers(scaling_settings.GetOutlierRejectNsigma() > 0.0),
      reject_nsigma(scaling_settings.GetOutlierRejectNsigma()) {
}

MergeOnTheFly &MergeOnTheFly::ReferenceCell(const std::optional<UnitCell> &cell) {
    reference_cell = cell;
    reference_reciprocal.reset();
    if (cell) {
        const CrystalLattice lattice(*cell);
        reference_reciprocal = {lattice.Astar(), lattice.Bstar(), lattice.Cstar()};
    }
    return *this;
}

float MergeOnTheFly::Resolution(const StillReflection &r) const {
    if (!reference_reciprocal)
        return r.d;
    const auto &[astar, bstar, cstar] = *reference_reciprocal;
    const float q = (static_cast<float>(r.h) * astar + static_cast<float>(r.k) * bstar
                     + static_cast<float>(r.l) * cstar).Length();
    return q > 0.0f ? 1.0f / q : NAN;
}

bool MergeOnTheFly::Accept(const StillReflection &r, std::optional<double> d_min_limit,
                           std::optional<double> d_max_limit) const {
    if (!AcceptReflection(r, std::nullopt, std::nullopt))
        return false;
    const float d = Resolution(r);
    return std::isfinite(d) && !(d_min_limit && d < *d_min_limit) && !(d_max_limit && d > *d_max_limit);
}

size_t MergeOnTheFly::Contributions(const IntegrationOutcome &outcome, std::vector<Contribution> &out) const {
    size_t rejected = 0;
    for (const auto &r: outcome.stills) {
        if (generator.IsSystematicallyAbsent(r))
            continue;

        if (r.image_scale_corr <= 0.0 || !std::isfinite(r.image_scale_corr))
            continue;
        if (!Accept(r, high_resolution_limit, std::nullopt))
            continue;
        if (exclude_ice_rings && r.on_ice_ring)
            continue;
        if (BelowMergeFloor(r.partiality))
            continue;

        auto hkl = generator(r);
        auto hkl_key = hkl.pack();
        const auto [I_corr, w] = Weigh(r, hkl_key);
        if (w == 0.0)
            continue;

        // Robust outlier rejection: drop this observation if it sits outside the band about the
        // reflection's median that the error model allows (OutlierBand.h). Needs the active error model
        // so sigma_corr reflects the real scatter (else the threshold is the bare counting sigma and
        // would cull good partials).
        if (reject_outliers && error_model_active) {
            const auto mit = reject_median_I.find(hkl_key);
            if (mit != reject_median_I.end()) {
                const double I_b = error_model_mean_I.at(hkl_key);
                if (OutsideOutlierBand(I_corr, mit->second, reject_nsigma, 1.0 / w, I_b,
                                       error_model_b * I_b, reject_up, reject_down)) {
                    ++rejected;
                    continue;
                }
            }
        }

        out.push_back(Contribution{
            .key = hkl_key,
            .h = hkl.plus ? hkl.h : -hkl.h,
            .k = hkl.plus ? hkl.k : -hkl.k,
            .l = hkl.plus ? hkl.l : -hkl.l,
            .w = w,
            .wI = w * I_corr,
            .d = Resolution(r),
            .on_ice_ring = r.on_ice_ring,
            .exists = r.partiality >= existence_min_partiality,
            .far_tail = r.partiality < FAR_TAIL_PARTIALITY
        });
    }
    return rejected;
}

// The tests of Contributions and Mask, each on its own rather than up to the first that fails.
ObservationVerdicts MergeOnTheFly::Verdicts(const std::vector<IntegrationOutcome> &outcomes,
                                            const ObservationSpill &spill) const {
    ObservationVerdicts out;
    out.first.resize(outcomes.size() + 1, 0);
    for (size_t i = 0; i < outcomes.size(); ++i)
        out.first[i + 1] = out.first[i] + outcomes[i].stills.size();
    out.v = ObservationArray<ObservationVerdict>(out.first.back(), spill);
    for (size_t i = 0; i < outcomes.size(); ++i) {
        ObservationVerdict *frame = out.v.data() + out.first[i];
        const uint32_t image_flags = Mask(outcomes[i]) ? OBS_IMAGE_MASKED : 0;
        for (const auto &r: outcomes[i].stills) {
            ObservationVerdict &v = *frame++;
            v = {.flags = image_flags};
            if (generator.IsSystematicallyAbsent(r))
                v.flags |= OBS_ABSENT;
            const bool scaled = r.image_scale_corr > 0.0 && std::isfinite(r.image_scale_corr);
            if (!scaled)
                v.flags |= OBS_NO_SCALE;
            if (!Accept(r, high_resolution_limit, std::nullopt))
                v.flags |= OBS_RESOLUTION;
            if (exclude_ice_rings && r.on_ice_ring)
                v.flags |= OBS_ICE_EXCLUDED;
            if (BelowMergeFloor(r.partiality))
                v.flags |= OBS_LOW_PARTIALITY;
            const uint64_t hkl_key = generator(r).pack();
            const auto [I_corr, w] = scaled ? Weigh(r, hkl_key) : Weighted{};
            if (w == 0.0) {
                if (scaled)
                    v.flags |= OBS_BAD_VALUE;
                continue;
            }
            v.sigma = static_cast<float>(std::sqrt(1.0 / w));
            if (reject_outliers && error_model_active) {
                const auto mit = reject_median_I.find(hkl_key);
                const auto bit = error_model_mean_I.find(hkl_key);
                if (mit != reject_median_I.end() && bit != error_model_mean_I.end()
                    && OutsideOutlierBand(I_corr, mit->second, reject_nsigma, 1.0 / w,
                                          bit->second, error_model_b * bit->second, reject_up, reject_down))
                    v.flags |= OBS_OUTLIER;
            }
        }
    }
    return out;
}

void MergeOnTheFly::Accumulate(const std::vector<Contribution> &contributions, int64_t image_id) {
    const int prefer = HalfForImage(image_id);

    for (const auto &c: contributions) {
        auto it = accumulator.find(c.key);
        if (it == accumulator.end())
            it = accumulator.emplace(c.key, MergeAccum{.h = c.h, .k = c.k, .l = c.l}).first;

        it->second.sum_wI += c.wI;
        it->second.sum_w += c.w;

        // CC1/2 correlates the two half-set means, so a reflection whose observations all land in one
        // half has no second mean and drops out of the statistic entirely. Taking the image's own
        // preference only while it keeps the two counts within one of each other splits every
        // reflection floor(n/2) against ceil(n/2): balanced halves following Karplus & Diederichs (2012)
        // Science 336, 1030-1033, as in XDS; agrees with cctbx (iotbx.merging_statistics).
        const int half = it->second.n_half[prefer] > it->second.n_half[1 - prefer]
                             ? 1 - prefer : prefer;
        it->second.sum_wI_half[half] += c.wI;
        it->second.sum_w_half[half] += c.w;
        it->second.n_half[half]++;
        it->second.sum_wI_split[prefer] += c.wI;
        it->second.sum_w_split[prefer] += c.w;
        it->second.n_split[prefer]++;
        if (c.exists) {
            it->second.exists = true;
            it->second.exists_half[half] = true;
            it->second.exists_split[prefer] = true;
        }
        if (c.far_tail)
            ++far_tail_count;

        if (c.on_ice_ring)
            it->second.on_ice_ring = true;

        if (!std::isfinite(it->second.d) && std::isfinite(c.d) && c.d > 0.0f)
            it->second.d = c.d;
    }
}

void MergeOnTheFly::AddImage(const IntegrationOutcome &outcome, int64_t image_id) {
    std::unique_lock ul(merged_mutex);

    if (Mask(outcome))
        return;
    std::vector<Contribution> contributions;
    reject_count += Contributions(outcome, contributions);
    Accumulate(contributions, image_id);
}

void MergeOnTheFly::AddImages(const std::vector<IntegrationOutcome> &outcomes) {
    std::unique_lock ul(merged_mutex);

    std::vector<size_t> rejected(outcomes.size(), 0);
    images_merged.assign(outcomes.size(), 0);
    ReduceImagesInOrder<Contribution>(
        outcomes.size(), nthreads,
        [&](size_t i, std::vector<Contribution> &out) {
            if (!Mask(outcomes[i]))
                rejected[i] = Contributions(outcomes[i], out);
        },
        [&](size_t i, const std::vector<Contribution> &out) {
            reject_count += rejected[i];
            images_merged[i] = !out.empty();
            Accumulate(out, static_cast<int64_t>(i));
        });
}

double MergeOnTheFly::CountingVariance(double sigma_corr, float image_scale_corr, float var_bkg, float partiality,
                                       double I_mean) const {
    // A weak observation's sigma^2 = a background/read part plus a Poisson signal part proportional to its
    // OWN intensity; weighting the merge by 1/sigma^2 with that per-observation sigma biases the
    // inverse-variance mean low at <1 photon (an up-fluctuated observation gets a larger sigma and is
    // over-downweighted, so the weighted mean drifts below <I>). Rebuild the signal part at the reflection's
    // EXPECTED intensity <I> instead - the background part plus corr*<I> - so the weight no longer
    // correlates with the observation's own fluctuation. This mirrors the rotation combine in
    // RotationScaleMerge::process_rawrun. A negative mean has no Poisson signal, hence max(0, <I>).
    double v = sigma_corr * sigma_corr;
    if (scaling_settings.GetExpectedVarianceMerge()) {
        const double base = static_cast<double>(image_scale_corr) * image_scale_corr * var_bkg
                            + static_cast<double>(image_scale_corr) * std::max(0.0, I_mean);
        if (base > 0.0)
            v = base;
    }
    const double capture = capture_coeff * (1.0 - std::min(1.0f, partiality)) * std::max(0.0, I_mean);
    return v + capture * capture;
}

double MergeOnTheFly::PartialityTerm(float partiality) {
    const double q = (1.0 - std::min(1.0f, partiality)) / partiality;
    return q * q;
}

double MergeOnTheFly::CorrectedVariance(double I_corr, double sigma_corr, float image_scale_corr,
                                        float var_bkg, float partiality,
                                        uint64_t hkl_key) const {
    // The systematic terms use the reflection's mean (constant over its observations), falling back to
    // this observation only if the mean is unknown: using the per-observation I_i instead would
    // over-weight down-fluctuated points.
    const auto it = error_model_mean_I.find(hkl_key);
    return CorrectedVariance(I_corr, sigma_corr, image_scale_corr, var_bkg, partiality,
                             it != error_model_mean_I.end() ? &it->second : nullptr);
}

double MergeOnTheFly::CorrectedVariance(double I_corr, double sigma_corr, float image_scale_corr,
                                        float var_bkg, float partiality, const float *I_mean_known) const {
    if (!error_model_active)
        return I_mean_known
                   ? CountingVariance(sigma_corr, image_scale_corr, var_bkg, partiality, *I_mean_known)
                   : sigma_corr * sigma_corr;
    const double I_mean = I_mean_known ? *I_mean_known : I_corr;
    const double v = error_model_a * CountingVariance(sigma_corr, image_scale_corr, var_bkg, partiality, I_mean)
                     + (error_model_b * error_model_b + error_model_c2 * PartialityTerm(partiality)) * I_mean * I_mean;
    return (v > 0.0) ? v : sigma_corr * sigma_corr;
}

MergeOnTheFly::Weighted MergeOnTheFly::Weigh(const StillReflection &r, uint64_t hkl_key) const {
    const double I_corr = static_cast<double>(r.I) * r.image_scale_corr;
    const double sigma_corr = static_cast<double>(r.sigma) * r.image_scale_corr;
    if (!std::isfinite(I_corr) || !std::isfinite(sigma_corr) || sigma_corr <= 0.0)
        return {};
    const double w = 1.0 / CorrectedVariance(I_corr, sigma_corr, r.image_scale_corr, r.var_bkg, r.partiality, hkl_key);
    if (!std::isfinite(w) || !(w > 0.0))
        return {};
    return {I_corr, w};
}

void MergeOnTheFly::RefineErrorModel(const std::vector<IntegrationOutcome> &outcomes) {
    // Reset to identity up front: every early return below then leaves the model inactive (CorrectedVariance
    // returns sigma unchanged) rather than keeping a stale model from a previous call.
    error_model_active = false;
    error_model_a = 1.0;
    error_model_b = 0.0;
    error_model_c2 = 0.0;
    error_model_chi2 = 0.0;
    error_model_b_resolved = true;
    error_model_mean_I.clear();
    reject_median_I.clear();
    reject_up = 0.0;
    reject_down = 0.0;
    reject_count = 0;

    // --- 1. The accepted, scaled observations - the filters AddImage uses, down to the existence partiality -
    //        and which unique reflection each belongs to. The observations are not copied out: they stay in
    //        the images, and every pass below reads them from there again, a block of images at a time on the
    //        workers (ReduceImagesInOrder), then adds up what it read on this thread in image order. Each
    //        reflection's sums therefore run over its observations in one fixed order, the same at any thread
    //        count; a run of hundreds of millions of observations holds four bytes for each of them here, where
    //        a copy sorted by reflection held a hundred.
    struct Obs { float I, sigma, corr, var_bkg, p; };
    const auto accepted = [&](const StillReflection &r) {
        if (generator.IsSystematicallyAbsent(r))
            return false;
        if (r.image_scale_corr <= 0.0 || !std::isfinite(r.image_scale_corr))
            return false;
        if (!Accept(r, high_resolution_limit, std::nullopt))
            return false;
        if (exclude_ice_rings && r.on_ice_ring)
            return false;
        if (r.partiality < existence_min_partiality)
            return false;
        const float I_corr = r.I * r.image_scale_corr;
        const float sigma_corr = r.sigma * r.image_scale_corr;
        return std::isfinite(I_corr) && std::isfinite(sigma_corr) && sigma_corr > 0.0f;
    };
    const auto values = [](const StillReflection &r) {
        return Obs{r.I * r.image_scale_corr, r.sigma * r.image_scale_corr, r.image_scale_corr, r.var_bkg, r.partiality};
    };
    // Image i's accepted observations are first[i] .. first[i + 1]) of everything indexed per observation.
    std::vector<size_t> first(outcomes.size() + 1, 0);
    ParallelChunks(static_cast<int>(outcomes.size()), ThreadsForWork(outcomes.size(), nthreads, 64), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i) {
            if (Mask(outcomes[i]))
                continue;
            for (const auto &r: outcomes[i].stills)
                first[i + 1] += accepted(r);
        }
    });
    for (size_t i = 0; i < outcomes.size(); ++i)
        first[i + 1] += first[i];
    const size_t n_obs = first.back();

    // The unique reflections, numbered as they first appear, then renumbered in key order - the order a sort
    // of the observations by key would have put them in, which is what the sample positions below follow.
    std::vector<uint32_t> which(n_obs);   // the reflection of each observation
    std::vector<uint64_t> keys;
    {
        std::unordered_map<uint64_t, uint32_t> index;
        ReduceImagesInOrder<uint64_t>(
            outcomes.size(), nthreads,
            [&](size_t i, std::vector<uint64_t> &out) {
                if (Mask(outcomes[i]))
                    return;
                for (const auto &r: outcomes[i].stills)
                    if (accepted(r))
                        out.push_back(generator(r).pack());
            },
            [&](size_t i, const std::vector<uint64_t> &out) {
                size_t pos = first[i];
                for (uint64_t key: out) {
                    const auto [it, inserted] = index.try_emplace(key, static_cast<uint32_t>(keys.size()));
                    if (inserted)
                        keys.push_back(key);
                    which[pos++] = it->second;
                }
            });
    }
    const int n_keys = static_cast<int>(keys.size());
    {
        std::vector<uint32_t> by_key(n_keys), rank(n_keys);
        for (int k = 0; k < n_keys; ++k)
            by_key[k] = k;
        std::sort(by_key.begin(), by_key.end(), [&](uint32_t x, uint32_t y) { return keys[x] < keys[y]; });
        std::vector<uint64_t> sorted(n_keys);
        for (int k = 0; k < n_keys; ++k) {
            rank[by_key[k]] = k;
            sorted[k] = keys[by_key[k]];
        }
        keys = std::move(sorted);
        // By images, whose count fits the int the chunks are counted in; the observations' may not.
        ParallelChunks(static_cast<int>(outcomes.size()), ThreadsForWork(n_obs, nthreads), [&](int lo, int hi) {
            for (size_t o = first[lo]; o < first[hi]; ++o)
                which[o] = rank[which[o]];
        });
    }
    const size_t key_threads = ThreadsForWork(keys.size(), nthreads, 1024);

    // One pass over the observations: item(k, o) on the workers for each accepted observation o of reflection k,
    // then add(k, item) on this thread, image by image in image order.
    const auto pass = [&](auto item, auto add) {
        using Item = decltype(item(uint32_t{}, Obs{}));
        ReduceImagesInOrder<Item>(
            outcomes.size(), nthreads,
            [&](size_t i, std::vector<Item> &out) {
                if (Mask(outcomes[i]))
                    return;
                size_t pos = first[i];
                for (const auto &r: outcomes[i].stills)
                    if (accepted(r))
                        out.push_back(item(which[pos++], values(r)));
            },
            [&](size_t i, const std::vector<Item> &out) {
                size_t pos = first[i];
                for (const auto &x: out)
                    add(which[pos++], x);
            });
    };

    // --- 2. The starting mean of each reflection (counting-sigma weights) and, where there are three
    //        observations for it to stand on, the median - the robust centre of the outlier test.
    std::vector<double> sum_w(n_keys, 0.0), sum_wI(n_keys, 0.0), mean(n_keys);
    std::vector<uint32_t> count(n_keys, 0);
    struct Counting { double w; float I; };
    pass([](uint32_t, const Obs &o) { return Counting{1.0 / (static_cast<double>(o.sigma) * o.sigma), o.I}; },
         [&](uint32_t k, const Counting &x) {
             sum_w[k] += x.w;
             sum_wI[k] += x.w * x.I;
             ++count[k];
         });
    for (int k = 0; k < n_keys; ++k)
        mean[k] = sum_wI[k] / sum_w[k];
    // Reflection k's observations, in key order, are start[k] .. start[k + 1]) - the places a copy sorted by
    // key would have given them, and where the samples of the fit below go.
    std::vector<size_t> start(n_keys + 1, 0);
    for (int k = 0; k < n_keys; ++k)
        start[k + 1] = start[k] + count[k];
    std::vector<uint32_t> seen(n_keys);   // of reflection k, how many a pass has added so far
    std::vector<float> median(n_keys, NAN);
    if (reject_outliers) {
        std::vector<float> I_by_key(n_obs);
        seen.assign(n_keys, 0);
        pass([](uint32_t, const Obs &o) { return o.I; },
             [&](uint32_t k, float I) { I_by_key[start[k] + seen[k]++] = I; });
        ParallelChunks(n_keys, key_threads, [&](int lo, int hi) {
            for (int k = lo; k < hi; ++k) {
                if (count[k] < 3)
                    continue;
                const auto lo_it = I_by_key.begin() + start[k], hi_it = I_by_key.begin() + start[k + 1];
                std::nth_element(lo_it, lo_it + count[k] / 2, hi_it);
                median[k] = *(lo_it + count[k] / 2);
            }
        });
    }
    for (int k = 0; k < n_keys; ++k)
        if (!std::isnan(median[k]))
            reject_median_I[keys[k]] = median[k];

    // --- 3. Fit the model (ErrorModel.h, FitStillsErrorModel) on the scatter about the reflection means,
    //        the counting variance rebuilt at the mean, and refit with the means the fitted model weights:
    //        the means and the model each depend on the other, and a single pass leaves the weights of
    //        the strong reflections at the counting-sigma means the fit started from. Measured on serial
    //        and rotation-as-serial sets, a few rounds raise the anomalous signal of the merge; they have
    //        settled after four, most often already after two or three: a round that leaves the model where
    //        the previous one put it (to 1e-3) would only reproduce the same means, and ends the iteration.
    //        The fit is of every stride-th observation (some four million of them, every one below that),
    //        which fixes the parameters far better than the merge can tell; the means are of them all.
    //        Each observation's sample goes to its own slot, so the pool is in key order whatever the number
    //        of workers; the slots left empty (single observations, the leverage cut) are dropped after.
    constexpr int ROUNDS = 4;
    const size_t stride = std::max<size_t>(1, n_obs >> 22);
    bool last_round = false;
    std::vector<StillsErrorModelSample> samples;
    StillsErrorModelFit fit;
    double a = 1.0, b2 = 0.0, c2 = 0.0;
    if (error_model_start) {
        a = (*error_model_start)[0]; b2 = (*error_model_start)[1]; c2 = (*error_model_start)[2];
        fit.a = a; fit.b2 = b2; fit.c2 = c2;
        fit.active = true;
    }
    auto variance = [&](const Obs &o, double m) {
        return a * CountingVariance(o.sigma, o.corr, o.var_bkg, o.p, m) + (b2 + c2 * PartialityTerm(o.p)) * m * m;
    };
    struct Sampled { StillsErrorModelSample sample; bool taken; };
    for (int round = 0; ; ++round) {
        // The weights of every observation under the model that made the means, summed per reflection: the
        // leverage of each residual below.
        std::fill(sum_w.begin(), sum_w.end(), 0.0);
        pass([&](uint32_t k, const Obs &o) { return variance(o, mean[k]); },
             [&](uint32_t k, double v) { sum_w[k] += 1.0 / v; });
        samples.assign((n_obs + stride - 1) / stride, StillsErrorModelSample{NAN, NAN, NAN, NAN});
        seen.assign(n_keys, 0);
        pass([&](uint32_t k, const Obs &o) {
                 // The residual from the weighted mean has E[(I_i - <I>)^2] = var_i (1 - h_i), h_i = w_i / sum_w
                 // its leverage, with the weights of the model that made the mean.
                 const double m = mean[k];
                 const double factor = 1.0 - 1.0 / (variance(o, m) * sum_w[k]);
                 if (count[k] < 2 || factor < 0.05)
                     return Sampled{{}, false};
                 const double resid = static_cast<double>(o.I) - m;
                 return Sampled{{CountingVariance(o.sigma, o.corr, o.var_bkg, o.p, m), m * m,
                                 PartialityTerm(o.p) * m * m, resid * resid / factor}, true};
             },
             [&](uint32_t k, const Sampled &x) {
                 const size_t place = start[k] + seen[k]++;
                 if (x.taken && place % stride == 0)
                     samples[place / stride] = x.sample;
             });
        samples.erase(std::remove_if(samples.begin(), samples.end(),
                                     [](const StillsErrorModelSample &x) { return std::isnan(x.dev2); }),
                      samples.end());
        const StillsErrorModelFit last = fit;
        if (!error_model_fixed)
            fit = FitStillsErrorModel(samples, nthreads, last);   // each round starts from the last one's model
        if (!fit.active)
            return;   // too little multiplicity to fit -> leave identity
        a = fit.a; b2 = fit.b2; c2 = fit.c2;
        const auto close = [](double x, double y) { return std::fabs(x - y) <= 1e-3 * std::fabs(y); };
        const bool settled = round > 0 && close(a, last.a) && close(b2, last.b2) && close(c2, last.c2);
        // The new means leave out what the merge's outlier test will leave out (the band of OutlierBand.h
        // about the median, as Contributions draws it): the systematic terms of every variance scale with the
        // mean, so a mean that took in the outliers - observations of the innermost reflections that carry a
        // beam-stop flare the frame's scale does not, read at 10-30x the median on weak frames - widens the
        // band by as much as it is off, keeps the outliers it should drop, and weights them like the rest.
        const double band = reject_nsigma * std::sqrt(b2);
        struct Reweighed { double w; float I; bool outlier; };
        std::fill(sum_w.begin(), sum_w.end(), 0.0);
        std::fill(sum_wI.begin(), sum_wI.end(), 0.0);
        pass([&](uint32_t k, const Obs &o) {
                 const double v = variance(o, mean[k]);
                 const bool outlier = reject_outliers && !std::isnan(median[k])
                                      && OutsideOutlierBand(o.I, median[k], reject_nsigma, v, mean[k],
                                                            std::sqrt(b2) * mean[k], band, band);
                 return Reweighed{1.0 / v, o.I, outlier};
             },
             [&](uint32_t k, const Reweighed &x) {
                 if (x.outlier)
                     return;
                 sum_w[k] += x.w;
                 sum_wI[k] += x.w * x.I;
             });
        for (int k = 0; k < n_keys; ++k)
            mean[k] = sum_wI[k] / sum_w[k];
        if (last_round || settled || round + 1 == ROUNDS)
            break;
        // From an earlier merge's model, one round carries the means to it.
        last_round = error_model_start.has_value();
    }
    for (int k = 0; k < n_keys; ++k)
        error_model_mean_I[keys[k]] = static_cast<float>(mean[k]);

    error_model_a = a;
    error_model_b = std::sqrt(b2);
    error_model_c2 = c2;
    error_model_b_resolved = fit.b_resolved;
    error_model_active = true;
    // A still's observations of one reflection spread by their partiality and per-crystal scale, not by a
    // multiplicative factor about the median: many read near zero, so a band drawn from the spread of
    // ln(I / median) would let through even a powder grain or a neighbour's spot at hundreds of sigma.
    // The band is the plain one of n sigma about the median.
    reject_up = reject_nsigma * error_model_b;
    reject_down = reject_nsigma * error_model_b;

    // Achieved goodness of fit: the median of dev2 / var over the samples, which is chi^2(1)-distributed
    // (median 0.4549) when the sigmas are right; normalised so that honest sigmas report 1.0.
    std::vector<double> chi2;
    chi2.reserve(samples.size());
    for (const auto &x: samples)
        chi2.push_back(x.dev2 / (a * x.s2 + b2 * x.I2 + c2 * x.P2));
    if (!chi2.empty()) {
        std::nth_element(chi2.begin(), chi2.begin() + chi2.size() / 2, chi2.end());
        error_model_chi2 = chi2[chi2.size() / 2] / ERROR_MODEL_CHI2_1_MEDIAN;
    }
}

void MergeOnTheFly::RefineErrorModel(const StillsObservationStore &store, const std::vector<IntegrationOutcome> &outcomes) {
    error_model_active = false;
    error_model_a = 1.0;
    error_model_b = 0.0;
    error_model_c2 = 0.0;
    error_model_chi2 = 0.0;
    error_model_b_resolved = true;
    error_model_mean_I.clear();
    reject_median_I.clear();
    reject_up = 0.0;
    reject_down = 0.0;
    reject_count = 0;
    mean_by_reflection.clear();
    median_by_reflection.clear();
    has_mean.clear();

    // The accepted observations are those of RefineErrorModel over the images: the static tests were made when
    // the store was built, the rest - the image's mask, its scale, the existence partiality - here.
    std::vector<uint8_t> merged_image(outcomes.size());
    ParallelChunks(static_cast<int>(outcomes.size()), nthreads, [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            merged_image[i] = !Mask(outcomes[i]);
    });
    struct Obs { float I, sigma, corr, var_bkg, p; };
    const auto accepted = [&](const StillsObservationStore::Observation &o) {
        if (!merged_image[o.image])
            return false;
        if (o.image_scale_corr <= 0.0 || !std::isfinite(o.image_scale_corr))
            return false;
        if (exclude_ice_rings && o.on_ice_ring)
            return false;
        if (o.partiality < existence_min_partiality)
            return false;
        const float I_corr = o.I * o.image_scale_corr;
        const float sigma_corr = o.sigma * o.image_scale_corr;
        return std::isfinite(I_corr) && std::isfinite(sigma_corr) && sigma_corr > 0.0f;
    };
    const auto values = [](const StillsObservationStore::Observation &o) {
        return Obs{o.I * o.image_scale_corr, o.sigma * o.image_scale_corr, o.image_scale_corr, o.var_bkg, o.partiality};
    };

    // --- 1. Each reflection's accepted observations, counted; their places in the key-ordered list of all
    //        accepted observations are start[k] .. start[k + 1]) - where the fit's samples are drawn from.
    const size_t n_keys = store.Reflections();
    const std::vector<size_t> ranges = store.Ranges(nthreads * 16);
    const int n_ranges = static_cast<int>(ranges.size()) - 1;
    std::vector<uint32_t> count(n_keys, 0);
    ParallelFor(n_ranges, nthreads, [&](int range) {
        for (size_t k = ranges[range]; k < ranges[range + 1]; ++k)
            for (const auto &o: store.Segment(k))
                count[k] += accepted(o);
    });
    std::vector<size_t> start(n_keys + 1, 0);
    for (size_t k = 0; k < n_keys; ++k)
        start[k + 1] = start[k] + count[k];
    const size_t n_obs = start.back();

    // --- 2. and 3. as RefineErrorModel over the images, each reflection's passes walked over its segment: the
    //        counting-weighted mean and the median, then per round the leverage sums and the samples, the fit,
    //        and the reweighed means that the next round's sums and samples start from - a round's last pass
    //        and the next round's first two in one walk, since all three depend on the reflection alone
    //        between the fits.
    std::vector<double> sum_w(n_keys, 0.0), mean(n_keys, 0.0);
    std::vector<float> median(n_keys, NAN);
    constexpr int ROUNDS = 4;
    const size_t stride = std::max<size_t>(1, n_obs >> 22);
    bool last_round = false;
    std::vector<StillsErrorModelSample> samples;
    StillsErrorModelFit fit;
    double a = 1.0, b2 = 0.0, c2 = 0.0;
    if (error_model_start) {
        a = (*error_model_start)[0]; b2 = (*error_model_start)[1]; c2 = (*error_model_start)[2];
        fit.a = a; fit.b2 = b2; fit.c2 = c2;
        fit.active = true;
    }
    auto variance = [&](const Obs &o, double m) {
        return a * CountingVariance(o.sigma, o.corr, o.var_bkg, o.p, m) + (b2 + c2 * PartialityTerm(o.p)) * m * m;
    };
    // The leverage sum and the samples of reflection k under the current model and mean.
    const auto sums_and_samples = [&](size_t k, std::span<const StillsObservationStore::Observation> segment) {
        double sw = 0.0;
        for (const auto &o: segment)
            if (accepted(o))
                sw += 1.0 / variance(values(o), mean[k]);
        sum_w[k] = sw;
        size_t place = start[k];
        for (const auto &o: segment) {
            if (!accepted(o))
                continue;
            const Obs v = values(o);
            const double m = mean[k];
            const double factor = 1.0 - 1.0 / (variance(v, m) * sw);
            if (count[k] >= 2 && factor >= 0.05 && place % stride == 0) {
                const double resid = static_cast<double>(v.I) - m;
                samples[place / stride] = {CountingVariance(v.sigma, v.corr, v.var_bkg, v.p, m), m * m,
                                           PartialityTerm(v.p) * m * m, resid * resid / factor};
            }
            ++place;
        }
    };
    const auto compact_samples = [&]() {
        samples.erase(std::remove_if(samples.begin(), samples.end(),
                                     [](const StillsErrorModelSample &x) { return std::isnan(x.dev2); }),
                      samples.end());
    };
    samples.assign((n_obs + stride - 1) / stride, StillsErrorModelSample{NAN, NAN, NAN, NAN});
    ParallelFor(n_ranges, nthreads, [&](int range) {
        std::vector<float> I_sorted;
        for (size_t k = ranges[range]; k < ranges[range + 1]; ++k) {
            if (count[k] == 0)
                continue;
            const auto segment = store.Segment(k);
            double sw = 0.0, swI = 0.0;
            for (const auto &o: segment)
                if (accepted(o)) {
                    const Obs v = values(o);
                    const double w = 1.0 / (static_cast<double>(v.sigma) * v.sigma);
                    sw += w;
                    swI += w * v.I;
                }
            mean[k] = swI / sw;
            if (reject_outliers && count[k] >= 3) {
                I_sorted.clear();
                for (const auto &o: segment)
                    if (accepted(o))
                        I_sorted.push_back(values(o).I);
                std::nth_element(I_sorted.begin(), I_sorted.begin() + count[k] / 2, I_sorted.end());
                median[k] = I_sorted[count[k] / 2];
            }
            sums_and_samples(k, segment);
        }
    });
    compact_samples();
    for (int round = 0; ; ++round) {
        const StillsErrorModelFit last = fit;
        if (!error_model_fixed)
            fit = FitStillsErrorModel(samples, nthreads, last);
        if (!fit.active)
            return;
        a = fit.a; b2 = fit.b2; c2 = fit.c2;
        const auto close = [](double x, double y) { return std::fabs(x - y) <= 1e-3 * std::fabs(y); };
        const bool settled = round > 0 && close(a, last.a) && close(b2, last.b2) && close(c2, last.c2);
        const bool stop = last_round || settled || round + 1 == ROUNDS;
        const double band = reject_nsigma * std::sqrt(b2);
        if (!stop)
            samples.assign((n_obs + stride - 1) / stride, StillsErrorModelSample{NAN, NAN, NAN, NAN});
        ParallelFor(n_ranges, nthreads, [&](int range) {
            for (size_t k = ranges[range]; k < ranges[range + 1]; ++k) {
                if (count[k] == 0)
                    continue;
                const auto segment = store.Segment(k);
                double sw = 0.0, swI = 0.0;
                for (const auto &o: segment) {
                    if (!accepted(o))
                        continue;
                    const Obs v = values(o);
                    const double var = variance(v, mean[k]);
                    if (reject_outliers && !std::isnan(median[k])
                        && OutsideOutlierBand(v.I, median[k], reject_nsigma, var, mean[k], std::sqrt(b2) * mean[k], band, band))
                        continue;
                    const double w = 1.0 / var;
                    sw += w;
                    swI += w * v.I;
                }
                mean[k] = swI / sw;
                if (!stop)
                    sums_and_samples(k, segment);
            }
        });
        if (stop)
            break;
        compact_samples();
        last_round = error_model_start.has_value();
    }
    mean_by_reflection.resize(n_keys);
    has_mean.assign(n_keys, 0);
    median_by_reflection = median;
    for (size_t k = 0; k < n_keys; ++k) {
        if (count[k] == 0)
            continue;
        mean_by_reflection[k] = static_cast<float>(mean[k]);
        has_mean[k] = 1;
        error_model_mean_I[store.Key(k)] = mean_by_reflection[k];
        if (!std::isnan(median[k]))
            reject_median_I[store.Key(k)] = median[k];
    }

    error_model_a = a;
    error_model_b = std::sqrt(b2);
    error_model_c2 = c2;
    error_model_b_resolved = fit.b_resolved;
    error_model_active = true;
    reject_up = reject_nsigma * error_model_b;
    reject_down = reject_nsigma * error_model_b;

    std::vector<double> chi2;
    chi2.reserve(samples.size());
    for (const auto &x: samples)
        chi2.push_back(x.dev2 / (a * x.s2 + b2 * x.I2 + c2 * x.P2));
    if (!chi2.empty()) {
        std::nth_element(chi2.begin(), chi2.begin() + chi2.size() / 2, chi2.end());
        error_model_chi2 = chi2[chi2.size() / 2] / ERROR_MODEL_CHI2_1_MEDIAN;
    }
}

bool MergeOnTheFly::Mask(const IntegrationOutcome &outcome) const {
    if (only_group && outcome.group != *only_group)
        return true;
    if (reference_cell) {
        auto cell = outcome.latt.GetUnitCell();
        if (!cell.is_close(*reference_cell,
                          indexing_settings.GetUnitCellDistTolerance(),
                          indexing_settings.GetUnitCellAngleTolerance_deg()))
            return true;
    }

    if (filter_by_image_cc && image_cc_limit) {
        if (!outcome.image_scale_cc
            || std::isnan(outcome.image_scale_cc.value())
            || outcome.image_scale_cc.value() < image_cc_limit.value())
            return true;
    }
    return false;
}

std::vector<MergedReflection> MergeOnTheFly::ExportIntensities() {
    std::unique_lock ul(merged_mutex);

    std::vector<MergedReflection> out;
    std::vector<std::pair<uint64_t, const MergeAccum *>> by_key;
    by_key.reserve(accumulator.size());
    for (const auto &[key, accum]: accumulator)
        by_key.emplace_back(key, &accum);
    std::sort(by_key.begin(), by_key.end(),
              [](const auto &a, const auto &b) { return a.first < b.first; });

    out.reserve(accumulator.size());
    for (const auto &[key, accum_ptr]: by_key)
        if (const auto mr = MergedFrom(*accum_ptr))
            out.push_back(*mr);
    return out;
}

std::optional<MergedReflection> MergeOnTheFly::MergedFrom(const MergeAccum &accum) {
    if (accum.sum_w <= 0.0 || !accum.exists)
        return std::nullopt;

    MergedReflection mr{
        .h = accum.h,
        .k = accum.k,
        .l = accum.l,
        .I = static_cast<float>(accum.sum_wI / accum.sum_w),
        .sigma = static_cast<float>(1.0 / std::sqrt(accum.sum_w)),
        .I_half = {NAN, NAN},
        .sigma_half = {NAN, NAN},
        .d = accum.d,
        .on_ice_ring = accum.on_ice_ring,
        .n_obs = static_cast<int32_t>(accum.n_half[0] + accum.n_half[1])
    };

    if (accum.exists_half[0] && accum.exists_half[1]) {
        for (int i = 0; i < 2; ++i) {
            mr.I_half[i] = static_cast<float>(accum.sum_wI_half[i] / accum.sum_w_half[i]);
            mr.sigma_half[i] = static_cast<float>(1.0 / std::sqrt(accum.sum_w_half[i]));
        }
    }

    for (int i = 0; i < 2; ++i)
        if (accum.exists_split[i]) {
            mr.I_split[i] = static_cast<float>(accum.sum_wI_split[i] / accum.sum_w_split[i]);
            mr.sigma_split[i] = static_cast<float>(1.0 / std::sqrt(accum.sum_w_split[i]));
            mr.n_split[i] = static_cast<int32_t>(accum.n_split[i]);
        }

    if (!std::isfinite(accum.d) || accum.d <= 0.0f)
        return std::nullopt;
    return mr;
}

std::vector<MergedReflection> MergeOnTheFly::ExportReflections() {
    return ExportReflections(ExportIntensities());
}

std::vector<MergedReflection> MergeOnTheFly::ExportReflections(std::vector<MergedReflection> out) const {
    AssignRfreeFlags(out, space_group, scaling_settings.GetRfreeFraction(), 500, reference_cell, nthreads);
    FrenchWilsonOptions fw_opts;
    fw_opts.num_threads = static_cast<int>(nthreads);   // the same amplitudes at any worker count
    ApplyFrenchWilson(out, space_group, fw_opts);
    return out;
}

MergeOnTheFly &MergeOnTheFly::WeighAtMeans() {
    std::unique_lock ul(merged_mutex);
    error_model_mean_I.clear();
    for (const auto &[key, accum]: accumulator)
        error_model_mean_I[key] = static_cast<float>(accum.sum_wI / accum.sum_w);
    accumulator.clear();
    reject_count = 0;
    far_tail_count = 0;
    return *this;
}

std::vector<MergedReflection> MergeAll(const DiffractionExperiment &x,
                                       const std::vector<IntegrationOutcome> &integration_outcome,
                                       size_t nthreads,
                                       const std::optional<UnitCell> &reference_cell) {
    MergeOnTheFly merge(x);
    merge.Threads(nthreads).ReferenceCell(reference_cell).AddImages(integration_outcome);
    // No error model weighs a reference, so the merge above weighs each observation by its own sigma, whose
    // Poisson part grows with its own intensity: on stills, where one reflection reads anywhere from zero to
    // its full intensity, that mean leans to the weak observations and lies the further below the truth the
    // stronger the reflection - a compression no per-frame scale can take out. Weighed instead by the
    // counting variance rebuilt at the reflection's mean, as the final merge is (CountingVariance), the
    // weight no longer depends on the observation's own value. The mean and the weights depend on each
    // other: a strong reflection's weights ~ 1/(corr <I>) give its mean in one round, a weak one's are the
    // background's whatever the mean, and the rounds after the first only settle the ones in between.
    for (int round = 0; round < 3; ++round)
        merge.WeighAtMeans().AddImages(integration_outcome);
    return merge.ExportIntensities();
}

std::vector<MergedReflection> MergeAll(const DiffractionExperiment &x, const StillsObservationStore &store,
                                       const std::vector<IntegrationOutcome> &integration_outcome,
                                       size_t nthreads,
                                       const std::optional<UnitCell> &reference_cell) {
    MergeOnTheFly merge(x);
    merge.Threads(nthreads).ReferenceCell(reference_cell);
    return merge.MergeStore(store, integration_outcome, 4);
}

std::vector<MergedReflection> MergeOnTheFly::MergeStore(const StillsObservationStore &store,
                                                        const std::vector<IntegrationOutcome> &outcomes, int rounds) {
    std::unique_lock ul(merged_mutex);
    // What is per image: Mask, and the half each image prefers.
    std::vector<uint8_t> merged_image(outcomes.size());
    std::vector<uint8_t> prefer(outcomes.size());
    ParallelChunks(static_cast<int>(outcomes.size()), nthreads, [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i) {
            merged_image[i] = !Mask(outcomes[i]);
            prefer[i] = static_cast<uint8_t>(HalfForImage(i));
        }
    });

    const size_t n_keys = store.Reflections();
    std::vector<MergeAccum> accum(n_keys);
    // Which images an observation reached the merge from: set from every worker, so atomic.
    std::unique_ptr<std::atomic<uint8_t>[]> reached(new std::atomic<uint8_t>[outcomes.size()]());
    // With an error model, the means it left by reflection (RefineErrorModel over the store) weigh the
    // observations and centre the outlier band; without one, the rounds' own means do.
    const bool with_model = error_model_active && !has_mean.empty();
    const std::vector<size_t> ranges = store.Ranges(nthreads * 16);
    std::vector<size_t> far_tail(ranges.size() - 1, 0), rejected(ranges.size() - 1, 0);
    ParallelFor(static_cast<int>(ranges.size()) - 1, nthreads, [&](int range) {
        for (size_t k = ranges[range]; k < ranges[range + 1]; ++k) {
            const HKLKey hkl = HKLKey::unpack(store.Key(k));
            const std::span<const StillsObservationStore::Observation> segment = store.Segment(k);
            MergeAccum &a = accum[k];
            const float *model_mean = with_model && has_mean[k] ? &mean_by_reflection[k] : nullptr;
            const bool test_outliers = reject_outliers && error_model_active && with_model && !std::isnan(median_by_reflection[k]);
            // The accumulator holds a reflection from its first contribution, and WeighAtMeans makes a mean of
            // every reflection it holds - so a round after the first has one iff the round before added to it.
            bool held = false;
            float mean = 0.0f;
            for (int round = 0; round < rounds; ++round) {
                const bool at_mean = round > 0 && held;
                if (round > 0 && held)
                    mean = static_cast<float>(a.sum_wI / a.sum_w);
                a = MergeAccum{.h = hkl.plus ? hkl.h : -hkl.h, .k = hkl.plus ? hkl.k : -hkl.k, .l = hkl.plus ? hkl.l : -hkl.l};
                held = false;
                for (const auto &o: segment) {
                    if (!merged_image[o.image])
                        continue;
                    if (o.image_scale_corr <= 0.0 || !std::isfinite(o.image_scale_corr))
                        continue;
                    if (exclude_ice_rings && o.on_ice_ring)
                        continue;
                    if (BelowMergeFloor(o.partiality))
                        continue;
                    const double I_corr = static_cast<double>(o.I) * o.image_scale_corr;
                    const double sigma_corr = static_cast<double>(o.sigma) * o.image_scale_corr;
                    if (!std::isfinite(I_corr) || !std::isfinite(sigma_corr) || sigma_corr <= 0.0)
                        continue;
                    const double w = 1.0 / (at_mean || with_model || !error_model_active
                                                ? CorrectedVariance(I_corr, sigma_corr, o.image_scale_corr, o.var_bkg,
                                                                    o.partiality, at_mean ? &mean : model_mean)
                                                : CorrectedVariance(I_corr, sigma_corr, o.image_scale_corr, o.var_bkg,
                                                                    o.partiality, store.Key(k)));
                    if (!std::isfinite(w) || !(w > 0.0))
                        continue;
                    if (test_outliers) {
                        const double I_b = *model_mean;
                        if (OutsideOutlierBand(I_corr, median_by_reflection[k], reject_nsigma, 1.0 / w, I_b,
                                               error_model_b * I_b, reject_up, reject_down)) {
                            if (round + 1 == rounds)
                                ++rejected[range];
                            continue;
                        }
                    }
                    const double wI = w * I_corr;
                    held = true;
                    if (round + 1 == rounds)
                        reached[o.image].store(1, std::memory_order_relaxed);
                    const int pref = prefer[o.image];
                    a.sum_wI += wI;
                    a.sum_w += w;
                    const int half = a.n_half[pref] > a.n_half[1 - pref] ? 1 - pref : pref;
                    a.sum_wI_half[half] += wI;
                    a.sum_w_half[half] += w;
                    a.n_half[half]++;
                    a.sum_wI_split[pref] += wI;
                    a.sum_w_split[pref] += w;
                    a.n_split[pref]++;
                    if (o.partiality >= existence_min_partiality) {
                        a.exists = true;
                        a.exists_half[half] = true;
                        a.exists_split[pref] = true;
                    }
                    if (round + 1 == rounds && o.partiality < FAR_TAIL_PARTIALITY)
                        ++far_tail[range];
                    if (o.on_ice_ring)
                        a.on_ice_ring = true;
                    if (!std::isfinite(a.d) && std::isfinite(o.d) && o.d > 0.0f)
                        a.d = o.d;
                }
            }
        }
    });
    far_tail_count = 0;
    reject_count = 0;
    for (size_t r = 0; r + 1 < ranges.size(); ++r) {
        far_tail_count += far_tail[r];
        reject_count += rejected[r];
    }
    images_merged.resize(outcomes.size());
    for (size_t i = 0; i < outcomes.size(); ++i)
        images_merged[i] = reached[i].load(std::memory_order_relaxed);
    // Exported as ExportIntensities does, the reflections being in key order already.
    std::vector<MergedReflection> out;
    out.reserve(n_keys);
    for (const MergeAccum &a: accum)
        if (const auto mr = MergedFrom(a))
            out.push_back(*mr);
    return out;
}

struct ShellAccum {
    int64_t total_obs = 0;
    int unique = 0;
    int possible = 0;

    double sum_i_over_sigma = 0.0;
    int n_i_over_sigma = 0;

    CorrelationCoefficient cc_half;
    CorrelationCoefficient cc_ref;

    CorrelationCoefficient cc_split;
    CorrelationCoefficient cc_anom;
    double sigano_sum = 0.0;
    int sigano_pairs = 0;
    int anom_pairs = 0, anom_measurable = 0;
    double split_abs_diff = 0.0;
    double split_sum = 0.0;
    int split_pairs = 0;
};

ReferenceIntensityMap ReferenceIntensities(const std::vector<MergedReflection> &merged, const HKLKeyGenerator &generator) {
    ReferenceIntensityMap reference;
    reference.reserve(merged.size());
    for (const auto &m: merged)
        reference[generator(m).pack()] = m.I;
    return reference;
}

ImageReferences::ImageReferences(const std::vector<MergedReflection> &merged, const HKLKeyGenerator &generator)
    : generator(generator), by_key(ReferenceIntensities(merged, generator)) {}

ImageReferences::ImageReferences(const std::vector<MergedReflection> &merged, const HKLKeyGenerator &generator,
                                 const StillsObservationStore &store)
    : generator(generator), store(&store), by_reflection(store.ReferenceByReflection(merged, generator)) {}

void ImageReferences::ForImage(size_t i, std::span<const StillReflection> reflections, std::vector<double> &out) const {
    if (store) {
        store->ReferenceForImage(i, by_reflection, out);
        return;
    }
    out.resize(reflections.size());
    for (size_t j = 0; j < reflections.size(); ++j) {
        const auto it = by_key.find(generator(reflections[j]).pack());
        out[j] = it == by_key.end() ? NAN : it->second;
    }
}

std::pair<double, size_t> ImageReferenceCC(std::span<const StillReflection> reflections,
                                           std::span<const double> reference,
                                           std::optional<double> d_min_limit,
                                           std::optional<double> d_max_limit,
                                           double min_partiality) {
    constexpr size_t MIN_REFLECTIONS = 20;

    double sum_x = 0.0;
    double sum_y = 0.0;
    double sum_x2 = 0.0;
    double sum_y2 = 0.0;
    double sum_xy = 0.0;
    size_t n = 0;

    for (size_t j = 0; j < reflections.size(); ++j) {
        const StillReflection &r = reflections[j];
        if (r.on_ice_ring)
            continue;
        if (!AcceptReflection(r, d_min_limit, d_max_limit))
            continue;
        if (r.partiality < min_partiality)
            continue;
        if (!std::isfinite(r.I) || !std::isfinite(r.image_scale_corr) || r.image_scale_corr <= 0.0f)
            continue;
        if (!std::isfinite(r.sigma) || r.sigma <= 0.0f)
            continue;

        const double image_i = static_cast<double>(r.I) * static_cast<double>(r.image_scale_corr);
        const double ref_i = reference[j];

        if (!std::isfinite(image_i) || !std::isfinite(ref_i))
            continue;

        sum_x += image_i;
        sum_y += ref_i;
        sum_x2 += image_i * image_i;
        sum_y2 += ref_i * ref_i;
        sum_xy += image_i * ref_i;
        ++n;
    }

    if (n < MIN_REFLECTIONS)
        return {NAN, n};

    const double nd = static_cast<double>(n);
    const double cov = sum_xy - sum_x * sum_y / nd;
    const double var_x = sum_x2 - sum_x * sum_x / nd;
    const double var_y = sum_y2 - sum_y * sum_y / nd;

    if (!(var_x > 0.0 && var_y > 0.0))
        return {NAN, n};

    return {cov / std::sqrt(var_x * var_y), n};
}

void CalcPossibleReflections(const gemmi::SpaceGroup &sg,
                             const UnitCell &cell,
                             double d_min,
                             double d_max,
                             const ResolutionShells &shells,
                             std::vector<ShellAccum> &acc,
                             bool merge_friedel) {
    gemmi::UnitCell gemmi_cell = cell;

    // Generate unique reflections
    std::vector<gemmi::Miller> possible_hkls = gemmi::make_miller_vector(gemmi_cell, &sg, d_min, d_max, true);
    const gemmi::GroupOps gops = sg.operations();
    CrystalLattice lattice(cell);
    const auto astar = lattice.Astar();
    const auto bstar = lattice.Bstar();
    const auto cstar = lattice.Cstar();

    for (const auto &hkl: possible_hkls) {
        const auto q = hkl[0] * astar + hkl[1] * bstar + hkl[2] * cstar;
        const auto qlen = q.Length();
        if (qlen < 1e-6)
            continue;
        const auto d = 1.0 / qlen;
        const auto shell = shells.GetShell(d);
        if (!shell.has_value())
            continue;
        const int s = *shell;
        if (s >= 0 && s < acc.size())
            // Anomalous (no Friedel merge): an acentric reflection has two unique members (I+ and I-),
            // a centric one only one — match how unique_reflections is counted, so completeness stays
            // <=100% instead of approaching 200%.
            acc[s].possible += (merge_friedel || gops.is_reflection_centric(hkl)) ? 1 : 2;
    }
}


MergeStatistics MergeOnTheFly::MergeStats(const std::vector<MergedReflection> &merged,
                           const std::vector<IntegrationOutcome > &integration_outcome,
                           const std::vector<MergedReflection> &reference,
                           std::optional<double> d_min_override,
                           std::optional<ReportResolutionRange> declared_range,
                           const StillsObservationStore *store) {

    const int n_shells = scaling_settings.GetReportShellCount();

    auto d_min_limit_A = d_min_override.has_value()
        ? d_min_override : scaling_settings.GetHighResolutionLimit_A();
    // The low-resolution limit bounds the scale fit, not the merge (ScalingSettings), so the statistics
    // run to the coarsest reflection unless a range is declared.
    std::optional<double> d_max_limit_A;
    if (declared_range) {
        d_min_limit_A = declared_range->d_min;
        d_max_limit_A = std::isfinite(declared_range->d_max)
            ? std::optional<double>(declared_range->d_max) : std::nullopt;
    }

    std::unordered_map<uint64_t, float> reference_intensities;
    if (!reference.empty()) {
        reference_intensities.reserve(reference.size());
        for (const auto &r: reference) {
            if (!std::isfinite(r.I))
                continue;

            const auto hkl = generator(r);
            reference_intensities[hkl.pack()] = r.I;
        }
    }

    float d_min = std::numeric_limits<float>::max();
    float d_max = 0.0f;

    for (const auto &m: merged) {
        if (!std::isfinite(m.d) || m.d <= 0.0f)
            continue;
        if (d_min_limit_A && m.d < d_min_limit_A)
            continue;
        if (d_max_limit_A && m.d > d_max_limit_A)
            continue;

        d_min = std::min(d_min, m.d);
        d_max = std::max(d_max, m.d);
    }

    // A declared range is a grid whether or not anything landed in it.
    if (!(d_min < d_max && d_min > 0.0f) && !declared_range)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
            "MergeStats: Error in resolution calculation");

    // Completeness is a claim about how much of a defined set was measured, so the set has to be
    // defined by something other than what was measured. The shell grid - and with it the
    // denominator, which shares its bounds so nothing is enumerated outside a shell - runs to the
    // low resolution the run DECLARES, not to the coarsest reflection that happened to survive the
    // beam stop, a detector mask and the limit itself: what those ate now counts as missing, which
    // is what it is. An undeclared low limit is the whole sphere, i.e. 1/d^2 down to 0, and an
    // infinite d_max is how that is spelled. The high end stays the finest d reached anywhere -
    // that is the resolution the run reports, and the full sphere down to it already shows
    // anisotropic loss.
    const float d_min_pad = declared_range ? static_cast<float>(declared_range->d_min)
                                           : d_min * 0.999f;   // GetShell rejects d <= d_min; the finest reflection needs the room
    const float d_max_declared = d_max_limit_A ? static_cast<float>(*d_max_limit_A)
                                               : std::numeric_limits<float>::infinity();
    // The innermost shell is labelled by the bound it reaches, except when that bound is infinite
    // and the coarsest reflection measured is the only finite thing to say.
    const float d_max_label = std::isfinite(d_max_declared) ? d_max_declared : d_max;

    ResolutionShells shells(d_min_pad, d_max_declared, n_shells);
    const auto shell_mean_1_d2 = shells.GetShellMeanOneOverResSq();
    const auto shell_min_res = shells.GetShellMinRes();

    std::vector<ShellAccum> acc(n_shells);

    if (reference_cell.has_value())
        CalcPossibleReflections(space_group, reference_cell.value(),
            d_min_pad, d_max_declared, shells, acc, scaling_settings.GetMergeFriedel());

    CorrelationCoefficient cc_half_overall;
    CorrelationCoefficient cc_ref_overall;
    ShellAccum split_overall;

    for (const auto &m: merged) {
        const auto shell = shells.GetShell(m.d);
        if (!shell.has_value())
            continue;

        const int s = *shell;
        if (s >= 0 && s < n_shells) {
            if (std::isfinite(m.I) && std::isfinite(m.sigma) && m.sigma > 0.0) {
                acc[s].unique++;
                acc[s].sum_i_over_sigma += m.I / m.sigma;
                ++acc[s].n_i_over_sigma;

                if (!reference_intensities.empty()) {
                    const auto hkl = generator(m);
                    const auto ref_it = reference_intensities.find(hkl.pack());
                    if (ref_it != reference_intensities.end() && std::isfinite(ref_it->second)) {
                        acc[s].cc_ref.Add(m.I, ref_it->second);
                        cc_ref_overall.Add(m.I, ref_it->second);
                    }
                }

                if (std::isfinite(m.I_half[0]) && std::isfinite(m.I_half[1])) {
                    acc[s].cc_half.Add(m.I_half[0], m.I_half[1]);
                    cc_half_overall.Add(m.I_half[0], m.I_half[1]);
                }

                if (std::isfinite(m.I_split[0]) && std::isfinite(m.I_split[1])) {
                    for (auto *a: {&acc[s], &split_overall}) {
                        a->cc_split.Add(m.I_split[0], m.I_split[1]);
                        a->split_abs_diff += std::fabs(m.I_split[0] - m.I_split[1]);
                        a->split_sum += 0.5 * (m.I_split[0] + m.I_split[1]);
                        a->split_pairs++;
                    }
                }

            }
        }
    }

    // Anomalous statistics where the merge keeps the Friedel hands apart: an I(-) is stored at the negated
    // index of its I(+). CC_anom between the frame-whole half-sets (I_split), so the two differences come
    // from different crystals; SigAno from the observation half-sets (I_half), as on rotation data.
    // Acentric reflections only.
    if (!scaling_settings.GetMergeFriedel()) {
        std::map<std::tuple<int, int, int>, const MergedReflection *> by_index;
        for (const auto &m: merged)
            by_index[{m.h, m.k, m.l}] = &m;
        const auto &ops = space_group.operations();
        for (const auto &[hkl, plus]: by_index) {
            const auto it = by_index.find({-plus->h, -plus->k, -plus->l});
            if (it == by_index.end() || hkl <= it->first)   // each pair once
                continue;
            const MergedReflection &minus = *it->second;
            if (ops.is_reflection_centric({plus->h, plus->k, plus->l}))
                continue;
            const auto shell = shells.GetShell(plus->d);
            if (!shell.has_value() || *shell < 0 || *shell >= n_shells)
                continue;
            for (auto *a: {&acc[*shell], &split_overall}) {
                if (std::isfinite(plus->I_half[0]) && std::isfinite(minus.I_half[0])) {
                    a->sigano_sum += BijvoetDifferenceOverSigma(
                        0.5 * (plus->I_half[0] + plus->I_half[1]),
                        0.5 * std::hypot(plus->sigma_half[0], plus->sigma_half[1]),
                        0.5 * (minus.I_half[0] + minus.I_half[1]),
                        0.5 * std::hypot(minus.sigma_half[0], minus.sigma_half[1]));
                    a->sigano_pairs++;
                }
                if (std::isfinite(plus->I) && std::isfinite(minus.I) && plus->sigma > 0.0f && minus.sigma > 0.0f) {
                    a->anom_pairs++;
                    if (std::fabs(plus->I - minus.I) >= 3.0f * std::hypot(plus->sigma, minus.sigma)
                        && plus->I >= 3.0f * plus->sigma && minus.I >= 3.0f * minus.sigma)
                        a->anom_measurable++;
                }
                if (std::isfinite(plus->I_split[0]) && std::isfinite(plus->I_split[1])
                    && std::isfinite(minus.I_split[0]) && std::isfinite(minus.I_split[1]))
                    a->cc_anom.Add(plus->I_split[0] - minus.I_split[0], plus->I_split[1] - minus.I_split[1]);
            }
        }
    }

    // The observations are counted again, now only those of the reflections that are reported. No
    // R_merge / R_meas / R_pim: they are rotation statistics, and on partials scaled to full equivalents
    // they read hundreds of percent and mean nothing. R_split (below) is the serial one.
    std::unordered_set<uint64_t> reported;
    reported.reserve(merged.size());
    for (const auto &m: merged)
        if (std::isfinite(m.I))
            reported.insert(generator(m).pack());

    struct ShellObs { int shell; bool merged; };
    if (store) {
        // The same count over the store: the reflections that are reported, each segment's observations
        // through the tests above, one walk of the view; integers, so the order of the summation is nothing.
        std::vector<uint8_t> reported_k(store->Reflections(), 0);
        const std::span<const uint64_t> keys = store->Keys();
        for (const uint64_t key: reported) {
            const auto it = std::lower_bound(keys.begin(), keys.end(), key);
            if (it != keys.end() && *it == key)
                reported_k[it - keys.begin()] = 1;
        }
        std::vector<uint8_t> merged_image(integration_outcome.size());
        ParallelChunks(static_cast<int>(integration_outcome.size()), nthreads, [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i)
                merged_image[i] = !Mask(integration_outcome[i]);
        });
        const bool with_model = error_model_active && !has_mean.empty();
        const std::vector<size_t> ranges = store->Ranges(nthreads * 16);
        std::vector<std::vector<int>> counts(ranges.size() - 1, std::vector<int>(n_shells, 0));
        ParallelFor(static_cast<int>(ranges.size()) - 1, nthreads, [&](int range) {
            for (size_t k = ranges[range]; k < ranges[range + 1]; ++k) {
                if (!reported_k[k])
                    continue;
                const float *model_mean = with_model && has_mean[k] ? &mean_by_reflection[k] : nullptr;
                for (const auto &o: store->Segment(k)) {
                    if (!merged_image[o.image])
                        continue;
                    if (o.image_scale_corr <= 0.0 || !std::isfinite(o.image_scale_corr))
                        continue;
                    if (!std::isfinite(o.d) || (d_min_limit_A && o.d < *d_min_limit_A) || (d_max_limit_A && o.d > *d_max_limit_A))
                        continue;
                    if (BelowMergeFloor(o.partiality))
                        continue;
                    const double I_corr = static_cast<double>(o.I) * o.image_scale_corr;
                    const double sigma_corr = static_cast<double>(o.sigma) * o.image_scale_corr;
                    if (!std::isfinite(I_corr) || !std::isfinite(sigma_corr) || sigma_corr <= 0.0)
                        continue;
                    const double w = 1.0 / (with_model || !error_model_active
                                                ? CorrectedVariance(I_corr, sigma_corr, o.image_scale_corr, o.var_bkg, o.partiality, model_mean)
                                                : CorrectedVariance(I_corr, sigma_corr, o.image_scale_corr, o.var_bkg, o.partiality, store->Key(k)));
                    if (!std::isfinite(w) || !(w > 0.0))
                        continue;
                    const auto shell = shells.GetShell(o.d);
                    if (shell && *shell >= 0 && *shell < n_shells)
                        counts[range][*shell]++;
                }
            }
        });
        for (const auto &c: counts)
            for (int s = 0; s < n_shells; ++s)
                acc[s].total_obs += c[s];
    } else
    ReduceImagesInOrder<ShellObs>(
        integration_outcome.size(), nthreads,
        [&](size_t i, std::vector<ShellObs> &out) {
            if (Mask(integration_outcome[i]))
                return;
            for (const auto &r: integration_outcome[i].stills) {
                if (generator.IsSystematicallyAbsent(r))
                    continue;
                if (r.image_scale_corr <= 0.0 || !std::isfinite(r.image_scale_corr))
                    continue;
                if (!Accept(r, d_min_limit_A, d_max_limit_A))
                    continue;
                if (BelowMergeFloor(r.partiality))
                    continue;
                const auto key = generator(r).pack();
                const auto [I_corr, w] = Weigh(r, key);
                if (w == 0.0)
                    continue;

                const auto shell = shells.GetShell(Resolution(r));
                if (!shell.has_value())
                    continue;
                const int s = *shell;
                if (s >= 0 && s < n_shells)
                    out.push_back({s, reported.contains(key)});
            }
        },
        [&](size_t, const std::vector<ShellObs> &out) {
            for (const auto &o: out)
                if (o.merged)   // the observations of a reflection that is not reported are not counted
                    acc[o.shell].total_obs++;
        });

    // R_split as White et al. (2012) J. Appl. Cryst. 45, 335-341 define it (CrystFEL's compare_hkl).
    auto set_split = [](const ShellAccum &a, MergeStatisticsShell &ss) {
        if (a.anom_pairs > 0) {
            if (a.sigano_pairs > 0)
                ss.abs_diff_over_sigma_anomalous = a.sigano_sum / a.sigano_pairs;
            ss.cc_anom = a.cc_anom.GetCC();
            ss.cc_anom_pairs = a.cc_anom.GetN();
            ss.anomalous_measurability = static_cast<double>(a.anom_measurable) / a.anom_pairs;
        }
        ss.n_split_pairs = a.split_pairs;
        if (a.split_pairs == 0)
            return;
        ss.cc_half_split = a.cc_split.GetCC();
        if (a.split_sum > 0.0)
            ss.r_split = a.split_abs_diff / a.split_sum / std::sqrt(2.0);
    };

    MergeStatistics out;
    out.stills = true;
    out.shells.resize(n_shells);
    out.n_observations_rejected = reject_count;

    for (int s = 0; s < n_shells; ++s) {
        const auto &sa = acc[s];
        auto &ss = out.shells[s];

        ss.mean_one_over_d2 = shell_mean_1_d2[s];
        ss.d_min = shell_min_res[s];
        ss.d_max = s == 0 ? d_max_label : shell_min_res[s - 1];
        ss.total_observations = sa.total_obs;
        ss.unique_reflections = sa.unique;
        ss.possible_unique_reflections = sa.possible;
        ss.mean_i_over_sigma = sa.n_i_over_sigma > 0
                                   ? sa.sum_i_over_sigma / sa.n_i_over_sigma
                                   : 0.0;

        ss.cc_half = sa.cc_half.GetCC();
        ss.cc_half_internal = ss.cc_half;   // stills weight nothing
        ss.cc_ref = sa.cc_ref.GetCC();
        set_split(sa, ss);
    }

    auto &overall = out.overall;
    overall.d_min = d_min < d_max ? d_min : 0.0f;   // 0: nothing landed in a declared range
    overall.d_max = d_max;

    int all_possible = 0;
    int all_unique = 0;
    double sum_i_over_sigma = 0.0;
    int n_i_over_sigma = 0;


    for (const auto &sa: acc) {
        overall.total_observations += sa.total_obs;
        all_unique += sa.unique;
        all_possible += sa.possible;
        sum_i_over_sigma += sa.sum_i_over_sigma;
        n_i_over_sigma += sa.n_i_over_sigma;

    }

    overall.possible_unique_reflections = all_possible;
    overall.unique_reflections = all_unique;
    overall.mean_i_over_sigma = n_i_over_sigma > 0 ? sum_i_over_sigma / n_i_over_sigma : 0.0;
    overall.cc_half = cc_half_overall.GetCC();
    overall.cc_half_internal = overall.cc_half;
    overall.cc_ref = cc_ref_overall.GetCC();
    set_split(split_overall, overall);

    return out;
}

const char *SweepQualityReasonCode(SweepQualityReason reason) {
    switch (reason) {
        case SweepQualityReason::NoDiffraction:    return "no_diffraction";
        case SweepQualityReason::CrystalOutOfBeam: return "crystal_out_of_beam";
        case SweepQualityReason::WeakDiffraction:  return "weak_diffraction";
        case SweepQualityReason::LossOfCentring:   return "loss_of_centring";
        case SweepQualityReason::RadiationDamage:  return "radiation_damage";
        case SweepQualityReason::InconsistentWithMerge: return "inconsistent_with_merge";
    }
    return "unknown";
}

const char *SweepQualityReasonText(SweepQualityReason reason) {
    switch (reason) {
        case SweepQualityReason::NoDiffraction:    return "no diffraction";
        case SweepQualityReason::CrystalOutOfBeam: return "out of beam";
        case SweepQualityReason::WeakDiffraction:  return "weak diffraction";
        case SweepQualityReason::LossOfCentring:   return "loss of centring";
        case SweepQualityReason::RadiationDamage:  return "radiation damage";
        case SweepQualityReason::InconsistentWithMerge: return "inconsistent with the merge";
    }
    return "unknown";
}

bool WeightedRmeasTerms(double sum_v_absdev, double sum_v_I, double sum_v, double sum_v2,
                        double &num, double &den) {
    if (!(sum_v > 0.0) || !(sum_v2 > 0.0))
        return false;
    const double n_eff = sum_v * sum_v / sum_v2;
    if (!(n_eff > 1.0))
        return false;
    const double scale = n_eff / sum_v;
    num = std::sqrt(n_eff / (n_eff - 1.0)) * scale * sum_v_absdev;
    den = scale * sum_v_I;
    return true;
}

namespace {
    // The (mean, difference) normal equations of one pair: sweep s contributes its hand means y = (I+, I-) =
    // mu + u_s +/- d/2 with covariance [[a + tau2, tau2], [tau2, b + tau2]] (a, b the hands' variances), whose
    // inverse is P, or the one hand it measured at variance a + tau2; the design rows are (1, 1/2) and (1, -1/2).
    // sw(s, hand) and swI(s, hand) are the sums that enter (the whole pair's, or one half's). Returns d, var(d).
    template <typename Sw, typename SwI>
    std::pair<double, double> SweepDifferenceGls(size_t n_sweeps, double tau2, Sw sw, SwI swI) {
        double F00 = 0.0, F01 = 0.0, F11 = 0.0, g0 = 0.0, g1 = 0.0;
        for (size_t s = 0; s < n_sweeps; ++s) {
            const bool plus = sw(s, 0) > 0.0, minus = sw(s, 1) > 0.0;
            const double a = plus ? 1.0 / sw(s, 0) : 0.0, b = minus ? 1.0 / sw(s, 1) : 0.0;
            const double y0 = plus ? swI(s, 0) / sw(s, 0) : 0.0, y1 = minus ? swI(s, 1) / sw(s, 1) : 0.0;
            double p00 = 0.0, p01 = 0.0, p11 = 0.0;
            if (plus && minus) {
                const double det = a * b + tau2 * (a + b);
                p00 = (b + tau2) / det; p11 = (a + tau2) / det; p01 = -tau2 / det;
            } else if (plus)
                p00 = 1.0 / (a + tau2);
            else if (minus)
                p11 = 1.0 / (b + tau2);
            F00 += p00 + 2.0 * p01 + p11;
            F01 += 0.5 * (p00 - p11);
            F11 += 0.25 * (p00 - 2.0 * p01 + p11);
            g0 += (p00 + p01) * y0 + (p01 + p11) * y1;
            g1 += 0.5 * ((p00 - p01) * y0 + (p01 - p11) * y1);
        }
        const double det = F00 * F11 - F01 * F01;
        if (!(det > 0.0)) return {NAN, NAN};
        return {(F00 * g1 - F01 * g0) / det, F00 / det};
    }
}

// In the limit of a large tau2, each data set's Bijvoet mates paired within it before the data sets are
// averaged, as in Terwilliger et al. (2016) Acta Cryst. D72, 359-374.
DifferenceFirst CombineSweepDifferences(std::span<const SweepBijvoetSums> sweeps, double tau2) {
    DifferenceFirst out;
    std::tie(out.d, out.var) = SweepDifferenceGls(sweeps.size(), tau2,
            [&](size_t s, int hand) { return sweeps[s].sw[hand][0] + sweeps[s].sw[hand][1]; },
            [&](size_t s, int hand) { return sweeps[s].swI[hand][0] + sweeps[s].swI[hand][1]; });
    for (int h = 0; h < 2; ++h)
        out.half[h] = SweepDifferenceGls(sweeps.size(), tau2,
                [&](size_t s, int hand) { return sweeps[s].sw[hand][h]; },
                [&](size_t s, int hand) { return sweeps[s].swI[hand][h]; }).first;
    return out;
}

MidpointScatter SweepMidpointScatter(std::span<const SweepBijvoetSums> sweeps) {
    // Midpoint and its variance of each sweep with both hands, and their inverse-variance sums.
    std::vector<std::pair<double, double>> mid;
    double w = 0.0, wc = 0.0;
    for (const SweepBijvoetSums &s : sweeps) {
        const double swp = s.sw[0][0] + s.sw[0][1], swm = s.sw[1][0] + s.sw[1][1];
        if (!(swp > 0.0 && swm > 0.0)) continue;
        const double c = 0.5 * ((s.swI[0][0] + s.swI[0][1]) / swp + (s.swI[1][0] + s.swI[1][1]) / swm);
        const double v = 0.25 * (1.0 / swp + 1.0 / swm);
        mid.emplace_back(c, v);
        w += 1.0 / v; wc += c / v;
    }
    MidpointScatter out;
    if (mid.size() < 2) return out;
    for (const auto &[c, v] : mid) {
        const double w_others = w - 1.0 / v;
        const double c_others = (wc - c / v) / w_others;
        out.sum += (c - c_others) * (c - c_others) - v - 1.0 / w_others;
        out.n++;
    }
    return out;
}

const char *FrameDispositionCode(FrameDisposition disposition) {
    switch (disposition) {
        case FrameDisposition::Merged:     return "merged";
        case FrameDisposition::Downgraded: return "downgraded";
        case FrameDisposition::Rejected:   return "rejected";
    }
    return "unknown";
}

namespace {
    // A quantity a run did not measure prints as a dash, not as "nan": CCref has nothing to compare
    // against unless a reference was given, CCanom needs both Bijvoet mates split in two, and a thin
    // shell can be short of the reflections either of them needs. A dash is what XDS and AIMLESS put
    // in the same place, and it does not read as a measured value the way "nan" does. A measured
    // value always prints, including a negative one - a negative CCanom is a result, not a gap.
    std::string Measured(double value, const char *suffix = "", int decimals = 1) {
        return std::isfinite(value) ? fmt::format("{:.{}f}{}", value, decimals, suffix)
                                    : std::string("-");
    }
}

std::string ShellTableRow(const MergeStatisticsShell &in, bool r_factors) {
    // NaN, not 0.0, where the denominator is empty: Measured() below turns that into a dash, and a
    // printed 0.0% reads as a measured total failure rather than as a quantity nobody could form.
    double completeness = in.possible_unique_reflections > 0
        ? static_cast<double>(in.unique_reflections) / in.possible_unique_reflections * 100.0 : NAN;
    double multiplicity = in.unique_reflections > 0
        ? static_cast<double>(in.total_observations) / in.unique_reflections : NAN;

    std::string out = fmt::format("{:8d} {:8d} {:8d} {:>8s} {:>7s} {:>8s} ",
                in.total_observations,
                in.unique_reflections,
                in.possible_unique_reflections,
                Measured(completeness, "%"),
                Measured(multiplicity),
                Measured(in.mean_i_over_sigma));
    if (r_factors)
        out += fmt::format("{:>8s} {:>8s} {:>8s} ",
                Measured(in.r_merge*100.0, "%"),
                Measured(in.r_meas*100.0, "%"),
                Measured(in.r_pim*100.0, "%"));
    out += fmt::format("{:>8s} {:>8s} {:>8s} {:>8s} {:>8s}",
                Measured(in.cc_half*100.0, "%"),
                Measured(CCStar(in.cc_half)*100.0, "%"),
                Measured(in.cc_ref*100.0, "%"),
                Measured(in.cc_anom*100.0, "%"),
                Measured(in.abs_diff_over_sigma_anomalous, "", 2));
    return out;
}

std::ostream &operator<<(std::ostream &output, const MergeStatisticsShell &in) {
    return output << ShellTableRow(in, true);
}

std::string ShellTableHeader(bool r_factors) {
    return fmt::format("  {:>8s} {:>8s} {:>8s} {:>8s} {:>8s} {:>7s} {:>8s} ",
                       "d_min", "N_obs", "N_uniq", "N_possib", "Compl", "Mult", "<I/sig>")
           + (r_factors ? fmt::format("{:>8s} {:>8s} {:>8s} ", "R_merge", "R_meas", "R_pim") : std::string())
           + fmt::format("{:>8s} {:>8s} {:>8s} {:>8s} {:>8s}", "CC1/2", "CC*", "CCref", "CCanom", "SigAno");
}

std::string ShellTableRule(bool r_factors) {
    const std::string dash8(8, '-');
    std::string rule = fmt::format("  {0} {0} {0} {0} {0} {1} {0}", dash8, std::string(7, '-'));
    for (int i = 0; i < (r_factors ? 8 : 5); ++i)
        rule += " " + dash8;
    return rule;
}

std::string SerialShellTable(const MergeStatistics &in) {
    if (in.overall.n_split_pairs == 0)
        return "";
    std::string o = "\n  Serial statistics: every frame whole in one half-set (as CrystFEL's partialator splits by crystal)\n";
    o += fmt::format("  {:>8s} {:>8s} {:>8s} {:>8s} {:>8s}\n", "d_min", "N_pairs", "CC1/2", "CC*", "R_split");
    o += fmt::format("  {:->8s} {:->8s} {:->8s} {:->8s} {:->8s}\n", "", "", "", "", "");
    auto row = [](const MergeStatisticsShell &sh) {
        return fmt::format("{:8d} {:>8s} {:>8s} {:>8s}\n", sh.n_split_pairs,
                           Measured(sh.cc_half_split * 100.0, "%"),
                           Measured(CCStar(sh.cc_half_split) * 100.0, "%"),
                           Measured(sh.r_split * 100.0, "%"));
    };
    for (const auto &sh: in.shells)
        if (sh.n_split_pairs > 0)
            o += fmt::format("  {:8.2f} ", sh.d_min) + row(sh);
    o += fmt::format("  {:->8s} {:->8s} {:->8s} {:->8s} {:->8s}\n", "", "", "", "", "");
    o += fmt::format("  {:>8s} ", "Overall") + row(in.overall);
    return o;
}

std::ostream &operator<<(std::ostream &output, const MergeStatistics &in) {
    // A stills merge has no R_merge / R_meas / R_pim columns: see MergeOnTheFly::MergeStats.
    const bool r_factors = !in.stills;
    output << std::endl;
    output << ShellTableHeader(r_factors) << std::endl;
    output << ShellTableRule(r_factors) << std::endl;
    for (const auto &sh: in.shells) {
        if (sh.unique_reflections == 0)
            continue;
        output << fmt::format("  {:8.2f} ", sh.d_min);
        output << ShellTableRow(sh, r_factors);
        output << std::endl;
    }
    output << ShellTableRule(r_factors) << std::endl;

    output << fmt::format("  {:>8s} ", "Overall");
    output << ShellTableRow(in.overall, r_factors);
    output << std::endl;
    output << SerialShellTable(in);
    if (std::isfinite(in.wilson_b) && in.wilson_b > 0.0)
        output << fmt::format("  Wilson B-factor estimate: {:.2f} A^2 (correlation {:.3f}, fitted over {:.2f}-{:.2f} A)",
                              in.wilson_b, in.wilson_b_correlation, in.wilson_b_d_low_A, in.wilson_b_d_high_A)
               << std::endl;
    if (std::isfinite(in.radiation_damage_delta_b))
        output << fmt::format("  Radiation damage: relative B-factor change over run = {:+.2f} A^2 "
                              "(first->last, {} batches)",
                              in.radiation_damage_delta_b, in.radiation_damage_b_batch.size()) << std::endl;
    output << std::endl;
    return output;
}
