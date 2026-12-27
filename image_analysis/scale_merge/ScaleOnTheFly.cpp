// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ScaleOnTheFly.h"

#include "../../common/Logger.h"
#include "../../common/ThreadAffinity.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <future>
#include <thread>
#include <vector>

namespace {
    // Robust loss scale (in sigma units) for the per-image scale fit: a few outlier reflections
    // (zingers, overlaps, a mis-predicted spot) must not drag a frame's G/B into a bad optimum -
    // that is the stochastic per-frame mis-scaling that elevates R-meas and collapses CC1/2 at low
    // symmetry. Cauchy down-weights residuals beyond ~this many sigma without a hard cut.
    constexpr double SCALE_ROBUST_K = 3.0;

    // Smallest per-image scale, relative to the run's median, that is still believable as a scale
    // rather than a failed fit. The same ratio guards the rotation path's per-frame scales.
    constexpr double MIN_CREDIBLE_SCALE_RATIO = 0.02;

    double SafeInv(double x, double fallback) {
        if (!std::isfinite(x) || x == 0.0)
            return fallback;
        return 1.0 / x;
    }

    // The scatter of a still about its scale model is not counting noise: the strong reflections of a frame
    // scatter by tens of percent (partiality, orientation, the crystal itself), far beyond their counting
    // sigma. Measured in counting sigmas alone, every strong reflection is an outlier to the robust fit and
    // the scale is decided by the weak ones. So the fit's variance carries a model error proportional to
    // the predicted intensity. Its size barely matters (0.1-1.0 all fit alike); its presence does.
    constexpr double SCALE_MODEL_ERROR = 0.3;

    // One reflection reduced to the 1-D scale fit: predicted intensity is G * coeff (coeff is constant
    // while B is fixed), measured is Iobs; sigma2 its measured variance, var_bkg the background part of it.
    struct ScaleObs {
        double coeff;
        double Iobs;
        double sigma2;
        double var_bkg;
    };

    // The variance of an observation at the model m = G * coeff: background, the counting noise of m and
    // the model error.
    double ModelVariance(const ScaleObs &o, double G) {
        const double m = G * o.coeff;
        return o.var_bkg + std::max(0.0, m) + SCALE_MODEL_ERROR * SCALE_MODEL_ERROR * m * m;
    }

    // Robust per-image scale: minimise sum_i Cauchy_k( (G*coeff_i - Iobs_i) / sqrt(var_i(G)) ) over G >= 0.
    // The model is linear in G, so this M-estimate is a few reweighted-least-squares steps (each a
    // closed-form weighted ratio), the variances re-evaluated at each step's G. Seeded from the plain
    // least-squares solution weighted by the measured variances; Cauchy weight is 1/(1 + (res/k)^2).
    double SolveScaleIRLS(const std::vector<ScaleObs> &obs, double robust_k) {
        double num = 0.0, den = 0.0;
        for (const auto &o: obs) {
            num += o.coeff * o.Iobs / o.sigma2;
            den += o.coeff * o.coeff / o.sigma2;
        }
        if (!(den > 0.0) || !std::isfinite(num / den))
            return 1.0;
        double G = std::max(0.0, num / den);

        const double k2 = robust_k * robust_k;
        for (int iter = 0; iter < 30; ++iter) {
            num = den = 0.0;
            for (const auto &o: obs) {
                const double var = ModelVariance(o, G);
                const double res = G * o.coeff - o.Iobs;
                const double w = 1.0 / (var + res * res / k2);   // Cauchy weight / var
                num += w * o.coeff * o.Iobs;
                den += w * o.coeff * o.coeff;
            }
            if (!(den > 0.0) || !std::isfinite(num / den))
                break;
            const double G_prev = G;
            G = std::max(0.0, num / den);
            if (std::abs(G - G_prev) <= 1e-7 * std::max(G, 1.0))
                break;
        }
        return G;
    }

}

ScaleOnTheFly::ScaleOnTheFly(const DiffractionExperiment &x, const std::vector<MergedReflection> &ref)
    : s(x.GetScalingSettings()),
      hkl_key_generator(s.GetMergeFriedel(), x.GetSpaceGroupOrP1()),
      references(ref, hkl_key_generator) {}

ScaleOnTheFly::ScaleOnTheFly(const DiffractionExperiment &x, const std::vector<MergedReflection> &ref,
                             const StillsObservationStore &store)
    : s(x.GetScalingSettings()),
      hkl_key_generator(s.GetMergeFriedel(), x.GetSpaceGroupOrP1()),
      references(ref, hkl_key_generator, store) {}

bool ScaleOnTheFly::Accept(const StillReflection &r) const {
    if (r.on_ice_ring)   // ice-contaminated intensity would drag the per-image scale; keep it out of the fit
        return false;

    return AcceptReflection(r, s.GetHighResolutionLimit_A(), s.GetLowResolutionLimit_A());
}

void ScaleOnTheFly::Scale(IntegrationOutcome &integration_outcome) const {
    std::vector<double> reference;
    references.ForImage(0, integration_outcome.stills, reference);   // by key: the image's index is not read
    Scale(integration_outcome, reference);
}

void ScaleOnTheFly::Scale(IntegrationOutcome &integration_outcome, std::span<const double> reference) const {
    if (integration_outcome.stills.empty())
        return;

    ScaleOnTheFlyResult result{ .G = 1.0 };

    auto clear_scale = [&]() {
        integration_outcome.image_scale_cc.reset();
        integration_outcome.image_scale_cc_n.reset();
        integration_outcome.image_scale_g.reset();
    };

    // The fixed-partiality model G * coeff is linear in G, so the robust per-image scale is a 1-D
    // M-estimate solved directly (IRLS) rather than a Ceres problem per image.
    {
        std::vector<ScaleObs> obs;
        obs.reserve(integration_outcome.stills.size());
        for (size_t j = 0; j < integration_outcome.stills.size(); ++j) {
            const StillReflection &r = integration_outcome.stills[j];
            if (!Accept(r))
                continue;
            if (std::isnan(reference[j]))
                continue;
            const double coeff = r.partiality * SafeInv(r.corr, 1.0) * reference[j];
            const double sigma2 = static_cast<double>(r.sigma) * r.sigma;
            if (!(sigma2 > 0.0) || !std::isfinite(sigma2))
                continue;
            const double var_bkg = std::isfinite(r.var_bkg) && r.var_bkg > 0.0f ? r.var_bkg : sigma2;
            obs.push_back({coeff, static_cast<double>(r.I), sigma2, var_bkg});
        }

        // Too few reflections to put the image on the merge's scale: it is left out of the merge (a
        // non-finite correction is what the merge skips on) rather than merged at the scale of 1 its
        // prediction carries, which is no scale at all.
        if (obs.size() < MIN_REFLECTIONS) {
            clear_scale();
            for (auto &r: integration_outcome.stills)
                r.image_scale_corr = NAN;
            return;
        }

        result.G = SolveScaleIRLS(obs, SCALE_ROBUST_K);
    }

    for (auto &r: integration_outcome.stills) {
        const double denom = r.partiality * result.G;
        r.image_scale_corr = (std::isfinite(r.corr) && std::isfinite(denom) && denom > 0.0)
                                 ? static_cast<float>(r.corr / denom)
                                 : NAN;
    }

    const auto [cc, cc_n] = ImageReferenceCC(integration_outcome.stills, reference, s.GetHighResolutionLimit_A(),
                                            s.GetLowResolutionLimit_A(), s.GetMinPartiality());
    result.cc = cc;
    result.cc_n = cc_n;

    integration_outcome.image_scale_cc = cc;
    integration_outcome.image_scale_cc_n = cc_n;
    integration_outcome.image_scale_g = result.G;
    integration_outcome.image_scale_wedge_deg.reset();
}

// A per-image scale that has collapsed toward zero multiplies that image's intensities by 1/G - and its
// sigmas by the same factor, so nothing downstream can recognise it: the merge's n-sigma outlier test
// scales with the very number that is wrong. The rotation path already refuses a per-frame scale this
// far below its neighbours; the stills path had no such guard.
//
// Such an image is DROPPED from the merge, not merged unscaled. Substituting G = 1 looks conservative
// but is the more damaging of the two errors: if the collapsed value was a failed fit, the image goes in
// mis-scaled by an unknown factor, and if it was a real scale (per-crystal scales on serial stills
// genuinely span orders of magnitude, unlike frames of one rotation sweep) then G = 1 divides both its
// intensities AND its sigmas by 1/G, so it enters at 1/G^2 times the weight it deserves - the merge
// cannot down-weight it, because the number that is wrong is the same number the weight is built from.
// An image whose scale is not believable has no usable scale, so it contributes nothing instead.
void ScaleOnTheFly::RejectCollapsedScales(std::vector<IntegrationOutcome> &integration) {
    std::vector<double> fitted;
    fitted.reserve(integration.size());
    for (const auto &i: integration)
        if (i.image_scale_g && std::isfinite(*i.image_scale_g) && *i.image_scale_g > 0.0)
            fitted.push_back(*i.image_scale_g);
    if (fitted.size() < 2)
        return;

    const size_t mid = fitted.size() / 2;
    std::nth_element(fitted.begin(), fitted.begin() + mid, fitted.end());
    const double g_floor = fitted[mid] * MIN_CREDIBLE_SCALE_RATIO;

    int64_t n_rejected = 0;
    for (auto &i: integration) {
        if (!i.image_scale_g || !std::isfinite(*i.image_scale_g) || *i.image_scale_g >= g_floor)
            continue;
        // A non-finite correction is what every merge path already skips on (Merge.cpp), so this drops
        // the image consistently from the merged intensities, the error model and the statistics.
        for (auto &r: i.stills)
            r.image_scale_corr = NAN;
        i.image_scale_cc.reset();
        i.image_scale_cc_n.reset();
        i.image_scale_g.reset();
        ++n_rejected;
    }
    if (n_rejected > 0)
        Logger("ScaleOnTheFly").Warning(
            "Dropped {} image(s) from the merge: their per-image scale collapsed more than {:.0f}x below "
            "the run median, so it is not a scale the intensities can be put on",
            n_rejected, 1.0 / MIN_CREDIBLE_SCALE_RATIO);
}

void ScaleOnTheFly::Scale(std::vector<IntegrationOutcome> &integration, size_t nthreads) const {
    if (nthreads == 0)
        nthreads = AvailableCpus();

    if (nthreads <= 1) {
        std::vector<double> reference;
        for (size_t i = 0; i < integration.size(); ++i) {
            references.ForImage(i, integration[i].stills, reference);
            Scale(integration[i], reference);
        }
    } else {
        auto local_nthreads = std::min(nthreads, integration.size());
        std::vector<std::future<void>> futures;
        futures.reserve(local_nthreads);
        std::atomic<size_t> curr_image = 0;

        for (size_t t = 0; t < local_nthreads; ++t)
            futures.emplace_back(std::async(std::launch::async, [&] {
                std::vector<double> reference;
                size_t i = curr_image.fetch_add(1);
                while (i < integration.size()) {
                    references.ForImage(i, integration[i].stills, reference);
                    Scale(integration[i], reference);
                    i = curr_image.fetch_add(1);
                }
            }));

        for (auto &f: futures)
            f.get();
    }

    RejectCollapsedScales(integration);
}
