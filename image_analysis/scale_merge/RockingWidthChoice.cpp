// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RockingWidthChoice.h"

#include <algorithm>
#include <array>
#include <iterator>
#include <cmath>
#include <random>
#include <tuple>
#include <unordered_map>

#include <spdlog/fmt/fmt.h>

#include "../../common/ParallelFor.h"
#include "HKLKey.h"
#include "../structure_refinement/PortableRandom.h"

namespace {
    constexpr int BOOTSTRAP = 200;             // paired bootstrap, Efron (1979) Ann. Statist. 7, 1-26
    constexpr int LOW_RES_FRACTION = 10;   // the lowest-resolution tenth: the first of ten equal shells

    // One reflection of both merges: for R_meas each merge's numerator sqrt(n/(n-1)) sum |I_i - <I>| and
    // denominator sum I_i, for CCanom each merge's anomalous difference on the two half-sets.
    struct Pair {
        double num[2] = {0.0, 0.0}, den[2] = {0.0, 0.0};
        float anom[2][2] = {{NAN, NAN}, {NAN, NAN}};
        float d = NAN;
        uint64_t key = 0;
    };

    // The statistics of both merges at once, over the reflections next() hands out, n of them.
    // R_meas weighs each reflection by its own intensity, so a merge that only reads some reflections higher -
    // a rocking width that grows with d lifts the low-resolution fulls by up to 2x and leaves their relative
    // spread where it was - would come out the better one by giving its best-measured reflections more of the
    // sum. Each reflection's spread is therefore read relative to its own intensity, and the two merges are
    // summed with ONE weight per reflection, the geometric mean of the two intensities: the comparison sees
    // only how far the fulls of a reflection stand from each other, never how high the merge put them.
    struct Rmeas {
    template <class Next>
    std::array<double, 2> operator()(const std::vector<Pair> &p, size_t n, Next next) const {
        double num[2] = {0.0, 0.0}, den[2] = {0.0, 0.0};
        for (size_t j = 0; j < n; ++j) {
            const Pair &q = p[next()];
            const double w = std::sqrt(q.den[0] * q.den[1]);
            for (int m = 0; m < 2; ++m) {
                num[m] += w * q.num[m] / q.den[m];
                den[m] += w;
            }
        }
        std::array<double, 2> out;
        for (int m = 0; m < 2; ++m)
            out[m] = den[m] > 0.0 ? num[m] / den[m] : NAN;
        return out;
    }
    };

    struct AnomCC {
    template <class Next>
    std::array<double, 2> operator()(const std::vector<Pair> &p, size_t n, Next next) const {
        double sx[2] = {}, sy[2] = {}, sxx[2] = {}, syy[2] = {}, sxy[2] = {};
        for (size_t j = 0; j < n; ++j) {
            const Pair &q = p[next()];
            for (int m = 0; m < 2; ++m) {
                const double x = q.anom[m][0], y = q.anom[m][1];
                sx[m] += x; sy[m] += y; sxx[m] += x * x; syy[m] += y * y; sxy[m] += x * y;
            }
        }
        std::array<double, 2> out;
        const double nn = static_cast<double>(n);
        for (int m = 0; m < 2; ++m) {
            const double vx = sxx[m] - sx[m] * sx[m] / nn, vy = syy[m] - sy[m] * sy[m] / nn;
            out[m] = vx > 0.0 && vy > 0.0 ? (sxy[m] - sx[m] * sy[m] / nn) / std::sqrt(vx * vy) : NAN;
        }
        return out;
    }
    };
    // The statistic on both merges, and the standard error of their difference over BOOTSTRAP resamples of
    // the reflections, the same resample for both. Resample k draws from its own generator, so the answer
    // does not depend on the thread count.
    template <class F>
    MergeAgreement Measure(const std::vector<Pair> &p, const std::vector<int> &idx, F stat, size_t nthreads) {
        MergeAgreement out;
        out.n = static_cast<int>(idx.size());
        if (idx.size() < 3)
            return out;
        size_t next = 0;
        const auto v = stat(p, idx.size(), [&] { return idx[next++]; });
        out.value[0] = v[0];
        out.value[1] = v[1];
        std::vector<double> va(BOOTSTRAP), vb(BOOTSTRAP), diff(BOOTSTRAP);
        ParallelFor(BOOTSTRAP, nthreads, [&](int k) {
            std::mt19937 rng(k + 1);
            const auto n = static_cast<uint32_t>(idx.size());
            const auto s = stat(p, idx.size(), [&] { return idx[PortableIndex(rng, n)]; });
            va[k] = s[0];
            vb[k] = s[1];
            diff[k] = vb[k] - va[k];
        });
        const auto sd = [](const std::vector<double> &v) {
            double sum = 0.0, sum2 = 0.0;
            for (const double d : v) { sum += d; sum2 += d * d; }
            const double n = static_cast<double>(v.size());
            return std::sqrt(std::max(0.0, sum2 / n - (sum / n) * (sum / n)));
        };
        out.se[0] = sd(va);
        out.se[1] = sd(vb);
        out.se_diff = sd(diff);
        return out;
    }

    // +1 where b is better by more than two standard errors, -1 where a is, 0 otherwise.
    int Verdict(const MergeAgreement &m, bool higher_is_better) {
        const double d = m.value[1] - m.value[0];
        if (!std::isfinite(d) || !(m.se_diff > 0.0) || std::fabs(d) <= 2.0 * m.se_diff)
            return 0;
        return (d > 0.0) == higher_is_better ? 1 : -1;
    }
}

MergeAgreementTerms MergeAgreementTermsOf(const std::vector<MergedReflection> &merged,
                                          const std::vector<ScaledFull> &fulls,
                                          const gemmi::SpaceGroup &group, size_t nthreads) {
    const HKLKeyGenerator keygen(/*merge_friedel=*/true, group);
    MergeAgreementTerms out;
    // Every reflection the merge holds, by its key.
    std::unordered_map<uint64_t, int> id;
    for (const auto &r : merged) {
        const uint64_t key = keygen(r.h, r.k, r.l).pack();
        const auto [it, added] = id.try_emplace(key, static_cast<int>(out.key.size()));
        if (added) {
            out.key.push_back(key);
            out.anom.emplace_back();
            out.d.push_back(NAN);
        }
        out.anom[it->second] = {r.anom_half[0], r.anom_half[1]};
        out.d[it->second] = r.d;
    }
    // R_meas of each reflection from its fulls: their mean, then the spread about it, each summed in the
    // order the fulls come in.
    const size_t n_refl = out.key.size();
    std::vector<int> of(fulls.size(), -1);
    ParallelChunks(static_cast<int>(fulls.size()), nthreads, [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            if (std::isfinite(fulls[i].I))
                if (const auto it = id.find(keygen(fulls[i].h, fulls[i].k, fulls[i].l).pack()); it != id.end())
                    of[i] = it->second;
    });
    std::vector<double> sum(n_refl, 0.0), mean(n_refl, 0.0), dev(n_refl, 0.0);
    std::vector<int> n(n_refl, 0);
    for (size_t i = 0; i < fulls.size(); ++i)
        if (of[i] >= 0) {
            sum[of[i]] += fulls[i].I;
            ++n[of[i]];
        }
    for (size_t j = 0; j < n_refl; ++j)
        mean[j] = sum[j] / static_cast<double>(n[j]);
    for (size_t i = 0; i < fulls.size(); ++i)
        if (of[i] >= 0)
            dev[of[i]] += std::fabs(fulls[i].I - mean[of[i]]);
    out.num.assign(n_refl, 0.0);
    out.den.assign(n_refl, 0.0);
    for (size_t j = 0; j < n_refl; ++j)
        if (n[j] >= 2) {
            out.num[j] = std::sqrt(n[j] / (n[j] - 1.0)) * dev[j];
            out.den[j] = sum[j];
        }
    return out;
}

namespace {
    auto ObservationId(const HeldOutObservation &o) { return std::make_tuple(o.frame, o.h, o.k, o.l); }

    // The ids of the observations outside the stretch that the merge kept.
    std::vector<std::tuple<int32_t, int32_t, int32_t, int32_t>> KeptHeldOut(const std::vector<HeldOutObservation> &obs) {
        std::vector<std::tuple<int32_t, int32_t, int32_t, int32_t>> ids;
        for (const auto &o : obs)
            if (o.held_out && !o.rejected)
                ids.push_back(ObservationId(o));
        std::sort(ids.begin(), ids.end());
        return ids;
    }

    // `obs` with only the observations used: outside the stretch those in `common`, inside it those the merge kept.
    MergeAgreementTerms HeldOutTermsOn(std::vector<HeldOutObservation> obs,
                                       const std::vector<std::tuple<int32_t, int32_t, int32_t, int32_t>> &common) {
        std::erase_if(obs, [&](const HeldOutObservation &o) {
            return o.held_out ? !std::binary_search(common.begin(), common.end(), ObservationId(o)) : o.rejected;
        });
        // Stable: a reflection's observations stay in the order they came in, which is the order its sums
        // below are added in - not one a standard library picks.
        std::stable_sort(obs.begin(), obs.end(), [](const HeldOutObservation &x, const HeldOutObservation &y) {
            return x.key < y.key;
        });
        MergeAgreementTerms out;
        for (size_t i = 0; i < obs.size();) {
            size_t j = i;
            double w = 0.0, wI = 0.0;
            int n_held_out = 0;
            for (; j < obs.size() && obs[j].key == obs[i].key; ++j) {
                const double wj = 1.0 / (static_cast<double>(obs[j].sigma) * obs[j].sigma);
                w += wj;
                wI += wj * obs[j].I;
                n_held_out += obs[j].held_out ? 1 : 0;
            }
            if (n_held_out >= 2) {
                double num = 0.0, den = 0.0;
                for (size_t k = i; k < j; ++k)
                    if (obs[k].held_out) {
                        const double wk = 1.0 / (static_cast<double>(obs[k].sigma) * obs[k].sigma);
                        num += std::fabs(obs[k].I - (wI - wk * obs[k].I) / (w - wk));
                        den += obs[k].I;
                    }
                out.key.push_back(obs[i].key);
                out.num.push_back(num);
                out.den.push_back(den);
                out.anom.push_back({NAN, NAN});
                out.d.push_back(obs[i].d);
            }
            i = j;
        }
        return out;
    }
}

std::pair<MergeAgreementTerms, MergeAgreementTerms> HeldOutAgreementTerms(std::vector<HeldOutObservation> a,
                                                                          std::vector<HeldOutObservation> b) {
    const auto kept_a = KeptHeldOut(a), kept_b = KeptHeldOut(b);
    std::vector<std::tuple<int32_t, int32_t, int32_t, int32_t>> common;
    std::set_intersection(kept_a.begin(), kept_a.end(), kept_b.begin(), kept_b.end(), std::back_inserter(common));
    return {HeldOutTermsOn(std::move(a), common), HeldOutTermsOn(std::move(b), common)};
}

MergeAgreementComparison CompareMergeAgreement(const std::vector<MergedReflection> &merged_a,
                                               const std::vector<ScaledFull> &fulls_a,
                                               const std::vector<MergedReflection> &merged_b,
                                               const std::vector<ScaledFull> &fulls_b,
                                               const gemmi::SpaceGroup &group, size_t nthreads) {
    return CompareMergeAgreement(MergeAgreementTermsOf(merged_a, fulls_a, group, nthreads),
                                 MergeAgreementTermsOf(merged_b, fulls_b, group, nthreads), nthreads);
}

MergeAgreementComparison CompareMergeAgreement(const MergeAgreementTerms &a, const MergeAgreementTerms &b,
                                               size_t nthreads) {
    // The reflections both merges hold.
    std::unordered_map<uint64_t, size_t> in_b;
    for (size_t j = 0; j < b.key.size(); ++j)
        in_b.emplace(b.key[j], j);
    MergeAgreementComparison out;
    std::vector<Pair> p;
    for (size_t ja = 0; ja < a.key.size(); ++ja)
        if (const auto it = in_b.find(a.key[ja]); it != in_b.end()) {
            const size_t jb = it->second;
            Pair q;
            q.num[0] = a.num[ja];
            q.den[0] = a.den[ja];
            q.anom[0][0] = a.anom[ja][0];
            q.anom[0][1] = a.anom[ja][1];
            q.num[1] = b.num[jb];
            q.den[1] = b.den[jb];
            q.anom[1][0] = b.anom[jb][0];
            q.anom[1][1] = b.anom[jb][1];
            q.d = a.d[ja];
            q.key = a.key[ja];
            p.push_back(q);
        }
    // In resolution order, low resolution first, so that the low-resolution tenth is a prefix.
    std::sort(p.begin(), p.end(), [](const Pair &x, const Pair &y) {
        return x.d != y.d ? x.d > y.d : x.key < y.key;
    });

    std::vector<int> rmeas, anom;
    for (int i = 0; i < static_cast<int>(p.size()); ++i) {
        if (p[i].den[0] > 0.0 && p[i].den[1] > 0.0) rmeas.push_back(i);
        bool an = true;
        for (const auto &h : p[i].anom)
            an &= std::isfinite(h[0]) && std::isfinite(h[1]);
        if (an) anom.push_back(i);
    }
    const std::vector<int> low(rmeas.begin(), rmeas.begin() + (rmeas.size() + LOW_RES_FRACTION - 1) / LOW_RES_FRACTION);

    out.anom_cc = Measure(p, anom, AnomCC{}, nthreads);
    out.r_meas_low = Measure(p, low, Rmeas{}, nthreads);
    out.r_meas = Measure(p, rmeas, Rmeas{}, nthreads);
    const auto describe = [](const char *name, const MergeAgreement &m) {
        return fmt::format("{} {:.4f} -> {:.4f} (se of the difference {:.4f}, {} refl.)", name, m.value[0], m.value[1],
                           m.se_diff, m.n);
    };
    // CCanom only where there is a signal: otherwise the two merges' CCanom are both noise about zero, and a
    // difference between them - CCanom is negative as often as positive there - says nothing.
    const bool anomalous = out.anom_cc.value[0] > 2.0 * out.anom_cc.se[0] || out.anom_cc.value[1] > 2.0 * out.anom_cc.se[1];
    // b is better where one number says so and none says the opposite, each two standard errors clear.
    std::string better, worse;
    for (const auto &[name, m, higher] : {std::make_tuple("CCanom", &out.anom_cc, true),
                                          std::make_tuple("low-resolution R_meas", &out.r_meas_low, false),
                                          std::make_tuple("R_meas", &out.r_meas, false)}) {
        if (m == &out.anom_cc && !anomalous)
            continue;
        const int v = Verdict(*m, higher);
        if (v > 0 && better.empty())
            better = describe(name, *m);
        if (v < 0 && worse.empty())
            worse = describe(name, *m);
    }
    out.prefer_b = !better.empty() && worse.empty();
    if (!worse.empty())
        out.reason = "worse on " + worse;
    else if (!better.empty())
        out.reason = "better on " + better;
    else
        out.reason = "no difference two standard errors clear: " + describe("CCanom", out.anom_cc) + ", "
                     + describe("low-resolution R_meas", out.r_meas_low) + ", " + describe("R_meas", out.r_meas);
    return out;
}

std::pair<MergeAgreementTerms, MergeAgreementTerms> StretchAgreementTerms(std::vector<HeldOutObservation> obs) {
    std::erase_if(obs, [](const HeldOutObservation &o) { return o.rejected; });
    std::stable_sort(obs.begin(), obs.end(), [](const HeldOutObservation &x, const HeldOutObservation &y) {
        return x.key < y.key;
    });   // stable, as in HeldOutTermsOn
    MergeAgreementTerms rest, stretch;
    for (size_t i = 0; i < obs.size();) {
        size_t j = i;
        double w = 0.0, wI = 0.0;
        int n_rest = 0, n_stretch = 0;
        for (; j < obs.size() && obs[j].key == obs[i].key; ++j)
            if (obs[j].held_out) {
                const double wj = 1.0 / (static_cast<double>(obs[j].sigma) * obs[j].sigma);
                w += wj;
                wI += wj * obs[j].I;
                ++n_rest;
            } else
                ++n_stretch;
        if (n_rest >= 2 && n_stretch >= 1) {
            double num_rest = 0.0, den_rest = 0.0, num_stretch = 0.0, den_stretch = 0.0;
            for (size_t k = i; k < j; ++k) {
                if (obs[k].held_out) {
                    const double wk = 1.0 / (static_cast<double>(obs[k].sigma) * obs[k].sigma);
                    num_rest += std::fabs(obs[k].I - (wI - wk * obs[k].I) / (w - wk));
                    den_rest += obs[k].I;
                } else {
                    num_stretch += std::fabs(obs[k].I - wI / w);
                    den_stretch += obs[k].I;
                }
            }
            for (auto [t, num, den] : {std::make_tuple(&rest, num_rest, den_rest),
                                       std::make_tuple(&stretch, num_stretch, den_stretch)}) {
                t->key.push_back(obs[i].key);
                t->num.push_back(num);
                t->den.push_back(den);
                t->anom.push_back({NAN, NAN});
                t->d.push_back(obs[i].d);
            }
        }
        i = j;
    }
    return {rest, stretch};
}
