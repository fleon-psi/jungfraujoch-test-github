// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RugnuxJointSweeps.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <future>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <thread>
#include <unordered_map>

#include "../common/CrystalLattice.h"
#include "../common/HostMemory.h"
#include "../common/Logger.h"
#include <spdlog/fmt/fmt.h>

#include "../image_analysis/scale_merge/HKLKey.h"
#include "../image_analysis/scale_merge/CrystalSetting.h"
#include "../image_analysis/scale_merge/ReindexAmbiguity.h"
#include "../image_analysis/scale_merge/RotationScaleMerge.h"
#include "../image_analysis/structure_refinement/PortableRandom.h"
#include "../gemmi_gph/gemmi/mtz.hpp"

SweepIsomorphism MeasureSweepIsomorphism(const std::vector<ScaledFull> &a, const gemmi::Op &cob_a,
                                         const std::vector<ScaledFull> &b, const gemmi::Op &cob_b,
                                         const gemmi::SpaceGroup &space_group) {
    const HKLKeyGenerator key(/*merge_friedel=*/true, space_group);
    // Per unique reflection of one sweep: the weighted sums of each half and of both (halves alternate
    // over the fulls in their stored order, which is deterministic).
    struct Sums { double w[2] = {0, 0}, wi[2] = {0, 0}; float d = 0; };
    const auto merge = [&](const std::vector<ScaledFull> &fulls, const gemmi::Op &cob) {
        const gemmi::Op hkl_op = HklOperator(cob);
        std::unordered_map<uint64_t, Sums> out;
        size_t i = 0;
        for (const ScaledFull &f : fulls) {
            if (!std::isfinite(f.I) || !(f.sigma > 0.0f))
                continue;
            const auto hkl = hkl_op.apply_to_hkl({{f.h, f.k, f.l}});
            Sums &s = out[key(hkl[0], hkl[1], hkl[2]).pack()];
            const double w = 1.0 / (static_cast<double>(f.sigma) * f.sigma);
            s.w[i % 2] += w;
            s.wi[i % 2] += w * f.I;
            s.d = f.d;
            ++i;
        }
        return out;
    };
    const auto ma = merge(a, cob_a);
    const auto mb = merge(b, cob_b);
    struct Row { double fa, a1, a2, fb, b1, b2; bool ha, hb; float d; uint64_t key; };
    std::vector<Row> rows;
    for (const auto &[k, sa] : ma) {
        const auto it = mb.find(k);
        if (it == mb.end())
            continue;
        const Sums &sb = it->second;
        const auto full = [](const Sums &s) { return (s.wi[0] + s.wi[1]) / (s.w[0] + s.w[1]); };
        const auto half = [](const Sums &s, int h) { return s.w[h] > 0 ? s.wi[h] / s.w[h] : 0.0; };
        rows.push_back({full(sa), half(sa, 0), half(sa, 1), full(sb), half(sb, 0), half(sb, 1),
                        sa.w[0] > 0 && sa.w[1] > 0, sb.w[0] > 0 && sb.w[1] > 0, sa.d, k});
    }
    SweepIsomorphism out;
    out.n = static_cast<int64_t>(rows.size());
    constexpr size_t MIN_ROWS = 200;   // 100 in the half the ratio is measured on
    if (rows.size() < MIN_ROWS)
        return out;
    // The coarser half of the common range, in a fixed order (the map's order is not).
    std::sort(rows.begin(), rows.end(), [](const Row &x, const Row &y) {
        return x.d != y.d ? x.d > y.d : x.key < y.key;   // ties by index, not by the map's hash order
    });
    rows.resize(rows.size() / 2);
    out.n = static_cast<int64_t>(rows.size());

    const auto ratio = [&](const std::vector<size_t> &idx) {
        const auto cc = [&](auto x, auto y, auto use) {
            double sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
            double n = 0;
            for (const size_t i : idx) {
                if (!use(rows[i])) continue;
                const double u = x(rows[i]), v = y(rows[i]);
                sx += u; sy += v; sxx += u * u; syy += v * v; sxy += u * v; n += 1;
            }
            const double vx = n * sxx - sx * sx, vy = n * syy - sy * sy;
            return (vx > 0 && vy > 0) ? (n * sxy - sx * sy) / std::sqrt(vx * vy) : NAN;
        };
        const auto all = [](const Row &) { return true; };
        const double cc_ab = cc([](const Row &r) { return r.fa; }, [](const Row &r) { return r.fb; }, all);
        const double cc_a = cc([](const Row &r) { return r.a1; }, [](const Row &r) { return r.a2; },
                               [](const Row &r) { return r.ha; });
        const double cc_b = cc([](const Row &r) { return r.b1; }, [](const Row &r) { return r.b2; },
                               [](const Row &r) { return r.hb; });
        const auto star = [](double c) { return c > 0 ? std::sqrt(2.0 * c / (1.0 + c)) : NAN; };
        return cc_ab / (star(cc_a) * star(cc_b));
    };
    std::vector<size_t> idx(rows.size());
    std::iota(idx.begin(), idx.end(), 0);
    out.ratio = ratio(idx);
    constexpr int BOOTSTRAP = 200;
    std::mt19937 rng(12345);
    const auto n = static_cast<uint32_t>(rows.size());
    double s = 0, ss = 0;
    int m = 0;
    for (int t = 0; t < BOOTSTRAP; ++t) {
        for (size_t &i : idx)
            i = PortableIndex(rng, n);
        const double r = ratio(idx);
        if (!std::isfinite(r)) continue;
        s += r; ss += r * r; ++m;
    }
    if (m > 1)
        out.se = std::sqrt(std::max(0.0, (ss - s * s / m) / (m - 1)));
    return out;
}

// The merge with and without a data set, after the delta-CC1/2 of Assmann, Brehm & Diederichs (2016)
// J. Appl. Cryst. 49, 1021-1028
std::vector<HeldOutGain> MeasureHeldOutGains(const std::vector<const std::vector<ScaledFull> *> &base,
                                              const std::vector<gemmi::Op> &base_cob,
                                              const std::vector<const std::vector<ScaledFull> *> &ds,
                                              const std::vector<gemmi::Op> &cob_ds,
                                              const gemmi::SpaceGroup &space_group) {
    const HKLKeyGenerator key(/*merge_friedel=*/true, space_group);
    struct Obs { float I, sigma, d; };
    const auto group = [&](const std::vector<ScaledFull> &fulls, const gemmi::Op &cob) {
        const gemmi::Op hkl_op = HklOperator(cob);
        std::map<uint64_t, std::vector<Obs>> out;
        for (const ScaledFull &f : fulls) {
            if (!std::isfinite(f.I) || !(f.sigma > 0.0f) || !(f.d > 0.0f))
                continue;
            const auto hkl = hkl_op.apply_to_hkl({{f.h, f.k, f.l}});
            out[key(hkl[0], hkl[1], hkl[2]).pack()].push_back({f.I, f.sigma, f.d});
        }
        return out;
    };
    const auto mean = [](const std::vector<Obs> &obs) {
        double w = 0, wi = 0;
        for (const Obs &o : obs) {
            w += 1.0 / (static_cast<double>(o.sigma) * o.sigma);
            wi += o.I / (static_cast<double>(o.sigma) * o.sigma);
        }
        return wi / w;
    };
    // Onto the reference's scale: ln(sum I_ref / sum I) per shell of equal count, interpolated linearly in
    // 1/d^2 between the shells and held flat past the outer two, applied to every observation. Not a
    // straight line through them (a scale and a B factor): a sweep's own scaling can leave a shape that line
    // cannot follow, and the residual below then charges the shape to the sweep's intensities - measured, a
    // sweep of the crystal 15 % high against the line at low resolution and 10 % at high read as raising the
    // held-out residual by 1.6 % +- 0.1 %, and by 0.45 % +- 0.06 % on its shells' own scales. A scale per
    // shell takes out no difference between reflections of one shell, which is what another crystal's
    // intensities have.
    const auto put_on_scale = [&](std::map<uint64_t, std::vector<Obs>> &m,
                                  const std::map<uint64_t, std::vector<Obs>> &ref) {
        std::vector<std::array<double, 3>> rows;   // 1/d^2, I_ref, I
        for (const auto &[k, obs] : m)
            if (const auto it = ref.find(k); it != ref.end())
                rows.push_back({1.0 / (obs[0].d * obs[0].d), mean(it->second), mean(obs)});
        // Up to ten shells of at least 20; with fewer than two, one overall scale.
        constexpr size_t MAX_SHELLS = 10, MIN_PER_SHELL = 20;
        const size_t SHELLS = std::min(MAX_SHELLS, rows.size() / MIN_PER_SHELL);
        if (SHELLS == 0)
            return;
        std::sort(rows.begin(), rows.end());
        std::vector<std::pair<double, double>> shells;   // mean 1/d^2, ln scale
        for (size_t s = 0; s < SHELLS; ++s) {
            double x = 0, a = 0, b = 0;
            const size_t lo = s * rows.size() / SHELLS, hi = (s + 1) * rows.size() / SHELLS;
            for (size_t i = lo; i < hi; ++i) {
                x += rows[i][0]; a += rows[i][1]; b += rows[i][2];
            }
            if (a > 0 && b > 0)
                shells.emplace_back(x / static_cast<double>(hi - lo), std::log(a / b));
        }
        if (shells.empty())
            return;
        const auto ln_scale = [&shells](double x) {
            if (x <= shells.front().first)
                return shells.front().second;
            if (x >= shells.back().first)
                return shells.back().second;
            const auto hi = std::upper_bound(shells.begin(), shells.end(), x,
                                             [](double v, const auto &s) { return v < s.first; });
            const auto lo = hi - 1;
            return lo->second + (hi->second - lo->second) * (x - lo->first) / (hi->first - lo->first);
        };
        for (auto &[k, obs] : m)
            for (Obs &o : obs) {
                const auto f = static_cast<float>(std::exp(ln_scale(1.0 / (o.d * o.d))));
                o.I *= f;
                o.sigma *= f;
            }
    };

    std::map<uint64_t, std::vector<Obs>> pool = group(*base[0], base_cob[0]);
    const auto reference = pool;
    for (size_t s = 1; s < base.size(); ++s) {
        auto m = group(*base[s], base_cob[s]);
        put_on_scale(m, reference);
        for (auto &[k, obs] : m)
            pool[k].insert(pool[k].end(), obs.begin(), obs.end());
    }
    // The merge of `base` is the same for every sweep measured against it, so it is made once.
    const auto measure = [&](const std::vector<ScaledFull> &d, const gemmi::Op &cob_d) {
        // On the scale of the merge it would join, which is what its intensities are compared with below:
        // the reference's alone leaves the joined sweeps' share of that merge's scale in the comparison.
        auto added = group(d, cob_d);
        put_on_scale(added, pool);

        // Per reflection both have, with observations of the merge in both halves: the weighted squared
        // residual of each half against the other half's mean, without and with the doubtful sweep's.
        struct Row { double without, with; };   // per held-out observation
        std::vector<Row> rows;
        for (const auto &[k, obs] : pool) {
            const auto it = added.find(k);
            if (it == added.end() || obs.size() < 2)
                continue;
            double wd = 0, wid = 0;
            for (const Obs &o : it->second) {
                wd += 1.0 / (static_cast<double>(o.sigma) * o.sigma);
                wid += o.I / (static_cast<double>(o.sigma) * o.sigma);
            }
            Row r{0, 0};
            double n_target = 0;
            for (int h = 0; h < 2; ++h) {
                double w = 0, wi = 0;   // the predicting half
                for (size_t i = 1 - h; i < obs.size(); i += 2) {
                    w += 1.0 / (static_cast<double>(obs[i].sigma) * obs[i].sigma);
                    wi += obs[i].I / (static_cast<double>(obs[i].sigma) * obs[i].sigma);
                }
                const double without = wi / w, with = (wi + wid) / (w + wd);
                for (size_t i = h; i < obs.size(); i += 2) {
                    const double wt = 1.0 / (static_cast<double>(obs[i].sigma) * obs[i].sigma);
                    r.without += wt * (obs[i].I - without) * (obs[i].I - without);
                    r.with += wt * (obs[i].I - with) * (obs[i].I - with);
                    n_target += 1;
                }
            }
            rows.push_back({r.without / n_target, r.with / n_target});
        }
        HeldOutGain out;
        out.base_unique = static_cast<int64_t>(pool.size());
        for (const auto &[k, obs] : added)
            if (!pool.contains(k))
                ++out.added;
        constexpr size_t MIN_ROWS = 50;
        if (rows.size() < MIN_ROWS)
            return out;
        // Medians, not sums: one reflection a twin overlap or an ice ring spoils would otherwise decide it.
        // The median change per reflection, relative to the median residual without the sweep.
        const auto change = [&](const std::vector<size_t> &idx) {
            std::vector<double> diff(idx.size()), without(idx.size());
            for (size_t j = 0; j < idx.size(); ++j) {
                diff[j] = rows[idx[j]].with - rows[idx[j]].without;
                without[j] = rows[idx[j]].without;
            }
            const auto median = [](std::vector<double> &v) {
                std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
                return v[v.size() / 2];
            };
            const double base = median(without);
            return base > 0 ? median(diff) / base : NAN;
        };
        std::vector<size_t> idx(rows.size());
        std::iota(idx.begin(), idx.end(), 0);
        out.change = change(idx);
        out.n = static_cast<int64_t>(rows.size());
        constexpr int BOOTSTRAP = 200;
        std::mt19937 rng(12345);
        const auto n = static_cast<uint32_t>(rows.size());
        double s = 0, ss = 0;
        int m = 0;
        for (int t = 0; t < BOOTSTRAP; ++t) {
            for (size_t &i : idx)
                i = PortableIndex(rng, n);
            const double c = change(idx);
            if (!std::isfinite(c)) continue;
            s += c; ss += c * c; ++m;
        }
        if (m > 1)
            out.se = std::sqrt(std::max(0.0, (ss - s * s / m) / (m - 1)));
        return out;
    };
    // ... and each sweep against it on its own, all of them at once.
    std::vector<std::future<HeldOutGain>> gains;
    for (size_t i = 0; i < ds.size(); ++i)
        gains.push_back(std::async(std::launch::async, [&measure, &ds, &cob_ds, i] { return measure(*ds[i], cob_ds[i]); }));
    std::vector<HeldOutGain> out;
    for (auto &g : gains)
        out.push_back(g.get());
    return out;
}

HeldOutGain MeasureHeldOutGain(const std::vector<const std::vector<ScaledFull> *> &base,
                               const std::vector<gemmi::Op> &base_cob,
                               const std::vector<ScaledFull> &d, const gemmi::Op &cob_d,
                               const gemmi::SpaceGroup &space_group) {
    return MeasureHeldOutGains(base, base_cob, {&d}, {cob_d}, space_group)[0];
}

namespace {
// The change of basis that moves a Miller index by `cob`'s operator and then by `law`, a twin law on the
// reference's axes.
gemmi::Op ThenLaw(const gemmi::Op &cob, const gemmi::Op &law) {
    return HklOperator(HklOperator(cob).combine(law));
}

// A sweep put on the axes of a reference merged in `reference_sg` (ChooseReferenceSetting). A small wedge's
// own run can end on the primitive cell of a centred lattice - its few frames do not show the centring - and
// no change of basis of determinant 1 carries that cell onto the centred one: such a sweep is first carried
// onto the centred cell's axes (GEMMI's centred_to_primitive, read forward, carries the primitive cell onto
// the centred one) and put on the reference's from there.
ReferenceSettingChoice ChooseSweepSetting(const JointMemberSweep &sweep, const std::vector<MergedReflection> &reference,
                                          const UnitCell &reference_cell, const gemmi::SpaceGroup &reference_sg) {
    const ReferenceSettingChoice choice = ChooseReferenceSetting(sweep.merged, sweep.cell, sweep.space_group,
                                                                 reference, reference_cell, reference_sg);
    const char centring = reference_sg.centring_type();
    if (std::isfinite(choice.cc) || centring == 'P' || sweep.space_group.centring_type() != 'P')
        return choice;
    const gemmi::Op from_primitive{gemmi::centred_to_primitive(centring), {0, 0, 0}, 'x'};
    gemmi::UnitCell primitive(reference_cell.a, reference_cell.b, reference_cell.c,
                              reference_cell.alpha, reference_cell.beta, reference_cell.gamma);
    primitive = primitive.changed_basis_forward(from_primitive.inverse(), false);
    const gemmi::UnitCell own(sweep.cell.a, sweep.cell.b, sweep.cell.c,
                              sweep.cell.alpha, sweep.cell.beta, sweep.cell.gamma);
    const std::vector<gemmi::Op> ops = CellMappingOperators(own, primitive);
    if (ops.empty())
        return choice;
    const gemmi::Op to_centred = from_primitive.combine(ops.front());
    // On the centred axes its twin laws are the reference group's: an operator of that group is one the
    // comparison against the reference folds anyway.
    ReferenceSettingChoice centred = ChooseReferenceSetting(ReindexReflections(sweep.merged, HklOperator(to_centred)),
                                                            CellInBasis(sweep.cell, to_centred), reference_sg,
                                                            reference, reference_cell, reference_sg);
    if (!std::isfinite(centred.cc))
        return choice;
    centred.cob = centred.cob.combine(to_centred);
    centred.identity_cc = choice.identity_cc;
    return centred;
}
}  // namespace

namespace {
// The merged intensities of the sweeps `placed` says are on the reference's axes, each put there by its
// change of basis and divided by its own mean, so that no sweep's scale weighs on the others', and
// averaged per reflection of the reference's group.
std::vector<MergedReflection> PooledReference(const std::vector<JointMemberSweep> &sweeps,
                                              const JointSweepRelation &relation,
                                              const std::function<bool(size_t)> &placed) {
    const gemmi::SpaceGroup &sg = RelationGroup(sweeps, relation);
    const HKLKeyGenerator key(/*merge_friedel=*/true, sg);
    std::unordered_map<uint64_t, std::pair<MergedReflection, int>> pool;
    for (size_t k = 0; k < sweeps.size(); ++k) {
        if (!placed(k))
            continue;
        const std::vector<MergedReflection> on_ref = ReindexReflections(sweeps[k].merged,
                                                                        HklOperator(relation.sweeps[k].cob));
        double sum = 0.0;
        int count = 0;
        for (const auto &r : on_ref)
            if (std::isfinite(r.I)) {
                sum += r.I;
                count++;
            }
        if (count == 0 || !(sum > 0.0))
            continue;
        const double mean = sum / count;
        for (const auto &r : on_ref) {
            if (!std::isfinite(r.I))
                continue;
            auto [it, fresh] = pool.try_emplace(key(r).pack(), r, 0);
            if (fresh)
                it->second.first.I = 0.0f;
            it->second.first.I += static_cast<float>(r.I / mean);
            it->second.second++;
        }
    }
    std::vector<MergedReflection> out;
    out.reserve(pool.size());
    for (auto &[k, v] : pool) {
        v.first.I /= static_cast<float>(v.second);
        out.push_back(v.first);
    }
    return out;
}
}

void ConsensusTwinLaws(const std::vector<JointMemberSweep> &sweeps, JointSweepRelation &relation) {
    const JointMemberSweep &ref = sweeps[relation.reference];
    const gemmi::SpaceGroup &group = RelationGroup(sweeps, relation);
    std::vector<gemmi::Op> laws{gemmi::Op::identity()};
    for (const gemmi::Op &law : ReindexAmbiguityOperators(ref.cell, group))
        laws.push_back(law);
    std::vector<size_t> members;   // the sweeps on the reference's axes, the reference first
    members.push_back(relation.reference);
    for (size_t k = 0; k < sweeps.size(); ++k)
        if (static_cast<int>(k) != relation.reference && relation.sweeps[k].decision.empty())
            members.push_back(k);
    if (laws.size() < 2 || members.size() < 3)
        return;   // no alternative, or only the reference and one sweep: the pair already decided it
    const size_t n = members.size(), m = laws.size();
    // Each member's merge under each law, on the reference's axes.
    std::vector<std::vector<std::vector<MergedReflection>>> on(n, std::vector<std::vector<MergedReflection>>(m));
    for (size_t i = 0; i < n; ++i)
        for (size_t t = 0; t < m; ++t)
            on[i][t] = ReindexReflections(sweeps[members[i]].merged,
                                          HklOperator(ThenLaw(relation.sweeps[members[i]].cob, laws[t])));
    // cc[i][j][t][u]: member i under law t against member j under law u (NaN counts as nothing).
    std::vector<double> cc(n * n * m * m, 0.0);
    const auto at = [&](size_t i, size_t j, size_t t, size_t u) -> double & { return cc[((i * n + j) * m + t) * m + u]; };
    for (size_t i = 0; i < n; ++i)
        for (size_t j = i + 1; j < n; ++j)
            for (size_t t = 0; t < m; ++t)
                for (size_t u = 0; u < m; ++u) {
                    const double c = ReferenceIntensityCC(on[i][t], on[j][u], group);
                    at(i, j, t, u) = at(j, i, u, t) = std::isfinite(c) ? c : 0.0;
                }
    const auto total = [&](const std::vector<size_t> &law) {
        double sum = 0;
        for (size_t i = 0; i < n; ++i)
            for (size_t j = i + 1; j < n; ++j)
                sum += at(i, j, law[i], law[j]);
        return sum;
    };
    // The reference keeps its own indexing. Every assignment of the others where there are few (exact),
    // else one sweep at a time to its best against all the others until none changes.
    std::vector<size_t> best(n, 0);
    size_t combinations = 1;
    for (size_t i = 1; i < n && combinations <= 4096; ++i)
        combinations *= m;
    if (combinations <= 4096) {
        std::vector<size_t> law(n, 0);
        double best_sum = total(law);
        for (size_t c = 1; c < combinations; ++c) {
            size_t r = c;
            for (size_t i = 1; i < n; ++i) {
                law[i] = r % m;
                r /= m;
            }
            const double sum = total(law);
            if (sum > best_sum) {
                best_sum = sum;
                best = law;
            }
        }
    } else {
        for (int round = 0; round < 20; ++round) {
            bool changed = false;
            for (size_t i = 1; i < n; ++i) {
                size_t pick = best[i];
                double pick_sum = -INFINITY;
                for (size_t t = 0; t < m; ++t) {
                    double sum = 0;
                    for (size_t j = 0; j < n; ++j)
                        if (j != i)
                            sum += at(i, j, t, best[j]);
                    if (sum > pick_sum) {
                        pick_sum = sum;
                        pick = t;
                    }
                }
                changed |= pick != best[i];
                best[i] = pick;
            }
            if (!changed)
                break;
        }
    }
    // A sweep the consensus would move to another law is measured under both against the merge of the other
    // sweeps under theirs (against the reference sweep alone a small wedge shares too few reflections to be
    // measured at all), and moves only where it correlates better there: the pairs that decided the move can be a
    // handful of reflections, the merge of the others is all of them.
    std::vector<gemmi::Op> cob_before(n);
    for (size_t i = 0; i < n; ++i)
        cob_before[i] = relation.sweeps[members[i]].cob;
    for (size_t i = 1; i < n; ++i)
        if (best[i] != 0)
            relation.sweeps[members[i]].cob = ThenLaw(cob_before[i], laws[best[i]]);
    for (size_t i = 1; i < n; ++i)
        if (best[i] != 0) {
            const std::vector<MergedReflection> others = PooledReference(sweeps, relation, [&](size_t k) {
                return k != members[i] && std::find(members.begin(), members.end(), k) != members.end();
            });
            JointSweepRelation::Sweep &s = relation.sweeps[members[i]];
            const double moved = ReferenceIntensityCC(on[i][best[i]], others, group);
            const double stayed = ReferenceIntensityCC(on[i][0], others, group);
            if (moved > stayed)
                s.cc = moved;
            else
                s.cob = cob_before[i];   // where it was placed, on the CC it was placed on
        }
}


const gemmi::SpaceGroup &RelationGroup(const std::vector<JointMemberSweep> &sweeps, const JointSweepRelation &relation) {
    return relation.group ? *relation.group : sweeps[relation.reference].space_group;
}

JointMergeOnReference JointMergeOnReferenceAxes(const std::vector<MergedReflection> &merged,
                                                const UnitCell &cell, const gemmi::SpaceGroup &space_group,
                                                const JointMemberSweep &reference) {
    std::vector<MergedReflection> sphere;
    const gemmi::GroupOps ops = space_group.operations();
    for (const auto &r : merged) {
        if (!std::isfinite(r.I))
            continue;
        for (const gemmi::Op &op : ops.sym_ops) {
            const gemmi::Op::Miller h = op.apply_to_hkl({{r.h, r.k, r.l}});
            MergedReflection e = r;
            e.h = h[0]; e.k = h[1]; e.l = h[2];
            sphere.push_back(e);
        }
    }
    // On the merge's reduced primitive cell first: a wedge merged alone is on a reduced primitive cell, and a
    // centred merge's conventional axes (C2, C222) are no axis permutation of that - the changes of basis the
    // reference can be put on a merge by (CellMappingOperators) would find none. `to_reduced` is the change of
    // basis from the merge's axes to the reduced ones: P (new axis i = sum_j P[i][j] old axis j) read off the two
    // lattices, and the index operator is its transpose (BasisMatrix).
    const CrystalLattice conventional(cell);
    const CrystalLattice reduced = conventional.ToPrimitive(space_group.centring_type()).NiggliReduce();
    const auto mat = [](const CrystalLattice &l) {
        const Coord v[3] = {l.Vec0(), l.Vec1(), l.Vec2()};
        return gemmi::Mat33(v[0].x, v[0].y, v[0].z, v[1].x, v[1].y, v[1].z, v[2].x, v[2].y, v[2].z);
    };
    const gemmi::Mat33 P = mat(reduced).multiply(mat(conventional).inverse());
    gemmi::Op hkl_to_reduced = gemmi::Op::identity();
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            hkl_to_reduced.rot[i][j] = static_cast<int>(std::lround(P.a[j][i] * gemmi::Op::DEN));
    const gemmi::Op to_reduced = hkl_to_reduced.inverse();   // HklOperator(to_reduced) is hkl_to_reduced
    const std::vector<MergedReflection> sphere_reduced = ReindexReflections(sphere, hkl_to_reduced);
    const UnitCell reduced_cell = reduced.GetUnitCell();
    // The reference sweep's merge is in the joint one, so it is put on the merge's reduced axes as any sweep is put
    // on a reference's, compared over the whole sphere; the merge then goes the other way.
    const gemmi::SpaceGroup &p1 = *gemmi::find_spacegroup_by_name("P 1");
    const ReferenceSettingChoice choice = ChooseReferenceSetting(reference.merged, reference.cell,
                                                                 reference.space_group, sphere_reduced, reduced_cell, p1);
    if (!std::isfinite(choice.cc))
        return {};
    const gemmi::Op to_reference = choice.cob.inverse().combine(to_reduced);
    return {ReindexReflections(sphere_reduced, HklOperator(choice.cob.inverse())),
            SpaceGroupInBasis(space_group, to_reference)};
}

JointSweepRelation RelateJointSweeps(const std::vector<JointMemberSweep> &sweeps,
                                     const std::vector<MergedReflection> *placed_merge,
                                     const gemmi::SpaceGroup *group) {
    JointSweepRelation out;
    if (group)
        out.group = *group;
    out.sweeps.resize(sweeps.size());
    if (sweeps.empty())
        return out;
    // No sweep merged: there is no reference (-1) and nothing to relate.
    if (std::all_of(sweeps.begin(), sweeps.end(), [](const JointMemberSweep &s) { return s.merged.empty(); })) {
        for (auto &s : out.sweeps) {
            s.decision = "no merge";
            s.why_left_out = "it merged nothing";
        }
        return out;
    }
    // Every sweep put on the axes of every other (ChooseReferenceSetting): on[k][j] puts sweep k on sweep j's.
    Logger logger("Rugnux");
    TimingMark axes_mark(logger, "joint sweeps: axes");
    const size_t n = sweeps.size();
    std::vector<std::vector<ReferenceSettingChoice>> on(n, std::vector<ReferenceSettingChoice>(n));
    std::vector<std::future<void>> rows;
    for (size_t k = 0; k < n; ++k)
        rows.push_back(std::async(std::launch::async, [&sweeps, &on, n, k] {
            for (size_t j = 0; j < n; ++j)
                if (j != k && !sweeps[k].merged.empty() && !sweeps[j].merged.empty())
                    on[k][j] = ChooseSweepSetting(sweeps[k], sweeps[j].merged, sweeps[j].cell, sweeps[j].space_group);
        }));
    for (auto &row : rows)
        row.get();

    // The reference (RelateJointSweeps in the header): of the sweeps with a resolved ISa, those that the most
    // others correlate with on their axes; of these the finest, within 1%, then the higher ISa. The others counted
    // are those whose own accuracy is measured, as the candidates are: a sweep with no resolved ISa correlates best
    // with a reference that stops as early as it does, since only their common low-resolution reflections are
    // compared, and counted it made a 3.2 A wedge the reference over a 2.1 A one (21 wedges: one such partner more),
    // against which no isomorphism ratio of the weak sweeps could be measured (+- 0.31 against +- 0.03).
    const auto accuracy_known = [&](size_t k) { return sweeps[k].isa > 0.0; };   // false on NaN
    const auto d_min = [&](size_t k) { return std::isfinite(sweeps[k].d_min) ? sweeps[k].d_min : INFINITY; };
    const auto isa = [&](size_t k) { return std::isfinite(sweeps[k].isa) ? sweeps[k].isa : 0.0; };
    const bool any_known = std::any_of(sweeps.begin(), sweeps.end(), [](const JointMemberSweep &s) {
        return !s.merged.empty() && s.isa > 0.0;
    });
    std::vector<int> partners(n, 0);
    for (size_t k = 0; k < n; ++k)
        for (size_t j = 0; j < n; ++j)
            if (ReferenceCCPlaces(on[k][j].cc) && accuracy_known(k) == any_known)
                partners[j]++;
    for (size_t k = 0; k < n; ++k)
        logger.Info("Sweep {}: {} of the other sweeps{} can be put on its axes", k + 1, partners[k],
                    any_known ? " with a resolved ISa" : "");
    std::vector<size_t> candidates;   // only a sweep that merged something can be the reference
    for (size_t k = 0; k < n; ++k)
        if (!sweeps[k].merged.empty() && accuracy_known(k) == any_known)
            candidates.push_back(k);
    const int most = partners[*std::max_element(candidates.begin(), candidates.end(),
                                                [&](size_t a, size_t b) { return partners[a] < partners[b]; })];
    std::erase_if(candidates, [&](size_t k) { return partners[k] < most; });
    double finest = INFINITY;
    for (const size_t k : candidates)
        finest = std::min(finest, d_min(k));
    const auto reaches_finest = [&](size_t k) { return d_min(k) <= 1.01 * finest; };
    const auto better = [&](size_t k, size_t than) {
        if (reaches_finest(k) != reaches_finest(than))
            return reaches_finest(k);
        if (!reaches_finest(k) && d_min(k) != d_min(than))
            return d_min(k) < d_min(than);
        return isa(k) > isa(than);
    };
    out.reference = static_cast<int>(candidates.front());
    for (const size_t k : candidates)
        if (better(k, out.reference))
            out.reference = static_cast<int>(k);
    // Where the reference is a piece of one continuous sweep cut into several (one series of frame files, each
    // piece starting where the one before ended), the pieces before it are the same crystal at a lower dose:
    // among the candidates, the earliest piece the reference is reached from is taken. Judged against a late
    // piece, the early ones differ by the damage between them; and the ISa that picked it is, between pieces of
    // one sweep, mostly the noise of a short sweep's error model.
    // The pieces are followed back through every piece that merged, however fine or well measured each one is on its
    // own, and the earliest candidate of the chain is taken: between pieces of one sweep a resolution 1% apart is
    // as much noise as the ISa (36 pieces of 10 degrees: the finest merged to 1.65-1.67 A on its own, piece by piece
    // at random).
    {
        std::vector<size_t> chain{static_cast<size_t>(out.reference)};
        for (bool moved = true; moved && !sweeps[chain.back()].series.empty();) {
            moved = false;
            const JointMemberSweep &r = sweeps[chain.back()];
            for (size_t k = 0; k < n; ++k)
                if (!sweeps[k].merged.empty() && sweeps[k].series == r.series && sweeps[k].series_first >= 0
                    && sweeps[k].series_first + sweeps[k].n_frames == r.series_first) {
                    chain.push_back(k);
                    moved = true;
                    break;
                }
        }
        for (const size_t k : chain)
            if (std::find(candidates.begin(), candidates.end(), k) != candidates.end())
                out.reference = static_cast<int>(k);
    }
    const JointMemberSweep &ref = sweeps[out.reference];
    const gemmi::SpaceGroup &rsg = RelationGroup(sweeps, out);
    out.sweeps[out.reference].included = true;
    out.sweeps[out.reference].cc = out.sweeps[out.reference].identity_cc = 1.0;
    out.sweeps[out.reference].decision = "reference";

    // First the axes: each sweep on the reference's, then the twin laws of the lattice settled over all
    // the pairs at once (ConsensusTwinLaws).
    for (size_t k = 0; k < n; ++k) {
        if (static_cast<int>(k) == out.reference)
            continue;
        JointSweepRelation::Sweep &s = out.sweeps[k];
        if (sweeps[k].merged.empty()) {
            s.decision = "no merge";
            s.why_left_out = "it merged nothing";
            continue;
        }
        // In a group given, compared again: on[] holds each pair in the sweeps' own groups.
        const ReferenceSettingChoice choice = group ? ChooseSweepSetting(sweeps[k], ref.merged, ref.cell, rsg)
                                                    : on[k][out.reference];
        s.cob = choice.cob;
        s.cc = choice.cc;
        s.identity_cc = choice.identity_cc;
        if (!std::isfinite(choice.cc)) {
            s.decision = "no axes";
            s.why_left_out = "it shares too few reflections with the reference sweep to be put on its axes";
        } else if (ref.twin_overlap_index > 0 && sweeps[k].twin_overlap_index == 0) {
            // The reference's integration left out the reflections the other twin domain overlaps; this
            // sweep's kept them, and there each holds both domains' intensity.
            s.decision = "twin overlap";
            s.why_left_out = "its integration kept the reflections the other twin domain overlaps, which the "
                             "reference sweep's left out";
        }
    }
    // A small wedge shares a few dozen reflections with any one other sweep, often too few to be put on
    // its axes; with the sweeps already placed it shares many. So a sweep that cannot be put on the
    // reference sweep's axes, or correlates with it on none, is asked again against the merge of the
    // reference and every sweep placed so far, until no more is placed.
    const auto placed = [&](size_t k) {
        return static_cast<int>(k) == out.reference
               || (out.sweeps[k].decision.empty() && ReferenceCCPlaces(out.sweeps[k].cc));
    };
    for (bool grew = true; grew;) {
        grew = false;
        std::vector<size_t> ask;
        for (size_t k = 0; k < n; ++k)
            if (!placed(k) && !sweeps[k].merged.empty()
                && (out.sweeps[k].decision.empty() || out.sweeps[k].decision == "no axes"))
                ask.push_back(k);
        if (ask.empty())
            break;
        const std::vector<MergedReflection> pool = PooledReference(sweeps, out, placed);
        for (const size_t k : ask) {
            const ReferenceSettingChoice choice = ChooseSweepSetting(sweeps[k], pool, ref.cell, rsg);
            if (!ReferenceCCPlaces(choice.cc))
                continue;
            JointSweepRelation::Sweep &s = out.sweeps[k];
            s.cob = choice.cob;
            s.cc = choice.cc;
            s.identity_cc = choice.identity_cc;
            s.decision.clear();
            s.why_left_out.clear();
            grew = true;
            logger.Info("Sweep {}: put on the reference's axes against the merge of the sweeps placed so far "
                        "(CC {:.3f})", k + 1, choice.cc);
        }
    }
    // Those still on no axes, against a joint merge of the placed sweeps where one was made (placed_merge).
    for (size_t k = 0; placed_merge && k < n; ++k) {
        if (placed(k) || sweeps[k].merged.empty()
            || !(out.sweeps[k].decision.empty() || out.sweeps[k].decision == "no axes"))
            continue;
        const ReferenceSettingChoice choice = ChooseSweepSetting(sweeps[k], *placed_merge, ref.cell, rsg);
        if (!ReferenceCCPlaces(choice.cc))
            continue;
        JointSweepRelation::Sweep &s = out.sweeps[k];
        s.cob = choice.cob;
        s.cc = choice.cc;
        s.identity_cc = choice.identity_cc;
        s.decision.clear();
        s.why_left_out.clear();
        logger.Info("Sweep {}: put on the reference's axes against the joint merge of the sweeps placed (CC {:.3f})",
                    k + 1, choice.cc);
    }
    axes_mark.Stop();
    TimingMark laws_mark(logger, "joint sweeps: twin laws");
    ConsensusTwinLaws(sweeps, out);
    laws_mark.Stop();

    TimingMark iso_mark(logger, "joint sweeps: isomorphism");
    // Each sweep's ratio is measured on its own, all of them at once.
    std::vector<std::future<SweepIsomorphism>> isomorphism(sweeps.size());
    for (size_t k = 0; k < sweeps.size(); ++k) {
        JointSweepRelation::Sweep &s = out.sweeps[k];
        if (static_cast<int>(k) == out.reference || !s.decision.empty())
            continue;
        if (!ReferenceCCPlaces(s.cc)) {
            s.decision = "no axes";
            s.why_left_out = fmt::format("its intensities correlate with the reference sweep's on no axes "
                                         "(best CC {:.3f})", s.cc);
            continue;
        }
        isomorphism[k] = std::async(std::launch::async, [&sweeps, &ref, &rsg, cob = s.cob, k] {
            return MeasureSweepIsomorphism(sweeps[k].fulls, cob, ref.fulls, gemmi::Op::identity(), rsg);
        });
    }
    std::vector<uint8_t> measured(sweeps.size(), 0);
    for (size_t k = 0; k < sweeps.size(); ++k)
        if (isomorphism[k].valid()) {
            measured[k] = 1;
            JointSweepRelation::Sweep &s = out.sweeps[k];
            const SweepIsomorphism iso = isomorphism[k].get();
            s.iso_ratio = iso.ratio;
            s.iso_se = iso.se;
            s.iso_n = iso.n;
        }
    // What one crystal's sweeps measure against the reference: the median ratio of the sweeps placed, and its
    // robust spread. A sweep's two halves share everything wrong with that sweep - its scales, partialities,
    // absorption - so its CC1/2 counts its own systematic error as signal, CC* comes out high, and two sweeps of
    // one crystal stand below 1, the further the weaker the sweeps (simulated wedges of one crystal, ISa about 4:
    // 0.73-1.34 against the reference, the two lowest 4-5 of their own standard errors below 1). The bootstrap
    // over reflections cannot see that error; the sweeps around the sweep can, as they carry it too. The median
    // is the reference's crystal where it has most partners, which is how the reference is chosen.
    std::vector<double> ratios;
    for (size_t k = 0; k < sweeps.size(); ++k)
        if (measured[k] && std::isfinite(out.sweeps[k].iso_ratio))
            ratios.push_back(out.sweeps[k].iso_ratio);
    double typical = 1.0, spread = 0.0;
    if (ratios.size() >= 3) {
        const auto median = [](std::vector<double> v) {
            std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
            return v[v.size() / 2];
        };
        typical = std::min(1.0, median(ratios));
        std::vector<double> dev;
        for (const double r : ratios)
            dev.push_back(std::fabs(r - typical));
        spread = 1.4826 * median(dev);   // the standard deviation a normal spread would have
    }
    std::vector<size_t> doubtful;
    for (size_t k = 0; k < sweeps.size(); ++k) {
        if (!measured[k])
            continue;
        JointSweepRelation::Sweep &s = out.sweeps[k];
        if (std::isfinite(s.iso_ratio) && std::isfinite(s.iso_se)) {
            // Decided on the ratio's size, the cosine of the angle between the two data sets: Diederichs
            // (2017) Acta Cryst. D73, 286-293
            if (s.iso_ratio - 2.0 * s.iso_se >= JOIN_RATIO) {
                s.included = true;
                s.decision = "isomorphous";
                continue;
            }
            // Below the bar and below the sweeps of the reference's crystal, by its own error and their spread.
            if (s.iso_ratio + 2.0 * s.iso_se < LEAVE_RATIO
                && s.iso_ratio + 2.0 * std::hypot(s.iso_se, spread) < typical) {
                s.decision = "not isomorphous";
                // Where fewer than three of the sweeps placed have a ratio, their median and spread are not
                // measured, and the 1 +- 0 of one crystal stands in for them: said as the assumption it is.
                const std::string peers = ratios.size() >= 3
                        ? fmt::format("the {:.3f} +- {:.3f} the {} sweeps placed reach", typical, spread, ratios.size())
                        : fmt::format("the 1 one crystal's sweeps are assumed to reach (only {} of the sweeps placed "
                                      "had a ratio, too few to measure what they reach)", ratios.size());
                s.why_left_out = fmt::format("its intensities are not the reference sweep's: the isomorphism "
                                             "ratio is {:.3f} +- {:.3f} on {} reflections, below {:.2f} and below "
                                             "{}", s.iso_ratio, s.iso_se, s.iso_n, LEAVE_RATIO, peers);
                continue;
            }
        }
        doubtful.push_back(k);
    }

    iso_mark.Stop();

    // The doubtful sweeps, each against the merge of every other sweep placed on the reference's axes - the clearly
    // joined ones and the other doubtful ones, not those whose isomorphism ratio refused them. Not against the
    // clearly joined ones alone: those are the sweeps most like the reference, and where the sweeps differ by dose
    // they are the reference's end of the dose series, against which every wedge from the other end raises the
    // residual (36 wedges of one crystal: the reference the 33rd, its clearly joined neighbours all late, and the
    // eight earliest, least-damaged wedges left out at +2 to +6%; with the 11th as reference all 36 joined).
    TimingMark held_out_mark(logger, "joint sweeps: held-out");
    // Each holds a merge of nearly every sweep: as many at a time as there are cores, and as the host's worker
    // pool holds them (HostMemory.h) - which decides when each runs, not what it measures.
    const size_t at_once = std::max(1u, std::thread::hardware_concurrency());
    std::vector<HeldOutGain> gains;
    for (size_t first = 0; first < doubtful.size(); first += at_once) {
        std::vector<std::future<HeldOutGain>> held_out;
        for (size_t i = first; i < std::min(doubtful.size(), first + at_once); ++i)
            held_out.push_back(std::async(std::launch::async, [&sweeps, &out, &ref, &rsg, &doubtful, i] {
                std::vector<const std::vector<ScaledFull> *> base{&ref.fulls};
                std::vector<gemmi::Op> base_cob{gemmi::Op::identity()};
                for (size_t k = 0; k < sweeps.size(); ++k) {
                    const JointSweepRelation::Sweep &s = out.sweeps[k];
                    const bool placed = s.included || std::find(doubtful.begin(), doubtful.end(), k) != doubtful.end();
                    if (placed && static_cast<int>(k) != out.reference && k != doubtful[i]) {
                        base.push_back(&sweeps[k].fulls);
                        base_cob.push_back(s.cob);
                    }
                }
                size_t n_fulls = ref.fulls.size() + sweeps[doubtful[i]].fulls.size();   // the reference twice
                for (const auto *fulls : base)
                    n_fulls += fulls->size();
                const HostWorkerPool::Reservation reserved(HostWorkerPool::Instance(),
                                                           HELD_OUT_BYTES_PER_FULL * n_fulls);
                return MeasureHeldOutGain(base, base_cob, sweeps[doubtful[i]].fulls, out.sweeps[doubtful[i]].cob,
                                          rsg);
            }));
        for (auto &g : held_out)
            gains.push_back(g.get());
    }
    // What one crystal's doubtful sweeps do to the merge: the median change and its robust spread. The merge's two
    // halves share every base sweep's own systematic error, so any sweep with an error of its own - every sweep of
    // the crystal - raises their residual somewhat (as the isomorphism ratio reads it below 1, above); a sweep is
    // left out only where it raises it more than the others do, by two of the combined error.
    std::vector<double> changes;
    for (const HeldOutGain &g : gains)
        if (std::isfinite(g.change))
            changes.push_back(g.change);
    double typical_change = 0.0, change_spread = 0.0;
    if (changes.size() >= 3) {
        const auto median = [](std::vector<double> v) {
            std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
            return v[v.size() / 2];
        };
        typical_change = std::max(0.0, median(changes));
        std::vector<double> dev;
        for (const double c : changes)
            dev.push_back(std::fabs(c - typical_change));
        change_spread = 1.4826 * median(dev);
    }
    for (size_t i = 0; i < doubtful.size(); ++i) {
        const size_t k = doubtful[i];
        JointSweepRelation::Sweep &s = out.sweeps[k];
        const HeldOutGain &g = gains[i];
        s.held_out_change = g.change;
        s.held_out_se = g.se;
        s.held_out_n = g.n;
        s.held_out_added = g.added;
        s.included = !(std::isfinite(g.change) && std::isfinite(g.se)
                       && g.change - 2.0 * g.se > MIN_HELD_OUT_DEGRADATION
                       && g.change - 2.0 * std::hypot(g.se, change_spread) > typical_change);
        s.decision = s.included ? "doubtful: kept" : "doubtful: left out";
        if (!s.included)
            s.why_left_out = fmt::format("its isomorphism ratio ({:.3f} +- {:.3f}) leaves it in doubt, and adding "
                                         "it raises the held-out residual of the merge ({:+.1f}% +- {:.1f}% on "
                                         "{} reflections, {} unique reflections added)", s.iso_ratio, s.iso_se,
                                         100.0 * g.change, 100.0 * g.se, g.n, g.added);
    }
    return out;
}

void KeepEverySweep(JointSweepRelation &relation) {
    for (JointSweepRelation::Sweep &s : relation.sweeps)
        if (s.decision == "not isomorphous" || s.decision == "doubtful: left out") {
            s.included = true;
            s.decision += " (kept: --sweeps all)";
            s.why_left_out.clear();
        }
}

double VolumeLength(const UnitCell &cell) {
    return std::cbrt(static_cast<double>(CrystalLattice(cell).CalcVolume()));
}

std::vector<std::vector<size_t>> DetectorSettings(const std::vector<JointMemberSweep> &sweeps) {
    const auto same = [](const JointMemberSweep &a, const JointMemberSweep &b) {
        return std::fabs(a.header_distance_mm - b.header_distance_mm) <= 1e-4 * a.header_distance_mm
               && std::fabs(a.header_beam_x_px - b.header_beam_x_px) <= 0.01
               && std::fabs(a.header_beam_y_px - b.header_beam_y_px) <= 0.01
               && std::fabs(a.header_wavelength_A - b.header_wavelength_A) <= 1e-5 * a.header_wavelength_A
               && std::fabs(a.header_rot1_rad - b.header_rot1_rad) <= 1e-4
               && std::fabs(a.header_rot2_rad - b.header_rot2_rad) <= 1e-4;
    };
    std::vector<std::vector<size_t>> settings;
    std::vector<bool> placed(sweeps.size(), false);
    for (size_t first = 0; first < sweeps.size(); ++first) {
        if (placed[first] || !std::isfinite(sweeps[first].header_distance_mm))
            continue;
        std::vector<size_t> setting;
        for (size_t k = first; k < sweeps.size(); ++k)
            if (!placed[k] && std::isfinite(sweeps[k].header_distance_mm) && same(sweeps[first], sweeps[k])) {
                placed[k] = true;
                setting.push_back(k);
            }
        settings.push_back(std::move(setting));
    }
    return settings;
}

double CellSpread(const std::vector<JointMemberSweep> &sweeps, const std::vector<size_t> &subset) {
    if (subset.empty())
        return NAN;
    const auto median = [](std::vector<double> v) {
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    };
    std::vector<double> length;
    for (const size_t k : subset)
        length.push_back(VolumeLength(sweeps[k].cell));
    const double centre = median(length);
    std::vector<double> deviation;
    for (const double l : length)
        if (std::pow(std::max(l / centre, centre / l), 3) < 1.5)
            deviation.push_back(std::fabs(l / centre - 1.0));
    return median(deviation);
}

double CellSpreadUncertainty(const std::vector<JointMemberSweep> &sweeps, const std::vector<size_t> &subset) {
    std::vector<double> u;
    for (const size_t k : subset)
        if (const auto &e = sweeps[k].cell_esd) {
            const UnitCell &c = sweeps[k].cell;
            u.push_back(std::sqrt(e->esd[0] * e->esd[0] / (c.a * c.a) + e->esd[1] * e->esd[1] / (c.b * c.b)
                                  + e->esd[2] * e->esd[2] / (c.c * c.c)) / 3.0);
        }
    if (u.empty())
        return 0.0;
    std::nth_element(u.begin(), u.begin() + u.size() / 2, u.end());
    return std::sqrt(2.0) * u[u.size() / 2];
}

int64_t MergedSignal(const JointMemberSweep &sweep) {
    // Counted on the P1 hemisphere, each merged reflection as many times as its symmetry mates there: two runs of one
    // sweep can merge in different groups (P321 and P6222), and a count in each group's asymmetric unit is no
    // comparison between them.
    const gemmi::GroupOps ops = sweep.space_group.operations();
    int64_t signal = 0;
    for (const MergedReflection &r : sweep.merged) {
        if (!(r.sigma > 0.0f))
            continue;
        const int sign = (r.I / r.sigma >= 2.0f) - (r.I / r.sigma <= -2.0f);
        if (sign == 0)
            continue;
        std::set<std::array<int, 3>> mates;
        for (const gemmi::Op &op : ops.sym_ops) {
            const auto m = op.apply_to_hkl({{r.h, r.k, r.l}});
            const std::array<int, 3> a{m[0], m[1], m[2]}, b{-m[0], -m[1], -m[2]};
            mates.insert(std::min(a, b));
        }
        signal += sign * static_cast<int64_t>(mates.size());
    }
    return signal;
}

std::vector<HeldOutGain> HeldOutAgainst(const std::vector<const JointMemberSweep *> &base,
                                        const std::vector<gemmi::Op> &base_cob, const JointMemberSweep &reference,
                                        const std::vector<const JointMemberSweep *> &ds) {
    std::vector<const std::vector<ScaledFull> *> fulls;
    for (const JointMemberSweep *m : base)
        fulls.push_back(&m->fulls);
    // Each on the reference's axes; one that cannot be put there is measured as having nothing in common.
    static const std::vector<ScaledFull> none;
    std::vector<const std::vector<ScaledFull> *> d_fulls;
    std::vector<gemmi::Op> d_cob;
    for (const JointMemberSweep *d : ds) {
        const ReferenceSettingChoice choice = ChooseSweepSetting(*d, reference.merged, reference.cell,
                                                                 reference.space_group);
        d_fulls.push_back(std::isfinite(choice.cc) ? &d->fulls : &none);
        d_cob.push_back(choice.cob);
    }
    return MeasureHeldOutGains(fulls, base_cob, d_fulls, d_cob, reference.space_group);
}

int SharedCellTarget(const std::vector<JointMemberSweep> &sweeps, const JointSweepRelation &relation) {
    int best = -1;
    for (size_t k = 0; k < sweeps.size(); ++k) {
        if (!relation.sweeps[k].included || !std::isfinite(sweeps[k].d_min))
            continue;
        if (best < 0 || sweeps[k].d_min < sweeps[best].d_min
            || (sweeps[k].d_min == sweeps[best].d_min && sweeps[k].isa > sweeps[best].isa))
            best = static_cast<int>(k);
    }
    return best;
}

size_t JointMergeHostBytes(const std::vector<JointMemberSweep> &sweeps) {
    const bool two_widths = std::any_of(sweeps.begin(), sweeps.end(),
                                        [](const JointMemberSweep &m) { return !m.rocking_width_fulls.empty(); });
    size_t held = 0, n_fulls = 0;
    for (const JointMemberSweep &m : sweeps) {
        held += (m.fulls.size() + m.rocking_width_fulls.size()) * sizeof(ScaledFull);
        n_fulls += std::max(m.fulls.size(), m.rocking_width_fulls.size());
    }
    return (two_widths ? held : 0)
           + n_fulls * (sizeof(Reflection) + RotationScaleMerge::HostBytesPerObservation(/*on_gpu=*/false));
}

size_t PredictedJointMergeHostBytes(const JointMemberSweep &sweep, double sweep_arc_deg, double total_arc_deg) {
    if (!(sweep_arc_deg > 0.0))
        return 0;
    // JointMergeHostBytes of the one sweep, without a copy of its fulls.
    const size_t n_fulls = std::max(sweep.fulls.size(), sweep.rocking_width_fulls.size());
    const size_t held = sweep.rocking_width_fulls.empty()
                        ? 0 : (sweep.fulls.size() + sweep.rocking_width_fulls.size()) * sizeof(ScaledFull);
    const size_t bytes = held + n_fulls * (sizeof(Reflection) + RotationScaleMerge::HostBytesPerObservation(false));
    return static_cast<size_t>(static_cast<double>(bytes) * total_arc_deg / sweep_arc_deg);
}

int SweepsSideBySide(size_t sweeps, unsigned cpus, const std::vector<CardUse> &cards) {
    size_t n = std::min<size_t>({sweeps, cpus / 8, MAX_SWEEPS_SIDE_BY_SIDE});
    size_t sweep_bytes = 0;   // on all the cards together
    for (const CardUse &card : cards)
        sweep_bytes += card.most > card.before ? card.most - card.before : 0;
    for (const CardUse &card : cards) {
        if (card.total == 0)
            continue;
        const size_t room = card.total / 5 * 4 > card.before ? card.total / 5 * 4 - card.before : 0;
        n = std::min(n, cards.size() * (room / std::max<size_t>(sweep_bytes, 1)));
    }
    return static_cast<int>(std::max<size_t>(n, 1));
}

JointMergeInput BuildJointMergeInput(const std::vector<JointMemberSweep> &sweeps,
                                     const JointSweepRelation &relation) {
    JointMergeInput out;
    const CrystalLattice lattice(sweeps[relation.reference].cell);
    const Coord astar = lattice.Astar(), bstar = lattice.Bstar(), cstar = lattice.Cstar();
    int32_t first = 0;
    for (size_t k = 0; k < sweeps.size(); ++k) {
        const auto &sweep = sweeps[k];
        const auto &rel = relation.sweeps[k];
        if (!rel.included || sweep.n_frames <= 0)
            continue;
        const gemmi::Op hkl_op = HklOperator(rel.cob);
        out.segments.push_back({first, static_cast<int32_t>(sweep.n_frames)});
        out.segment_sweep.push_back(static_cast<int>(k));
        out.outcomes.resize(first + sweep.n_frames);
        for (int64_t f = 0; f < sweep.n_frames; ++f)
            out.outcomes[first + f].latt = lattice;
        const auto usable = [](const ScaledFull &full) {
            return std::isfinite(full.I) && std::isfinite(full.var_bkg) && full.var_per_I > 0.0f && full.d > 0.0f;
        };
        const auto frame_of = [&](const ScaledFull &full) {
            return std::clamp<int64_t>(std::llround(full.image_number), 0, sweep.n_frames - 1);
        };
        // Each frame's reflections reserved at their count first: grown one by one, a large cell's
        // sweeps held up to twice their size in spare capacity.
        std::vector<size_t> count(sweep.n_frames, 0);
        for (const ScaledFull &full : sweep.fulls)
            if (usable(full))
                count[frame_of(full)]++;
        for (int64_t f = 0; f < sweep.n_frames; ++f)
            out.outcomes[first + f].reflections.reserve(count[f]);
        for (const ScaledFull &full : sweep.fulls) {
            if (!usable(full))
                continue;
            const auto frame = frame_of(full);
            const gemmi::Op::Miller hkl = hkl_op.apply_to_hkl({{full.h, full.k, full.l}});
            // A full as the merge takes a pre-combined observation, so that the combine rebuilds the variance
            // its own sweep's merge gave it: a count c of intensity I/c at correction c = var_per_I is a
            // variance c^2 var_bkg' + c I at I, which is the sweep's var_bkg + var_per_I I with
            // var_bkg' = var_bkg / c^2 (the capture term folded in at the full's own intensity).
            const float c = full.var_per_I;
            const float capture_var = std::isfinite(full.capture) ? full.capture * full.I * full.capture * full.I : 0.0f;
            Reflection r{};
            r.h = hkl[0]; r.k = hkl[1]; r.l = hkl[2];
            r.image_number = static_cast<float>(first + frame);
            r.d = full.d;
            r.I = full.I / c;
            r.var_bkg = (full.var_bkg + capture_var) / (c * c);
            r.sigma = std::sqrt(std::max(r.var_bkg + std::max(0.0f, r.I), 1e-12f));
            r.prescaling_corr = c;
            r.partiality = 1.0f;
            r.zeta = 1.0f;
            r.image_scale_corr = c;
            r.observed = true;
            // The diffracted beam in the crystal, on the reference's axes, as polar angles in the predicted
            // position (which a pre-combined full has no other use for): the joint absorption surface's
            // coordinate (RotationScaleMerge::RefineAbsorptionJoint).
            r.predicted_x = r.predicted_y = NAN;
            if (std::isfinite(full.s1_cell[0])) {
                std::array<double, 3> v{};
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                        v[i] += hkl_op.rot[j][i] * static_cast<double>(full.s1_cell[j]) / gemmi::Op::DEN;
                const Coord u = (astar * static_cast<float>(v[0]) + bstar * static_cast<float>(v[1])
                                 + cstar * static_cast<float>(v[2])).Normalize();
                r.predicted_x = std::acos(std::clamp(u.z, -1.0f, 1.0f));
                r.predicted_y = std::atan2(u.y, u.x);
            }
            out.outcomes[first + frame].reflections.push_back(r);
        }
        first += static_cast<int32_t>(sweep.n_frames);
    }
    return out;
}

std::vector<SweepIce> JointSegmentIce(const std::vector<JointMemberSweep> &sweeps, const JointMergeInput &input) {
    std::vector<SweepIce> out;
    for (const int k : input.segment_sweep)
        out.push_back(sweeps[k].ice);
    return out;
}

int64_t JointBatchBase(const JointMergeInput &input) {
    int64_t longest = 0;
    for (const auto &seg : input.segments)
        longest = std::max<int64_t>(longest, seg.n_frames);
    int64_t base = 1;
    while (base <= longest)
        base *= 10;
    return base;
}

MtzTable JointUnmergedMtzTable(const std::vector<ScaledFull> &fulls, const UnitCell &cell,
                               const gemmi::SpaceGroup &space_group, const std::vector<JointMemberSweep> &sweeps,
                               const JointMergeInput &input, float wavelength_A,
                               const std::vector<std::string> &history) {
    MtzTable mtz;
    mtz.space_group_name = space_group.xhm();
    mtz.unit_cell = cell;
    mtz.title = "Rugnux unmerged observations, scaled, joint merge of several sweeps";
    mtz.history = history;
    mtz.datasets = {{"HKL_base", "HKL_base", "HKL_base", 0.0f}, {"unmerged", "", "unmerged", wavelength_A}};
    for (const auto &[label, type] : std::vector<std::pair<const char *, char>>{
             {"H", 'H'}, {"K", 'H'}, {"L", 'H'}, {"M/ISYM", 'Y'}, {"BATCH", 'B'}, {"I", 'J'}, {"SIGI", 'Q'},
             {"FRACTIONCALC", 'R'}, {"ROT", 'R'}})
        mtz.columns.push_back({label, type, 0, {}});

    const int64_t base = JointBatchBase(input);
    // Per segment, a header for every frame: the sweep's own where its file has one, else its nearest one
    // turned by the frames between them (a sweep's file holds the frames its observations span, and a
    // batch with no header stops a reading program).
    std::vector<std::map<int32_t, MtzTable::Batch>> own(input.segments.size());
    for (size_t s = 0; s < input.segments.size(); ++s) {
        const auto &batches = sweeps[input.segment_sweep[s]].batches;
        if (batches.empty())
            continue;
        for (int32_t n = 1; n <= input.segments[s].n_frames; ++n) {
            const auto nearest = std::min_element(batches.begin(), batches.end(), [n](const auto &a, const auto &b) {
                return std::abs(a.number - n) < std::abs(b.number - n);
            });
            MtzTable::Batch copy = *nearest;
            if (copy.number != n && copy.floats.size() > 47) {
                const float shift = static_cast<float>(n - copy.number) * copy.floats[47];
                copy.floats[36] += shift;
                copy.floats[37] += shift;
            }
            own[s][n] = copy;
            copy.number = static_cast<int32_t>((s + 1) * base + n);
            mtz.batches.push_back(std::move(copy));
        }
    }

    const gemmi::GroupOps ops = space_group.operations();
    const auto centring_absent = [&](int h, int k, int l) {
        for (const auto &t : ops.cen_ops)
            if ((h * t[0] + k * t[1] + l * t[2]) % gemmi::Op::DEN != 0)
                return true;
        return false;
    };
    gemmi::UnmergedHklMover mover(&space_group);
    std::vector<std::array<float, 9>> rows;
    for (const ScaledFull &f : fulls) {
        if (centring_absent(f.h, f.k, f.l))
            continue;
        const auto frame = static_cast<int32_t>(std::lround(f.image_number));
        size_t s = 0;
        while (s + 1 < input.segments.size() && frame >= input.segments[s + 1].first_frame)
            ++s;
        const int32_t local = frame - input.segments[s].first_frame + 1;   // the sweep's own batch
        float rot = NAN;
        if (const auto it = own[s].find(local); it != own[s].end() && it->second.floats.size() > 47)
            rot = it->second.floats[36] + it->second.floats[47] / 2.0f;
        std::array<int, 3> hkl{f.h, f.k, f.l};
        const int isym = mover.move_to_asu(hkl);
        rows.push_back({static_cast<float>(hkl[0]), static_cast<float>(hkl[1]), static_cast<float>(hkl[2]),
                        static_cast<float>(isym), static_cast<float>((s + 1) * base + local), f.I, f.sigma, 1.0f,
                        rot});
    }
    std::vector<size_t> order(rows.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return std::lexicographical_compare(rows[a].begin(), rows[a].begin() + 5, rows[b].begin(), rows[b].begin() + 5);
    });
    for (size_t c = 0; c < mtz.columns.size(); ++c) {
        mtz.columns[c].values.resize(rows.size());
        for (size_t i = 0; i < order.size(); ++i)
            mtz.columns[c].values[i] = rows[order[i]][c];
    }
    mtz.sort_order = {1, 2, 3, 4, 5};
    return mtz;
}

namespace {
// Each frame's capped squared residuals summed, from a fit with the geometry frozen (refine_beam_distance off).
std::vector<double> FrameResiduals(const GeometryRefinerResult &r, const std::vector<GeomRefineFrame> &frames) {
    constexpr double CAP_PX = 2.0;   // so a spot predicted nowhere counts CAP_PX^2 = 4 (PooledSettingDistance)
    std::vector<double> out(frames.size(), 0.0);
    for (size_t i = 0; i < frames.size() && i < r.predicted_px.size(); ++i)
        for (size_t j = 0; j < frames[i].spots.size() && j < r.predicted_px[i].size(); ++j) {
            const auto &p = r.predicted_px[i][j];
            double d = CAP_PX;
            if (std::isfinite(p[0]) && std::isfinite(p[1]))
                d = std::min(CAP_PX, static_cast<double>(std::hypot(p[0] - frames[i].spots[j].x, p[1] - frames[i].spots[j].y)));
            out[i] += d * d;
        }
    return out;
}
}

SettingDistance PooledSettingDistance(const std::vector<JointMemberSweep> &sweeps, const std::vector<size_t> &setting,
                                     const UnitCell &cell, size_t nthreads, char centring) {
    SettingDistance out;
    if (setting.empty() || !sweeps[setting.front()].header_geometry)
        return out;
    const DiffractionGeometry files = *sweeps[setting.front()].header_geometry;
    // The fits start where the sweeps' own runs put the direct beam and the distance (their medians): their spots
    // were indexed there, and a file's centre can be off by more than the fit's box (a simulated set: 34 px). They
    // hold the tilt those runs refined (the median), which the spots of a few sweeps cannot pin down beside the
    // distance and the beam; held at the files' tilt instead, the distance took up the tilt the spots show (the same
    // sweep given twice: 0.15 mm short of its own run's). The direct beam, not the PONI: a run that refined a tilt
    // moved its PONI with it (the simulated set: 17 px further), so the PONI is placed where the held tilt puts that
    // direct beam.
    std::vector<double> bx, by, dist, rot1, rot2;
    for (const size_t k : setting) {
        if (std::isfinite(sweeps[k].beam_x_px) && std::isfinite(sweeps[k].beam_y_px) && std::isfinite(sweeps[k].distance_mm)) {
            bx.push_back(sweeps[k].beam_x_px);
            by.push_back(sweeps[k].beam_y_px);
            dist.push_back(sweeps[k].distance_mm);
        }
        if (std::isfinite(sweeps[k].rot1_rad) && std::isfinite(sweeps[k].rot2_rad)) {
            rot1.push_back(sweeps[k].rot1_rad);
            rot2.push_back(sweeps[k].rot2_rad);
        }
    }
    const auto median = [](std::vector<double> v) {
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    };
    DiffractionGeometry start = files;
    if (!rot1.empty())
        start.PoniRot1_rad(static_cast<float>(median(rot1))).PoniRot2_rad(static_cast<float>(median(rot2)));
    out.rot1_rad = start.GetPoniRot1_rad();
    out.rot2_rad = start.GetPoniRot2_rad();
    // The same start with the distance at the files', for the fit that holds it there - its direct beam where the
    // runs had it as well: on a detector swung to 45 deg, the PONI held while the distance moved 4% put the pattern
    // somewhere no spot indexed.
    DiffractionGeometry start_at_files = start;
    if (!dist.empty()) {
        start.DetectorDistance_mm(static_cast<float>(median(dist)));
        // The direct beam moves with the PONI one for one, so one step puts it where the sweeps' runs had it.
        const double want_x = median(bx), want_y = median(by);
        for (DiffractionGeometry *g : {&start, &start_at_files}) {
            g->BeamX_pxl(static_cast<float>(want_x)).BeamY_pxl(static_cast<float>(want_y));
            const auto [direct_x, direct_y] = g->GetDirectBeam_pxl();
            g->BeamX_pxl(static_cast<float>(2.0 * want_x - direct_x)).BeamY_pxl(static_cast<float>(2.0 * want_y - direct_y));
        }
    }
    // Every sweep's frames on `cell`'s axes, dealt into two halves sweep by sweep. A sweep that indexed the
    // primitive cell of a centred `cell` is put on the primitive cell's axes and from there on `cell`'s.
    // (GEMMI's centred_to_primitive, read as changed_basis_forward reads a change of basis, carries the primitive
    // cell onto the centred one.)
    const gemmi::UnitCell target(cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma);
    const gemmi::Op from_primitive{gemmi::centred_to_primitive(centring), {0, 0, 0}, 'x'};
    gemmi::UnitCell primitive = target;
    primitive = primitive.changed_basis_forward(from_primitive.inverse(), false);
    std::vector<GeomRefineFrame> half[2];
    std::vector<double> lengths[3];   // the sweeps' own cells on `cell`'s axes
    int dealt = 0;
    for (const size_t k : setting) {
        if (sweeps[k].geometry_frames.empty())
            continue;
        const UnitCell own = sweeps[k].geometry_frames.front().lattice.GetUnitCell();
        const gemmi::UnitCell own_cell(own.a, own.b, own.c, own.alpha, own.beta, own.gamma);
        std::optional<gemmi::Op> op;
        if (const std::vector<gemmi::Op> ops = CellMappingOperators(own_cell, target); !ops.empty())
            op = ops.front();
        else if (centring != 'P')
            if (const std::vector<gemmi::Op> ops = CellMappingOperators(own_cell, primitive); !ops.empty())
                op = from_primitive.combine(ops.front());
        if (!op)
            continue;
        const gemmi::Mat33 basis = BasisMatrix(*op);
        const gemmi::Op hkl = HklOperator(*op);
        const UnitCell mapped = sweeps[k].geometry_frames.front().lattice.Multiply(basis).GetUnitCell();
        lengths[0].push_back(mapped.a);
        lengths[1].push_back(mapped.b);
        lengths[2].push_back(mapped.c);
        for (const GeomRefineFrame &f : sweeps[k].geometry_frames) {
            GeomRefineFrame g = f;
            g.lattice = f.lattice.Multiply(basis);
            for (auto &sp : g.spots) {
                const auto h = hkl.apply_to_hkl({{sp.h, sp.k, sp.l}});
                sp.h = h[0]; sp.k = h[1]; sp.l = h[2];
            }
            half[dealt % 2].push_back(std::move(g));
        }
        ++dealt;
    }
    if (half[0].empty() || half[1].empty())
        return out;
    // ... and its cell where they measured it, at the distance they measured it at: on a detector swung to 45 deg,
    // started from the reference sweep's cell 1.2% shorter than their own, the fit indexed no spot at all.
    UnitCell start_cell = cell;
    start_cell.a = static_cast<float>(median(lengths[0]));
    start_cell.b = static_cast<float>(median(lengths[1]));
    start_cell.c = static_cast<float>(median(lengths[2]));

    GeometryRefinerSettings fit;
    fit.num_threads = static_cast<int>(nthreads);
    // The cell is no prior on the scale here: the reference's cell was measured at a distance the sweeps could not
    // tell from its scale - the very thing being fitted - and held to it, the fit takes over the reference's error
    // (simulated wedges whose own runs walked 1.2% long: 258 mm fitted for a true 250).
    fit.cell_length_sigma = 1.0;
    // One detector, one tilt, which the keystone of many frames can measure: a fit that frees it as well. Held at
    // the runs' (the upper of two sweeps' on a detector swung to 45 deg), the distance took up the difference and
    // came out 0.6 mm long; freed where it was not asked for (a setting of 18 wedges), it took up 0.3 deg the reruns
    // held, and their low-resolution R_meas doubled - so it is taken only on a gain of its own.
    GeometryRefinerSettings with_tilt = fit;
    with_tilt.refine_tilt = true;
    GeometryRefinerSettings beam_only = fit;
    beam_only.refine_distance = false;
    GeometryRefinerSettings held = beam_only;
    held.refine_beam = false;
    GeometryRefinerSettings frozen = fit;
    frozen.refine_beam_distance = false;
    // The fit on `on` from `from`, scored on `held_out` with its geometry and cell frozen.
    const auto held_out_residuals = [&](const GeometryRefinerSettings &s, const DiffractionGeometry &from,
                                        const std::vector<GeomRefineFrame> &on,
                                        const std::vector<GeomRefineFrame> &held_out) -> std::vector<double> {
        // A geometry the spots cannot be fitted at (too few left on the lattice) predicts none of them: every
        // held-out spot then counts at the cap.
        std::vector<double> none(held_out.size(), 0.0);
        for (size_t i = 0; i < held_out.size(); ++i)
            none[i] = 4.0 * static_cast<double>(held_out[i].spots.size());
        const GeometryRefinerResult r = RefineGlobalGeometry(from, start_cell, on, s);
        if (!r.ok)
            return none;
        DiffractionGeometry g = from;
        g.BeamX_pxl(r.beam_x_px).BeamY_pxl(r.beam_y_px).DetectorDistance_mm(r.distance_mm)
         .PoniRot1_rad(static_cast<float>(r.rot1_rad)).PoniRot2_rad(static_cast<float>(r.rot2_rad));
        const GeometryRefinerResult e = RefineGlobalGeometry(g, r.cell, held_out, frozen);
        return e.ok ? FrameResiduals(e, held_out) : none;
    };
    // The mean over the held-out frames of how much lower `better`'s residual is than `worse`'s, and its standard error.
    const auto mean_gain = [](const std::vector<double> &worse, const std::vector<double> &better) {
        std::vector<double> diff;
        for (size_t i = 0; i < worse.size() && i < better.size(); ++i)
            diff.push_back(worse[i] - better[i]);
        if (diff.size() < 2)
            return std::pair<double, double>{NAN, NAN};
        double mean = 0.0;
        for (const double d : diff)
            mean += d;
        mean /= static_cast<double>(diff.size());
        double var = 0.0;
        for (const double d : diff)
            var += (d - mean) * (d - mean);
        var /= static_cast<double>(diff.size() - 1);
        return std::pair<double, double>{mean, std::sqrt(var / static_cast<double>(diff.size()))};
    };
    // Four nested hypotheses, each fold fitted on one half and scored on the other: the files' geometry as it
    // stands, the beam centre (at the runs' tilt) fitted with the distance held at the files', the distance fitted
    // as well, and the tilt as well. Each is taken only on its own gain over the one before: a fitted beam is no
    // reason to move a distance the files have right (a set's centre a few pixels off, its distance right, adopted
    // both together).
    std::vector<double> at_files, at_beam, at_fitted, at_tilted;
    const auto append = [](std::vector<double> &to, const std::vector<double> &from) {
        to.insert(to.end(), from.begin(), from.end());
    };
    for (int fold = 0; fold < 2; ++fold) {
        append(at_files, held_out_residuals(held, files, half[fold], half[1 - fold]));
        append(at_beam, held_out_residuals(beam_only, start_at_files, half[fold], half[1 - fold]));
        append(at_fitted, held_out_residuals(fit, start, half[fold], half[1 - fold]));
        append(at_tilted, held_out_residuals(with_tilt, start, half[fold], half[1 - fold]));
    }
    std::tie(out.beam_gain, out.beam_gain_se) = mean_gain(at_files, at_beam);
    std::tie(out.gain, out.gain_se) = mean_gain(at_beam, at_fitted);
    std::tie(out.tilt_gain, out.tilt_gain_se) = mean_gain(at_fitted, at_tilted);
    out.frames = static_cast<int64_t>(at_files.size());

    // Each fit again on all the frames; one that fails there is not adopted.
    std::vector<GeomRefineFrame> all = half[0];
    all.insert(all.end(), half[1].begin(), half[1].end());
    // The fit is the setting's where the beam or the distance earned its place, and then with the distance fitted
    // beside the beam, not the files': the frames that show a centre need not show the distance (two sweeps reaching
    // 2.9 A: the free distance read -5.4 +- 1.2 against the beam alone), and held at a files' distance 4% short their
    // cells came out 3% short, where the fitted 107.3 mm agreed with the high-angle sweeps' 106.9 mm. Whether the
    // sweeps keep it is decided on their cells (rugnux_cli). The tilt is freed only on a gain of its own beyond that.
    out.adopted = out.beam_gain > 2.0 * out.beam_gain_se || out.gain > 2.0 * out.gain_se;
    out.tilt_adopted = out.adopted && out.tilt_gain > 2.0 * out.tilt_gain_se;
    if (const GeometryRefinerResult r = RefineGlobalGeometry(start, start_cell, all, out.tilt_adopted ? with_tilt : fit);
        r.ok) {
        out.distance_mm = r.distance_mm;
        out.beam_x_px = r.beam_x_px;
        out.beam_y_px = r.beam_y_px;
        out.fitted_rot1_rad = r.rot1_rad;
        out.fitted_rot2_rad = r.rot2_rad;
    } else
        out.adopted = out.tilt_adopted = false;
    return out;
}

std::pair<std::string, int64_t> SweepSeriesPlace(const std::string &first_frame_file) {
    std::error_code ec;
    const std::filesystem::path real = std::filesystem::canonical(first_frame_file, ec);
    const std::string path = ec ? first_frame_file : real.string();
    const size_t name = path.find_last_of('/') + 1;
    const size_t dot = path.find_last_of('.');
    const size_t stem_end = dot != std::string::npos && dot > name ? dot : path.size();
    const size_t end = path.find_last_of("0123456789", stem_end - 1);
    if (end == std::string::npos || end < name)
        return {"", -1};
    size_t begin = end;
    while (begin > name && std::isdigit(static_cast<unsigned char>(path[begin - 1])))
        --begin;
    return {path.substr(0, begin) + "#" + path.substr(end + 1), std::stoll(path.substr(begin, end - begin + 1))};
}
