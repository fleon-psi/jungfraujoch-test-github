// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RockingWidthFit.h"

#include <algorithm>
#include <array>
#include <cmath>

#include "../../common/JFJochMath.h"
#include "../../common/ParallelFor.h"

namespace {
    // The strongest rocking events carry the shape of the curve; this many of them fit two numbers to well
    // under a percent, and bound the work on a long sweep.
    constexpr size_t FIT_EVENTS = 20000;
    // At most this many partials are sorted into events: on a longer sweep every m-th raw hkl is taken.
    constexpr size_t MAX_PARTIALS = 1000000;

    struct Entry {
        uint64_t key;
        float image;
        int32_t frame;
        int32_t idx;
    };

    struct Partial {
        double I, w, dphi, zeta, d, mos, bw;
    };

    double Slice(double dphi, double half_wedge, double c1) {
        const double a = (dphi - half_wedge) * c1, b = (dphi + half_wedge) * c1;
        if (a > 0.0) return (std::erfc(a) - std::erfc(b)) / 2.0;
        if (b < 0.0) return (std::erfc(-b) - std::erfc(-a)) / 2.0;
        return (std::erf(b) - std::erf(a)) / 2.0;
    }

    // Sum over events of the weighted residual of I_j = F p_j with F at its least-squares value. In fixed
    // blocks of events (ParallelBlocks), so the sum has the same bits at any thread count.
    double Rss(const std::vector<Partial> &p, const std::vector<int32_t> &ev_start, double half_wedge,
               double kappa, double rho, size_t nthreads) {
        const int n_ev = static_cast<int>(ev_start.size()) - 1;
        std::vector<double> block(ReductionBlocks(n_ev, 256), 0.0);
        ParallelBlocks(n_ev, nthreads, [&](int b, int lo, int hi) {
            double rss = 0.0;
            for (int e = lo; e < hi; ++e) {
                double s_ii = 0.0, s_ip = 0.0, s_pp = 0.0;
                for (int32_t j = ev_start[e]; j < ev_start[e + 1]; ++j) {
                    const Partial &q = p[j];
                    const double km = kappa * q.mos, rd = rho * q.d;
                    const double sigma = std::sqrt(km * km + q.bw * q.bw + rd * rd);
                    const double pj = Slice(q.dphi, half_wedge, q.zeta / (std::sqrt(2.0) * sigma));
                    s_ii += q.w * q.I * q.I;
                    s_ip += q.w * q.I * pj;
                    s_pp += q.w * pj * pj;
                }
                rss += s_pp > 0.0 ? s_ii - s_ip * s_ip / s_pp : s_ii;
            }
            block[b] = rss;
        }, 256);
        double rss = 0.0;
        for (const double v : block) rss += v;
        return rss;
    }

    // Minimum of f on [lo, hi]: the best of a grid, refined by golden section between its neighbours.
    template <class F>
    double Minimise(F f, double lo, double hi) {
        constexpr int N = 12;
        int best = 0;
        double fbest = INFINITY;
        for (int i = 0; i <= N; ++i) {
            const double v = f(lo + (hi - lo) * i / N);
            if (v < fbest) { fbest = v; best = i; }
        }
        double a = lo + (hi - lo) * std::max(best - 1, 0) / N, b = lo + (hi - lo) * std::min(best + 1, N) / N;
        const double g = 0.618033988749895;
        double c = b - g * (b - a), d = a + g * (b - a), fc = f(c), fd = f(d);
        for (int it = 0; it < 20; ++it) {
            if (fc < fd) { b = d; d = c; fd = fc; c = b - g * (b - a); fc = f(c); }
            else { a = c; c = d; fc = fd; d = a + g * (b - a); fd = f(d); }
        }
        return (a + b) / 2.0;
    }
}

double RockingWidth_deg(const RockingWidthModel &m, double mos_deg, double d_A, double bandwidth_sigma,
                        double wavelength_A) {
    const double km = m.kappa * mos_deg;
    const double rd = m.rlp_sigma_recipA * d_A * 180.0 / PI;
    double bw = 0.0;
    if (bandwidth_sigma > 0.0) {
        const double sin_theta = wavelength_A / (2.0 * d_A);
        bw = (180.0 / PI) * bandwidth_sigma * sin_theta / std::sqrt(1.0 - sin_theta * sin_theta);
    }
    return std::sqrt(km * km + bw * bw + rd * rd);
}

RockingWidthFit FitRockingWidth(const std::vector<IntegrationOutcome> &frames, const std::vector<float> &mos_deg,
                                double wedge_deg, double increment_deg, float max_frame_gap,
                                double bandwidth_sigma, double wavelength_A, size_t nthreads) {
    RockingWidthFit out;
    const int n_frames = static_cast<int>(mos_deg.size());
    size_t total = 0;
    for (int f = 0; f < n_frames; ++f)
        total += frames[f].reflections.size();
    const uint64_t stride = std::max<uint64_t>(1, (total + MAX_PARTIALS - 1) / MAX_PARTIALS);

    auto hkl_key = [](int32_t h, int32_t k, int32_t l) {
        return (static_cast<uint64_t>(h + 1024) << 22) | (static_cast<uint64_t>(k + 1024) << 11)
               | static_cast<uint64_t>(l + 1024);
    };
    std::vector<Entry> entries;
    entries.reserve(std::min<size_t>(total, MAX_PARTIALS + MAX_PARTIALS / 8));
    for (int f = 0; f < n_frames; ++f) {
        if (!(std::isfinite(mos_deg[f]) && mos_deg[f] > 0.0f))
            continue;
        const auto &refl = frames[f].reflections;
        for (int32_t i = 0; i < static_cast<int32_t>(refl.size()); ++i) {
            const Reflection &r = refl[i];
            const uint64_t key = hkl_key(r.h, r.k, r.l);
            if ((key * 0x9E3779B97F4A7C15ULL >> 40) % stride != 0)
                continue;
            if (std::isfinite(r.I) && std::isfinite(r.sigma) && r.sigma > 0.0f && std::isfinite(r.delta_phi_deg)
                && r.zeta > 0.0f && r.d > 0.0f)
                entries.push_back({key, r.image_number, f, i});
        }
    }
    std::sort(entries.begin(), entries.end(), [](const Entry &a, const Entry &b) {
        return a.key != b.key ? a.key < b.key : a.image < b.image;
    });

    // Rocking events with at least two partials (one partial says nothing about the curve's shape) and no
    // overloaded pixel, ranked by their summed signal-to-noise.
    struct Event { size_t begin, end; double strength; };
    std::vector<Event> events;
    for (size_t i = 0; i < entries.size();) {
        size_t j = i + 1;
        while (j < entries.size() && entries[j].key == entries[i].key
               && entries[j].image - entries[j - 1].image <= max_frame_gap)
            ++j;
        if (j - i >= 2) {
            double s = 0.0, v = 0.0;
            bool overloaded = false;
            for (size_t m = i; m < j; ++m) {
                const Reflection &r = frames[entries[m].frame].reflections[entries[m].idx];
                s += r.I;
                v += static_cast<double>(r.sigma) * r.sigma;
                overloaded |= r.overloaded;
            }
            if (!overloaded && s > 0.0)
                events.push_back({i, j, s / std::sqrt(v)});
        }
        i = j;
    }
    if (events.size() > FIT_EVENTS) {
        std::nth_element(events.begin(), events.begin() + FIT_EVENTS, events.end(),
                         [](const Event &a, const Event &b) { return a.strength > b.strength; });
        events.resize(FIT_EVENTS);
    }

    const double deg = PI / 180.0;
    std::vector<Partial> p;
    std::vector<int32_t> ev_start;
    for (const Event &e : events) {
        ev_start.push_back(static_cast<int32_t>(p.size()));
        // One exact-Bragg angle per event, as the scaling lays its partials (SmoothMosaicityAndPartiality):
        // delta_phi falls by one increment per frame, and only the offset is taken from the frames.
        const float f0 = entries[e.begin].image;
        double c = 0.0;
        for (size_t m = e.begin; m < e.end; ++m) {
            const Reflection &r = frames[entries[m].frame].reflections[entries[m].idx];
            c += r.delta_phi_deg + increment_deg * (r.image_number - f0);
        }
        c /= static_cast<double>(e.end - e.begin);
        for (size_t m = e.begin; m < e.end; ++m) {
            const Reflection &r = frames[entries[m].frame].reflections[entries[m].idx];
            double bw = 0.0;
            if (bandwidth_sigma > 0.0) {
                const double sin_theta = wavelength_A / (2.0 * r.d);
                bw = bandwidth_sigma * sin_theta / std::sqrt(1.0 - sin_theta * sin_theta);
            }
            p.push_back({r.I, 1.0 / (static_cast<double>(r.sigma) * r.sigma),
                         (c - increment_deg * (r.image_number - f0)) * deg, r.zeta, r.d,
                         mos_deg[entries[m].frame] * deg, bw});
        }
    }
    ev_start.push_back(static_cast<int32_t>(p.size()));
    out.n_events = static_cast<int64_t>(events.size());
    out.n_partials = static_cast<int64_t>(p.size());
    if (events.empty())
        return out;

    const double half_wedge = wedge_deg * deg / 2.0;
    const auto rss = [&](double kappa, double rho) { return Rss(p, ev_start, half_wedge, kappa, rho, nthreads); };
    out.single.rss = rss(1.0, 0.0);

    // rho = 0.40 / L for a block of size L (Nave 1998), and a block holds at least one unit cell: L is no
    // shorter than the cell's longest edge.
    double a_max = 0.0;
    for (const auto &f : frames)
        if (f.latt.CalcVolume() > 0.0f) {
            a_max = std::max({f.latt.Vec0().Length(), f.latt.Vec1().Length(), f.latt.Vec2().Length()});
            break;
        }
    const double rho_max = a_max > 0.0 ? 0.40 / a_max : 0.01;
    out.rho.rlp_sigma_recipA = Minimise([&](double r) { return rss(1.0, r); }, 0.0, rho_max);
    out.rho.rss = rss(1.0, out.rho.rlp_sigma_recipA);
    if (!(out.rho.rss < out.single.rss))   // the minimum is at rho = 0, which the search only approaches
        out.rho = out.single;

    // The pair: kappa between a tenth and three times the spot-based sigma_M, from rho's basin, then the two
    // together by the simplex of Nelder & Mead (1965) Comput. J. 7, 308-313: kappa and rho trade against
    // each other along a narrow valley that one-coordinate steps walk only slowly.
    double rho = out.rho.rlp_sigma_recipA;
    constexpr double KAPPA_MIN = 0.1, KAPPA_MAX = 3.0;
    double kappa = std::exp(Minimise([&](double lk) { return rss(std::exp(lk), rho); }, std::log(KAPPA_MIN),
                                     std::log(KAPPA_MAX)));
    // In (ln kappa, rho / 1e-3), so that both coordinates are of order one.
    const auto rho_of = [&](double v) { return std::min(std::fabs(v) * 1e-3, rho_max); };
    const auto kappa_of = [&](double v) { return std::clamp(std::exp(v), KAPPA_MIN, KAPPA_MAX); };
    auto f = [&](const std::array<double, 2> &v) { return rss(kappa_of(v[0]), rho_of(v[1])); };
    std::array<std::array<double, 2>, 3> x{{{std::log(kappa), rho * 1e3}, {std::log(kappa) + 0.1, rho * 1e3},
                                            {std::log(kappa), rho * 1e3 + 0.1}}};
    std::array<double, 3> fx{f(x[0]), f(x[1]), f(x[2])};
    for (int it = 0; it < 200; ++it) {
        std::array<int, 3> o{0, 1, 2};
        std::sort(o.begin(), o.end(), [&](int i, int j) { return fx[i] < fx[j]; });
        const int b = o[0], m = o[1], w = o[2];
        if (std::fabs(x[w][0] - x[b][0]) + std::fabs(x[w][1] - x[b][1]) < 1e-4)
            break;
        const std::array<double, 2> c{(x[b][0] + x[m][0]) / 2, (x[b][1] + x[m][1]) / 2};
        auto along = [&](double t) { return std::array<double, 2>{c[0] + t * (x[w][0] - c[0]), c[1] + t * (x[w][1] - c[1])}; };
        const auto r = along(-1.0);
        const double fr = f(r);
        if (fr < fx[b]) {
            const auto e = along(-2.0);
            const double fe = f(e);
            if (fe < fr) { x[w] = e; fx[w] = fe; } else { x[w] = r; fx[w] = fr; }
        } else if (fr < fx[m]) {
            x[w] = r; fx[w] = fr;
        } else {
            const auto k = along(0.5);
            const double fk = f(k);
            if (fk < fx[w]) { x[w] = k; fx[w] = fk; }
            else {
                for (const int i : {m, w}) {
                    x[i] = {(x[i][0] + x[b][0]) / 2, (x[i][1] + x[b][1]) / 2};
                    fx[i] = f(x[i]);
                }
            }
        }
    }
    const int best = static_cast<int>(std::min_element(fx.begin(), fx.end()) - fx.begin());
    out.kappa_rho.kappa = kappa_of(x[best][0]);
    out.kappa_rho.rlp_sigma_recipA = rho_of(x[best][1]);
    out.kappa_rho.rss = rss(out.kappa_rho.kappa, out.kappa_rho.rlp_sigma_recipA);
    if (!(out.kappa_rho.rss < out.rho.rss))
        out.kappa_rho = out.rho;
    return out;
}
