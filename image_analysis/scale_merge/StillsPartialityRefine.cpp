// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "StillsPartialityRefine.h"
#include "StillsObservationStore.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <future>
#include <limits>
#include <thread>
#include <vector>

#include <Eigen/Dense>
#include <ceres/rotation.h>

#include "Merge.h"
#include "StillsPartialityModel.h"
#include "../../common/Logger.h"
#include "../../common/ThreadAffinity.h"
#include "../../common/ParallelFor.h"

using stills_partiality::VecLen;
using stills_partiality::Width;
using stills_partiality::TiltMatrix;
using stills_partiality::RightJacobian;
using stills_partiality::CrystalModel;
using stills_partiality::MakeCrystalModel;
using stills_partiality::PartialityModel;
using stills_partiality::FitObservations;
using stills_partiality::RefineCrystal;

namespace {
    constexpr size_t MIN_FIT_REFLECTIONS = 20;
    constexpr double kRadToDeg = 180.0 / 3.14159265358979323846;

    // Model error of the per-crystal scale fit, as a fraction of the predicted intensity - ScaleOnTheFly's.
    constexpr double SCALE_MODEL_ERROR = 0.3;

    // The width scales BalanceRunWidth searches: from 1/BALANCE_RANGE to BALANCE_RANGE times the table.
    constexpr double BALANCE_RANGE = 3.0;

    // The smallest priors on a crystal's radial scale and log width scale (RunPrior).
    constexpr double MIN_PRIOR_ETA = 1e-5;
    constexpr double MIN_PRIOR_LN_WIDTH = 0.01;

    double SafeInv(double x, double fallback) {
        if (!std::isfinite(x) || x == 0.0)
            return fallback;
        return 1.0 / x;
    }

    // The variance of an observation at the model m: background, the counting noise of m and the model error.
    Eigen::ArrayXd ModelVariance(const FitObservations &o, const Eigen::ArrayXd &m) {
        return o.var_bkg + m.max(0.0) + SCALE_MODEL_ERROR * SCALE_MODEL_ERROR * m.square();
    }



    // The prediction window cuts the rocking curve. Reflections fill a window of half-width W evenly, so
    // their plain moment of de is u = W^2 / 3, and the intensity-weighted moment m of a Gaussian of width
    // s cut at +-W is u * g(a), a = W / s, with g(a) = 3/a^2 (1 - 2 a phi(a) / erf(a / sqrt 2)): 1 for a
    // curve much wider than the window, s^2 / u for a much narrower one. Solves g(a) = m / u for s^2 by
    // bisection (g falls with a). A curve wider than the window cannot be measured through it: empty.
    std::optional<double> UntruncatedVariance(double m, double u) {
        auto g = [](double a) {
            const double phi = std::exp(-0.5 * a * a) / std::sqrt(2.0 * 3.14159265358979323846);
            return 3.0 / (a * a) * (1.0 - 2.0 * a * phi / std::erf(a / std::sqrt(2.0)));
        };
        const double t = m / u;
        double lo = 1.0, hi = 50.0;
        if (!(t < g(lo)))
            return std::nullopt;
        for (int i = 0; i < 60; ++i) {
            const double mid = 0.5 * (lo + hi);
            (g(mid) > t ? lo : hi) = mid;
        }
        const double a = 0.5 * (lo + hi);
        return 3.0 * u / (a * a);
    }

    // A wider curve at finer resolution is the physics (every term grows with d*), so the width table is made
    // non-decreasing: pool adjacent violators, weighted by w.
    void PoolNonDecreasing(std::vector<double> &s, const std::vector<double> &w) {
        std::vector<double> block_s, block_w;
        std::vector<size_t> block_n;
        for (size_t i = 0; i < s.size(); ++i) {
            block_s.push_back(s[i]);
            block_w.push_back(w[i]);
            block_n.push_back(1);
            while (block_s.size() > 1 && block_s[block_s.size() - 2] > block_s.back()) {
                const size_t j = block_s.size() - 2;
                block_s[j] = (block_s[j] * block_w[j] + block_s.back() * block_w.back()) / (block_w[j] + block_w.back());
                block_w[j] += block_w.back();
                block_n[j] += block_n.back();
                block_s.pop_back();
                block_w.pop_back();
                block_n.pop_back();
            }
        }
        s.clear();
        for (size_t j = 0; j < block_s.size(); ++j)
            s.insert(s.end(), block_n[j], block_s[j]);
    }

    // The three-term formula s^2 = gamma0^2 + (gamma_e d*)^2 + (bw lambda d*^2 / 2)^2 fitted to the width
    // table, which the prediction window uses. Least squares for s^2 = A + B d*^2 + C d*^4 over the shells,
    // each weighted by 1 / s^4 so that all count the same in proportion: unweighted, the finest shells (the
    // largest s^2) decided the fit, and the low-resolution end of the curve, where the window matters most,
    // was their extrapolation - on one run it fell from 7.4e-5 to 2.7e-5 1/A, under the width measured there,
    // when two pixels were masked. Every term is a variance, so a negative one is unphysical: of the fits on
    // each subset of the three terms, the best with none negative is kept. Over 13-2 A the three terms are
    // nearly collinear, so which of them carries the width is not determined - one or two come out at zero
    // on most runs - but the curve is, and the curve is all the window and the partiality use.
    bool FitWidthFormula(StillsRunWidth &width, double wavelength) {
        const std::vector<double> &sx = width.table_dstar, &sy = width.table_s;
        std::array<double, 3> best{};
        double best_residual = INFINITY;
        for (int mask = 1; mask < 8; ++mask) {
            std::vector<int> terms;
            for (int t = 0; t < 3; ++t)
                if (mask & (1 << t))
                    terms.push_back(t);
            const int m = static_cast<int>(terms.size());
            Eigen::MatrixXd M = Eigen::MatrixXd::Zero(m, m);
            Eigen::VectorXd v = Eigen::VectorXd::Zero(m);
            for (size_t k = 0; k < sx.size(); ++k) {
                const double x = sx[k] * sx[k], y = sy[k] * sy[k], w = 1.0 / (y * y);
                for (int i = 0; i < m; ++i) {
                    const double fi = std::pow(x, terms[i]);
                    v(i) += w * fi * y;
                    for (int j = 0; j < m; ++j)
                        M(i, j) += w * fi * std::pow(x, terms[j]);
                }
            }
            const Eigen::VectorXd c = M.ldlt().solve(v);
            if (!c.allFinite() || (c.array() < 0.0).any())
                continue;
            std::array<double, 3> coef{};
            for (int i = 0; i < m; ++i)
                coef[terms[i]] = c(i);
            double residual = 0.0;
            for (size_t k = 0; k < sx.size(); ++k) {
                const double x = sx[k] * sx[k], y = sy[k] * sy[k];
                const double r = (y - coef[0] - coef[1] * x - coef[2] * x * x) / y;
                residual += r * r;
            }
            if (residual < best_residual) {
                best_residual = residual;
                best = coef;
            }
        }
        if (!std::isfinite(best_residual) || !(best[0] + best[1] + best[2] > 0.0))
            return false;
        // The d*^4 term is a bandwidth: its radial smear bw |q_z|, with |q_z| = lambda d*^2 / 2 on the sphere.
        width.gamma0 = std::sqrt(best[0]);
        width.gamma_e = std::sqrt(best[1]);
        width.bandwidth_sigma = 2.0 * std::sqrt(best[2]) / wavelength;
        return true;
    }

    // Robust per-crystal scale G (linear in G given the model coefficients), the objective of
    // ScaleOnTheFly::SolveScaleIRLS: minimise sum Cauchy_k( (G*coeff - Iobs) / sqrt(var(G*coeff)) ) over G >= 0,
    // the variances re-evaluated at each step's G.
    double SolveScaleIRLS(const FitObservations &obs, const Eigen::ArrayXd &coeff, double robust_k) {
        double num = (coeff * obs.Iobs / obs.sigma2).sum();
        double den = (coeff.square() / obs.sigma2).sum();
        if (!(den > 0.0) || !std::isfinite(num / den))
            return 1.0;
        double G = std::max(0.0, num / den);

        const double k2 = robust_k * robust_k;
        for (int iter = 0; iter < 30; ++iter) {
            const Eigen::ArrayXd m = G * coeff;
            const Eigen::ArrayXd w = 1.0 / (ModelVariance(obs, m) + (m - obs.Iobs).square() / k2);
            num = (w * coeff * obs.Iobs).sum();
            den = (w * coeff.square()).sum();
            if (!(den > 0.0) || !std::isfinite(num / den))
                break;
            const double G_prev = G;
            G = std::max(0.0, num / den);
            if (std::abs(G - G_prev) <= 1e-7 * std::max(G, 1.0))
                break;
        }
        return G;
    }

    // The partiality model linearised about the crystal model x0: per observation the excitation error and the
    // run's sigma^2 at x0 and their derivatives in (psi_x, psi_y, eta) (PartialityModel::Excite). Exact at x0;
    // away from it the model the fit's trial steps are taken in.
    struct LinearisedModel {
        Eigen::Vector4d x0;
        PartialityModel::Excitation e;
    };

    // The linearised model evaluated at x: the partialities, the residuals r = a p - y and the cost.
    struct Evaluation {
        Eigen::ArrayXd de, s2, p, r;
        double cost;
    };
}

namespace stills_partiality {
    // Refine the crystal model holding the scale G fixed: minimise
    //   sum_i rho(r_i^2) / 2 + sum_k (x_k / sigma_k)^2 / 2,   r_i = weight_i (G p_i(x) Iref_i / corr_i - Iobs_i),
    // over x = (psi_x, psi_y, eta, ln_width), with the Cauchy rho(s) = k^2 log(1 + s / k^2) - the intensity-
    // space objective of ScaleOnTheFly - and Gaussian priors about the run (x = 0), proper MAP terms since
    // r_i is already in sigma units, every step held inside the bounds.
    //
    // Gauss-Newton on the geometry, Levenberg-Marquardt inside it: the excitation errors and the run's widths are
    // linearised in (psi_x, psi_y, eta) about the current model (exactly evaluated there), the cost in that
    // linearised model - still the Gaussian and the Cauchy loss, exact in ln_width - is minimised by
    // Levenberg-Marquardt on the normal equations reweighted by rho', and the model is then evaluated exactly at
    // the result, which is kept where the exact cost fell. The linearised model has the exact cost's gradient at
    // the point it was made, so the minimum is the exact one; the inner loop runs over columns, one exp and one
    // log per observation, without the rotation and the width table.
    bool RefineCrystal(const FitObservations &obs, const PartialityModel &model, double G, double robust_k,
                       const std::array<double, 4> &inv_sigma_prior, const std::array<double, 4> &bound,
                       CrystalModel &crystal, std::array<double, 4> &variance, Eigen::ArrayXd &p) {
        constexpr int MAX_ITERATIONS = 25;
        const double k2 = robust_k * robust_k;
        const size_t n = obs.size();
        const Eigen::Array4d prior2 = Eigen::Array4d(inv_sigma_prior.data()).square();

        // r = a p - y
        const Eigen::ArrayXd a = obs.weight * G * obs.inv_corr * obs.Iref;
        const Eigen::ArrayXd y = obs.weight * obs.Iobs;
        std::vector<size_t> segment(n, 0);
        auto linearise = [&](const Eigen::Vector4d &x0) {
            return LinearisedModel{.x0 = x0, .e = model.Excite(TiltMatrix(x0(0), x0(1)), RightJacobian(x0(0), x0(1)),
                                                               1.0 + x0(2), obs.qx, obs.qy, obs.qz, segment)};
        };

        auto evaluate = [&](const LinearisedModel &L, const Eigen::Vector4d &x) {
            const Eigen::Vector3d d = (x - L.x0).head<3>();
            Evaluation e;
            e.de = L.e.de + (L.e.dde * d).array();
            e.s2 = (L.e.s2 + (L.e.ds2 * d).array()) * std::exp(2.0 * x(3));
            // where the width is not positive p is 1 whatever the model (PartialityModel::At): de = 0 there says so
            for (Eigen::Index i = 0; i < e.s2.size(); ++i) {
                if (!(e.s2(i) > 0.0)) {
                    e.de(i) = 0.0;
                    e.s2(i) = 1.0;
                }
            }
            e.p = (-0.5 * e.de.square() / e.s2).exp();
            e.r = a * e.p - y;
            e.cost = 0.5 * (prior2 * x.array().square()).sum() + 0.5 * k2 * (1.0 + e.r.square() / k2).log().sum();
            return e;
        };

        // The normal equations of the data at e (the Jacobian of r, weighted by rho'): A and b.
        Eigen::MatrixXd J(n, 4), WJ(n, 4);
        auto normal_equations = [&](const LinearisedModel &L, const Eigen::Vector4d &x, const Evaluation &e,
                                    Eigen::Matrix4d &A, Eigen::Vector4d &b) {
            const double width2 = std::exp(2.0 * x(3));
            const Eigen::ArrayXd dp_dde = -e.p * e.de / e.s2;
            const Eigen::ArrayXd dp_ds2 = 0.5 * e.p * e.de.square() / e.s2.square();
            for (int k = 0; k < 3; ++k)
                J.col(k) = (a * (dp_dde * L.e.dde.col(k).array() + dp_ds2 * width2 * L.e.ds2.col(k).array())).matrix();
            J.col(3) = (a * 2.0 * dp_ds2 * e.s2).matrix();   // d s2 / d ln_width = 2 s2
            const Eigen::ArrayXd w = 1.0 / (1.0 + e.r.square() / k2);   // rho'
            WJ = (J.array().colwise() * w).matrix();
            for (int k = 0; k < 4; ++k) {
                for (int l = 0; l <= k; ++l)
                    A(k, l) = A(l, k) = J.col(k).dot(WJ.col(l));
                b(k) = WJ.col(k).dot(e.r.matrix());
            }
        };

        Eigen::Vector4d x(crystal.psi_x, crystal.psi_y, crystal.eta, crystal.ln_width);
        LinearisedModel L = linearise(x);
        Evaluation e = evaluate(L, x);
        if (!std::isfinite(e.cost))
            return false;
        double lambda = 1e-4;
        for (int outer = 0; outer < MAX_ITERATIONS; ++outer) {
            // Levenberg-Marquardt in the model linearised about x
            Eigen::Vector4d z = x;
            Evaluation ez = e;
            for (int iter = 0; iter < MAX_ITERATIONS; ++iter) {
                Eigen::Matrix4d A;
                Eigen::Vector4d b;
                normal_equations(L, z, ez, A, b);
                A.diagonal().array() += prior2;
                b.array() += prior2 * z.array();

                bool accepted = false;
                Eigen::Vector4d trial = z;
                Evaluation et;
                while (lambda < 1e10) {
                    Eigen::Matrix4d M = A;
                    M.diagonal() *= 1.0 + lambda;
                    const Eigen::Vector4d dx = M.ldlt().solve(b);
                    if (!dx.allFinite())
                        break;
                    for (int k = 0; k < 4; ++k)
                        trial(k) = std::clamp(z(k) - dx(k), -bound[k], bound[k]);
                    et = evaluate(L, trial);
                    if (std::isfinite(et.cost) && et.cost < ez.cost) {
                        accepted = true;
                        lambda = std::max(lambda / 10.0, 1e-12);
                        break;
                    }
                    lambda *= 10.0;
                }
                if (!accepted)
                    break;
                const double decrease = ez.cost - et.cost;
                const double step = (trial - z).norm();
                z = trial;
                ez = std::move(et);
                if (decrease <= 1e-6 * ez.cost || step <= 1e-10)
                    break;
            }
            if (z == x)
                break;

            // the exact model at the linearised minimum
            LinearisedModel Lz = linearise(z);
            Evaluation exact = evaluate(Lz, z);
            if (!(std::isfinite(exact.cost) && exact.cost < e.cost))
                break;
            const double decrease = e.cost - exact.cost;
            const double step = (z - x).norm();
            x = z;
            L = std::move(Lz);
            e = std::move(exact);
            if (decrease <= 1e-6 * e.cost || step <= 1e-10)
                break;
        }
        crystal = MakeCrystalModel(x(0), x(1), x(2), x(3));
        p = e.p;
        Eigen::Matrix4d data_A;
        Eigen::Vector4d b;
        normal_equations(L, x, e, data_A, b);
        const Eigen::Matrix4d cov = data_A.inverse();
        for (int k = 0; k < 4; ++k)
            variance[k] = cov(k, k);
        return true;
    }
}

StillsPartialityRefine::StillsPartialityRefine(const DiffractionExperiment &x)
    : experiment_(x),
      hkl_key_generator_(x.GetScalingSettings().GetMergeFriedel(), x.GetSpaceGroupOrP1()),
      d_min_limit_(x.GetScalingSettings().GetHighResolutionLimit_A()),
      d_max_limit_(x.GetScalingSettings().GetLowResolutionLimit_A()),
      min_partiality_(x.GetScalingSettings().GetMinPartiality()),
      bandwidth_sigma_(x.GetBandwidthFWHM().value_or(0.0f) / 2.3548f) {}

StillsPartialityRefine::CrystalFit StillsPartialityRefine::RefineOne(IntegrationOutcome &outcome,
                                         std::span<const double> reference,
                                         const std::optional<RunWidth> &run_width,
                                         double radial_scale, const CrystalPrior &prior,
                                         const CrystalFit *start) const {
    if (outcome.stills.empty())
        return {};

    const Coord Astar = outcome.latt.Astar();
    const Coord Bstar = outcome.latt.Bstar();
    const Coord Cstar = outcome.latt.Cstar();
    const Coord S0 = outcome.geom.GetScatteringVector();
    const double inv_lambda = 1.0 / outcome.geom.GetWavelength_A();

    auto base_q = [&](const StillReflection &r) {
        return (Astar * static_cast<float>(r.h) + Bstar * static_cast<float>(r.k)
                + Cstar * static_cast<float>(r.l)) * static_cast<float>(radial_scale);
    };

    // Collect the reflections that constrain the fit (accepted, non-ice, finite, present in the reference).
    FitObservations obs;
    obs.resize(static_cast<Eigen::Index>(outcome.stills.size()));
    Eigen::Index n_obs = 0;
    // Moments of the excitation error against resolution: de^2 ~ gamma0^2 + gamma_e^2 * d*^2, fitted per
    // crystal by ordinary least squares on (d*^2, de^2). Both components come out of the data.
    double m_n = 0.0, m_x = 0.0, m_xx = 0.0, m_y = 0.0, m_xy = 0.0;
    size_t n_de = 0;
    for (size_t j = 0; j < outcome.stills.size(); ++j) {
        const StillReflection &r = outcome.stills[j];
        if (r.on_ice_ring || !AcceptReflection(r, d_min_limit_, d_max_limit_))
            continue;
        if (!std::isfinite(r.I) || !std::isfinite(r.sigma) || r.sigma <= 0.0f)
            continue;
        if (!std::isfinite(reference[j]))
            continue;

        const Coord q = base_q(r);
        const Eigen::Index i = n_obs++;
        obs.qx(i) = q.x;
        obs.qy(i) = q.y;
        obs.qz(i) = q.z;
        obs.Iref(i) = reference[j];
        obs.Iobs(i) = static_cast<double>(r.I);
        obs.inv_corr(i) = SafeInv(r.corr, 1.0);
        obs.sigma2(i) = static_cast<double>(r.sigma) * r.sigma;
        obs.var_bkg(i) = std::isfinite(r.var_bkg) && r.var_bkg > 0.0f ? r.var_bkg : static_cast<double>(r.sigma) * r.sigma;
        obs.weight(i) = SafeInv(r.sigma, 1.0);

        // Excitation error at the stored orientation (psi = 0), collected as the moments of de^2 against
        // d*^2, so BOTH width components are fitted rather than one being forced to zero. Forcing the
        // width to be purely angular (gamma0 = 0) pins it to the high-resolution edge - it is fitted over
        // a d*^2-dense population - and it then collapses at low d*, giving p ~ 0 for reflections that
        // were plainly recorded, which inflated the merged low-resolution intensity scale ~3.6x.
        const double dstar = VecLen(q.x, q.y, q.z);
        const double de0 = VecLen(q.x + S0.x, q.y + S0.y, q.z + S0.z) - inv_lambda;
        if (dstar > 1e-9) {
            const double x = dstar * dstar, y = de0 * de0;
            m_n += 1.0;
            m_x += x;
            m_xx += x * x;
            m_y += y;
            m_xy += x * y;
            ++n_de;
        }
    }

    obs.resize(n_obs);
    if (static_cast<size_t>(obs.size()) < MIN_FIT_REFLECTIONS || n_de == 0)
        return {};

    // Without the run's measured width (too few reflections in the run to measure it), the width comes
    // from this crystal's own reflections. Solve the 2x2 normal equations for de^2 = A + B d*^2. A degenerate spread in d* (all reflections in
    // one shell) leaves B undetermined, so fall back to the pure angular width there; a negative fitted
    // component is unphysical and is clamped to zero, which reduces to the previous model.
    //
    // Measured outcome, worth knowing before touching this: the fit does NOT split the width between the
    // two terms - it returns gamma0 ~ 4e-4 1/A and gamma_e ~ 0 (their cross-over sits at d = 0.3 A, far
    // outside any measured range), i.e. a width constant in the LINEAR Ewald distance. That is
    // structural, not a fluke: prediction accepts reflections on a fixed linear |dist_ewald| cutoff, so
    // the accepted population's de^2 is flat in d*^2 by construction and the slope is genuinely ~0. The
    // truncated population cannot constrain an angular term, and its width is the window's, not the
    // crystal's - which is why the run's measured width is used wherever there is one.
    const double det = m_n * m_xx - m_x * m_x;
    double A = 0.0, B = 0.0;
    if (std::fabs(det) > 1e-30) {
        A = (m_xx * m_y - m_x * m_xy) / det;
        B = (m_n * m_xy - m_x * m_y) / det;
    } else {
        B = m_x > 0.0 ? m_y / m_x : 0.0;
    }
    double gamma0 = std::sqrt(std::max(0.0, A));
    const double gamma_e_fit = std::max(std::sqrt(std::max(0.0, B)), 1e-9);
    double gamma_e = settings_.gamma_e > 0.0 ? settings_.gamma_e : gamma_e_fit;
    double bw = bandwidth_sigma_;
    if (run_width) {
        gamma0 = run_width->gamma0;
        gamma_e = std::max(run_width->gamma_e, 1e-9);
        bw = run_width->bandwidth_sigma;
    }
    const Width width{.gamma0 = gamma0, .gamma_e = gamma_e, .bw = bw,
                      .table_dstar = run_width ? &run_width->table_dstar : nullptr,
                      .table_s = run_width ? &run_width->table_s : nullptr};

    // The second cycle starts each crystal where the first left it: the same minimum, reached in fewer steps.
    CrystalModel crystal = start && start->refined
                               ? MakeCrystalModel(start->psi_x, start->psi_y, start->eta, start->ln_width)
                               : CrystalModel{};
    double G = 1.0;

    const PartialityModel model{.s0x = S0.x, .s0y = S0.y, .s0z = S0.z, .inv_lambda = inv_lambda, .width = width};
    const bool refine_crystal = static_cast<size_t>(obs.size()) >= settings_.min_reflections;
    const int inner = refine_crystal ? settings_.inner_iterations : 1;
    const std::array<double, 4> inv_sigma_prior = {kRadToDeg / settings_.prior_sigma_deg,
                                                   kRadToDeg / settings_.prior_sigma_deg,
                                                   1.0 / prior.sigma_eta, 1.0 / prior.sigma_ln_width};
    std::array<double, 4> variance{NAN, NAN, NAN, NAN};
    const std::array<double, 4> bound = {settings_.max_tilt_rad, settings_.max_tilt_rad,
                                         settings_.max_eta, settings_.max_ln_width};

    // the partialities at the current model: here, then as each refinement leaves them
    Eigen::ArrayXd p(obs.size());
    const auto R0 = TiltMatrix(crystal.psi_x, crystal.psi_y);
    for (Eigen::Index j = 0; j < obs.size(); ++j)
        p(j) = model.At(R0, crystal, obs.qx(j), obs.qy(j), obs.qz(j));

    for (int it = 0; it < inner; ++it) {
        // (1) Solve G given the current partialities, and weight the model fit by the variances at that model.
        const Eigen::ArrayXd coeff = p * obs.inv_corr * obs.Iref;
        G = SolveScaleIRLS(obs, coeff, settings_.robust_k);
        if (!(G > 0.0) || !std::isfinite(G))
            return {};
        obs.weight = 1.0 / ModelVariance(obs, G * coeff).sqrt();

        if (!refine_crystal)
            break;

        // (2) Refine the crystal model holding G fixed. A cost that cannot be evaluated keeps the model this
        // crystal came in with and stops refining it - G alone is still a usable model.
        if (!RefineCrystal(obs, model, G, settings_.robust_k, inv_sigma_prior, bound, crystal, variance, p))
            break;
    }

    // Write the refined partiality + scale correction onto every reflection of the crystal (not only the
    // fit subset), so the merge sees a consistent model. image_scale_corr = prescaling_corr * qe_corr * flight_corr /
    // (partiality * G), the same composition ScaleOnTheFly writes.
    const auto R = TiltMatrix(crystal.psi_x, crystal.psi_y);
    for (auto &r: outcome.stills) {
        const Coord q = base_q(r);
        const double p = model.At(R, crystal, q.x, q.y, q.z);
        r.partiality = static_cast<float>(p);
        const float corr = r.corr;
        const double denom = p * G;
        r.image_scale_corr = (std::isfinite(corr) && std::isfinite(denom) && denom > 0.0)
                                 ? static_cast<float>(corr / denom)
                                 : NAN;
    }
    outcome.image_scale_g = static_cast<float>(G);

    // The corrections just changed, so the CC that ScaleOnTheFly measured no longer describes them.
    // Refresh it here: it is reported per image and --min-image-cc drops images by it, so it has to be
    // the CC of the data that is actually merged.
    const auto [cc, cc_n] = ImageReferenceCC(outcome.stills, reference, d_min_limit_, d_max_limit_, min_partiality_);

    outcome.image_scale_cc = cc;
    outcome.image_scale_cc_n = cc_n;

    return {.refined = refine_crystal, .psi_x = crystal.psi_x, .psi_y = crystal.psi_y,
            .tilt_deg = std::hypot(crystal.psi_x, crystal.psi_y) * kRadToDeg,
            .eta = crystal.eta, .ln_width = crystal.ln_width, .var_eta = variance[2], .var_ln_width = variance[3]};
}

double StillsPartialityRefine::MeasureRadialScale(const std::vector<IntegrationOutcome> &outcomes,
                                                  const std::optional<UnitCell> &reference_cell,
                                                  double radial_scale, size_t frame_step) const {
    // A scale of the reciprocal lattice - a wavelength, or a cell, a little off - leaves every spot where
    // it was (positions fix only lambda d*), but moves each reflection's excitation error by
    // eps lambda d*^2 / 2 for q -> (1 + eps) q, so the run's rocking curve sits off zero by an amount
    // growing as d*^2. The prediction window is symmetric in de, so the intensity-weighted mean de of a
    // shell is that offset, and a line through the origin in lambda d*^2 / 2 gives eps. A window that cuts
    // an off-centre curve pulls the mean toward zero, so the caller iterates from the scale found.
    const auto &indexing = experiment_.GetIndexingSettings();
    struct Point { double x, de, w; };
    std::vector<Point> pts;
    double max_x = 0.0;
    for (size_t i = 0; i < outcomes.size(); i += frame_step) {
        const IntegrationOutcome &o = outcomes[i];
        if (!o.image_scale_g || !(*o.image_scale_g > 0.0))
            continue;
        if (reference_cell && !o.latt.GetUnitCell().is_close(*reference_cell, indexing.GetUnitCellDistTolerance(),
                                                               indexing.GetUnitCellAngleTolerance_deg()))
            continue;
        const Coord S0 = o.geom.GetScatteringVector();
        const double inv_lambda = 1.0 / o.geom.GetWavelength_A();
        for (const auto &r: o.stills) {
            if (r.on_ice_ring || !AcceptReflection(r, d_min_limit_, d_max_limit_) || !(r.d > 0.0f))
                continue;
            const double w = r.I * r.corr / *o.image_scale_g;
            if (!std::isfinite(w))
                continue;
            const Coord q = (o.latt.Astar() * static_cast<float>(r.h) + o.latt.Bstar() * static_cast<float>(r.k)
                             + o.latt.Cstar() * static_cast<float>(r.l)) * static_cast<float>(radial_scale);
            const double x = 0.5 / (inv_lambda * r.d * r.d);
            pts.push_back({x, VecLen(q.x + S0.x, q.y + S0.y, q.z + S0.z) - inv_lambda, w});
            max_x = std::max(max_x, x);
        }
    }
    constexpr int N_SHELLS = 8;
    if (pts.size() < 100 * N_SHELLS)
        return radial_scale;
    std::array<double, N_SHELLS> sw{}, swde{}, swx{};
    for (const auto &p: pts) {
        const int b = std::min(N_SHELLS - 1, static_cast<int>(p.x / max_x * N_SHELLS));
        sw[b] += p.w;
        swde[b] += p.w * p.de;
        swx[b] += p.w * p.x;
    }
    double sxy = 0.0, sxx = 0.0;
    for (int b = 0; b < N_SHELLS; ++b) {
        if (!(sw[b] > 0.0))
            continue;
        const double x = swx[b] / sw[b], y = swde[b] / sw[b];
        sxy += sw[b] * x * y;
        sxx += sw[b] * x * x;
    }
    if (!(sxx > 0.0) || !std::isfinite(sxy))
        return radial_scale;
    // the slope is eps, removed by scaling q by (1 - eps)
    return radial_scale * (1.0 - sxy / sxx);
}

double StillsPartialityRefine::MeasureRadialSpread(const std::vector<IntegrationOutcome> &outcomes,
                                                   const RunWidth &width) const {
    // Strong spots only: their centroids are good to a fraction of a pixel.
    constexpr double MIN_I_OVER_SIGMA = 10.0;
    constexpr size_t MIN_SPOTS = 200;
    constexpr float STEP = 1e-3f;   // of the wavenumber, for the direction a spot moves in
    // Per spot: m = how far (px, on the plane) the model moves it per unit s^2, and d = observed - predicted.
    struct Spot { double mx, my, dx, dy; };
    std::vector<Spot> spots;
    for (const auto &o: outcomes) {
        if (!o.image_scale_g || !(*o.image_scale_g > 0.0))
            continue;
        const Coord S0 = o.geom.GetScatteringVector();
        for (const auto &r: o.reflections) {
            if (r.on_ice_ring || !AcceptReflection(r, d_min_limit_, d_max_limit_) || !(r.d > 0.0f)
                || !(r.I > MIN_I_OVER_SIGMA * r.sigma) || !std::isfinite(r.observed_x) || !std::isfinite(r.observed_y)
                || !std::isfinite(r.dist_ewald))
                continue;
            const Coord q = o.latt.Astar() * static_cast<float>(r.h) + o.latt.Bstar() * static_cast<float>(r.k)
                            + o.latt.Cstar() * static_cast<float>(r.l);
            const double dstar = 1.0 / r.d, qz = std::fabs(q.z);
            const double a = width.gamma_e * dstar, b = width.bandwidth_sigma * qz;
            const double sigma2 = width.gamma0 * width.gamma0 + a * a + b * b;
            if (!(sigma2 > 0.0))
                continue;
            const auto p0 = o.geom.RecipToDetector(q);
            const auto p1 = o.geom.RecipToDetector(q + S0 * STEP);
            const double f = qz * r.dist_ewald / sigma2 / STEP;
            Spot s{f * (p1.first - p0.first), f * (p1.second - p0.second),
                   r.observed_x - r.predicted_x, r.observed_y - r.predicted_y};
            if (std::isfinite(s.mx) && std::isfinite(s.my))
                spots.push_back(s);
        }
    }
    if (spots.size() < MIN_SPOTS)
        return 0.0;
    // Least squares, reweighted against the spots the model does not describe (overlaps, split spots):
    // Cauchy weights at three times the typical residual.
    double s2 = 0.0;
    std::vector<double> r2(spots.size());
    for (int iter = 0; iter < 5; ++iter) {
        for (size_t i = 0; i < spots.size(); ++i) {
            const double ex = spots[i].dx - s2 * spots[i].mx, ey = spots[i].dy - s2 * spots[i].my;
            r2[i] = ex * ex + ey * ey;
        }
        std::vector<double> sorted = r2;
        std::nth_element(sorted.begin(), sorted.begin() + sorted.size() / 2, sorted.end());
        const double scale2 = 9.0 * sorted[sorted.size() / 2] / 1.386;   // median r^2 = 1.386 sigma^2 in 2D
        double num = 0.0, den = 0.0;
        for (size_t i = 0; i < spots.size(); ++i) {
            const double w = 1.0 / (1.0 + r2[i] / scale2);
            num += w * (spots[i].mx * spots[i].dx + spots[i].my * spots[i].dy);
            den += w * (spots[i].mx * spots[i].mx + spots[i].my * spots[i].my);
        }
        if (!(den > 0.0))
            return 0.0;
        s2 = num / den;
    }
    return std::max(0.0, s2);
}

std::optional<StillsPartialityRefine::RunWidth> StillsPartialityRefine::MeasureRunWidth(
        const std::vector<IntegrationOutcome> &outcomes, const std::optional<UnitCell> &reference_cell,
        double radial_scale, const RunWidth *window_width, size_t frame_step) const {
    // The rocking width measured on the crystals rather than on the prediction window. A lattice point
    // sits anywhere across the window with equal likelihood, while what it records is I_full * p(de), so
    // the intensity-weighted second moment of the excitation error, sum I de^2 / sum I, is the width s^2
    // of a Gaussian p - corrected for the window cutting the curve's tails (UntruncatedVariance). The
    // plain moment of de over the predicted reflections, which the per-crystal fit in RefineOne uses, is
    // instead the window's own (W^2 / 3). Measured in shells of d*^2 over the whole run, where the
    // intensities of thousands of crystals average out, and fitted as s^2 = gamma0^2 + gamma_e^2 d*^2 +
    // (bandwidth_sigma lambda d*^2 / 2)^2.
    //
    // Each frame predicts through a window of its own (twice its profile radius), and these differ by an
    // order of magnitude within a run. Pooled, the frames with the widest windows decide both moments, and
    // the correction then reads their window: on a run whose windows are mostly narrower than the curve at
    // high resolution, the pooled measurement came out as the window at every resolution, a width constant
    // in d* that is several times too wide at low resolution. So within a shell the frames are taken in
    // WINDOW_GROUPS groups of similar window, each measured against its own, and the shell's width is the
    // median of the groups whose curve is narrower than their window; a shell where no group can see the
    // curve is left out.
    //
    // A frame's window is the largest excitation error it predicted where it predicted through one width.
    // Predicted through the run's width (window_width), the window is its formula at the reflection's own
    // resolution: the frame's largest excitation error is then the high-resolution window, and taken as the
    // window of its low-resolution reflections it put them in the wrong group.
    const auto &indexing = experiment_.GetIndexingSettings();
    struct Point { double x, de2, w, var_w, window; };
    std::vector<Point> pts;
    for (size_t i = 0; i < outcomes.size(); i += frame_step) {
        const IntegrationOutcome &o = outcomes[i];
        if (!o.image_scale_g || !(*o.image_scale_g > 0.0))
            continue;
        if (reference_cell && !o.latt.GetUnitCell().is_close(*reference_cell, indexing.GetUnitCellDistTolerance(),
                                                               indexing.GetUnitCellAngleTolerance_deg()))
            continue;
        float frame_window = 0.0f;   // the largest excitation error the frame predicted
        for (const auto &r: o.stills)
            if (std::isfinite(r.dist_ewald))
                frame_window = std::max(frame_window, std::fabs(r.dist_ewald));
        for (const auto &r: o.stills) {
            if (r.on_ice_ring || !AcceptReflection(r, d_min_limit_, d_max_limit_))
                continue;
            const double corr = r.corr / *o.image_scale_g;
            const double w = r.I * corr, sigma_w = r.sigma * corr;
            if (!std::isfinite(w) || !std::isfinite(sigma_w) || !std::isfinite(r.dist_ewald) || !(r.d > 0.0f))
                continue;
            // The excitation error the window was cut in is the prediction's; the curve's is taken at the
            // run's radial scale (MeasureRadialScale), recomputed from the lattice when that is not one.
            double de = r.dist_ewald;
            if (radial_scale != 1.0) {
                const Coord q = (o.latt.Astar() * static_cast<float>(r.h) + o.latt.Bstar() * static_cast<float>(r.k)
                                 + o.latt.Cstar() * static_cast<float>(r.l)) * static_cast<float>(radial_scale);
                const Coord S0 = o.geom.GetScatteringVector();
                de = VecLen(q.x + S0.x, q.y + S0.y, q.z + S0.z) - 1.0 / o.geom.GetWavelength_A();
            }
            double window = frame_window;
            if (window_width) {
                // the formula at the reflection's d*, its bandwidth term at |q_z| = lambda d*^2 / 2
                const double dstar = 1.0 / r.d;
                const double a = window_width->gamma_e * dstar;
                const double b = window_width->bandwidth_sigma * o.geom.GetWavelength_A() * dstar * dstar / 2.0;
                window = std::sqrt(window_width->gamma0 * window_width->gamma0 + a * a + b * b);
            }
            pts.push_back({1.0 / (static_cast<double>(r.d) * r.d), de * de, w, sigma_w * sigma_w, window});
        }
    }
    constexpr size_t N_SHELLS = 8;
    constexpr size_t WINDOW_GROUPS = 4;
    if (pts.size() < 100 * N_SHELLS)
        return std::nullopt;
    std::sort(pts.begin(), pts.end(), [](const Point &a, const Point &b) { return a.x < b.x; });

    Logger logger("StillsPartialityRefine");
    // A group's moment is no better than the summed intensity it is weighted by, so a group is used only
    // where that sum is measured to 10 % (sum I / sigma(sum I) >= 10): beyond the diffraction limit the
    // sum is noise and can even be negative, and says nothing about the width.
    constexpr double MIN_SHELL_SIGNAL = 10.0;
    // The width of the points [lo, hi) of pts (sorted by d*): the median of the window groups' widths.
    auto shell_width = [&](size_t lo, size_t hi) -> std::optional<double> {
        std::vector<Point> shell(pts.begin() + lo, pts.begin() + hi);
        std::sort(shell.begin(), shell.end(), [](const Point &a, const Point &b) { return a.window < b.window; });
        std::vector<double> widths;
        for (size_t g = 0; g < WINDOW_GROUPS; ++g) {
            const size_t glo = g * shell.size() / WINDOW_GROUPS, ghi = (g + 1) * shell.size() / WINDOW_GROUPS;
            double sw = 0.0, svar = 0.0, swde2 = 0.0, sde2 = 0.0;
            for (size_t i = glo; i < ghi; ++i) {
                sw += shell[i].w;
                svar += shell[i].var_w;
                swde2 += shell[i].w * shell[i].de2;
                sde2 += shell[i].de2;
            }
            if (!(sw >= MIN_SHELL_SIGNAL * std::sqrt(svar)) || !(swde2 > 0.0))
                continue;
            if (const auto v = UntruncatedVariance(swde2 / sw, sde2 / static_cast<double>(ghi - glo)))
                widths.push_back(*v);
        }
        if (widths.empty())
            return std::nullopt;
        std::sort(widths.begin(), widths.end());
        const size_t m = widths.size();
        return m % 2 ? widths[m / 2] : 0.5 * (widths[m / 2 - 1] + widths[m / 2]);
    };

    // Shells of equal width in d*, kept as a table for the partiality and fitted for the formula. Equal-count
    // shells crowd where the reflections are - on a run predicting ~1000 reflections a frame, all eight sat
    // at 3.8-1.8 A, so the low-resolution width was the formula's extrapolation, and the three-term fit
    // flipped between forms with the number of frames (to a pure bandwidth at 50k frames). A wider curve at
    // finer resolution is the physics (every term grows with d*), so the table is made non-decreasing (pool
    // adjacent violators, weighted by the shells' summed signal).
    std::vector<double> table_dstar, table_s, table_weight;
    {
        const double lo_d = std::sqrt(pts.front().x), hi_d = std::sqrt(pts.back().x);
        size_t lo = 0;
        for (size_t k = 0; k < N_SHELLS; ++k) {
            const double edge = lo_d + (hi_d - lo_d) * static_cast<double>(k + 1) / N_SHELLS;
            size_t hi = lo;
            while (hi < pts.size() && (k + 1 == N_SHELLS || std::sqrt(pts[hi].x) < edge))
                ++hi;
            double sw = 0.0, svar = 0.0, sds = 0.0;
            for (size_t i = lo; i < hi; ++i) {
                sw += pts[i].w;
                svar += pts[i].var_w;
                sds += std::sqrt(pts[i].x);
            }
            if (hi - lo >= 400 && sw >= MIN_SHELL_SIGNAL * std::sqrt(svar))
                if (const auto y = shell_width(lo, hi)) {
                    table_dstar.push_back(sds / static_cast<double>(hi - lo));
                    table_s.push_back(std::sqrt(*y));
                    table_weight.push_back(sw / std::sqrt(svar));
                }
            lo = hi;
        }
    }
    if (table_dstar.size() < 3)
        return std::nullopt;
    PoolNonDecreasing(table_s, table_weight);
    for (size_t i = 0; i < table_dstar.size(); ++i)
        logger.Debug("Stills rocking width at d = {:.2f} A: {:.2e} 1/A ({:.3f} deg)", 1.0 / table_dstar[i],
                     table_s[i], table_s[i] * table_dstar[i] * kRadToDeg);

    RunWidth width{.radial_scale = radial_scale, .table_dstar = table_dstar, .table_s = table_s};
    if (!FitWidthFormula(width, experiment_.GetWavelength_A()))
        return std::nullopt;
    logger.Info("Stills rocking width measured: {:.2e} 1/A + {:.3f} deg angular + {:.4f} bandwidth (FWHM)",
                width.gamma0, width.gamma_e * kRadToDeg, width.bandwidth_sigma * 2.3548);
    std::string table;
    for (size_t i = 0; i < table_dstar.size(); ++i)
        table += fmt::format(" {:.2f} A {:.2e}", 1.0 / table_dstar[i], table_s[i]);
    logger.Info("Stills rocking width for the partiality, against resolution (1/A):{}", table);
    return width;
}

StillsPartialityRefine::RunWidth StillsPartialityRefine::BalanceRunWidth(
        const std::vector<IntegrationOutcome> &outcomes, const ImageReferences &reference,
        const std::optional<UnitCell> &reference_cell, const RunWidth &width, size_t nthreads) const {
    // The width table is measured from moments of the excitation error through the prediction window, and
    // the tails of the curve are where that is least sure: on rotation sweeps processed as stills, the
    // reflections recorded at under a third of their peak came out 30% fainter than the model at low
    // resolution and up to 50% brighter at high resolution, against those recorded near their peak. So
    // each shell of the table is scaled by the factor s at which its reflections predicted below half
    // their peak and those above it put the same scale on the merged intensities:
    // sum I / sum p_s I_ref is the same for both, p_s the Gaussian of width s sigma.
    if (width.table_dstar.empty())
        return width;
    const auto &indexing = experiment_.GetIndexingSettings();
    const Width w{.gamma0 = width.gamma0, .gamma_e = width.gamma_e, .bw = width.bandwidth_sigma,
                  .table_dstar = &width.table_dstar, .table_s = &width.table_s};
    // The reflections of a shell are not kept but summed as they come: sum I on each side of half the peak,
    // which no s changes, and the reference intensity in bins of |u| = |eps| / sigma, fine enough that
    // sum p_s I_ref at any s is the sum over the bins of p_s at the bin's mean |u| times its reference -
    // to within 1e-8 of the sum over the reflections themselves, where the bisection below resolves the
    // factor to 2e-6. Each side has its own bins, so the two are told apart exactly. Beyond BALANCE_U_MAX
    // the curve is zero at every s tried (exp(-50) at the widest), and only the intensity is summed.
    constexpr double BALANCE_BIN = 2e-4, BALANCE_U_MAX = 30.0;
    constexpr size_t N_BINS = static_cast<size_t>(BALANCE_U_MAX / BALANCE_BIN);
    const double half = std::sqrt(2.0 * std::log(2.0));   // |u| at half the peak
    struct Side {
        double x = 0.0;   // sum I / G
        std::vector<double> ref, ref_u;   // per bin of |u|: sum I_ref, sum I_ref |u|
    };
    struct Shell { size_t n = 0; Side lo, hi; };   // below half the peak (|u| > half), above it
    std::vector<Shell> shells(width.table_dstar.size());
    for (auto &sh: shells)
        for (auto *side: {&sh.lo, &sh.hi}) {
            side->ref.assign(N_BINS, 0.0);
            side->ref_u.assign(N_BINS, 0.0);
        }
    // Each frame's points on the workers, then summed in frame order.
    struct Point { size_t shell; double u, x, ref; };   // |eps| / sigma, I / G (corrected), the reference intensity
    ReduceImagesInOrder<Point>(
        outcomes.size(), nthreads,
        [&](size_t i, std::vector<Point> &out) {
            const auto &o = outcomes[i];
            if (!o.image_scale_g || !(*o.image_scale_g > 0.0))
                return;
            if (reference_cell && !o.latt.GetUnitCell().is_close(*reference_cell, indexing.GetUnitCellDistTolerance(),
                                                                   indexing.GetUnitCellAngleTolerance_deg()))
                return;
            const Coord S0 = o.geom.GetScatteringVector();
            const double inv_lambda = 1.0 / o.geom.GetWavelength_A();
            std::vector<double> ref;
            reference.ForImage(i, o.stills, ref);
            for (size_t j = 0; j < o.stills.size(); ++j) {
                const auto &r = o.stills[j];
                if (r.on_ice_ring || !AcceptReflection(r, d_min_limit_, d_max_limit_) || !std::isfinite(r.I))
                    continue;
                if (!(ref[j] > 0.0))
                    continue;
                const Coord q = (o.latt.Astar() * static_cast<float>(r.h) + o.latt.Bstar() * static_cast<float>(r.k)
                                 + o.latt.Cstar() * static_cast<float>(r.l)) * static_cast<float>(width.radial_scale);
                const double dstar = VecLen(q.x, q.y, q.z);
                const double de = VecLen(q.x + S0.x, q.y + S0.y, q.z + S0.z) - inv_lambda;
                const double x = r.I * r.corr / *o.image_scale_g;
                if (!std::isfinite(x))
                    continue;
                // the table shell nearest in d*
                size_t k = std::upper_bound(width.table_dstar.begin(), width.table_dstar.end(), dstar)
                           - width.table_dstar.begin();
                if (k == width.table_dstar.size() || (k > 0 && dstar - width.table_dstar[k - 1] < width.table_dstar[k] - dstar))
                    k = k > 0 ? k - 1 : 0;
                out.push_back({k, std::fabs(de / std::sqrt(w.Sigma2(dstar, q.z))), x, ref[j]});
            }
        },
        [&](size_t, const std::vector<Point> &out) {
            for (const auto &p: out) {
                Shell &sh = shells[p.shell];
                Side &side = p.u > half ? sh.lo : sh.hi;
                ++sh.n;
                side.x += p.x;
                if (p.u < BALANCE_U_MAX) {
                    const size_t b = static_cast<size_t>(p.u / BALANCE_BIN);
                    side.ref[b] += p.ref;
                    side.ref_u[b] += p.ref * p.u;
                }
            }
        });
    // log(sum I / sum p_s I_ref) over the reflections below half the table's peak, less the same over those
    // above it; falls as s grows.
    auto gap = [](const Shell &sh, double s) {
        const auto m = [s](const Side &side) {
            double sum = 0.0;
            for (size_t b = 0; b < side.ref.size(); ++b)
                if (side.ref[b] > 0.0) {
                    const double u = side.ref_u[b] / side.ref[b];
                    sum += std::exp(-0.5 * u * u / (s * s)) * side.ref[b];
                }
            return sum;
        };
        const double m_lo = m(sh.lo), m_hi = m(sh.hi);
        if (!(sh.lo.x > 0.0 && m_lo > 0.0 && sh.hi.x > 0.0 && m_hi > 0.0))
            return std::numeric_limits<double>::quiet_NaN();
        return std::log(sh.lo.x / m_lo) - std::log(sh.hi.x / m_hi);
    };
    // Each shell on its own worker.
    std::vector<double> factor(shells.size(), NAN);
    ParallelFor(static_cast<int>(shells.size()), nthreads, [&](int k) {
        double lo = 1.0 / BALANCE_RANGE, hi = BALANCE_RANGE;
        const double g_lo = gap(shells[k], lo), g_hi = gap(shells[k], hi);
        if (shells[k].n < 400 || !(g_lo > 0.0) || !(g_hi < 0.0))
            return;
        for (int i = 0; i < 20; ++i) {   // the factor to 2e-6
            const double mid = std::sqrt(lo * hi);
            (gap(shells[k], mid) > 0.0 ? lo : hi) = mid;
        }
        factor[k] = std::sqrt(lo * hi);
    });
    RunWidth balanced = width;
    std::string table;
    for (size_t k = 0; k < shells.size(); ++k) {
        if (std::isnan(factor[k]))
            continue;
        balanced.table_s[k] *= factor[k];
        table += fmt::format(" {:.2f} A x{:.2f}", 1.0 / width.table_dstar[k], factor[k]);
    }
    Logger("StillsPartialityRefine").Info("Stills rocking width balanced on the partials, against resolution:{}",
                                          table.empty() ? " unchanged" : table);
    // Balanced shell by shell, the table can lose the order the physics gives it. A shell the partials cannot
    // balance (too few, or a factor outside the range) keeps the width it was measured with, and this evens it
    // with its neighbour where it falls below: taking the neighbour's factor instead stretched the curve over
    // shells nothing had measured it on, and the error model then put the run's scatter on the partials.
    std::vector<double> count(shells.size());
    for (size_t k = 0; k < shells.size(); ++k)
        count[k] = static_cast<double>(shells[k].n);
    PoolNonDecreasing(balanced.table_s, count);
    return balanced;
}

StillsPartialityRefine::CrystalPrior StillsPartialityRefine::RunPrior(const std::vector<CrystalFit> &fits) const {
    // The spread of a parameter over the crystals: the variance of the estimates less the median variance
    // they carry from their own data, floored at a small value (a crystal is never held exactly).
    auto spread = [&](auto value, auto variance, double floor) {
        std::vector<double> x, v;
        for (const auto &f: fits)
            if (f.refined && std::isfinite(variance(f)) && variance(f) > 0.0) {
                x.push_back(value(f));
                v.push_back(variance(f));
            }
        if (x.size() < 10)
            return floor;
        double mean = 0.0;
        for (double e: x)
            mean += e;
        mean /= static_cast<double>(x.size());
        double var = 0.0;
        for (double e: x)
            var += (e - mean) * (e - mean);
        var /= static_cast<double>(x.size() - 1);
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return std::max(floor, std::sqrt(std::max(0.0, var - v[v.size() / 2])));
    };
    const CrystalPrior prior{
        .sigma_eta = spread([](const CrystalFit &f) { return f.eta; },
                            [](const CrystalFit &f) { return f.var_eta; }, MIN_PRIOR_ETA),
        .sigma_ln_width = spread([](const CrystalFit &f) { return f.ln_width; },
                                 [](const CrystalFit &f) { return f.var_ln_width; }, MIN_PRIOR_LN_WIDTH)};
    Logger("StillsPartialityRefine").Info("Stills crystals differ in radial scale by {:.1e} and in rocking width "
                                          "by {:.0f}% (sd over the crystals, net of their own uncertainty)",
                                          prior.sigma_eta, 100.0 * prior.sigma_ln_width);
    return prior;
}

double StillsPartialityRefine::Run(std::vector<IntegrationOutcome> &outcomes, size_t nthreads,
                                   const std::optional<UnitCell> &reference_cell,
                                   const std::optional<RunWidth> &given_width,
                                   std::optional<RunWidth> *used_width,
                                   std::optional<CrystalPrior> *used_prior,
                                   StillsObservationStore *store) const {
    const auto &indexing = experiment_.GetIndexingSettings();
    auto merged_crystal = [&](const IntegrationOutcome &o) {
        return !reference_cell || o.latt.GetUnitCell().is_close(*reference_cell,
                                                                indexing.GetUnitCellDistTolerance(),
                                                                indexing.GetUnitCellAngleTolerance_deg());
    };
    if (nthreads == 0)
        nthreads = AvailableCpus();
    nthreads = std::max<size_t>(1, nthreads);

    // Where the frames were predicted through a curve measured before the image pass, the partialities use
    // that same curve. Measured again here, through windows that follow it, the width reads narrower at low
    // resolution (its constant term falls to about zero), and the merge it gave moved R-free against the
    // models by up to +-0.015 per run in both directions, where the one curve moved it by at most +0.008.
    std::optional<RunWidth> run_width = given_width;
    if (!run_width) {
        // A merge of a file that does not keep its width (an old _process.h5): measured here, on at most
        // WIDTH_MAX_FRAMES frames spread over the run.
        const size_t step = (outcomes.size() + WIDTH_MAX_FRAMES - 1) / WIDTH_MAX_FRAMES;
        double radial_scale = 1.0;
        for (int i = 0; i < 3; ++i)
            radial_scale = MeasureRadialScale(outcomes, reference_cell, radial_scale, step);
        Logger("StillsPartialityRefine").Info("Stills rocking curve centre: reciprocal lattice scaled by {:+.2e}",
                                              radial_scale - 1.0);
        run_width = MeasureRunWidth(outcomes, reference_cell, radial_scale, nullptr, step);
    }
    const double radial_scale = run_width ? run_width->radial_scale : 1.0;

    // The priors on a crystal's radial scale and width are the run's own spread of them: the first cycle
    // refines every crystal against loose priors, and the spread of those estimates less their own
    // uncertainty (method of moments) is how much crystals really differ. On an XFEL each shot has its
    // photon energy and the spread is large; on a monochromatic or a stable pink beam it comes out small,
    // and the crystals are held to the run's curve.
    CrystalPrior prior{.sigma_eta = settings_.max_eta, .sigma_ln_width = settings_.max_ln_width};
    std::vector<CrystalFit> fits(outcomes.size());
    Logger logger("StillsPartialityRefine");
    for (int outer = 0; outer < settings_.outer_iterations; ++outer) {
        // Reference full intensities from the current corrections (the crystals' own copy; the store is
        // brought up to them first).
        TimingMark merge_mark(logger, "stills partiality post-refine, reference merge");
        if (store)
            store->Refresh(outcomes, nthreads);
        const ImageReferences reference = store
            ? ImageReferences(MergeAll(experiment_, *store, outcomes, nthreads, reference_cell), hkl_key_generator_, *store)
            : ImageReferences(MergeAll(experiment_, outcomes, nthreads, reference_cell), hkl_key_generator_);
        merge_mark.Stop();
        if (outer == 0 && run_width) {
            TimingMark balance_mark(logger, "stills partiality post-refine, width balance");
            run_width = BalanceRunWidth(outcomes, reference, reference_cell, *run_width, nthreads);
        }

        TimingMark crystals_mark(logger, "stills partiality post-refine, crystals");
        std::atomic<size_t> next{0};
        auto worker = [&]() {
            std::vector<double> ref;
            size_t i = next.fetch_add(1);
            while (i < outcomes.size()) {
                if (merged_crystal(outcomes[i])) {
                    reference.ForImage(i, outcomes[i].stills, ref);
                    fits[i] = RefineOne(outcomes[i], ref, run_width, radial_scale, prior, outer > 0 ? &fits[i] : nullptr);
                } else
                    fits[i] = CrystalFit{};
                i = next.fetch_add(1);
            }
        };

        const size_t nt = std::min(nthreads, std::max<size_t>(1, outcomes.size()));
        if (nt <= 1) {
            worker();
        } else {
            std::vector<std::future<void>> futures;
            futures.reserve(nt);
            for (size_t t = 0; t < nt; ++t)
                futures.emplace_back(std::async(std::launch::async, worker));
            for (auto &f: futures)
                f.get();
        }

        if (outer == 0)
            prior = RunPrior(fits);
    }

    if (used_width)
        *used_width = run_width;
    if (used_prior)
        *used_prior = prior;

    double tilt_sum = 0.0;
    size_t tilt_n = 0;
    for (const auto &f: fits)
        if (f.refined) {
            tilt_sum += f.tilt_deg;
            ++tilt_n;
        }
    const double last_mean_tilt = tilt_n > 0 ? tilt_sum / static_cast<double>(tilt_n) : 0.0;
    return last_mean_tilt;
}

void StillsPartialityRefine::RefineAgainst(std::vector<IntegrationOutcome> &outcomes, size_t nthreads,
                                           const std::optional<UnitCell> &reference_cell,
                                           const std::vector<MergedReflection> &reference,
                                           const RunWidth &run_width, const CrystalPrior &prior) const {
    const auto &indexing = experiment_.GetIndexingSettings();
    const ImageReferences references(reference, hkl_key_generator_);
    const std::optional<RunWidth> width = run_width;
    ParallelFor(static_cast<int>(outcomes.size()), std::max<size_t>(1, nthreads), [&](int i) {
        auto &o = outcomes[i];
        if (!reference_cell || o.latt.GetUnitCell().is_close(*reference_cell, indexing.GetUnitCellDistTolerance(),
                                                             indexing.GetUnitCellAngleTolerance_deg())) {
            std::vector<double> ref;
            references.ForImage(i, o.stills, ref);
            RefineOne(o, ref, width, run_width.radial_scale, prior);
        }
    });
}
