// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

#include <Eigen/Dense>

// The partiality model of StillsPartialityRefine (see there): a reflection's base reciprocal vector q under a
// crystal's orientation tilt, radial scale and width scale, the derivatives of its partiality in them, and the
// per-crystal fit of the four. In a header so that the tests can hold the derivatives against finite differences
// and the fit against a plain Levenberg-Marquardt on the exact model.
namespace stills_partiality {

    inline double VecLen(double x, double y, double z) { return std::sqrt(x * x + y * y + z * z); }

    // The rocking width sigma^2 at a reflection of resolution d* (and |q_z|, for the bandwidth term): the
    // run's table where there is one - linear in d* between its shells, held beyond the outermost - else
    // the three-term formula.
    struct Width {
        double gamma0, gamma_e, bw;
        const std::vector<double> *table_dstar = nullptr, *table_s = nullptr;

        double Sigma2(double dstar, double qz) const {
            if (table_dstar && !table_dstar->empty()) {
                const auto &x = *table_dstar;
                const auto &y = *table_s;
                double s = y.front();
                if (dstar >= x.back())
                    s = y.back();
                else if (dstar > x.front()) {
                    const size_t i = std::upper_bound(x.begin(), x.end(), dstar) - x.begin();
                    s = y[i - 1] + (dstar - x[i - 1]) / (x[i] - x[i - 1]) * (y[i] - y[i - 1]);
                }
                return s * s;
            }
            const double sig_ang = gamma_e * dstar;
            const double sbw = bw * std::fabs(qz);
            return gamma0 * gamma0 + sig_ang * sig_ang + sbw * sbw;
        }

        // Sigma2 and its partial derivatives in d* and in q_z: the table's segment slope times 2 s (zero beyond its
        // ends, where the width is held), or the formula's two terms. segment is the table's segment d* was in the
        // last time (0 for none yet), kept up to date: the table is searched only when d* has left it.
        struct Sigma2AndGradient {
            double s2, ds2_ddstar, ds2_dqz;
        };
        Sigma2AndGradient Sigma2WithGradient(double dstar, double qz, size_t &segment) const {
            if (table_dstar && !table_dstar->empty()) {
                const auto &x = *table_dstar;
                const auto &y = *table_s;
                if (!(dstar > x.front()))
                    return {y.front() * y.front(), 0.0, 0.0};
                if (dstar >= x.back())
                    return {y.back() * y.back(), 0.0, 0.0};
                if (!(segment > 0 && segment < x.size() && x[segment - 1] <= dstar && dstar < x[segment]))
                    segment = std::upper_bound(x.begin(), x.end(), dstar) - x.begin();
                const size_t i = segment;
                const double s = y[i - 1] + (dstar - x[i - 1]) / (x[i] - x[i - 1]) * (y[i] - y[i - 1]);
                const double slope = (y[i] - y[i - 1]) / (x[i] - x[i - 1]);
                return {s * s, 2.0 * s * slope, 0.0};
            }
            return {Sigma2(dstar, qz), 2.0 * gamma_e * gamma_e * dstar, 2.0 * bw * bw * qz};
        }
    };

    // The rotation by the angle-axis vector (psi_x, psi_y, 0) as a matrix (Rodrigues), so that one tilt
    // is applied to all the reflections of a crystal by a matrix product each.
    inline std::array<double, 9> TiltMatrix(double psi_x, double psi_y) {
        const double theta = std::sqrt(psi_x * psi_x + psi_y * psi_y);
        if (theta < 1e-15)
            return {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        const double kx = psi_x / theta, ky = psi_y / theta;
        const double c = std::cos(theta), s = std::sin(theta), t = 1.0 - c;
        return {c + t * kx * kx, t * kx * ky, s * ky,
                t * kx * ky, c + t * ky * ky, -s * kx,
                -s * ky, s * kx, c};
    }

    // The right Jacobian of SO(3) at the angle-axis vector psi = (psi_x, psi_y, 0): to first order
    // R(psi + d) q = R(psi) (q + (Jr d) x q), so d(R q) / d psi_k = R ((Jr e_k) x q).
    // Jr = I - (1 - cos t) / t^2 [psi]x + (t - sin t) / t^3 [psi]x^2, t = |psi|, [psi]x^2 = psi psi^T - t^2 I.
    inline std::array<double, 9> RightJacobian(double psi_x, double psi_y) {
        const double t2 = psi_x * psi_x + psi_y * psi_y, t = std::sqrt(t2);
        double a, b;   // (1 - cos t) / t^2 and (t - sin t) / t^3, by their series where t is small
        if (t < 1e-4) {
            a = 0.5 - t2 / 24.0;
            b = 1.0 / 6.0 - t2 / 120.0;
        } else {
            a = (1.0 - std::cos(t)) / t2;
            b = (t - std::sin(t)) / (t2 * t);
        }
        const std::array<double, 9> K = {0.0, 0.0, psi_y, 0.0, 0.0, -psi_x, -psi_y, psi_x, 0.0};
        const std::array<double, 9> K2 = {psi_x * psi_x - t2, psi_x * psi_y, 0.0,
                                          psi_x * psi_y, psi_y * psi_y - t2, 0.0,
                                          0.0, 0.0, -t2};
        std::array<double, 9> J{};
        for (int i = 0; i < 9; ++i)
            J[i] = (i % 4 == 0 ? 1.0 : 0.0) - a * K[i] + b * K2[i];
        return J;
    }

    // A crystal's model of its partialities: the orientation tilt (psi_x, psi_y) about the two axes
    // perpendicular to the beam, a radial scale eta of its reciprocal lattice (q -> (1 + eta) q: a
    // wavelength or a cell a little off for this crystal - on an XFEL the photon energy of its shot) and a
    // scale exp(ln_width) of the run's rocking width (a crystal's own mosaicity or domain size).
    // Per-crystal mosaicity and lattice scale in post-refinement, following Uervirojnangkoorn et al. (2015)
    // eLife 4, e05421 and Sauter et al. (2014) Acta Cryst. D70, 3299-3309.
    struct CrystalModel {
        double psi_x = 0.0, psi_y = 0.0, eta = 0.0, ln_width = 0.0;
        double width2 = 1.0;   // exp(2 ln_width), the factor on the run's sigma^2
    };
    inline CrystalModel MakeCrystalModel(double psi_x, double psi_y, double eta, double ln_width) {
        return {psi_x, psi_y, eta, ln_width, std::exp(2.0 * ln_width)};
    }

    // The partiality of a reflection whose base reciprocal vector is q under a crystal model. Mirrors
    // BraggPrediction: dist_ewald = |S| - 1/lambda with S = q' + S0, q' = (1 + eta) R(psi) q, and
    // p = exp(-dist_ewald^2 / 2 sigma^2), sigma = exp(ln_width) sigma_run(d*).
    struct PartialityModel {
        double s0x, s0y, s0z, inv_lambda;
        Width width;

        double At(const std::array<double, 9> &R, const CrystalModel &m, double qx0, double qy0, double qz0) const {
            const double f = 1.0 + m.eta;
            const double qx = f * (R[0] * qx0 + R[1] * qy0 + R[2] * qz0);
            const double qy = f * (R[3] * qx0 + R[4] * qy0 + R[5] * qz0);
            const double qz = f * (R[6] * qx0 + R[7] * qy0 + R[8] * qz0);
            const double de = VecLen(qx + s0x, qy + s0y, qz + s0z) - inv_lambda;
            const double sig2 = width.Sigma2(VecLen(qx, qy, qz), qz) * m.width2;
            if (!(sig2 > 0.0))
                return 1.0;
            return std::exp(-0.5 * de * de / sig2);
        }

        // What the partiality depends on besides the width scale, and its derivatives in (psi_x, psi_y, eta), for
        // the reflections whose base reciprocal vectors are the columns (qx, qy, qz), under R = TiltMatrix(psi),
        // Jr = RightJacobian(psi) and f = 1 + eta: the excitation error de = |S| - 1/lambda, S = q' + S0, and the
        // run's sigma^2 s2 = Sigma2(|q'|, q'_z), so that p = exp(-de^2 / (2 s2 width2)). d(de) = S . dq' / |S|,
        // with dq' / d psi_k = f R ((Jr e_k) x q) = f (R Jr e_k) x (R q) and dq' / d eta = R q; s2 changes with q'
        // through the width's table or formula (|q'| does not change with the tilt). Column by column, so that
        // it vectorises; segment as in Width::Sigma2WithGradient, one per reflection.
        struct Excitation {
            Eigen::ArrayXd de, s2;
            Eigen::MatrixXd dde, ds2;   // N x 3
        };
        Excitation Excite(const std::array<double, 9> &R, const std::array<double, 9> &Jr, double f,
                          const Eigen::ArrayXd &qx, const Eigen::ArrayXd &qy, const Eigen::ArrayXd &qz,
                          std::vector<size_t> &segment) const {
            const Eigen::ArrayXd ux = R[0] * qx + R[1] * qy + R[2] * qz;   // R q
            const Eigen::ArrayXd uy = R[3] * qx + R[4] * qy + R[5] * qz;
            const Eigen::ArrayXd uz = R[6] * qx + R[7] * qy + R[8] * qz;
            const Eigen::ArrayXd sx = f * ux + s0x, sy = f * uy + s0y, sz = f * uz + s0z;
            const Eigen::ArrayXd ns = (sx.square() + sy.square() + sz.square()).sqrt();
            const Eigen::ArrayXd dstar = f * (ux.square() + uy.square() + uz.square()).sqrt();

            const size_t n = qx.size();
            Eigen::ArrayXd s2(n), ds2_ddstar(n), ds2_dqz(n);
            for (size_t i = 0; i < n; ++i) {
                const auto w = width.Sigma2WithGradient(dstar(i), f * uz(i), segment[i]);
                s2(i) = w.s2;
                ds2_ddstar(i) = w.ds2_ddstar;
                ds2_dqz(i) = w.ds2_dqz;
            }

            Excitation e{.de = ns - inv_lambda, .s2 = s2, .dde = Eigen::MatrixXd(n, 3), .ds2 = Eigen::MatrixXd(n, 3)};
            for (int k = 0; k < 2; ++k) {
                // c = R Jr e_k; dq' / d psi_k = f c x u
                const double cx = R[0] * Jr[k] + R[1] * Jr[3 + k] + R[2] * Jr[6 + k];
                const double cy = R[3] * Jr[k] + R[4] * Jr[3 + k] + R[5] * Jr[6 + k];
                const double cz = R[6] * Jr[k] + R[7] * Jr[3 + k] + R[8] * Jr[6 + k];
                const Eigen::ArrayXd dz = f * (cx * uy - cy * ux);
                e.dde.col(k) = ((sx * (f * (cy * uz - cz * uy)) + sy * (f * (cz * ux - cx * uz)) + sz * dz) / ns).matrix();
                e.ds2.col(k) = (ds2_dqz * dz).matrix();
            }
            // d* = f |q|
            e.dde.col(2) = ((sx * ux + sy * uy + sz * uz) / ns).matrix();
            e.ds2.col(2) = (ds2_ddstar * dstar / f + ds2_dqz * uz).matrix();
            return e;
        }
    };

    // A crystal's reflections reduced to the physical partiality fit, as columns (one entry per accepted
    // reflection): the base reciprocal vector q (crystal frame at the stored per-image orientation), the reference
    // full intensity, the measured intensity, the reciprocal of the prescaling correction (the factor that turns a
    // true intensity back into counts), the measured variance and its background part, and the weight the model is
    // refined with. dist_ewald / partiality are recomputed from q under the refined model.
    struct FitObservations {
        Eigen::ArrayXd qx, qy, qz;
        Eigen::ArrayXd Iref;
        Eigen::ArrayXd Iobs;
        Eigen::ArrayXd inv_corr;   // 1 / (prescaling_corr * qe_corr * flight_corr)
        Eigen::ArrayXd sigma2;
        Eigen::ArrayXd var_bkg;
        Eigen::ArrayXd weight;     // 1 / sqrt(variance at the current model), set with each G

        Eigen::Index size() const { return qx.size(); }
        void resize(Eigen::Index n) {
            for (Eigen::ArrayXd *c: {&qx, &qy, &qz, &Iref, &Iobs, &inv_corr, &sigma2, &var_bkg, &weight})
                c->conservativeResize(n);
        }
    };

    // Refine the crystal model holding the scale G fixed (StillsPartialityRefine.cpp). Returns false when the
    // cost cannot be evaluated, leaving the model as it came in; else variance gets the inverse of the data's
    // normal matrix at the result and p the observations' partialities there.
    bool RefineCrystal(const FitObservations &obs, const PartialityModel &model, double G, double robust_k,
                       const std::array<double, 4> &inv_sigma_prior, const std::array<double, 4> &bound,
                       CrystalModel &crystal, std::array<double, 4> &variance, Eigen::ArrayXd &p);
}
