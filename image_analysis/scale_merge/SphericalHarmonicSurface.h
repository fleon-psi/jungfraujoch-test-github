// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <vector>

// A smooth multiplicative surface over directions, log A(u) = sum_lm theta_lm Y_lm(u) for l = 1..lmax,
// fitted by the correction-surface engine through fine direction cells: each cell carries the basis
// evaluated at its centre, and one round of the engine's per-cell statistics becomes one ridge-damped
// Gauss-Newton step on the coefficients. l = 0 is left out - the overall level is a null direction of
// every surface.
struct SphericalHarmonicBasis {
    int lmax = 0;
    int nterm = 0;                // (lmax + 1)^2 - 1
    int nz = 0, nphi = 0;         // the cell grid: nz equal-area bands in u.z, nphi sectors in azimuth
    std::vector<double> y;        // ncell x nterm, the basis at each cell's centre
    std::vector<double> prior;    // nterm, prior precision of each coefficient
    [[nodiscard]] int NCell() const { return nz * nphi; }
};

// Real spherical harmonics of the unit vector (x, y, z) for l = 1..lmax, in the order l, then
// m = -l..l, each scaled to unit rms over the sphere (so a coefficient is the rms amplitude of that
// component of log A). out holds (lmax + 1)^2 - 1 values.
void RealSphericalHarmonics(double x, double y, double z, int lmax, double *out);

// The cell grid and its basis. prior_sigma is the prior width of an l = 1 coefficient; a degree-l
// coefficient gets prior_sigma / l, so the surface is kept smooth where the data do not say otherwise.
SphericalHarmonicBasis MakeSphericalHarmonicBasis(int nz, int nphi, int lmax, double prior_sigma);

// The cell of unit vector (x, y, z) in that grid.
int SphericalHarmonicCell(const SphericalHarmonicBasis &basis, double x, double y, double z);

// One step of the fit. For each cell, ref2 is the Fisher information of its log factor and
// ref2 - cross the first-order residual (the correction-surface engine's per-cell sums); damping is
// added to each sampled cell's information, as the engine does. Updates theta and returns
// log A at every cell centre.
std::vector<double> SphericalHarmonicStep(const SphericalHarmonicBasis &basis, const std::vector<double> &ref2,
                                          const std::vector<double> &cross, double damping,
                                          std::vector<double> &theta);
