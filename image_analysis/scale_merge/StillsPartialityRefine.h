// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <optional>
#include <vector>

#include "../../common/DiffractionExperiment.h"
#include "../../common/StillsRunWidth.h"
#include "../IntegrationOutcome.h"
#include "HKLKey.h"
#include "Merge.h"

class StillsObservationStore;

// Physical partiality post-refinement for STILLS (on by default; rugnux --simple-stills opts out).
//
// The default stills partiality is a frozen scalar-sigma Gaussian (or p == 1): p is set once at
// prediction and never optimised, and any attempt to free a per-image sigma jointly with the per-image
// scale G collapses (within one still the excitation-error spread is narrow, so a scalar sigma is
// degenerate with G). This class instead parametrises partiality by the crystal ORIENTATION - a small
// tilt (dpsi_x, dpsi_y) about the two axes perpendicular to the beam - shared by all of a crystal's
// reflections. A tilt moves each reflection's excitation error by an amount that depends on where the
// reflection sits on the pattern (one side of the Ewald sphere approaches, the opposite recedes), so it
// reshapes the SPATIAL pattern of partialities in a way a single G cannot mimic. That breaks the
// degeneracy that killed the scalar-sigma fit.
//
// Two more parameters per crystal, each held by a prior about the run: a radial scale eta of its
// reciprocal lattice (q -> (1 + eta) q, which moves the excitation error by about eta lambda d*^2 / 2 -
// on an XFEL the photon energy of the crystal's own shot, which spot positions cannot pin) and a scale of
// the run's rocking width (the crystal's own mosaicity and size). Both change p differently across
// resolution, so neither is degenerate with G. Their priors are not constants: the first cycle refines
// against loose ones, and the run's spread of the estimates, net of their own uncertainty, becomes the
// prior of the next (RunPrior) - large on SASE XFEL data, small on a monochromatic or stable pink beam.
//
// Because the integrated intensity I_obs is fixed, refining the tilt only recomputes the partiality
// analytically from the stored per-image lattice/geometry (q = A*.h + B*.k + C*.l, then
// dist_ewald = |q + S0| - 1/lambda, signed) - NO pixel re-integration. The loop is: merge -> per-crystal
// refine tilt, eta and width (G profiled out by the same robust IRLS ScaleOnTheFly uses) -> recompute p and
// image_scale_corr -> re-merge, iterated a few times. Mutates each reflection's `partiality` and
// `image_scale_corr` in place; the existing MergeOnTheFly then consumes the improved corrections. The
// width of the Gaussian partiality is the run's, measured once from the intensity-weighted excitation
// errors (MeasureRunWidth).
// Following Uervirojnangkoorn et al. (2015) eLife 4, e05421 (PRIME) and Sauter et al. (2014) Acta Cryst. D70, 3299-3309
class StillsPartialityRefine {
public:
    struct Settings {
        int outer_iterations = 2;      // merge <-> refine cycles
        int inner_iterations = 3;      // (solve G) <-> (refine tilt) alternations per crystal
        size_t min_reflections = 40;   // skip tilt refinement below this (anti-overfit on sparse crystals)
        double max_tilt_rad = 0.0175;  // hard bound on |dpsi| (~1 deg); indexing already refined orientation
        double prior_sigma_deg = 0.02; // soft prior pulling dpsi toward 0; tames weak-data overfit,
                                       // inert on strong data (well-supported tilts overcome it)
        double max_eta = 5e-3;         // bound on a crystal's radial scale |eta|, and its prior in the first cycle
        double max_ln_width = 1.1;     // the same for the log of its width scale (a factor of 3)
        double robust_k = 3.0;         // Cauchy loss scale (sigma units)
        double gamma_e = 0.0;          // angular width sigma(d*) = gamma_e*d* (0 = measure from data)
    };

    explicit StillsPartialityRefine(const DiffractionExperiment &x);

    // The run's rocking width (common/StillsRunWidth.h): the three-term formula, which the prediction
    // window uses, and the table in d* the partiality uses where it is not empty; measured from the
    // intensity-weighted excitation errors with the reciprocal lattice scaled by radial_scale (the curve's
    // centre, MeasureRadialScale); empty when the run has too few reflections to measure it.
    using RunWidth = StillsRunWidth;

    // Refine all crystals in place. Returns the mean |dpsi| applied (degrees), for diagnostics.
    // Only the crystals whose cell is close to reference_cell (all without one) are refined and make the
    // reference: the others are not merged. The partiality width is run_width where one is given (the
    // width the frames were predicted with), else measured here (MeasureRunWidth); the one used is put in
    // used_width where that is given.
    // The priors of a crystal's radial scale eta and log width scale (Gaussian, about 0).
    struct CrystalPrior {
        double sigma_eta, sigma_ln_width;
    };
    // used_prior, where given, gets the prior of Run's last cycle (the run's own spread).
    // store, where given, is the run's observations sorted by reflection (built with reference_cell): each
    // cycle's reference is merged from it, refreshed from the crystals first.
    double Run(std::vector<IntegrationOutcome> &outcomes, size_t nthreads,
               const std::optional<UnitCell> &reference_cell,
               const std::optional<RunWidth> &run_width = std::nullopt,
               std::optional<RunWidth> *used_width = nullptr,
               std::optional<CrystalPrior> *used_prior = nullptr,
               StillsObservationStore *store = nullptr) const;
    // Run's last cycle for crystals that come after it: each crystal refined against `reference` (a merge
    // of the crystals Run refined), with the width and the prior Run used. One fit per crystal.
    void RefineAgainst(std::vector<IntegrationOutcome> &outcomes, size_t nthreads,
                       const std::optional<UnitCell> &reference_cell,
                       const std::vector<MergedReflection> &reference, const RunWidth &run_width,
                       const CrystalPrior &prior) const;
    // window: the width the frames were predicted through (|dist_ewald| <= k times its formula at the
    // reflection's d*), where they were; without one each frame's window is taken as the largest excitation
    // error it predicted. frame_step: measured on every frame_step-th frame only.
    std::optional<RunWidth> MeasureRunWidth(const std::vector<IntegrationOutcome> &outcomes,
                                            const std::optional<UnitCell> &reference_cell,
                                            double radial_scale = 1.0,
                                            const RunWidth *window = nullptr,
                                            size_t frame_step = 1) const;

    // The run's radial scale of the reciprocal lattice (a wavelength or cell scale the spot positions cannot
    // see), measured from where the rocking curve is centred against d*^2: one step from radial_scale, so
    // call it a few times. Returns radial_scale unchanged when the run has too few reflections.
    double MeasureRadialScale(const std::vector<IntegrationOutcome> &outcomes,
                              const std::optional<UnitCell> &reference_cell, double radial_scale,
                              size_t frame_step = 1) const;

    // The most frames the run's rocking width (and its radial scale) is measured on, spread evenly over the
    // run: both measurements hold every observation they read in memory, and the image pass's sample (a tenth
    // of the run) its frames' full reflections too, which at millions of frames is more than any host has.
    static constexpr size_t WIDTH_MAX_FRAMES = 20000;

    // How far the run's spots move radially with their excitation error, as the relative spread s of the
    // radial scale of the reciprocal lattice (a photon-energy spread, or a cell spread) that would move them
    // so. A node off the Ewald sphere is recorded where the part of its smeared node that IS on the sphere
    // diffracts: along the radial share of its rocking width, that is where the photon energy that puts the
    // node on the sphere sends it. With the rocking width sigma (width's three-term formula) made of a radial
    // part s |q_z| and the rest, the expected move is that of a change of the beam's wavenumber by
    // dk / k = s^2 |q_z| eps / sigma^2 - fitted by least squares to where the strong spots were observed
    // against where they were predicted. Returns s^2; 0 when the run has too few strong spots.
    double MeasureRadialSpread(const std::vector<IntegrationOutcome> &outcomes, const RunWidth &width) const;

private:
    const DiffractionExperiment experiment_;
    const Settings settings_{};
    const HKLKeyGenerator hkl_key_generator_;
    const std::optional<double> d_min_limit_;
    const std::optional<double> d_max_limit_;
    const double min_partiality_;
    const float bandwidth_sigma_;

    // One crystal's refined model: |dpsi| in degrees, eta, ln width and the variances of the last two from
    // its own data (no prior). refined = false where only G (or nothing) was fitted.
    struct CrystalFit {
        bool refined = false;
        double psi_x = 0.0, psi_y = 0.0;   // the tilt, radians
        double tilt_deg = 0.0, eta = 0.0, ln_width = 0.0, var_eta = NAN, var_ln_width = NAN;
    };

    // Refine one crystal against its reflections' references (ImageReferences::ForImage, one per reflection),
    // from the model `start` left it with where there is one (the previous cycle's fit), else from the run's.
    CrystalFit RefineOne(IntegrationOutcome &outcome, std::span<const double> reference,
                         const std::optional<RunWidth> &run_width, double radial_scale,
                         const CrystalPrior &prior, const CrystalFit *start = nullptr) const;
    // The run's width table, each shell rescaled so that its weak and strong partials agree on the scale.
    RunWidth BalanceRunWidth(const std::vector<IntegrationOutcome> &outcomes, const ImageReferences &reference,
                             const std::optional<UnitCell> &reference_cell, const RunWidth &width,
                             size_t nthreads) const;
    // The run's spread of eta and ln width over the crystals, net of their own uncertainty.
    CrystalPrior RunPrior(const std::vector<CrystalFit> &fits) const;
};
