#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""anomalous_fixed.py -- the anomalous signal of two or more rugnux merges of the same data, read with
everything but the merged Bijvoet differences held fixed.

Why: rugnux's own anomalous numbers depend on the sigmas of the merge. F(+) and F(-) come from the
French-Wilson treatment, which shrinks a weak amplitude by its sigma, and the sigma-weighted map weighs by
them directly. A change that only rescales the sigmas therefore moves ANOMALOUS_SCATTERER_MEAN_SIGMA and
the sites' heights although the measured differences did not change. An error-model,
rejection or weighting change cannot be judged on them.

What is held fixed, all taken from the reference arm (the first): the model and its phases (p_model.cif,
PHIC of p_maps.mtz), the weight of every reflection (the shell-ratio weight of rugnux's weighted map, from
the reference's F(+), F(-) and their sigmas) and the gain that turns an intensity difference into an
amplitude difference: the reference's own (F(+) - F(-)) / (I(+) - I(-)), its French-Wilson treatment as a
straight line through its two mates, kept between 0 and the 1 / (F(+) + F(-)) of a strong reflection.
What an arm contributes: its I(+) - I(-), nothing else. The coefficient is

    w_ref * gain_ref * (I(+) - I(-))_arm   on the phase PHIC_ref - 90 degrees,

on the reflections every arm holds, and the map is read at the model's atoms from phosphorus up with
cubic interpolation, in units of its rms. For the reference arm itself this is rugnux's weighted map
(ANOMALOUS_SCATTERER_MEAN_SIGMA from 1.0.3 on, but for the few reflections whose gain was clipped).

    anomalous_fixed.py REFERENCE ARM [ARM ...]             each a rugnux output prefix (.../p), or a
                                                           directory holding p.mtz, p_maps.mtz, p_model.cif
    anomalous_fixed.py --runs BASE_RUN TEST_RUN [--only a,b]   two battery run directories, every set of both

Prints, per set, the mean height per arm and its ratio to the reference. An arm with the reference's
intensities and any sigmas reads 1.000 by construction. The arms must be in one space group and
indexing: a set whose arms differ is skipped and said so. gemmi and numpy only.
"""
import argparse
import os

import gemmi
import numpy as np

SCATTERER_MIN_Z = 15     # phosphorus: as rugnux counts the model's anomalous scatterers
SHELL_PAIRS = 500        # the shells of the weight, as rugnux cuts them (AnomalousDifferenceWeights)
MIN_SHELLS, MAX_SHELLS = 5, 20


def prefix(arm):
    return os.path.join(arm, "p") if os.path.isdir(arm) else arm


def columns(path, labels):
    """{(h, k, l): row of the labelled columns} of an MTZ, with its cell and space group."""
    mtz = gemmi.read_mtz_file(path)
    data = np.column_stack([mtz.column_with_label(label).array for label in labels])
    return dict(zip(map(tuple, mtz.make_miller_array().tolist()), data)), mtz.cell, mtz.spacegroup


def shell_ratio_weights(inv_d2, difference, variance):
    """w = <dF^2>_shell / (<dF^2>_shell + sigma_dF^2), shells of equal count in resolution order."""
    n = len(difference)
    order = np.lexsort((np.arange(n), inv_d2))
    shells = min(max(n // SHELL_PAIRS, MIN_SHELLS), MAX_SHELLS)
    weight = np.empty(n)
    for s in range(shells):
        ix = order[s * n // shells:(s + 1) * n // shells]
        mean_square = np.mean(difference[ix] ** 2)
        weight[ix] = mean_square / (mean_square + variance[ix])
    return weight


def score(arms):
    """Mean height at the reference model's anomalous scatterers for each arm, or a string saying why not."""
    ref = prefix(arms[0])
    amplitudes, cell, sg = columns(ref + ".mtz", ["F(+)", "SIGF(+)", "F(-)", "SIGF(-)", "I(+)", "I(-)"])
    phases, _, _ = columns(ref + "_maps.mtz", ["PHIC"])
    intensities = []
    for arm in arms:
        i, _, arm_sg = columns(prefix(arm) + ".mtz", ["I(+)", "I(-)"])
        if arm_sg.hm != sg.hm:
            return f"space groups differ ({sg.hm}, {arm_sg.hm})"
        intensities.append(i)
    ops = sg.operations()
    hkl = [h for h, row in amplitudes.items()
           if h in phases and np.isfinite(row).all() and row[4] != row[5] and np.isfinite(phases[h][0])
           and not ops.is_reflection_centric(h) and all(h in i and np.isfinite(i[h]).all() for i in intensities)]
    model = gemmi.read_structure(ref + "_model.cif")
    sites = [a.pos for ch in model[0] for res in ch for a in res if a.element.atomic_number >= SCATTERER_MIN_Z]
    if not sites or len(hkl) < MIN_SHELLS:
        return "no anomalous scatterer in the model" if not sites else "no Bijvoet pairs in common"
    f = np.array([amplitudes[h] for h in hkl])
    miller = np.array(hkl, dtype=np.int32)
    weight = shell_ratio_weights(cell.calculate_1_d2_array(miller), f[:, 0] - f[:, 2], f[:, 1] ** 2 + f[:, 3] ** 2)
    gain = np.clip((f[:, 0] - f[:, 2]) / (f[:, 4] - f[:, 5]), 0, 1 / (f[:, 0] + f[:, 2]))
    phase = np.exp(1j * (np.deg2rad([phases[h][0] for h in hkl]) - np.pi / 2))
    heights = []
    for i in intensities:
        d_i = np.array([i[h][0] - i[h][1] for h in hkl])
        asu = gemmi.ComplexAsuData(cell, sg, miller, (weight * gain * d_i * phase).astype(np.complex64))
        grid = asu.transform_f_phi_to_map(sample_rate=3.0)
        rms = np.sqrt(np.mean(np.square(grid.array, dtype=np.float64)))
        heights.append(float(np.mean([grid.tricubic_interpolation(p) for p in sites]) / rms))
    return heights


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("arms", nargs="*", help="rugnux output prefixes or directories, the reference first")
    ap.add_argument("--runs", nargs=2, metavar=("BASE_RUN", "TEST_RUN"), help="two battery run directories")
    ap.add_argument("--only", help="with --runs: these sets only, comma separated")
    args = ap.parse_args()
    if args.runs:
        base, test = (os.path.join(r, "work") for r in args.runs)
        sets = sorted((arm, s) for arm in os.listdir(base) for s in os.listdir(os.path.join(base, arm))
                      if os.path.exists(os.path.join(test, arm, s, "p_maps.mtz"))
                      and os.path.exists(os.path.join(base, arm, s, "p_maps.mtz")))
        if args.only:
            sets = [x for x in sets if x[1] in args.only.split(",")]
        jobs = [(s, [os.path.join(base, arm, s), os.path.join(test, arm, s)]) for arm, s in sets]
    else:
        jobs = [(os.path.basename(os.path.dirname(os.path.abspath(prefix(args.arms[0])))), args.arms)]
    print(f"{'set':28s} reference  arms (ratio to the reference)")
    for name, arms in jobs:
        try:
            result = score(arms)
        except (OSError, RuntimeError, AttributeError) as e:   # a file or a column is missing
            result = str(e)
        if isinstance(result, str):
            print(f"{name:28s} skipped: {result}")
            continue
        print(f"{name:28s} {result[0]:9.2f}  " + "  ".join(f"{h:6.2f} ({h / result[0]:.3f})" if result[0] != 0
                                                             else f"{h:6.2f}" for h in result[1:]))


if __name__ == "__main__":
    main()
