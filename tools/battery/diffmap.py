#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""diffmap.py -- a light - dark difference map of a split run, read at known sites.

The two group merges of one rugnux split run (RUGNUX_SPLIT.md) are read on their common reflections
to a resolution; F_light is scaled to F_dark shell by shell; the difference F_light - F_dark takes the
phase of the dark model's Fc (gemmi, the model as deposited, no solvent); the map is in units of its
own rms over the cell. Reported: the most positive and most negative value within 3 A of the atoms of
each site, per chain and pooled, and the largest |value| anywhere in the cell with the atom nearest
to it. The same on a null pair (two halves of the dark) says what the noise reaches.

  diffmap.py --model dark.pdb --d-min 2.0 --site "Glu215=//A/215/CD,OE1,OE2" [--site ...] LIGHT.mtz DARK.mtz

A site is NAME=SELECTION[;SELECTION], gemmi selection syntax ("(5AD)" a residue name, "//A/215/CD,OE1,OE2"
chain, residue number and atom names). The still battery's time-resolved sets call score() directly.
gemmi and numpy only.
"""
import argparse
import json

import gemmi
import numpy as np

SHELLS = 20       # resolution shells of the light-to-dark scale, equal reflection counts
RADIUS = 3.0      # A around a site's atoms
SAMPLE_RATE = 4   # grid points per d_min


def amplitudes(path):
    """{(h, k, l): F} of a rugnux merge, without the reflections whose F is missing (NaN)."""
    mtz = gemmi.read_mtz_file(path)
    return {tuple(h): f for h, f in zip(mtz.make_miller_array().tolist(), mtz.column_with_label("F").array)
            if f == f}


def common(light, dark, cell, d_min):
    """hkl, F_light, F_dark of the reflections both merges hold, to d_min (in the model's cell)."""
    hkl = np.array([h for h in light if h in dark], dtype=np.int32)
    d = cell.calculate_d_array(hkl)
    keep = d >= d_min
    hkl = hkl[keep]
    return hkl, np.array([light[tuple(h)] for h in hkl]), np.array([dark[tuple(h)] for h in hkl]), d[keep]


def scaled(f_light, f_dark, d):
    """F_light brought onto F_dark's scale shell by shell (sum F_dark / sum F_light per shell)."""
    order = np.argsort(-d)
    out = np.empty_like(f_light)
    for shell in np.array_split(order, SHELLS):
        out[shell] = f_light[shell] * f_dark[shell].sum() / f_light[shell].sum()
    return out


def model_phases(st, hkl, d_min):
    """Phase (radians) of the model's Fc at each hkl: the density on a grid, Fourier transformed."""
    dc = gemmi.DensityCalculatorX()
    dc.d_min = d_min
    dc.rate = 1.5
    dc.set_grid_cell_and_spacegroup(st)
    dc.put_model_density_on_grid(st[0])
    fc = gemmi.transform_map_to_f_phi(dc.grid, half_l=True)
    return np.array([np.angle(fc.get_value(int(h), int(k), int(l))) for h, k, l in hkl])


def difference_map(st, hkl, delta_f, phase):
    data = gemmi.ComplexAsuData(st.cell, st.find_spacegroup(), hkl,
                                (delta_f * np.exp(1j * phase)).astype(np.complex64))
    data.ensure_asu()
    return data.transform_f_phi_to_map(sample_rate=SAMPLE_RATE)


def site_positions(st, selections):
    """{chain: [positions]} of the atoms the selections pick, and "all" where there is more than one chain."""
    out = {}
    for s in selections:
        sel = gemmi.Selection(s)
        for model in sel.models(st):
            for chain in sel.chains(model):
                for res in sel.residues(chain):
                    for atom in sel.atoms(res):
                        out.setdefault(chain.name, []).append(atom.pos)
    if len(out) > 1:
        out["all"] = [p for v in out.values() for p in v]
    return out


def extremes(grid, arr, rms, cell, positions):
    """(most positive, most negative) grid value within RADIUS of any of the positions, in rms units."""
    orth = np.array(cell.orth.mat.tolist())
    n = np.array([grid.nu, grid.nv, grid.nw])
    reach = np.ceil(RADIUS * np.array([cell.reciprocal().a, cell.reciprocal().b, cell.reciprocal().c]) * n).astype(int)
    taken = set()
    for p in positions:
        f = cell.fractionalize(p)
        centre = np.array([f.x, f.y, f.z]) * n
        lo = np.floor(centre - reach).astype(int)
        idx = np.stack(np.meshgrid(*[np.arange(lo[i], lo[i] + 2 * reach[i] + 1) for i in range(3)],
                                   indexing="ij"), -1).reshape(-1, 3)
        xyz = (idx / n) @ orth.T
        near = np.linalg.norm(xyz - np.array([p.x, p.y, p.z]), axis=1) <= RADIUS
        taken.update(map(tuple, (idx[near] % n).tolist()))
    values = arr[tuple(np.array(sorted(taken)).T)] / rms
    return float(values.max()), float(values.min())


def nearest_atom(st, grid, index):
    """'chain/RESnum/atom d A' for the model atom nearest a grid point."""
    u, v, w = index
    pos = st.cell.orthogonalize(gemmi.Fractional(u / grid.nu, v / grid.nv, w / grid.nw))
    mark = gemmi.NeighborSearch(st[0], st.cell, 6).populate().find_nearest_atom(pos)
    if mark is None:
        return "no atom within 6 A"
    cra = mark.to_cra(st[0])
    return (f"{cra.chain.name}/{cra.residue.name}{cra.residue.seqid.num}/{cra.atom.name} "
            f"{st.cell.find_nearest_image(pos, cra.atom.pos).dist():.1f} A")


def score(light_mtz, dark_mtz, model, d_min, sites):
    """The map of light minus dark at d_min, read at the sites ({name: [selection, ...]}): per site and
    chain {"pos", "neg"} in rms units, plus the map's reflection count, R between the scaled amplitudes,
    rms, and its largest |value| with the atom nearest to it."""
    st = gemmi.read_structure(model)
    st.setup_entities()
    hkl, f_light, f_dark, d = common(amplitudes(light_mtz), amplitudes(dark_mtz), st.cell, d_min)
    f_light = scaled(f_light, f_dark, d)
    grid = difference_map(st, hkl, f_light - f_dark, model_phases(st, hkl, d_min))
    arr = np.array(grid, copy=False)
    rms = float(arr.std())
    peak = np.unravel_index(np.abs(arr).argmax(), arr.shape)
    out = {"n_refl": int(len(hkl)), "d_min": d_min, "r_iso": float(np.abs(f_light - f_dark).sum() / f_dark.sum()),
           "rms": rms, "cell_max": float(arr[peak] / rms), "cell_max_at": nearest_atom(st, grid, peak), "sites": {}}
    for name, selections in sites.items():
        out["sites"][name] = {}
        for chain, positions in site_positions(st, selections).items():
            pos, neg = extremes(grid, arr, rms, st.cell, positions)
            out["sites"][name][chain] = {"pos": pos, "neg": neg, "atoms": len(positions)}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--model", required=True)
    ap.add_argument("--d-min", type=float, required=True)
    ap.add_argument("--site", action="append", default=[], help="NAME=SELECTION[;SELECTION]")
    ap.add_argument("light")
    ap.add_argument("dark")
    a = ap.parse_args()
    sites = {s.split("=", 1)[0]: s.split("=", 1)[1].split(";") for s in a.site}
    print(json.dumps(score(a.light, a.dark, a.model, a.d_min, sites), indent=1))


if __name__ == "__main__":
    main()
