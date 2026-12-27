#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""refine_parity.py -- rugnux's refinement score against REFMAC's, term by term, on identical inputs.

For one model and one merged MTZ (F, SIGF, FreeR_flag) it scores the model as given, refining nothing, twice:

  * REFMAC 5.8, restrained setup at 0 cycles (`ncyc 0`, `refi bref iso`, riding hydrogens restored as REFMAC
    does by default), read from its log: R-work / R-free overall and in its 20 resolution bins, the overall
    scale and B, the anisotropic B, the bulk solvent's k_sol / B_sol, the FOM, -LL / -LLfree and the geometry
    (rmsd and rmsZ of bonds and angles);
  * rugnux --mode refine --refine-score-only on the same files, read from its report (REFINE_SCORE_* keys).

The two are printed side by side with their differences, and one JSON line goes to stdout for scripts.
REFMAC's anisotropic B is printed in the convention exp(-sum B_ij h_i h_j a*_i a*_j), rugnux's in
exp(-s^T B s / 4); the REFMAC numbers are multiplied by 4 here so that the two columns compare.

Per reflection, REFMAC's model amplitude on the input's scale is recovered from its output MTZ: the output F
is the input F times REFMAC's overall scale, so FC_ALL_LS * F_in / F_out is the model amplitude R is computed
with. With --per-reflection the R of each data subset (resolution bins) is recomputed from both programs'
model amplitudes on the same reflections, rugnux's being FC of its _refined_maps.mtz.

  refine_parity.py --rugnux build/rugnux/rugnux --workdir DIR [--d-min D] [--refmac-extra 'make hydr no'] [--gpu] model data.mtz
"""
import argparse
import json
import os
import re
import subprocess

import gemmi
import numpy as np

CCP4_SETUP = os.environ.get("CCP4_SETUP", "/opt/xtal/ccp4-9/bin/ccp4.setup-sh")


def ccp4_env():
    out = subprocess.run(["bash", "-c", f"source {CCP4_SETUP} >/dev/null 2>&1; env -0"], capture_output=True).stdout
    return dict(kv.split("=", 1) for kv in out.decode().split("\0") if "=" in kv)


def run_refmac(workdir, model, mtz, d_min, extra):
    keywords = "labin FP=F SIGFP=SIGF FREE=FreeR_flag\nncyc 0\nweight auto\nrefi bref iso\n" \
               "make newligand continue\nmake check none\n"
    if d_min:
        keywords += f"reso 999 {d_min:.3f}\n"
    keywords += "".join(line + "\n" for line in extra) + "end\n"
    log = os.path.join(workdir, "refmac.log")
    with open(log, "w") as fh:
        subprocess.run(["nice", "refmac5", "hklin", mtz, "xyzin", model,
                        "hklout", os.path.join(workdir, "refmac.mtz"), "xyzout", os.path.join(workdir, "refmac.pdb")],
                       input=keywords.encode(), stdout=fh, stderr=subprocess.STDOUT, cwd=workdir, env=ccp4_env())
    return parse_refmac(open(log, errors="replace").read())


def parse_refmac(text):
    num = lambda pat: float(re.search(pat, text, re.M).group(1))
    out = {"r_work": num(r"^Overall R factor\s+=\s+([\d.]+)"), "r_free": num(r"^Free R factor\s+=\s+([\d.]+)")}
    m = re.search(r"Overall\s+: scale =\s+([-\d.]+), B\s+=\s+([-\d.]+)", text)
    out["k_overall"], out["b_iso"] = float(m.group(1)), float(m.group(2))
    m = re.search(r"Partial structure\s+1: scale =\s+([-\d.]+), B\s+=\s+([-\d.]+)", text)
    if m:
        out["k_sol"], out["b_sol"] = float(m.group(1)), float(m.group(2))
    m = re.search(r"B11 =\s*([-\d.]+) B22 =\s*([-\d.]+) B33 =\s*([-\d.]+) B12 =\s*([-\d.]+) B13 =\s*([-\d.]+) "
                  r"B23 =\s*([-\d.]+)", text)
    out["b_aniso"] = [4 * float(m.group(i)) for i in range(1, 7)]
    m = re.search(r"^\s+0\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)"
                  r"\s+([\d.]+)", text, re.M)
    if m:
        (out["fom"], out["nll_work"], out["nll_free"], out["rmsd_bonds"], out["rmsz_bonds"], out["rmsd_angles"],
         out["rmsz_angles"]) = [float(m.group(i)) for i in range(3, 10)]
    table = text.split("M(4SSQ/LL) NR_used")[1].split("$$")[2]
    out["shells"] = []
    for line in table.strip().splitlines():
        v = line.split()
        out["shells"].append({"inv_d2": float(v[0]), "n_work": int(v[1]), "r_work": float(v[5]),
                              "n_free": int(v[7]), "r_free": float(v[10])})
    return out


def run_rugnux(rugnux, workdir, model, mtz, d_min, gpu=False):
    prefix = os.path.join(workdir, "rugnux")
    cmd = ["nice", rugnux, "--mode", "refine", "--refine-score-only", "--developer", "-N", "8", "-o", prefix,
           "--model", model] + ([] if gpu else ["--no-gpu"])
    if d_min:
        cmd += ["--refine-d-min", f"{d_min:.3f}"]
    subprocess.run(cmd + [mtz], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    text = open(prefix + "_report.txt").read()
    key = lambda k: re.search(rf"^{k}=\s*(.+)$", text, re.M).group(1).strip()
    out = {k: float(key("REFINE_SCORE_" + k.upper())) for k in
           ("r_work", "r_free", "k_overall", "b_iso", "k_sol", "b_sol", "nll_work", "nll_free", "fom",
            "rmsd_bonds", "rmsz_bonds", "rmsd_angles", "rmsz_angles")}
    out["b_aniso"] = [float(x) for x in key("REFINE_SCORE_B_ANISO").split()]
    out["mask_spacing"] = float(key("REFINE_SCORE_MASK_SPACING"))
    # REFMAC's bond rmsd counts the metal links among its bonds; rugnux reports them apart
    out["rmsd_bonds"] = float(key("REFINE_SCORE_RMSD_BONDS_ALL"))
    return out


def per_reflection(workdir, data_mtz):
    """R per resolution bin of both programs' model amplitudes on the reflections both score."""
    din = gemmi.read_mtz_file(data_mtz)
    ref = gemmi.read_mtz_file(os.path.join(workdir, "refmac.mtz"))
    rug = gemmi.read_mtz_file(os.path.join(workdir, "rugnux_refined_maps.mtz"))

    asu, gops = gemmi.ReciprocalAsu(din.spacegroup), din.spacegroup.operations()

    def table(mtz, labels):
        a = np.array(mtz, copy=False)
        cols = {c.label: i for i, c in enumerate(mtz.columns)}
        out = {}
        for row in a:
            h = tuple(asu.to_asu([int(x) for x in row[:3]], gops)[0])
            out[(h[0] + 512) * 1048576 + (h[1] + 512) * 1024 + h[2] + 512] = row[[cols[l] for l in labels]]
        return out
    t_in = table(din, ["F", "FreeR_flag"])
    t_ref = table(ref, ["F", "FC_ALL_LS"])
    t_rug = table(rug, ["FC"])
    rows = []
    for k, (fo_ref, fc_ref) in t_ref.items():
        if k in t_in and k in t_rug and fo_ref > 0 and np.isfinite(fc_ref):
            fo, flag = t_in[k]
            rows.append((k, fo, flag == 0, fc_ref * fo / fo_ref, t_rug[k][0], 0.0))
    rows = np.array(rows)
    if len(rows):
        h = rows[:, 0].astype(np.int64)
        hkl = np.stack([h // 1048576 - 512, (h // 1024) % 1024 - 512, h % 1024 - 512], axis=1)
        rows[:, 5] = [1 / din.cell.calculate_d(list(map(int, x))) ** 2 for x in hkl]
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("model")
    ap.add_argument("data")
    ap.add_argument("--rugnux", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--d-min", type=float, default=None)
    ap.add_argument("--refmac-extra", action="append", default=[])
    ap.add_argument("--no-refmac", action="store_true", help="reuse refmac.log in the workdir")
    ap.add_argument("--gpu", action="store_true", help="rugnux on the GPU (the default is its CPU engine)")
    args = ap.parse_args()
    os.makedirs(args.workdir, exist_ok=True)
    model, data = os.path.abspath(args.model), os.path.abspath(args.data)
    if args.no_refmac:
        ref = parse_refmac(open(os.path.join(args.workdir, "refmac.log"), errors="replace").read())
    else:
        ref = run_refmac(args.workdir, model, data, args.d_min, args.refmac_extra)
    rug = run_rugnux(args.rugnux, args.workdir, model, data, args.d_min, args.gpu)
    print(f"{'term':<14} {'REFMAC':>10} {'rugnux':>10} {'diff':>10}")
    for k in ("r_work", "r_free", "k_overall", "b_iso", "k_sol", "b_sol", "fom", "nll_work", "nll_free",
              "rmsd_bonds", "rmsz_bonds", "rmsd_angles", "rmsz_angles"):
        a, b = ref.get(k), rug.get(k)
        if a is None or b is None:
            continue
        print(f"{k:<14} {a:10.4f} {b:10.4f} {b - a:+10.4f}")
    print("b_aniso REFMAC(x4) " + " ".join(f"{x:7.2f}" for x in ref["b_aniso"]))
    print("b_aniso rugnux     " + " ".join(f"{x:7.2f}" for x in rug["b_aniso"]))
    rows = per_reflection(args.workdir, data)
    if len(rows):
        fo, free, fr, fg = rows[:, 1], rows[:, 2] > 0, rows[:, 3], rows[:, 4]
        print(f"same reflections ({len(rows)}): R-work REFMAC {np.abs(fo - fr)[~free].sum() / fo[~free].sum():.4f} "
              f"rugnux {np.abs(fo - fg)[~free].sum() / fo[~free].sum():.4f}; R-free REFMAC "
              f"{np.abs(fo - fr)[free].sum() / fo[free].sum():.4f} rugnux {np.abs(fo - fg)[free].sum() / fo[free].sum():.4f}")
        # by resolution, on the work set: R of each and the mean model amplitude of rugnux over REFMAC's
        s2 = rows[:, 5]
        edges = np.linspace(s2.min(), s2.max() + 1e-12, 11)
        print(f"{'d_max':>7} {'d_min':>7} {'n':>6} {'R_REFMAC':>9} {'R_rugnux':>9} {'<Fr/Fref>':>10}")
        for lo, hi in zip(edges[:-1], edges[1:]):
            sel = (s2 >= lo) & (s2 < hi) & ~free
            if sel.sum() == 0:
                continue
            print(f"{1 / np.sqrt(lo):7.2f} {1 / np.sqrt(hi):7.2f} {sel.sum():6d} "
                  f"{np.abs(fo - fr)[sel].sum() / fo[sel].sum():9.4f} {np.abs(fo - fg)[sel].sum() / fo[sel].sum():9.4f} "
                  f"{fg[sel].sum() / fr[sel].sum():10.4f}")
    ref_short = {k: v for k, v in ref.items() if k != "shells"}
    print("JSON " + json.dumps({"refmac": ref_short, "rugnux": rug, "refmac_shells": ref["shells"]}))


if __name__ == "__main__":
    main()
