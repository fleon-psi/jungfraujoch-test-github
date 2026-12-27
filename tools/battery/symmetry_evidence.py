#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""symmetry_evidence.py -- an independent space-group assessment of one open-arm set by established
programs (CCP4: POINTLESS, AIMLESS, CTRUNCATE, ZANUDA), kept with the battery as
tools/battery/symmetry/<id>/.

For a set whose symmetry rugnux and the deposition disagree about, two data sets are examined
against the deposited model:

  (a) rugnux's own observations: the battery run's binary is run again on the set with the run's
      command and the unmerged export on (it changes no output: p.hkl must equal the run's), then
        POINTLESS  on the unmerged observations: Laue group, space group, their probabilities;
        POINTLESS  with the deposited model as reference: the observations reindexed to the
                   model's setting and group (its alternative-indexing table is kept);
        AIMLESS    scales and merges them in the deposited group to rugnux's d_min;
        CTRUNCATE  amplitudes;
        free set   chosen per orbit of the LATTICE's holohedry and Friedel, so that a reflection and
                   every mate a higher or a twin-related group could add are in the same set - a
                   free set made in the deposited group alone is part-shared with the work set of
                   the higher group. SEEDS such sets, as ZANUDA's verdict can move with the free set;
        ZANUDA     with the deposited model, once per free set.
  (b) the depositor's structure factors, as model_check.py reads them (amplitudes and the
      depositor's free set, in the model's cell and group): POINTLESS and ZANUDA.
  and, for both, the reflections along each cell axis (axial_reflections.txt), the screw evidence.

ZANUDA (Lebedev & Isupov (2014) Acta Cryst. D70, 2430-2443) refines the model in the subgroups of
the pseudo-symmetric group the MODEL obeys (operators within 3 A C-alpha r.m.s.d.) and picks the
highest symmetry whose refinement statistics hold up, so it can only offer a higher group the
deposited coordinates nearly obey; where they obey none, its verdict says nothing about the higher
group. POINTLESS: Evans (2011) Acta Cryst. D67, 282-292.

The logs are written to OUT with local paths and clock times removed. What they mean is a human's
call: OUT/summary.md is written by hand.

  symmetry_evidence.py RUN ID WORK OUT [--lock FILE] [--seeds N] [--cache DIR] [--logs-only]

RUN is a battery run directory, WORK an empty scratch directory, OUT tools/battery/symmetry/<ID>.
--lock FILE runs rugnux under `flock FILE` (the GPU queue); --logs-only writes OUT again from a
finished WORK. Needs CCP4 (model_check.CCP4_SETUP).
"""
import argparse
import hashlib
import json
import os
import re
import shlex
import subprocess

import gemmi
import numpy as np

import model_check


def run(cmd, cwd, log, stdin=""):
    with open(os.path.join(cwd, log), "w") as fh:
        subprocess.run(cmd, input=stdin, text=True, stdout=fh, stderr=subprocess.STDOUT, cwd=cwd,
                       env=model_check.ccp4_env())


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def rerun_rugnux(run_dir, set_id, work, lock):
    """The run's own command on the set again, with the unmerged export on (a WORK that already
    holds that re-run is reused); returns the run's d_min."""
    row = next(r for r in json.load(open(os.path.join(run_dir, "results.json")))
               if r["set"] == set_id and r["arm"] == "open")
    if os.path.exists(os.path.join(work, "p_unmerged.mtz")):
        return row["d_min"]
    tok = shlex.split(row["cmd"])
    args = [t for t in tok[next(i for i, t in enumerate(tok) if t.endswith("/rugnux")) + 1:]
            if t != "--no-export-unmerged"]
    cmd = [os.path.join(run_dir, "bin", "rugnux")] + args
    if lock:
        cmd = ["flock", lock] + cmd
    with open(os.path.join(work, "rugnux.log"), "w") as fh:
        subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=work)
    if md5(os.path.join(work, "p.hkl")) != md5(os.path.join(run_dir, "work", "open", set_id, "p.hkl")):
        raise RuntimeError(f"{set_id}: the re-run's p.hkl differs from the battery run's")
    return row["d_min"]


def add_free_flags(hklin, hklout, seed):
    """FreeR_flag 0..19 (0 = free) per orbit of the lattice holohedry and Friedel."""
    mtz = gemmi.read_mtz_file(hklin)
    ops = gemmi.find_lattice_symmetry(mtz.cell, mtz.spacegroup.centring_type(), 3.0)

    def flag(h):
        orbit = []
        for op in ops.sym_ops:
            m = op.apply_to_hkl(h)
            orbit += [tuple(m), tuple(-x for x in m)]
        return int(hashlib.md5(f"{seed}{max(orbit)}".encode()).hexdigest(), 16) % 20

    col = mtz.add_column("FreeR_flag", "I", dataset_id=0)
    data = np.array(mtz, copy=True)
    data[:, col.idx] = [flag([int(x) for x in row[:3]]) for row in data]
    mtz.set_data(data)
    mtz.write_to_file(hklout)


def zanuda(work, xyz, hklin, tag):
    tmp = os.path.join(work, "tmp_" + tag)
    os.makedirs(tmp, exist_ok=True)
    run(["zanuda", "xyzin", xyz, "hklin", hklin, "output", tag, "tmpdir", tmp], work, tag + ".log")


def clean(text):
    """Local paths to file names, clock times out."""
    text = re.sub(r"(?:(?<=[\s'\"=])|^)/(?:[\w.+-]+/)+([\w.+-]+)", r"\1", text, flags=re.M)
    return re.sub(r"^.*(current time|end of job|run on \d|elapsed time).*\n", "", text, flags=re.M)


def excerpt(text, patterns):
    """The parts of a long log that carry its result."""
    keep = []
    for pat in patterns:
        keep += [m.group(0).rstrip() for m in re.finditer(pat, text, re.S)]
    return "\n\n".join(dict.fromkeys(keep)) + "\n"


POINTLESS_RESULT = [r"Laue Group\s+Lklhd.*?\n\n.*?\n\n", r"Spacegroup\s+TotProb.*?\n\n.*?\n\n",
                    r"Best Solution:.*?Laue group confidence[^\n]*\n", r"\n[^\n]*L-test suggests[^\n]*"]
POINTLESS_REINDEX = [r"Alternative indexing scores relative to reference.*?\n\n"]


def axial(path, label, sigma):
    """The reflections along each cell axis of a merged MTZ, all of them and those an n-fold screw
    (n = 2, 3, 4, 6) would extinguish: the screw-axis evidence, which ZANUDA cannot weigh (a screw
    changes the structure, not only its symmetry)."""
    mtz = gemmi.read_mtz_file(path)
    hkl = mtz.make_miller_array()
    z = np.array(mtz.column_with_label(label)) / np.array(mtz.column_with_label(sigma))
    lines = [f"{os.path.basename(path)}: {label}/{sigma} along the axes (deposited setting); "
             "per class: count, mean, count above 3"]
    for ax, name in ((0, "h00"), (1, "0k0"), (2, "00l")):
        on = np.all(np.delete(hkl, ax, axis=1) == 0, axis=1) & np.isfinite(z)
        n, zz = hkl[on, ax], z[on]
        cls = [("all", zz)] + [(f"not {k}n", zz[n % k != 0]) for k in (2, 3, 4, 6)]
        lines.append(f"  {name}  " + " | ".join(
            f"{c}: {len(v)}, {v.mean():.1f}, {(v > 3).sum()}" if len(v) else f"{c}: 0" for c, v in cls))
    return "\n".join(lines) + "\n"


def write_logs(work, dep, out, seeds):
    def put(src, dst, patterns=None):
        text = open(src, errors="replace").read()
        open(os.path.join(out, dst), "w").write(clean(excerpt(text, patterns) if patterns else text))

    put(os.path.join(work, "pointless.log"), "pointless_rugnux.log", POINTLESS_RESULT)
    put(os.path.join(work, "pointless_reindex.log"), "pointless_reindex.log", POINTLESS_REINDEX)
    put(os.path.join(dep, "pointless.log"), "pointless_deposited.log", POINTLESS_RESULT)
    for s in range(seeds):
        put(os.path.join(work, f"zanuda_rugnux_free{s}.log"), f"zanuda_rugnux_free{s}.log")
    put(os.path.join(dep, "zanuda_deposited.log"), "zanuda_deposited.log")
    open(os.path.join(out, "axial_reflections.txt"), "w").write(
        axial(os.path.join(work, "sub.mtz"), "IMEAN", "SIGIMEAN") + "\n"
        + axial(os.path.join(dep, "deposited.mtz"), "F", "SIGF"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("id")
    ap.add_argument("work")
    ap.add_argument("out")
    ap.add_argument("--lock")
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--cache", default=model_check.DEFAULT_CACHE)
    ap.add_argument("--logs-only", action="store_true", help="only write OUT again from WORK")
    a = ap.parse_args()
    work, dep = os.path.abspath(a.work), os.path.abspath(os.path.join(a.work, "dep"))
    if a.logs_only:
        write_logs(work, dep, a.out, a.seeds)
        return
    os.makedirs(dep, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)

    d_min = rerun_rugnux(os.path.abspath(a.run), a.id, work, a.lock)
    st = model_check.read_model(model_check.deposition(a.id, a.cache)["xyz"])
    xyz, _ = model_check.model_for_refmac(st, work)

    # (a) rugnux's observations
    run(["pointless", "HKLIN", "p_unmerged.mtz"], work, "pointless.log")
    run(["pointless", "HKLIN", "p_unmerged.mtz", "XYZIN", xyz, "HKLOUT", "sub_unmerged.mtz"], work,
        "pointless_reindex.log")
    run(["aimless", "HKLIN", "sub_unmerged.mtz", "HKLOUT", "sub.mtz"], work, "aimless.log",
        f"RESOLUTION HIGH {d_min}\n")
    run(["ctruncate", "-hklin", "sub.mtz", "-hklout", "sub_f.mtz", "-colin", "/*/*/[IMEAN,SIGIMEAN]"],
        work, "ctruncate.log")
    for s in range(a.seeds):
        add_free_flags(os.path.join(work, "sub_f.mtz"), os.path.join(work, f"sub_free{s}.mtz"), s)
        zanuda(work, xyz, os.path.join(work, f"sub_free{s}.mtz"), f"zanuda_rugnux_free{s}")

    # (b) the depositor's structure factors
    got, why = model_check.depositor_data(a.id, a.cache, dep, st.cell, st.find_spacegroup())
    if got is None:
        raise RuntimeError(f"{a.id}: {why}")
    mtz, kind = got
    mtz.write_to_file(os.path.join(dep, "deposited.mtz"))
    run(["pointless", "HKLIN", "deposited.mtz"], dep, "pointless.log", "LABIN F=F SIGF=SIGF\n")
    zanuda(dep, xyz, os.path.join(dep, "deposited.mtz"), "zanuda_deposited")

    write_logs(work, dep, a.out, a.seeds)
    open(os.path.join(a.out, "deposited_data.txt"), "w").write(f"depositor's data: {kind}\n")


if __name__ == "__main__":
    main()
