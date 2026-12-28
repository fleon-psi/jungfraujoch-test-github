# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

"""The end-to-end test: one open-arm set (9zlo, its first 800 images) through the whole program, with
every result held to a stated value (README, 'The end-to-end test'). `--set full` is the second test: all
3600 images, with the commands the documentation gives to users (e2e_full.json, e2e_full_reference.txt).

e2e.json lists the steps: a rotation run that keeps its _process.h5, that file merged again, merged with
the AlphaFold prediction and with a wrong model (--mode scale), the placed model refined, and the images
as forced stills. The command line's own behaviour (`cli`) is the last step. Every step has two lists:

  right    limits that say the answer is right: the deposition, the deposited intensities, Wilson's
           random R. They are set by hand and do not follow the program.
  blessed  the values of the accepted version, each with the largest change that is noise. A change
           beyond it is not called wrong, only moved: `battery.py e2e-bless RUN` accepts the new values,
           and the diff of e2e.json and e2e_reference.txt is what a reviewer reads.

A value is a KEY= line of the step's report or one of the numbers computed here (lower case: `metrics`).
Its limit is {"value": v} (equal), {"value": v, "tol": t} (every number of the line within t),
{"min": x} or {"max": x}.

`parity` holds two runs of one build against each other, file by file: the CPU's and the GPU's.
"""
import json
import os
import re
import signal
import subprocess
import time

import gemmi
import h5py
import numpy as np

import depdata_check
import model_check
import nullmodel
import score
import timing

HERE = os.path.dirname(os.path.abspath(__file__))
SETS = ("800", "full")  # the default one first
RESULTS = "e2e_results.json"

SHELLS = 10             # equal-count resolution shells for a scale and a correlation of their own
REFERENCE_EVERY = 8     # every 8th reflection of the merge is kept in e2e_reference.txt
# what a report says about the run and the machine, not about the result
PROVENANCE = nullmodel.PROVENANCE | {"INPUT_FILE", "OUTPUT_PREFIX", "GPU", "GPU_COUNT", "BUILD_CXX_FLAGS",
                                     "RUGNUX_GIT", "RUGNUX_VERSION", "RUGNUX_DOWNLOAD", "MODEL_FILE",
                                     "MR_SEARCH_DEVICE", "MR_SECONDS", "REFINE_SECONDS"}
NUMBER = re.compile(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?")


def file_of(which, name):
    """A file of one of the two sets: e2e.json, e2e_full.json, e2e_reference.txt, ..."""
    return os.path.join(HERE, ("e2e" if which == SETS[0] else "e2e_" + which) + name)


def load(which=SETS[0]):
    return json.load(open(file_of(which, ".json")))


def set_of(run_dir):
    """Which set a run directory holds; one from before there were two has the first."""
    return json.load(open(os.path.join(run_dir, "manifest.json")))["options"].get("e2e_set", SETS[0])


def rows(man, base, names, gpu):
    """The manifest rows of the steps to run: `base` (the open-arm row of the set) under each step's own
    id. Without names, all of them but the ones too slow for this device."""
    if names:
        unknown = set(names) - set(man["steps"])
        if unknown:
            raise SystemExit(f"no such step in this set: {', '.join(sorted(unknown))}")
    out = []
    for name, step in man["steps"].items():
        if (name in names) if names else (gpu or not step.get("gpu_only")):
            out.append(dict(base, id=f"{base['id']}_{name}", e2e=name, args=step["args"]))
    return out


# ------------------------------------------------------------------ numbers

def merged(path):
    """(gemmi Mtz, hkl, I, sigma) of a merged MTZ."""
    mtz = gemmi.read_mtz_file(path)
    return (mtz, mtz.make_miller_array(), np.array(mtz.column_with_label("IMEAN"), copy=False).astype(float),
            np.array(mtz.column_with_label("SIGIMEAN"), copy=False).astype(float))


def common(hkl_a, hkl_b):
    _, a, b = np.intersect1d(model_check.hkl_key(hkl_a), model_check.hkl_key(hkl_b), return_indices=True)
    return a, b


def agreement(hkl, i, hkl_ref, i_ref, cell):
    """(common reflections, mean over the shells of the correlation, R after one scale per shell)."""
    a, b = common(hkl, hkl_ref)
    x, y, d = i[a], i_ref[b], cell.calculate_d_array(hkl_ref[b])
    ok = np.isfinite(x) & np.isfinite(y)
    x, y, d = x[ok], y[ok], d[ok]
    if len(x) < 20 * SHELLS:
        return len(x), None, None
    cc, misfit = [], 0.0
    for s in np.array_split(np.argsort(-d), SHELLS):
        cc.append(np.corrcoef(x[s], y[s])[0, 1])
        misfit += np.abs(x[s] - y[s] * x[s].sum() / y[s].sum()).sum()
    return len(x), round(float(np.mean(cc)), 4), round(float(misfit / x.sum()), 4)


def reference(which):
    a = np.loadtxt(file_of(which, "_reference.txt"))
    return a[:, :3].astype(int), a[:, 3], a[:, 4]


def write_reference(which, mtz_path):
    _, hkl, i, s = merged(mtz_path)
    order = np.argsort(model_check.hkl_key(hkl))[::REFERENCE_EVERY]
    with open(file_of(which, "_reference.txt"), "w") as fh:
        fh.write(f"# h k l I sigma: every {REFERENCE_EVERY}th reflection of the accepted merge of the e2e test "
                 "(battery.py e2e-bless)\n")
        for n in order:
            fh.write("%d %d %d %.2f %.2f\n" % (*hkl[n], i[n], s[n]))


def unmerged(wd, hkl, i, s):
    """(observations in p_unmerged.mtz, how far their weighted means are from the merge: 99% within, in sigma)."""
    mtz = gemmi.read_mtz_file(os.path.join(wd, "p_unmerged.mtz"))
    obs, w = (np.array(mtz.column_with_label(x), copy=False).astype(float) for x in ("I", "SIGI"))
    w = w ** -2
    _, first, n = np.unique(model_check.hkl_key(mtz.make_miller_array()), return_index=True, return_inverse=True)
    mean = np.bincount(n, obs * w) / np.bincount(n, w)
    a, b = common(hkl, mtz.make_miller_array()[first])
    return len(obs), round(float(np.quantile(np.abs(mean[b] - i[a]) / s[a], 0.99)), 4)


def file_problems(wd, rep):
    """What is wrong with the files of a merge: p.mtz, p.cif and p.hkl must be readable and hold one and
    the same merge, the one the report describes."""
    out = []
    mtz, hkl, i, s = merged(os.path.join(wd, "p.mtz"))
    cell = [float(x) for x in rep["UNIT_CELL_CONSTANTS"].split()]
    hands = {"I(+)", "SIGI(+)", "I(-)", "SIGI(-)"} if rep["EXPERIMENT_TYPE"] != "STILLS" else set()
    if mtz.column_labels()[:5] != ["H", "K", "L", "IMEAN", "SIGIMEAN"] or \
            not hands | {"F", "SIGF", "FreeR_flag"} <= set(mtz.column_labels()):
        out.append("p.mtz columns " + " ".join(mtz.column_labels()))
    if mtz.spacegroup.hm != rep["SPACE_GROUP_NAME"]:
        out.append(f"p.mtz space group {mtz.spacegroup.hm}")
    if np.abs(np.subtract(mtz.cell.parameters, cell)).max() > 6e-4:
        out.append(f"p.mtz cell {mtz.cell.parameters}")
    # the report counts every unique reflection, the file may lack the one or two without an intensity
    if abs(mtz.nreflections - int(rep["UNIQUE_REFLECTIONS"])) > 2:
        out.append(f"p.mtz has {mtz.nreflections} reflections, the report {rep['UNIQUE_REFLECTIONS']}")
    if not (np.isfinite(i).all() and np.isfinite(s).all() and (s > 0).all()):
        out.append("p.mtz has intensities without a value or a sigma")
    d_min = float(rep["INCLUDE_RESOLUTION_RANGE"].split()[1])
    if abs(mtz.resolution_high() - d_min) > 0.005:
        out.append(f"p.mtz reaches {mtz.resolution_high():.3f} A, the report {d_min}")
    free = np.array(mtz.column_with_label("FreeR_flag"), copy=False)
    if not 0.03 < (free == 0).mean() < 0.07 and not 0.03 < (free == 1).mean() < 0.07:
        out.append("p.mtz has no 5% free set")

    block = gemmi.as_refln_blocks(gemmi.cif.read(os.path.join(wd, "p.cif")))[0]
    if block.spacegroup.number != mtz.spacegroup.number or \
            np.abs(np.subtract(block.cell.parameters, cell)).max() > 6e-4:
        out.append("p.cif cell or space group")
    ci, cs = (np.array(block.make_float_array("intensity_" + x)) for x in ("meas", "sigma"))
    a, b = common(hkl, block.make_miller_array())
    if len(a) != mtz.nreflections or not np.allclose(i[a], ci[b], rtol=1e-3, atol=0.02) or \
            not np.allclose(s[a], cs[b], rtol=1e-3, atol=0.02):
        out.append("p.cif holds other intensities than p.mtz")

    shelx = shelx_hkl(os.path.join(wd, "p.hkl"))
    asu, ops = gemmi.ReciprocalAsu(mtz.spacegroup), mtz.spacegroup.operations()
    in_asu = np.array([asu.to_asu([int(x) for x in h], ops)[0] for h in shelx[:, :3]])
    if len(np.setdiff1d(model_check.hkl_key(in_asu), model_check.hkl_key(hkl))) or \
            len(np.unique(model_check.hkl_key(in_asu))) < 0.999 * mtz.nreflections:
        out.append("p.hkl holds other reflections than p.mtz")
    else:
        # p.hkl has the hands apart and a scale of its own: the correlation is what must be 1
        mean = np.bincount(np.searchsorted(np.sort(model_check.hkl_key(hkl)), model_check.hkl_key(in_asu)),
                           shelx[:, 3], len(hkl))
        n = np.bincount(np.searchsorted(np.sort(model_check.hkl_key(hkl)), model_check.hkl_key(in_asu)),
                        minlength=len(hkl))
        sorted_i = i[np.argsort(model_check.hkl_key(hkl))]
        if np.corrcoef(mean[n > 0] / n[n > 0], sorted_i[n > 0])[0, 1] < 0.999:
            out.append("p.hkl holds other intensities than p.mtz")
    return out


def shelx_hkl(path):
    """h k l I sigma of a SHELX HKLF 4 file (fixed columns), up to its 0 0 0 line."""
    out = []
    for line in open(path):
        h = [int(line[k:k + 4]) for k in (0, 4, 8)]
        if h == [0, 0, 0]:
            break
        out.append(h + [float(line[12:20]), float(line[20:28])])
    return np.array(out)


def metrics(man, name, run_dir, results):
    """Everything a limit of this step can name: its report's KEY= lines and the numbers computed here."""
    wd = step_dir(man, name, run_dir)
    row = results.get(name, {})
    rep = score.read_report(os.path.join(wd, "p_report.txt"))
    out = dict(rep, exit_code=row.get("exit_code"), crash=score.crash_note(row.get("exit_code"), wd) or "NONE")
    out["device"] = device(rep, row.get("cmd", ""), wd)
    out["files"] = " ".join(sorted(f for f in os.listdir(wd) if f.startswith("p")))
    if name == "refine":
        return out
    out["battery_verdict"] = row.get("verdict")
    if not os.path.exists(os.path.join(wd, "p.mtz")):
        return out
    try:
        out["file_problems"] = "; ".join(file_problems(wd, rep)) or "NONE"
    except (RuntimeError, ValueError, KeyError, IndexError, OSError) as ex:
        out["file_problems"] = f"unreadable: {type(ex).__name__}: {ex}"
    mtz, hkl, i, s = merged(os.path.join(wd, "p.mtz"))

    if name in ("rot", "still"):
        st = model_check.read_model(model_check.deposition(man["set"], None)["xyz"])
        sf = os.path.join(model_check.COMMITTED, man["set"] + "-sf.cif.gz")
        hkl_d, i_d, _, _ = depdata_check.deposited_intensities(sf, None, st.cell, st.find_spacegroup())[0]
        out["deposited_common"], out["deposited_cc"], out["deposited_r"] = agreement(hkl, i, hkl_d, i_d, st.cell)
    if os.path.exists(os.path.join(wd, "p_unmerged.mtz")):
        n, out["unmerged_i_sigma"] = unmerged(wd, hkl, i, s)
        out["unmerged_apart"] = n - int(rep["TOTAL_OBSERVATIONS"])
    if name == "rot" and os.path.exists(file_of(set_of(run_dir), "_reference.txt")):
        hkl_r, i_r, s_r = reference(set_of(run_dir))
        a, b = common(hkl, hkl_r)
        out["reference_missing"] = len(hkl_r) - len(a)
        if len(a):
            out["reference_i_sigma"] = round(float(np.quantile(np.abs(i[a] - i_r[b]) / s_r[b], 0.99)), 4)
            out["reference_sigma_ratio"] = round(float(np.quantile(np.abs(s[a] / s_r[b] - 1), 0.99)), 4)
    if name == "still":
        rot = os.path.join(step_dir(man, "rot", run_dir), "p.mtz")
        if os.path.exists(rot):
            _, hkl_r, i_r, _ = merged(rot)
            _, out["rotation_cc"], out["rotation_r"] = agreement(hkl, i, hkl_r, i_r, mtz.cell)
    if name == "remerge":
        # the merge goes on from the integrated frames as the first run did: the same files, the same keys
        rot = step_dir(man, "rot", run_dir)
        rep_rot = score.read_report(os.path.join(rot, "p_report.txt"))
        out["merge_differs"] = " ".join(
            f for f in ("p.hkl", "p.mtz") if not (nullmodel.same_mtz if f == "p.mtz" else same_bytes)(
                os.path.join(rot, f), os.path.join(wd, f))) or "NONE"
        out["keys_moved"] = " ".join(sorted(
            k for k in set(rep) & set(rep_rot) if rep[k] != rep_rot[k] and k not in PROVENANCE
            and k not in man["steps"][name]["own_keys"] and rep[k] != "NOT_MEASURED")) or "NONE"
    if name in ("mr", "null", "model"):
        # a model, right or wrong, changes nothing in the merge; null_verdict is the null benchmark's
        pair = nullmodel.score_pair(step_dir(man, man["steps"][name].get("merge_of", "remerge"), run_dir), wd)
        out["merge_differs"] = " ".join(pair["files_differ"]) or "NONE"
        out["decisions_moved"] = " ".join(pair["decisions_moved"]) or "NONE"
        out["null_verdict"] = pair["reason"] or "NONE"
        out["model_files"] = " ".join(f for f in ("p_model.pdb", "p_maps.mtz")
                                      if os.path.exists(os.path.join(wd, f))) or "NONE"
    if name in ("mr", "model") and os.path.exists(os.path.join(wd, "p_model.pdb")):
        cc = timing.placement_cc(os.path.join(wd, "p_model.pdb"), model_check.deposition(man["set"], None)["xyz"])
        out["placement_cc"] = cc and round(cc[0], 3)
    return out


def device(rep, cmd, wd):
    """Whether the run used the device it was asked to. rugnux goes on without a GPU it does not find or
    that fails under it (a card another job fills), on the CPU or without a hypothesis it could not test,
    with exit code 0: a GPU job would then test nothing of the GPU, or see another result."""
    gpus = int(rep.get("GPU_COUNT") or 0)
    if "--no-gpu" in cmd:
        return "as asked" if gpus == 0 else "a GPU in spite of --no-gpu"
    if gpus == 0:
        return "no GPU found"
    for line in open(os.path.join(wd, "p_log.txt"), errors="replace"):
        if "GPU failed" in line or "ran out of resources" in line:
            return line.strip().split("] ")[-1][:200]
    return "as asked"


def same_bytes(a, b):
    return nullmodel.sha256(a) == nullmodel.sha256(b)


def step_dir(man, name, run_dir):
    return os.path.join(run_dir, "work", man["arm"], f"{man['set']}_{name}")


# ------------------------------------------------------------------ limits

def numbers(text):
    return [float(x) for x in NUMBER.findall(str(text))]


def within(got, spec):
    """(holds, how much of the allowed change was used) for one limit; None where that has no meaning."""
    if got is None:
        return False, None
    if "min" in spec or "max" in spec:
        x = numbers(got)
        return bool(x) and spec.get("min", -np.inf) <= x[0] <= spec.get("max", np.inf), None
    if "tol" not in spec:
        return str(got) == str(spec["value"]), None
    a, b = numbers(got), numbers(spec["value"])
    if len(a) != len(b):
        return False, None
    used = max(abs(x - y) for x, y in zip(a, b)) / spec["tol"]
    return used <= 1 + 1e-9, round(used, 2)


def want(spec):
    if "min" in spec or "max" in spec:
        return " and ".join(f"{sign} {spec[k]}" for k, sign in (("min", ">="), ("max", "<=")) if k in spec)
    return str(spec["value"]) + (f" +- {spec['tol']}" if "tol" in spec else "")


def check_step(step, got):
    out = []
    for kind in ("right", "blessed"):
        for key, spec in step.get(kind, {}).items():
            ok, used = within(got.get(key), spec)
            out.append({"kind": kind, "check": key, "ok": ok, "got": got.get(key), "want": want(spec), "used": used})
    return out


def check_run(run_dir, results):
    """{step: [checks]} of the processing steps of a run directory; results are its rows."""
    man = load(set_of(run_dir))
    by_step = {r["set"].partition("_")[2]: r for r in results}
    return {name: check_step(step, metrics(man, name, run_dir, by_step))
            for name, step in man["steps"].items() if name in by_step}


def failed(checks):
    return [(name, c) for name, cs in checks.items() for c in cs if not c["ok"] and not c.get("known_defect")]


def console(checks):
    """Every check on one line, the failed ones again at the end."""
    out = []
    for name, cs in checks.items():
        bad = sum(not c["ok"] and not c.get("known_defect") for c in cs)
        out.append(f"{name}: {len(cs) - bad} of {len(cs)} hold")
        for c in cs:
            mark = "ok " if c["ok"] else "KNOWN DEFECT" if c.get("known_defect") else "BAD"
            out.append(f"    {mark} {c['kind']:7s} {c['check']:28s} {str(c['got'])[:90]} (want {c['want'][:90]}"
                       + (f"; {c['used']:.0%} of it used)" if c.get("used") is not None else ")"))
    bad = failed(checks)
    if bad:
        out.append(f"\n{len(bad)} check(s) FAILED")
    out += [f"  {name}: {c['check']} is {str(c['got'])[:300]}, "
            + (f"must be {c['want']}" if c["kind"] != "blessed" else f"the accepted version had {c['want']}")
            for name, c in bad]
    if bad and all(c["kind"] == "blessed" for _, c in bad):
        out.append("Every limit on the right answer holds, but the result moved. If the change is meant: "
                   "battery.py e2e-bless RUN, and commit the diff.")
    return "\n".join(out)


def section(doc, checks):
    """The report's section (e2e_results.json in a run directory)."""
    bad = failed(checks)
    doc.h(2, f"End-to-end test: {len(bad)} of {sum(map(len, checks.values()))} checks failed")
    doc.p("`right` limits hold the answer to the deposition and do not follow the program; `blessed` ones "
          "hold it to the values of the accepted version (e2e.json). Used: the share of the allowed change.")
    doc.table(["step", "kind", "check", "result", "value", "limit", "used"],
              [[name, c["kind"], c["check"], "ok" if c["ok"] else "known defect" if c.get("known_defect") else "FAIL",
                str(c["got"])[:120], c["want"][:120], f"{c['used']:.0%}" if c.get("used") is not None else ""]
               for name, cs in checks.items() for c in cs],
              row_class=lambda row: "fail" if row[3] == "FAIL" else "")


# ------------------------------------------------------------------ accepting new values

def bless(run_dir, results):
    """Write the values of a run into the `blessed` limits of its set's e2e.json and its merge into
    e2e_reference.txt (e2e_full...). The tolerances and the `right` limits stay, and a run that breaks one of those is
    refused. Returns what changed."""
    man = load(set_of(run_dir))
    by_step = {r["set"].partition("_")[2]: r for r in results}
    wrong = [f"{name}: {c['check']} is {c['got']}, must be {c['want']}"
             for name, c in failed(check_run(run_dir, results)) if c["kind"] == "right"]
    if wrong:
        raise SystemExit("not blessed, this run is not right:\n" + "\n".join(wrong))
    out = []
    for name, step in man["steps"].items():
        if name not in by_step:
            continue
        got = metrics(man, name, run_dir, by_step)
        for key, spec in step.get("blessed", {}).items():
            if "value" in spec and str(got.get(key)) != str(spec["value"]):
                out.append(f"{name}: {key} {spec['value']} -> {got.get(key)}")
                spec["value"] = got.get(key)
        for key in ("deposited_cc", "deposited_r"):
            if key in got:
                out.append(f"{name}: {key} is now {got[key]}")
    write_manifest(set_of(run_dir), man)
    if "rot" in by_step:
        write_reference(set_of(run_dir), os.path.join(step_dir(man, "rot", run_dir), "p.mtz"))
    return out


def write_manifest(which, man):
    """e2e.json with one limit per line, so that a diff of it reads value by value."""
    def block(d, indent):
        pad = " " * indent
        return "{\n" + ",\n".join(f"{pad} {json.dumps(k)}: {json.dumps(v)}" for k, v in d.items()) + "\n" + pad + "}"

    steps = []
    for name, step in man["steps"].items():
        parts = [f"   {json.dumps(k)}: {block(v, 3) if k in ('right', 'blessed') else json.dumps(v)}"
                 for k, v in step.items()]
        steps.append(f"  {json.dumps(name)}: {{\n" + ",\n".join(parts) + "\n  }")
    head = "".join(f" {json.dumps(k)}: {json.dumps(v)},\n" for k, v in man.items() if k not in ("steps", "cli"))
    if "cli" in man:
        head += ' "cli": [\n' + ",\n".join("  " + json.dumps(c) for c in man["cli"]) + "\n ],\n"
    with open(file_of(which, ".json"), "w") as fh:
        fh.write("{\n" + head + ' "steps": {\n' + ",\n".join(steps) + "\n }\n}\n")


# ------------------------------------------------------------------ two runs of one build

def parity(run_a, run_b):
    """{step: [checks]}: the files of two runs of the same build held against each other, for every step
    both have. The limits are `parity` of e2e.json."""
    if set_of(run_a) != set_of(run_b):
        raise SystemExit("the two runs are of different sets")
    man = load(set_of(run_a))
    out = {}
    for name in man["steps"]:
        da, db = step_dir(man, name, run_a), step_dir(man, name, run_b)
        if not (os.path.isdir(da) and os.path.isdir(db)):
            continue
        lim = dict(man["parity"], **man["steps"][name].get("parity", {}))
        a, b = (score.read_report(os.path.join(d, "p_report.txt")) for d in (da, db))
        got = {"report_keys": keys_apart(a, b, lim) if a and b else "no report"}
        if os.path.exists(os.path.join(da, "p.mtz")) and os.path.exists(os.path.join(db, "p.mtz")):
            got.update(merges_apart(os.path.join(da, "p.mtz"), os.path.join(db, "p.mtz")))
        elif name != "refine":
            got["reflections_apart"] = None
        step = {"right": {k: v for k, v in lim["limits"].items() if k in got}}
        out[name] = [dict(c, kind="parity") for c in check_step(step, got)]
    if not out:
        raise SystemExit("the two runs have no step in common")
    return out


def keys_apart(a, b, lim):
    """The report keys that differ by more than rounding, or by more than their own limit (`keys`)."""
    out = []
    for k in sorted(set(a) | set(b)):
        if k in PROVENANCE or k.startswith(tuple(lim["ignore"])) or a.get(k) == b.get(k):
            continue
        x, y = numbers(a.get(k)), numbers(b.get(k))
        text = [NUMBER.sub("#", str(d.get(k))) for d in (a, b)]
        rel = lim["keys"].get(k, lim["key_relative"])
        if k not in a or k not in b or text[0] != text[1] or len(x) != len(y) or \
                any(abs(p - q) > max(rel * abs(p), last_digit(a[k])) for p, q in zip(x, y)):
            out.append(f"{k} {a.get(k)} | {b.get(k)}")
    return "; ".join(out) or "NONE"


def last_digit(text):
    """One unit in the last decimal the report prints for this key (two roundings can part by it)."""
    decimals = [len(x.partition(".")[2]) for x in re.findall(r"\d+\.?\d*(?![\deE.])", text)]
    return 1.01 * 10.0 ** -max(decimals, default=0) if "." in text and "e" not in text.lower() else 0.0


def merges_apart(pa, pb):
    (ma, ha, ia, sa), (mb, hb, ib, sb) = merged(pa), merged(pb)
    a, b = common(ha, hb)
    out = {"reflections_apart": len(ha) + len(hb) - 2 * len(a),
           "columns_apart": "NONE" if ma.column_labels() == mb.column_labels() else " ".join(mb.column_labels()),
           "group_and_cell": "NONE" if ma.spacegroup.number == mb.spacegroup.number else mb.spacegroup.hm,
           "cell_apart": round(float(np.max(np.abs(np.subtract(ma.cell.parameters, mb.cell.parameters)))), 4)}
    if len(a):
        # the largest difference and the one 99.9% stay under: a few reflections sit on a decision
        for name, x in (("i_over_sigma_apart", np.abs(ia[a] - ib[b]) / sa[a]),
                        ("sigma_apart", np.abs(sb[b] / sa[a] - 1))):
            out[name] = round(float(np.max(x)), 5)
            out[name + "_999"] = round(float(np.quantile(x, 0.999)), 5)
        fa, fb = (np.array(m.column_with_label("FreeR_flag"), copy=False) for m in (ma, mb))
        out["free_flags_apart"] = int(np.sum(fa[a] != fb[b]))
        _, out["cc"], out["r"] = agreement(ha, ia, hb, ib, ma.cell)
    return out


# ------------------------------------------------------------------ the command line

def run_cli(binary, run_dir, master, extra, timeout):
    """The checks of `cli` in e2e.json, each in a directory of its own: what the program does with a bad
    command line or a bad input, and the modes no other step uses."""
    man = load()
    data = os.path.dirname(os.path.abspath(master))
    names = {"MASTER": os.path.abspath(master), "PROCESS": os.path.join(
        os.path.abspath(step_dir(man, "rot", run_dir)), "p_process.h5")}
    out = []
    for c in man["cli"]:
        wd = os.path.join(run_dir, "work", "cli", c["name"])
        os.makedirs(wd)
        for name, how in c.get("files", {}).items():
            source, path = os.path.join(data, name), os.path.join(wd, name)
            if how == "link":
                os.symlink(source, path)
            else:                               # the text itself
                open(path, "w").write(how)
        cmd = [binary] + ([] if c.get("bare") else ["-o", "p"] + extra) + [names.get(x, x) for x in c["args"]]
        t0 = time.time()
        with open(os.path.join(wd, "run.log"), "w") as log:
            proc = subprocess.Popen(cmd, cwd=wd, stdout=log, stderr=subprocess.STDOUT)
            try:
                if c.get("interrupt_at"):
                    wait_for(proc, os.path.join(wd, "run.log"), c["interrupt_at"], timeout)
                    proc.send_signal(signal.SIGINT)
                    t0 = time.time()
                rc = proc.wait(timeout=c.get("seconds", timeout))
            except subprocess.TimeoutExpired:
                rc = "none: it did not end"
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()
        # the terminal output wraps its lines
        text = open(os.path.join(wd, "run.log"), errors="replace").read()
        text = " ".join(re.sub(r"\n\d\d:\d\d:\d\d\.\d+ ", " ", text).split())
        files = sorted(f for f in os.listdir(wd) if f.startswith("p") and f != "p_log.txt")
        why = []
        if (rc != 0) != c["fails"]:
            why.append(f"exit {rc}")
        if c["says"] not in text:
            why.append(f"does not say '{c['says']}'")
        if files != c["writes"]:
            why.append("wrote " + (" ".join(files) or "nothing"))
        for name, shape in c.get("datasets", {}).items():
            why += dataset_problems(os.path.join(wd, "p_process.h5"), name, shape)
        if score.crash_note(rc if isinstance(rc, int) else None, wd):
            why.append(score.crash_note(rc, wd))
        out.append({"kind": "right", "check": c["name"], "ok": not why, "got": "; ".join(why) or f"exit {rc}",
                    "want": f"exit {'not 0' if c['fails'] else '0'}, '{c['says']}', "
                            + (" ".join(c["writes"]) or "no output files"),
                    "seconds": round(time.time() - t0, 1), "known_defect": c.get("known_defect")})
        for f in files:
            if f.endswith("_process.h5"):
                os.remove(os.path.join(wd, f))
    return out


def dataset_problems(path, name, shape):
    try:
        with h5py.File(path) as f:
            data = f[name][()]
    except (OSError, KeyError) as ex:
        return [f"{name}: {ex}"]
    if list(data.shape) != shape:
        return [f"{name} has shape {data.shape}"]
    return [] if np.isfinite(data).mean() > 0.5 and np.nanmax(data) > 0 else [f"{name} is empty"]


def wait_for(proc, log, text, timeout):
    end = time.time() + timeout
    while proc.poll() is None and time.time() < end:
        if text in open(log, errors="replace").read():
            return
        time.sleep(0.2)
