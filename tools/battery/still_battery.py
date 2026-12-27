#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""Rugnux still battery: run serial (XFEL stills) datasets, score the deposited model against each
merge, report, compare.

The rotation battery (battery.py) scores a lattice and a space group. For stills both are given
(-C/-S, the way a serial user runs), so this battery reports what the merge is worth and what it
costs instead: indexing rate, R_split, the R-free of the deposited model against our merge, not
refined (model_check.py: REFMAC's first cycle, the deposition's own free set) beside the R-free of
the same protocol on the deposited data (the target the verdict is taken against; the published
R-free is shown for information), and the wall time of the rugnux command with the input's I/O floor
next to it.

A time-resolved set (one with "groups" instead of "inputs": a dark and a light state, RUGNUX_SPLIT.md)
is one split run instead, and is scored on its light - dark difference map (diffmap.py): the peak at
the known sites, with the dark model's phases, against a null map of the dark frames in two halves.

Usage (README.md in this directory, section "The still battery", is the guide):
  still_battery.py run --rugnux BIN [--label L] [--only a,b | --tier smoke] [--threads N]
                       [--cold] [--io-gbps G] [--gpulock]
  still_battery.py compare RUN_A RUN_B
  still_battery.py report RUN [--out DIR]          re-render a run's report.md (a run scored by an
                                                   older protocol is rescored: give --out)
  still_battery.py list                            still runs under the runs root
  still_battery.py keep RUN --as workstation|server  copy report.md, results.json, manifest.json
                                                   into results/<role>/<run>/ (committed); refuses a
                                                   private run

The site config is the rotation battery's (--site, $JFJOCH_BATTERY_SITE, tools/battery/site.json),
with a "still" section: {"manifest": "still_manifest.json", "data_root": DIR}, optionally
"private_manifest" for local-only sets and "roots" {set id: DIR} for a set whose files are not under
the data root (DIR relative to it). A run writes <runs_root>/<YYYYMMDD-HHMM>_<git>_still-<label>/
(manifest.json, results.json, report.md, work/<set>/) and is made read-only when done; a run directory
is never reused.
"""
import argparse
import datetime
import glob
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import battery  # noqa: E402  binary_info, hardware_info, run_logged, write_json, make_read_only, ...
import diffmap  # noqa: E402  score
import model_check  # noqa: E402  check, fetch, RCSB

MANIFEST = os.path.join(HERE, "still_manifest.json")
KEPT_FILES = ("report.md", "results.json", "manifest.json")
IO_GBPS = 5.0          # sequential read speed the I/O floor is quoted at (a PCIe 4 NVMe SSD)
DRAW = 0.01            # R-free difference to the target still called a draw

COLUMNS = [("facility", "facility"), ("beamline", "beamline"), ("detector", "detector"),
           ("dataset", "set"), ("PDB", "pdb"), ("images", "images"), ("images (deposition)", "images_deposited"),
           ("indexed %", "indexed_pct"), ("d_min", "d_min"), ("R_split", "r_split"),
           ("R_free rugnux", "r_free"), ("R_free deposition", "r_free_depdata"),
           ("R_free published", "r_free_deposited"), ("difference", "r_free_diff"), ("quality", "quality"),
           ("time s", "wall_s"), ("ms/image", "ms_per_image"), ("I/O floor s", "io_floor_s"),
           ("page cache", "cache")]
TR_COLUMNS = [("dataset", "set"), ("PDB (dark)", "pdb"), ("images dark / light", "images_groups"),
              ("indexed %", "indexed_pct"), ("map d_min", "map_d_min"), ("site", "site"), ("peak", "peak"),
              ("null at site", "null_peak"), ("null max|cell|", "null_cell_max"), ("ratio", "ratio"),
              ("max|cell|", "cell_max"), ("max|cell| at", "cell_max_at"), ("quality", "quality"),
              ("time s", "wall_s"), ("null s", "null_wall_s"), ("page cache", "cache")]


# ------------------------------------------------------------------ configuration

def load_site(path):
    path = path or os.environ.get("JFJOCH_BATTERY_SITE") or battery.LOCAL_SITE
    if not os.path.exists(path):
        sys.exit(f"no site config at {path}: see site.example.json and README.md")
    site = json.load(open(path))
    if "still" not in site:
        sys.exit(f"{path}: no \"still\" section (see site.example.json)")
    base = os.path.dirname(os.path.abspath(path))
    st = site["still"]
    st["data_root"] = os.path.join(base, st["data_root"])
    st["roots"] = {k: os.path.normpath(os.path.join(st["data_root"], v)) for k, v in (st.get("roots") or {}).items()}
    st["gpulock"] = site.get("gpulock")
    st["manifest"] = os.path.join(HERE, st.get("manifest", "still_manifest.json"))
    if st.get("private_manifest"):
        st["private_manifest"] = os.path.join(base, st["private_manifest"])
    st["runs_root"] = os.path.join(base, st.get("runs_root") or site["runs_root"])
    st["pdb_cache"] = os.path.join(base, site.get("pdb_cache") or model_check.DEFAULT_CACHE)
    return st


def select(st, only, tier, private):
    path = st.get("private_manifest") if private else st["manifest"]
    if not path:
        sys.exit("--private: the site config names no still private_manifest")
    sets = json.load(open(path))["sets"]
    if only:
        want = [s.strip() for s in only.split(",") if s.strip()]
        unknown = [w for w in want if w not in {e["id"] for e in sets}]
        if unknown:
            sys.exit(f"not in the still manifest: {', '.join(unknown)}")
        sets = [e for e in sets if e["id"] in want]
    if tier:
        sets = [e for e in sets if tier in e.get("tiers", {})]
    return sets


# ------------------------------------------------------------------ one set

def set_root(e, st):
    """The directory a set's globs are relative to: the data root, or the set's own from the site config."""
    return st["roots"].get(e["id"], st["data_root"])


def patterns(e):
    """The input globs of a set: its `inputs`, or every group's of a time-resolved set."""
    return e.get("inputs") or [p for group in e["groups"].values() for p in group]


def inputs(e, root, limit=None):
    """The input files: each glob of the row in order, each glob's matches sorted by name (the first
    `limit` of them under a time-resolved tier)."""
    files = []
    for pattern in patterns(e):
        files += sorted(glob.glob(os.path.join(root, pattern)))[:limit]
    return files


def page_cache(files):
    """Fraction of the input bytes already in the page cache (fincore), or None without fincore."""
    if not shutil.which("fincore") or not files:
        return None
    r = subprocess.run(["fincore", "--bytes", "--noheadings", "--output", "RES,SIZE"] + files,
                       capture_output=True, text=True)
    res = size = 0
    for line in r.stdout.splitlines():
        parts = line.split()
        if len(parts) == 2:
            res, size = res + int(parts[0]), size + int(parts[1])
    return res / size if size else None


def evict(files):
    """Drop the input's pages from the page cache, so the run reads it from the disk."""
    for f in files:
        fd = os.open(f, os.O_RDONLY)
        os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
        os.close(fd)


def cache_state(fraction):
    if fraction is None:
        return "unknown"
    return "cold" if fraction < 0.05 else "warm" if fraction > 0.95 else f"partial {100 * fraction:.0f}%"


def frame_limit(e, opts):
    if opts["tier"]:
        return (e.get("tiers") or {}).get(opts["tier"], {}).get("images")
    return e.get("max_images")   # a set kept to a subset for now (see the manifest)


def file_limit(e, opts):
    """A time-resolved tier keeps the first few files of each glob."""
    if opts["tier"]:
        return (e.get("tiers") or {}).get(opts["tier"], {}).get("files")
    return None


def with_gpulock(cmd, opts):
    return ([opts["gpulock"]] if opts["gpulock"] else []) + cmd


def command(binary, e, root, opts, model):
    """The command run, and the same written for a reader: rugnux, the data root as <data>, the input
    globs instead of the file list, the model as <PDB>.pdb."""
    head = ["-o", "p", "--no-export-unmerged"] + (["-N", str(opts["threads"])] if opts["threads"] else [])
    if frame_limit(e, opts):
        head += ["-e", str(frame_limit(e, opts))]
    tail = ["--model", model] if model else []
    cmd = [binary] + head + [a.replace("{data}", root) for a in e["args"]] + tail + inputs(e, root)
    short = (["rugnux"] + head + [a.replace("{data}", "<data>") for a in e["args"]]
             + (["--model", e["pdb"].lower() + ".pdb"] if model else []) + ["<data>/" + p for p in e["inputs"]])
    return with_gpulock(cmd, opts), " ".join(short)


def tr_description(e, root, opts):
    """The split description of a time-resolved set: each group's globs in the manifest's order, as rugnux
    reads them (sorted by name within a glob), so the dark images come first in the run; a tier's `files`
    lists the first few files of each glob instead of the glob."""
    files = []
    for group, globs in e["groups"].items():
        for pattern in globs:
            paths = [os.path.join(root, pattern)]
            if file_limit(e, opts):
                paths = sorted(glob.glob(paths[0]))[:file_limit(e, opts)]
            files += [{"path": p, "assign": [{"group": group}]} for p in paths]
    return {"files": files}


def tr_command(binary, e, root, opts):
    """The split run of a time-resolved set, and the same for a reader (as command())."""
    head = ["-o", "p", "--no-export-unmerged", "--write-process-h5"] + (["-N", str(opts["threads"])] if opts["threads"] else [])
    cmd = [binary] + head + [a.replace("{data}", root) for a in e["args"]] + ["split.json"]
    short = ["rugnux"] + head + [a.replace("{data}", "<data>") for a in e["args"]] + ["split.json"]
    return with_gpulock(cmd, opts), " ".join(short)


def null_description(dark_images):
    """The dark images of p_process.h5 (the first ones of the run) in two halves, every other image each."""
    return {"files": [{"path": "../p_process.h5",
                       "assign": [{"group": "darkA", "images": f"0-{dark_images - 1}", "stride": 2},
                                  {"group": "darkB", "images": f"0-{dark_images - 1}"}]}]}


def report_keys(path):
    if not os.path.exists(path):
        return {}
    return dict(re.findall(r"^([A-Z_]+)= *(.*?)\s*$", open(path, errors="replace").read(), re.M))


def num(s):
    try:
        return float(str(s).split()[0].rstrip("%"))
    except (ValueError, IndexError):
        return None


def deposited_model(pdb, cache):
    """The deposited coordinates: PDB format where the RCSB serves it, else mmCIF (entries too large or
    too new for the PDB format exist only as mmCIF; rugnux reads both)."""
    return (model_check.fetch(model_check.RCSB + pdb + ".pdb", os.path.join(cache, pdb + ".pdb"))
            or model_check.fetch(model_check.RCSB + pdb + ".cif", os.path.join(cache, pdb + ".cif")))


def score(wd, mtz, e, cache):
    """R-free of the deposited model, not refined, against our merge and against the deposited data
    through the same protocol (model_check.py: REFMAC's first cycle, the deposition's free set, both
    data sets' common reflections at the lower of the two resolutions)."""
    res = model_check.check(mtz, e["pdb"], os.path.join(wd, "model_check"), cache)
    return {"r_work": res["rwork"], "r_free": res["rfree_depflags"], "r_free_depdata": res["rfree_depdata"],
            "d_min_used": res["d_min_used"],
            "score_note": res["reason"] or res["baseline_note"] or res["model_modification"]}


def quality(r_free, goal):
    """win / draw / loss of our R-free against the deposited data's."""
    if r_free is None or goal is None:
        return None
    d = r_free - goal
    return "win" if d < -DRAW else "draw" if d <= DRAW else "loss"


def run_one(run_dir, binary, e, st, opts):
    wd = os.path.join(run_dir, "work", e["id"])
    os.makedirs(wd)
    root = set_root(e, st)
    files = inputs(e, root, file_limit(e, opts))
    row = {k: e.get(k) for k in ("facility", "beamline", "detector", "pdb", "r_free_deposited",
                                 "images_deposited", "format")}
    row.update(set=e["id"], dataset=e.get("cxidb"))
    if not files:
        return dict(row, verdict="not_run", reason="no input files under the data root")
    model = None
    if e.get("pdb"):
        pdb = e["pdb"].lower()
        model = deposited_model(pdb, st["pdb_cache"])
    if e.get("groups"):
        battery.write_json(os.path.join(wd, "split.json"), tr_description(e, root, opts))
        cmd, short = tr_command(binary, e, root, opts)
    else:
        cmd, short = command(binary, e, root, opts, model)
    io_bytes = sum(os.path.getsize(f) for f in files)
    if opts["cold"]:
        evict(files)
    cached = page_cache(files)
    t0 = time.time()
    rc = battery.run_logged(cmd, wd, opts["timeout"])
    elapsed = time.time() - t0
    keys = report_keys(os.path.join(wd, "p_report.txt"))
    # rugnux's own WALL_TIME where it wrote one: the runner's clock also counts the wait for a GPU slot under --gpulock
    wall = num(keys.get("WALL_TIME")) or elapsed
    images = num(keys.get("IMAGES_PROCESSED"))
    rng = keys.get("INCLUDE_RESOLUTION_RANGE", "").split()
    row.update(command=short, command_run=" ".join(cmd), exit_code=rc, elapsed_s=round(elapsed, 1), wall_s=round(wall, 1),
               io_bytes=io_bytes,
               # with a frame limit (a smoke tier) only part of each file is read: no floor then
               io_floor_s=None if frame_limit(e, opts) else round(io_bytes / (opts["io_gbps"] * 1e9), 1),
               cache=cache_state(cached),
               input_files=len(files), images=int(images) if images else None,
               ms_per_image=round(1000 * wall / images, 2) if images else None,
               indexed_pct=round(100 * num(keys["INDEXING_RATE"]), 1) if keys.get("INDEXING_RATE") else None,
               d_min=num(rng[-1]) if rng else None, r_split=num(keys.get("R_SPLIT")),
               cc_half_split=num(keys.get("CC_HALF_SPLIT")), r_free_model_check=num(keys.get("R_FREE")))
    if rc != 0 or not keys:
        return dict(row, verdict="crash" if rc else "fail", reason=battery.failure_note(os.path.join(wd, "run.log")))
    if e.get("groups"):
        return run_null(wd, binary, e, opts, model, row)
    if e.get("pdb"):
        row.update(score(wd, os.path.join(wd, "p.mtz"), e, st["pdb_cache"]))
    return dict(row, verdict="done", reason="")


def run_null(wd, binary, e, opts, model, row):
    """The second half of a time-resolved set: the dark frames re-split into two halves from the run's
    p_process.h5 (--mode scale, CPU, minutes), the file dropped afterwards (tens of GB), and the two
    maps scored. The groups' image counts and merges come from the run's log."""
    log = open(os.path.join(wd, "p_log.txt"), errors="replace").read()
    counts = {g: int(n) for g, n in re.findall(r"Split: group (\w+) has (\d+) images", log)}
    merged = {g: (int(n), float(d)) for g, n, d in
              re.findall(r"Group (\w+): (\d+) frames merged, \d+ unique reflections to ([\d.]+) A", log)}
    row.update(images_dark=counts.get("dark"), images_light=counts.get("light"),
               merged_dark=merged.get("dark", (None,))[0], merged_light=merged.get("light", (None,))[0],
               d_min_dark=merged.get("dark", (None, None))[1], d_min_light=merged.get("light", (None, None))[1])
    nd = os.path.join(wd, "null")
    os.makedirs(nd)
    battery.write_json(os.path.join(nd, "null.json"), null_description(counts["dark"]))
    cmd = ([binary, "--mode", "scale", "-o", "n", "--no-export-unmerged"]
           + (["-N", str(opts["threads"])] if opts["threads"] else []) + ["null.json"])
    t0 = time.time()
    rc = battery.run_logged(cmd, nd, opts["timeout"])
    row.update(null_command_run=" ".join(cmd), null_exit_code=rc, null_wall_s=round(time.time() - t0, 1))
    if rc != 0:
        return dict(row, verdict="crash", reason="null: " + battery.failure_note(os.path.join(nd, "run.log")))
    os.remove(os.path.join(wd, "p_process.h5"))
    maps = {"light_dark": diffmap.score(os.path.join(wd, "p_light.mtz"), os.path.join(wd, "p_dark.mtz"),
                                        model, e["map_d_min"], e["sites"]),
            "null": diffmap.score(os.path.join(nd, "n_darkA.mtz"), os.path.join(nd, "n_darkB.mtz"),
                                  model, e["map_d_min"], e["sites"])}
    row.update(map_d_min=e["map_d_min"], maps=maps)
    row.update(tr_summary(row))
    return dict(row, verdict="done", reason="")


def peak(values):
    """The signed value of larger magnitude of a site's {"pos", "neg"}."""
    return values["pos"] if values["pos"] > -values["neg"] else values["neg"]


def tr_summary(row):
    """The row's headline numbers: the first site of the manifest, pooled over its chains, in the light -
    dark map and in the null; the null's largest |value| anywhere; their ratio; pass where the site's peak
    stands above everything in the null map."""
    main, null = row["maps"]["light_dark"], row["maps"]["null"]
    site = next(iter(main["sites"]))
    chains = main["sites"][site]
    pooled = "all" if "all" in chains else next(iter(chains))
    p = peak(chains[pooled])
    ratio = abs(p) / abs(null["cell_max"])
    return {"site": site, "peak": round(p, 2), "null_peak": round(peak(null["sites"][site][pooled]), 2),
            "null_cell_max": round(abs(null["cell_max"]), 2), "cell_max": round(main["cell_max"], 2),
            "cell_max_at": main["cell_max_at"], "ratio": round(ratio, 2), "n_refl": main["n_refl"],
            "r_iso": round(main["r_iso"], 4), "quality": "pass" if ratio > 1 else "fail"}


# ------------------------------------------------------------------ report

def fmt(v, key):
    if v is None:
        return "-"
    if key == "r_split":
        return f"{100 * v:.1f}%"
    if key in ("r_free", "r_free_deposited", "r_free_depdata"):
        return f"{v:.3f}"
    if key == "r_free_diff":
        return f"{v:+.3f}"
    if key == "images_deposited" and isinstance(v, (int, float)):
        return f"{int(v):,}"
    if key == "images":
        return f"{v:,}"
    if key in ("peak", "null_peak", "cell_max"):
        return f"{v:+.1f}"
    if key in ("null_cell_max", "ratio"):
        return f"{v:.2f}"
    return str(v)


def tr_rows(res):
    return [r for r in res if r.get("maps")]


def tr_lines(res):
    """The time-resolved table and, per set, every site and chain of both maps."""
    for r in tr_rows(res):
        r["images_groups"] = (f"{r['images_dark']:,} / {r['images_light']:,}"
                              if r.get("images_dark") is not None else None)
    lines = ["", "## Time-resolved difference maps", "",
             "light - dark at the map d_min, the dark model's phases (`diffmap.py`); values in units of the "
             "map's rms. peak: the largest |value| within 3 A of the first site's atoms, pooled over its chains; "
             "null: the same map between two halves of the dark frames, at the site and its largest |value| "
             "anywhere in the cell; ratio: |peak| / null max|cell|; quality: pass where the ratio is above 1. "
             "time: the split run; null: the re-split of its frames (`--mode scale`).", "",
             "| " + " | ".join(c for c, _ in TR_COLUMNS) + " |", "|" + "---|" * len(TR_COLUMNS)]
    for r in tr_rows(res):
        lines.append("| " + " | ".join(fmt(r.get(k), k) for _, k in TR_COLUMNS) + " |")
    lines += ["", "| set | map | site | chain | most positive | most negative |", "|---|---|---|---|---|---|"]
    for r in tr_rows(res):
        for name, m in r["maps"].items():
            for site, chains in m["sites"].items():
                for chain, v in chains.items():
                    lines.append(f"| {r['set']} | {name} | {site} | {chain} | {v['pos']:+.1f} | {v['neg']:+.1f} |")
    return lines


def render(run_dir, cache, src=None):
    """report.md of a run. A row scored by an older protocol (no r_free_depdata) is rescored from the
    merge in src's work/<set>/ (src: the run itself unless the report is written elsewhere), into
    run_dir's work/<set>/model_check/, and results.json is rewritten."""
    man = json.load(open(os.path.join(run_dir, "manifest.json")))
    res = json.load(open(os.path.join(run_dir, "results.json")))
    sets = {e["id"]: e for e in man["sets"]}
    stale = [r for r in res if r.get("verdict") == "done" and r.get("pdb") and "r_free_depdata" not in r
             and not r.get("maps")]
    for r in stale:
        r.update(score(os.path.join(run_dir, "work", r["set"]),
                       os.path.join(src or run_dir, "work", r["set"], "p.mtz"), sets[r["set"]], cache))
    if stale:
        battery.write_json(os.path.join(run_dir, "results.json"), res)
    for r in res:
        if r.get("maps"):
            continue
        if r.get("r_free") is not None and r.get("r_free_depdata") is not None:
            r["r_free_diff"] = r["r_free"] - r["r_free_depdata"]
        r["quality"] = quality(r.get("r_free"), r.get("r_free_depdata"))
    b = man["binary"]
    hw = man.get("hardware") or {}
    lines = [f"# Rugnux still battery - {os.path.basename(os.path.normpath(run_dir))}", "",
             f"- binary: rugnux {b.get('version')} (git {b.get('git')}), {b.get('flags', '?')}",
             f"- host: {man['host']}; {hw.get('cpu_model', '?')}, {hw.get('threads', '?')} threads, "
             f"{(hw.get('memory_gib') or 0):.0f} GiB; GPUs: "
             f"{', '.join(g['name'] for g in hw.get('gpus', [])) or 'none'}",
             f"- start {man['start']}, end {man.get('end') or 'unfinished'}; subset: {man.get('subset') or 'all sets'}"
             + ("; ABORTED" if man.get("aborted") else ""),
             f"- R_free rugnux: the deposited model against our merge, not refined (REFMAC's first cycle, bulk "
             f"solvent and anisotropic scale, the deposition's free set, the common reflections at the lower of "
             f"the two resolutions; model_check.py); R_free deposition: the same protocol on the deposited data, "
             f"the target; R_free published: the entry's own value, for information; difference: ours minus "
             f"the deposition's; quality: win where ours is lower by more than {DRAW}, "
             f"draw within {DRAW}, loss otherwise. Time: wall clock of the rugnux "
             f"command (to model validation); I/O floor: input bytes / {man['options']['io_gbps']} GB/s; page "
             f"cache: share of the input already in memory when the run started.", "",
             "| " + " | ".join(c for c, _ in COLUMNS) + " |", "|" + "---|" * len(COLUMNS)]
    for r in res:
        if not r.get("maps"):
            lines.append("| " + " | ".join(fmt(r.get(k), k) for _, k in COLUMNS) + " |")
    if tr_rows(res):
        lines += tr_lines(res)
    bad = [r for r in res if r.get("verdict") != "done"]
    if bad:
        lines += ["", "## Not processed", ""] + [f"- {r['set']}: {r.get('verdict')} - {r.get('reason')}" for r in bad]
    lines += ["", "## Commands", ""] + [f"- `{r['set']}`: `{r.get('command', '-')}`" for r in res]
    name = "report_PRIVATE.md" if man.get("private") else "report.md"
    open(os.path.join(run_dir, name), "w").write("\n".join(lines) + "\n")
    return os.path.join(run_dir, name)


# ------------------------------------------------------------------ commands

def cmd_run(a, st):
    sets = select(st, a.only, a.tier, a.private)
    if not sets:
        sys.exit("nothing selected")
    info = battery.binary_info(a.rugnux, a.build_dir)
    label = "still-" + (a.label or info.get("version") or "run")
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M")
    run_dir = os.path.join(st["runs_root"], f"{stamp}_{info['git']}_{label}" + ("_private" if a.private else ""))
    os.makedirs(run_dir)                      # never reuse or overwrite a run directory
    binary = os.path.join(run_dir, "bin", "rugnux")
    os.makedirs(os.path.dirname(binary))
    shutil.copy2(a.rugnux, binary)
    info.update(copied_from=os.path.realpath(a.rugnux), sha256=battery.sha256(binary))
    if a.gpulock and not st["gpulock"]:
        sys.exit("--gpulock: the site config names no gpulock")
    opts = {"threads": a.threads, "timeout": a.timeout, "tier": a.tier,
            "io_gbps": a.io_gbps, "cold": a.cold, "gpulock": st["gpulock"] if a.gpulock else None}
    man = {"kind": "still", "label": label, "private": a.private, "subset": a.only or (f"tier {a.tier}" if a.tier else None),
           "binary": info, "runner_git": battery.git(HERE, "rev-parse", "--short", "HEAD") or "unknown",
           "host": socket.gethostname(), "hardware": battery.hardware_info(),
           "start": datetime.datetime.now().isoformat(timespec="seconds"), "end": None, "complete": False,
           "options": opts, "sets": sets}
    battery.write_json(os.path.join(run_dir, "manifest.json"), man)
    print(f"run directory {run_dir}", flush=True)
    results = []
    try:
        for e in sets:
            row = run_one(run_dir, binary, e, st, opts)
            results.append(row)
            battery.write_json(os.path.join(run_dir, "results.json"), results)
            value = (f"peak={row.get('peak')} null={row.get('null_cell_max')} {row.get('quality')}" if row.get("maps")
                     else f"Rsplit={row.get('r_split')} Rfree={row.get('r_free')}")
            print(f"[{len(results)}/{len(sets)}] {e['id']:16s} {row['verdict']:8s} img={row.get('images')} "
                  f"idx={row.get('indexed_pct')}% {value} "
                  f"t={row.get('wall_s')}s io={row.get('io_floor_s')}s {row.get('cache')} {row.get('reason') or ''}",
                  flush=True)
    except KeyboardInterrupt:
        battery.mark_aborted(run_dir, f"interrupted after {len(results)} of {len(sets)} sets")
        sys.exit(f"aborted; {run_dir} is marked as such")
    man.update(end=datetime.datetime.now().isoformat(timespec="seconds"), complete=True)
    battery.write_json(os.path.join(run_dir, "manifest.json"), man)
    print(f"report {render(run_dir, st['pdb_cache'])}", flush=True)
    battery.make_read_only(run_dir)
    if any(r["verdict"] in ("crash", "fail") for r in results):
        sys.exit("some sets failed: " + ", ".join(r["set"] for r in results if r["verdict"] in ("crash", "fail")))


def run_path(st, run):
    return run if os.path.isdir(run) else os.path.join(st["runs_root"], run)


def cmd_compare(a, st):
    ra = {r["set"]: r for r in json.load(open(os.path.join(run_path(st, a.run_a), "results.json")))}
    rb = {r["set"]: r for r in json.load(open(os.path.join(run_path(st, a.run_b), "results.json")))}
    keys = [("indexed %", "indexed_pct"), ("d_min", "d_min"), ("R_split", "r_split"), ("R_free", "r_free"),
            ("time s", "wall_s"), ("cache", "cache")]
    tr_keys = [("indexed %", "indexed_pct"), ("peak", "peak"), ("null at site", "null_peak"),
               ("null max|cell|", "null_cell_max"), ("ratio", "ratio"), ("quality", "quality"), ("time s", "wall_s")]
    order = [s for s in ra if s in rb] + [s for s in rb if s not in ra]
    for cols, sets in ((keys, [s for s in order if not (ra.get(s) or rb[s]).get("maps")]),
                       (tr_keys, [s for s in order if (ra.get(s) or rb[s]).get("maps")])):
        if not sets:
            continue
        print("| set | " + " | ".join(f"{c} A -> B" for c, _ in cols) + " |")
        print("|---|" + "---|" * len(cols))
        for s in sets:
            x, y = ra.get(s, {}), rb.get(s, {})
            print(f"| {s} | " + " | ".join(f"{x.get(k, '-')} -> {y.get(k, '-')}" for _, k in cols) + " |")
        print()


def cmd_list(a, st):
    for d in sorted(glob.glob(os.path.join(st["runs_root"], "*_still-*"))):
        man = json.load(open(os.path.join(d, "manifest.json")))
        state = "aborted" if man.get("aborted") else "complete" if man.get("complete") else "unfinished"
        print(f"{os.path.basename(d):60s} {state}")


def cmd_report(a, st):
    src = run_path(st, a.run)
    dest = src
    if a.out:
        dest = os.path.join(a.out, os.path.basename(os.path.normpath(src)))
        os.makedirs(dest, exist_ok=True)
        for f in ("manifest.json", "results.json"):
            shutil.copyfile(os.path.join(src, f), os.path.join(dest, f))
    print(render(dest, st["pdb_cache"], src))


def cmd_keep(a, st):
    src = run_path(st, a.run)
    man = json.load(open(os.path.join(src, "manifest.json")))
    if man.get("private") or man.get("kind") != "still":
        sys.exit(f"{src}: refused - not a public still run")
    dest = os.path.join(battery.KEPT_ROOT, a.role, os.path.basename(os.path.normpath(src)))
    os.makedirs(dest, exist_ok=True)
    for name in KEPT_FILES:
        shutil.copyfile(os.path.join(src, name), os.path.join(dest, name))
    print(dest)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--site")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--rugnux", required=True)
    r.add_argument("--label")
    r.add_argument("--only")
    r.add_argument("--tier")
    r.add_argument("--private", action="store_true", help="the site's local-only still manifest")
    r.add_argument("--threads", type=int)
    r.add_argument("--cold", action="store_true", help="evict each set's input from the page cache before its run")
    r.add_argument("--gpulock", action="store_true", help="queue each rugnux behind the site's GPU lock")
    r.add_argument("--timeout", type=int, default=6 * 3600)
    r.add_argument("--build-dir")
    r.add_argument("--io-gbps", type=float, default=IO_GBPS)
    c = sub.add_parser("compare")
    c.add_argument("run_a")
    c.add_argument("run_b")
    p = sub.add_parser("report")
    p.add_argument("run")
    p.add_argument("--out")
    sub.add_parser("list")
    k = sub.add_parser("keep")
    k.add_argument("run")
    k.add_argument("--as", dest="role", required=True, choices=["workstation", "server"])
    a = ap.parse_args()
    st = load_site(a.site)
    {"run": cmd_run, "compare": cmd_compare, "list": cmd_list, "report": cmd_report, "keep": cmd_keep}[a.cmd](a, st)


if __name__ == "__main__":
    main()
