---
name: check-anomalous-signal
description: Measure whether a rugnux change helped or hurt the anomalous signal - anomalous difference density (ANODE peak height) at known scatterer sites, how to build a fair XDS reference, and the hand, -A and column traps. Use for any change to partiality, scaling, error model, outlier rejection or merging, and whenever "anomalous", "SAD", "ANODE", "SigAno" or "CC_anom" comes up in a comparison.
---

# Check the anomalous signal

The arbiter and its gate are documented in `docs/TESTS.md` ("The anomalous-peak-height arbiter");
the tool is `tools/battery/rugnux_anomalous.py`. Read that section first; this skill adds the
measurement rules.

## What to measure

- **Peak height (in map sigma) at the known sites, model-phased**, plus the highest off-site
  peak. This is the owner's criterion. Anomalous CC and SigAno are secondary columns; a uniform
  intensity rescale cancels in sigma units, which is why peak height survives partiality changes
  that fool ISa, R_meas and R-free.
- A dataset counts only when its reference arm clears the gate (top peak > 1.5x the highest
  off-site peak and >= 3 sites over 5 sigma). A failing dataset is `EXCLUDED`, never a zero.
- Look at the **low-resolution shells of a sharp crystal** when a metric disagrees with the map;
  the global number can hide a collapse there.

```
tools/battery/rugnux_anomalous.py --config <table>.json base=<dir-A> test=<dir-B>
tools/battery/rugnux_anomalous.py --place ...          # the one-off model placement, then held fixed
```

## A change of the sigmas: never on rugnux's own numbers

`ANOMALOUS_SCATTERER_MEAN_SIGMA`, the battery's `anom_sigma` and the `ANOM` column rise when sigmas
are merely inflated, with the intensities unchanged: French-Wilson and the sigma-weighted map both
use them as weights (ANODE does not). For an error-model, rejection or merge-weight change use a
judge that reads only the merged Bijvoet differences. The same holds for a baseline of 1.0.2 or
older, whose map was unweighted and reads about a quarter lower on the same merge:

```
tools/battery/anomalous_fixed.py --runs <baseline run> <new run> [--only a,b]   # fixed weights, seconds
tools/battery/rugnux_anomalous.py --config <table>.json base=<dir-A> test=<dir-B>   # ANODE
```

`anomalous_fixed.py` holds the model, phases, weights and French-Wilson treatment of the reference arm
and varies only I(+) - I(-); identical intensities read a ratio of exactly 1.000. Use it for every
set with a placed model, ANODE for the sets of the standing table. Rugnux's own columns still serve for
changes that leave the sigmas alone (geometry, integration, partiality).

## Traps

- **Same hand in both arms.** Anomalous is hand-sensitive; de-novo runs can land in the
  enantiomorph. Either run with `-S <model SG> -C <model cell>` or compare arms that share the
  de-novo hand. The model is placed once and held.
- **`-A` is not needed for the map.** The default Friedel-averaged merge carries I(+)/I(-); `-A`
  raises the anomalous statistics but does not raise the peaks, and on weak data halves the
  multiplicity the error model sees.
- **XDS reference: use XDSCONV**, never a POINTLESS->AIMLESS re-merge of `XDS_ASCII.HKL` (it keeps
  a quarter of the reflections and loses ~1.5 sigma of peak height, making rugnux look better than
  it is). `xdsconv` with `FRIEDEL'S_LAW=FALSE`, `MERGE=TRUE`, `OUTPUT_FILE=... SHELX`, then
  `shelxc` and `anode` exactly as for a rugnux MTZ.
- **SHELX HKLF4 export**: scale so max I < 9999, or F8.2 overflows and SHELXC reports a corrupted
  file.
- **Map reading**: read site densities with cubic interpolation; trilinear on a d_min/3 grid
  under-reads sharp peaks by up to a quarter and can reorder sites.
- Do not propose dropping the per-hand French-Wilson conversion on literature grounds: measured,
  it costs 0.5-0.9 sigma where the signal is weak.
- A multi-sweep merge takes one sweep decision for every output: a sweep joins or it does not,
  never different sweep sets for IMEAN and the anomalous differences.

## Reporting

Per dataset: mean site height, off-site floor, paired per-site change between arms; then anomalous
CC. Name datasets only by their open-arm PDB id or in-house standard name; private sets stay
unnamed outside the machine.
