---
name: crosscheck-external-programs
description: Cross-check a rugnux result against XDS, CCP4 (pointless, aimless, ctruncate, xtriage, anode), Phenix or DIALS - how to find and source those installs, what to feed them, and the comparison traps (XDS screw axes, last SPACE_GROUP_NUMBER, polarisation, negative sigmas, reindexing, resolution range, paired-refinement control). Use when asked whether XDS/DIALS "agrees", when building a reference, or when a battery reference row looks wrong.
---

# Cross-check against external programs

Run the programs as black boxes and cite them; what else may be done with them and their code is
AGENTS.md "Other programs" (under Licences and academic credit).

## Finding them

Install paths are site-specific and come from the site's local notes (the battery's site config
names the few it uses, e.g. `shelxl`). What is needed:

- **CCP4** (source its `ccp4.setup-sh`): pointless, aimless, ctruncate, sftools, mtzdump, xdsconv,
  shelxc, anode.
- **Phenix** (source its `phenix_env.sh`): phenix.xtriage, iotbx.merging_statistics; its bundled
  DIALS may not read our files.
- **DIALS** as its own standalone release (3.29 was checked): that one reads uint32 Jungfraujoch
  HDF5; xia2 needs CCP4 sourced first.
- **XDS** (`xds_par`) with `LIB=` pointing at the Durin plugin (or ours, `xds-plugin/`).

`which` finds none of them in a fresh shell; that does not mean they are absent. Their outputs are
independent reference implementations for anything rugnux computes about merged data; a battery
run's `<set>.mtz` (IMEAN/SIGIMEAN, F/SIGF) feeds xtriage and ctruncate directly. The README section
"Symmetry evidence from external programs" (`tools/battery/README.md`) is the formal procedure for
space-group evidence.

## XDS traps

- **Screw axes:** XDS never tests them; `SPACE_GROUP_NUMBER` in `CORRECT.LP` was supplied by a
  human. "XDS says P2_1" is not an independent arbiter; compare at point-group + centring level.
- **Which group:** the **last** `SPACE_GROUP_NUMBER=` in `CORRECT.LP` is what CORRECT merged in;
  the first is INTEGRATE's (often P1).
- **Resolution range:** `INCLUDE_RESOLUTION_RANGE` left at 0 or at the detector edge is reach, not
  signal; the battery derives the reference d_min from the `*`-marked CC1/2 shells (README "The XDS
  reference d_min"). Never force XDS's range onto rugnux.
- **`INTEGRATE.HKL` is not polarisation-corrected**, rugnux's observations are: a per-observation
  comparison shows a fake zeta/azimuth trend.
- **`XDS_ASCII.HKL` flags MISFITs with negative sigma** (0.3-19 % of records); drop them.
- **Reindex before refining:** XDS may sit in a symmetry-allowed alternative indexing; run
  `pointless xdsin XDS_ASCII.HKL hklref <rugnux>.mtz` (no SPACEGROUP card with HKLREF) and force both
  onto one cell, or R-free against XDS is spuriously catastrophic.
- **Anomalous reference:** XDSCONV, not a CCP4 re-merge (`check-anomalous-signal`).

## Model-based comparisons

- R-free of the deposited model: same free set, same resolution, same protocol for both arms;
  refinement is for development, publication uses the deposited model as given.
- **Paired refinement needs a positive control.** The method penalises the extended arm by
  0.25-0.6 % R_free even for extensions that are certainly real; run coarse-cut -> published-limit
  on the same crystal and subtract, or every verdict reads as a failure. dR_free below 0.2-0.3 % is
  noise.
- Deposited models and structure factors: `https://files.rcsb.org/download/<CODE>.cif` and
  `<CODE>-sf.cif` (open-arm ids only in anything committed).

## DIALS notes

Only a DIALS/xia2 as above reads our uint32 HDF5; `dials.export format=xds` writes a
`MINIMUM_VALID_PIXEL_VALUE` XDS rejects (set 0). XDS's `STRONG_PIXEL` is retired (`SIGNAL_PIXEL`).
