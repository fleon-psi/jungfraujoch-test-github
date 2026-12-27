# Rugnux with other programs

What the reflection files promise to a reading program, and the minimum commands that get each
downstream suite running on Rugnux output.

```{contents} On this page
:local:
:depth: 2
```

## Reflection-file conventions

**mmCIF.** Standard items carry their standard meanings — `_refln.intensity_meas` / `_intensity_sigma`,
the `pdbx_I_plus`/`pdbx_I_minus` and `pdbx_F_plus`/`pdbx_F_minus` anomalous pairs, `_reflns.*` and
`_reflns_shell.*` for the merging statistics, `_reflns.B_iso_Wilson_estimate` for the Wilson B, and
`_cell.*` / `_diffrn_radiation_wavelength.wavelength` for the geometry. On rotation data `_cell.*_esd`
carries the cell's standard uncertainties (`.` for a parameter the symmetry fixes) and
`_cell_measurement.reflns_used` / `theta_min` / `theta_max` the reflections they were measured on (see
[Cell e.s.d.s](RUGNUX_REPORT.md#cell-esds)).

`_software` names Rugnux under the dictionary's classifications `data reduction` and `data scaling`
(version and git commit), and Jungfraujoch under `data collection` where the input file records the
Jungfraujoch release that collected it; each row
points through `_software.citation_id` at its paper in the `_citation` and
`_citation_author` loops.

Anything Rugnux reports that has no standard item is written under a **`jfjoch_`** prefix, inside the
standard category it belongs to. That is a deliberate choice: a reader that does not know these items
ignores them, and one that does can find them without guessing.

| item | meaning |
|---|---|
| `_reflns.jfjoch_diffrn_ISa` | Asymptotic I/σ in **XDS's sense**: the whole-range `1/√(a·b)` of the error model, so it can be read directly against a `CORRECT.LP`. Rotation only: a stills merge writes the error-model terms instead |
| `_reflns.jfjoch_diffrn_ISa_asymptotic` | The **strong-reflection** tier — the counting-subtracted scatter of well-measured groups. XDS has no equivalent, and it can only ever be the more optimistic of the two. Rotation path only |
| `_reflns.jfjoch_error_model_a`, `_b` | The error model in XDS's convention, `σ² = a(σ₀² + b·I²)`, so the ISa above is re-derivable from the file rather than taken on trust |
| `_reflns.jfjoch_error_model_c` | Stills only: the partiality term, `σ² = a(σ₀² + b·I² + c·((1−p)/p)²·I²)` with p the observation's partiality |
| `_reflns.jfjoch_second_moment_I` | Twinning second moment ⟨I²⟩/⟨I⟩² — 2.00 untwinned, 1.50 for a perfect twin |
| `_reflns.jfjoch_L_test_mean_abs_L`, `_L_test_mean_L_squared` | Padilla–Yeates L-test. ⟨\|L\|⟩ is 0.500 untwinned / 0.375 for a perfect twin; ⟨L²⟩ is 0.333 / 0.200. Written only when the test found pairs |
| `_reflns.jfjoch_radiation_damage_relative_B` | Relative *B* from the first to the last rotation batch (Å², the Debye–Waller *B* of the Wilson *B*); positive is the usual direction, high-resolution intensity fading with dose |
| `_jfjoch_radiation_damage_batch.*` | Per-batch loop: `id`, `rotation_start_deg`, `relative_B` |
| `_diffrn_detector.jfjoch_distance_mm`, `_jfjoch_beam_center_x_pxl`, `_jfjoch_beam_center_y_pxl` | The refined detector geometry actually used, which is not otherwise recoverable from the reflection file |
| `_reflns.pdbx_aniso_B_tensor_eigenvalue_1..3`, `_pdbx_aniso_B_tensor_eigenvector_*` | The anisotropy tensor, eigen-decomposed. Eigenvalues are **relative to the weakest direction** (so the third is 0 and the first is the anisotropic Δ*B*), because only the deviatoric part is determined; eigenvectors are in the PDB orthogonalisation convention. Not written for a cubic Laue class, where symmetry forces Δ*B* to be zero |
| `_reflns.jfjoch_aniso_delta_B`, `_jfjoch_aniso_delta_B_linear` | The anisotropic Δ*B*, and the part of it that actually follows exp(−½ **s**ᵀ*B***s**). The second is what the verdict is gated on |
| `_reflns.jfjoch_aniso_d_min_1..3` | Diffraction limit (Å) along each principal direction. A comment marks a value that is the edge of the measured data rather than the crystal's own limit |
| `_reflns.jfjoch_aniso_shape`, `_jfjoch_aniso_floor`, `_jfjoch_aniso_significance`, `_jfjoch_aniso_verdict` | The resolution signature of the deficit, the data set's own systematic-error floor, Δ*B*<sub>linear</sub> over that floor, and the resulting verdict. Each carries its vocabulary as a comment |

**SHELX HKLF 4** (`<prefix>.hkl`). Fixed-format `3I4,2F8.2` — `h k l I σ(I)`, terminated by a
`0 0 0` record — which is what **SHELXL**, **SHELXC**, **SHELXD** and **ANODE** expect. It is
written with a SHELX instruction file, `<prefix>.ins`, beside it: `CELL`, `ZERR` (Z and the cell's
e.s.d.s, measured on rotation runs and written as 0 where they were not, as on stills or in
`--mode scale`; SHELXL stops with `** ZERR MISSING **` without the line), `LATT` and `SYMM`, and a
placeholder `SFAC`/`UNIT` (see
[Small-molecule structures](#small-molecule-structures-with-shelxt-and-shelxl)). No line is longer
than the 80 characters SHELXL accepts. Two properties of
the `.hkl` worth knowing before using it:

- **On rotation data it is unmerged**: one record per full reflection (its partials summed), with the
  per-frame scale and every correction applied and the σ(I) the merge weighted it with, but not
  averaged with its symmetry equivalents, and at the index it was measured at — the chemical
  crystallographer's convention, so SHELXL computes Rint and Rsigma itself and Friedel mates keep
  their own records. Observations the merge rejected as outliers or left out for an overloaded pixel,
  and those beyond its resolution cut, are not in the file. There is no batch number column (in HKLF 4 that selects a BASF scale factor).
  A **stills** run writes the merged reflections instead, Bijvoet mates at `+hkl` and `-hkl`, and so
  does a **joint merge of several sweeps**: its anomalous differences allow each sweep its own mean
  intensity (see `I(+)`/`I(-)` below), and a program that re-merged the unmerged records across the sweeps
  would form them across the sweeps again.
- **Intensities are rescaled** by a single global factor so the largest `|I|` or `σ(I)` is 9999.00:
  nothing overflows the `F8.2` field, a negative intensity included.
  `I` and `σ(I)` share that factor, so every ratio — and therefore the anomalous signal — is
  untouched, but the absolute scale is not meaningful. This matters only if you intend to compare
  magnitudes with another file; SHELXC and ANODE use ratios alone.

**MTZ** (`<prefix>.mtz`). The CCP4 anomalous layout, with the
column types CCP4 programs dispatch on:

```
H K L IMEAN SIGIMEAN N I(+) SIGI(+) I(-) SIGI(-) N(+) N(-) F SIGF F(+) SIGF(+) F(-) SIGF(-) FreeR_flag
H H H    J        Q I    K       M    K       M    I    I F    Q    G       L    G       L          I
```

`F` is the French–Wilson amplitude; `N` is the number of observations merged into `IMEAN`, and
`N(+)`/`N(-)` into each Bijvoet hand (the multiplicity columns `dials.merge` writes). The header carries the determined space group, the refined cell
and the wavelength, on a dataset of its own behind the reserved `HKL_base`, which is where the MTZ
format puts them. `<prefix>_unmerged.mtz` reads 1.54187 Å (CCP4's Cu Kα default) under `mtzinfo`
and is not wrong: its columns sit on `HKL_base` deliberately, as POINTLESS expects, and the
wavelength AIMLESS and POINTLESS read is the per-batch one, which is correct. The Bijvoet columns
are present on any rotation merge, with or without `-A`; a stills merge keeps the hands apart only
under `-A`, and without it the file stops after `F SIGF FreeR_flag`.

On a joint merge of several sweeps, `I(+)` - `I(-)` allows each sweep a mean intensity of its own, off the
others' by as much as the sweeps are measured to scatter: a sweep that measured both hands contributes its
own difference, and one that measured a single hand contributes that hand at a variance raised by the
scatter. The two hands are set about the midpoint of the hands merged over all sweeps, each with
σ = σ(ΔI)/√2 so that √(σ(+)² + σ(-)²) is the difference's σ. `IMEAN`, `N(+)` and `N(-)` are
those of the merge of every observation; a single sweep's files are unchanged by this. See
[CPU data analysis](CPU_DATA_ANALYSIS_INTEGRATION.md) for why.

There is deliberately **no `DANO`/`SIGDANO`** pair, the anomalous difference columns a CCP4 merged
file usually carries. They are a restatement rather than a measurement: `DANO` is `F(+) − F(-)` and
`SIGDANO` is `√(σ(+)² + σ(−)²)`, the quadrature sum being the convention whether or not the two
mates came from one scale model. Every program in the phasing routes below reads the Bijvoet columns directly and forms the
difference itself, and CCP4's own phasing engines prefer them: `bp3` and `afro` want `F+/SF+/F-/SF-`
and tell a user holding `F`/`DANO` to convert *to* that form, and `mtz2sca` ranks `I(+/-)` over
`F(+/-)` over `F/DANO`. Where the pair is genuinely wanted — `fft`'s anomalous-difference Fourier
takes a `DANO` label and has no other spelling — one command makes it, with the `ISYM` column that
belongs beside it:

```
ctruncate -hklin myrun.mtz -hklout myrun_ct.mtz \
    -colin '/*/*/[IMEAN,SIGIMEAN]' -colano '/*/*/[I(+),SIGI(+),I(-),SIGI(-)]'
```

## The unmerged export

`<prefix>_unmerged.mtz` holds the observations unmerged, in the column
layout POINTLESS writes and **aimless**, **pointless**, **careless** and `iotbx.merging_statistics`
read. It is written by default for rotation data, in `--mode mx` and `--mode scale` alike and with
`--no-merge` as well, and it replaces nothing — Rugnux still writes its own merged files in the same run. It needs an
output prefix (`-o`). It is the largest file a run produces, larger on a dense rotation dataset than
the merged `.mtz`, `.cif` and `.hkl` put together, so a run that only wants the merged numbers — a
regression battery, or a throughput pipeline — turns it off with `--no-export-unmerged`.

A stills run writes it only when `--export-unmerged` is given, in the same modes. Its observations run to
hundreds of millions on a long serial run: the file is written a part at a time, its rows never all held in
memory, and a run past the 2,147,483,647 rows an MTZ file can count writes no unmerged MTZ and says so in its
log, with the number of rows - the observations are then kept in the `_process.h5` (`--write-process-h5`, or
`--no-merge`), which `--mode scale` reads back, and the merge in the CrystFEL-style `_crystfel.hkl` files. A
split run ([Split runs](RUGNUX_SPLIT.md)) writes one file, of all its frames.

Use it to scale the data with a different program, to have pointless give an independent opinion on
the space group, or to compare Rugnux's merge against another one on identical input. Each sweep's
file is self-contained, so several of them can be handed to pointless and aimless as separate
`HKLIN`s to merge sweeps Rugnux processed separately (`--sweeps separate`).

> **Trap when combining a wild-carded series.** For an `HKLIN` given with wild-cards, POINTLESS
> accepts the files in order and **terminates acceptance at the first file out of chronological
> order**, then merges what it kept and prints a plausible result. Its own keyword lifts the check —
> `ALLOW OUTOFSEQUENCEFILES` — or name each file as its own `HKLIN`, which is not a series; either
> way, check the file count in its log against the number you meant to give.

**Columns.** `H K L M/ISYM BATCH I SIGI FRACTIONCALC XDET YDET ROT LP QE FLIGHT FLAG` —
POINTLESS's own set down to `FLAG`, plus `QE` and `FLIGHT` (the sensor-efficiency and flight-path
divisors described below; `QE` is DIALS's column) — then four Rugnux extras, `DELPHI` (offset from
the centre of the rocking curve), `ZETA` (the Lorentz geometry of that curve), `BGMEAN` and `BGVAR`
(the background that was subtracted, and its variance).
On a **stills** run the file holds what the run keeps of an observation to the merge (a compact store: the
positions, the background, the rocking-curve geometry and the three corrections apart are not kept), so its
columns are `H K L M/ISYM BATCH I SIGI FRACTIONCALC ROT CORR FLAG`: the POINTLESS set less `XDET` and `YDET`,
with `CORR` - the one deterministic correction `I` was multiplied by, `LP x QE x FLIGHT`, so that `I / CORR`
is the raw count sum - in `LP`'s place.
`BATCH` is the image ordinal plus one, and a batch header is written for every batch that carries an
observation. `M/ISYM` records both the symmetry operation and the Friedel hand, so the index as
measured is recoverable from the index as stored.

**Header symmetry and order.** The file's MTZ header carries the **space group the run determined**
(P1 where none was), and the rows are **sorted on `H K L M/ISYM BATCH`** — the order POINTLESS
leaves an unmerged file in, and the order AIMLESS requires of its input — so both programs take the
file directly.

**Scaled, on a rotation merge.** Where the merge ran on a rotation sweep, `I` and `SIGI` are those of
the merge's own fulls - every correction, the partiality and the scale applied, and the sigma the merge
weighted the full by - as a scaling program's unmerged output carries them. There is one row for each
full the merge used and for nothing else: a full it did not keep (an outlier, past the resolution cut, or
in an ice-ring band it left out) is not written; `FLAG` is then 0 throughout. `BATCH` is the image whose
scale the merge applied to the full, the one its rocking curve peaks on. A program that merges this file
reproduces Rugnux's merge, and one that scales it again starts from the scaled data.
The file's title says `scaled`. Each row's other columns are those of the event it was measured in, so the
paragraphs below - which describe the unscaled file written otherwise (stills, `--no-merge`, and
`--export-unmerged-partials`) - still hold for them, but not for `I` and `SIGI`. No `SCALEUSED` column is
written: a full is a weighted combination of its partials, each on its own frame's scale, so no one factor
takes it back to their sum.

**What has been applied to the intensities, and what has not (unscaled).** `I` and `SIGI` carry the
**deterministic per-reflection corrections and nothing else**. Three columns record them: `LP` is
Lorentz x polarization; `QE` is the sensor's quantum efficiency at the angle the diffracted beam
meets the detector; and `FLIGHT` is the attenuation in the medium the reflection crossed on its way
there. `QE` and `FLIGHT` are both **divisors** normalised to 1 at normal incidence, so raw counts are
`I / LP * QE * FLIGHT`. They are applied because they are per-observation geometry that varies by
more than two orders of magnitude across a sweep and no reader can reconstruct them. `QE` is at least
1 and `FLIGHT` at most 1: an oblique reflection crosses more sensor, which makes it read high, and
more of the medium, which makes it read low. `FLIGHT` is a column of ones under
`--flight-path vacuum`.

`QE` is kept out of `LP` because that is what the field means by `LP`: XDS's `RLP` is Lorentz x
polarization alone, and DIALS fills `LP` from lorentz/polarization only and writes `QE` as a separate column —
a column of ones where it has no correction. Rugnux normalises `QE` to normal incidence where DIALS
stores the un-normalised absorbed fraction; the two differ by a per-dataset constant, i.e. by an
overall scale. Deliberately *not* applied:
the **partiality is not divided out** (it is reported in `FRACTIONCALC`), and the **per-image scale is
not applied at all** — those programs fit their own scale model, and handing them pre-scaled data
would have them fit a correction to a correction. No resolution cut, outlier rejection or ice-ring
filtering is applied either.

**Partials.** On a rotation run the partials of each reflection are summed into one full, using the
same rule Rugnux's own 3D combine uses — consecutive frames no more than two apart — and the full is
written at the batch its rocking curve is centred on, with the summed rocking-curve fraction in
`FRACTIONCALC`. An event that caught less of its rocking curve than `--min-captured-fraction` (or
`--min-partiality`) is not written, and neither is one with an overloaded pixel on any of its frames,
exactly as in the merge. Summing is the default because a downstream program's own partial
handling is far more conservative than Rugnux's: given raw partials, AIMLESS accepts only a small
fraction of the file; given summed fulls it uses essentially all of it. `--export-unmerged-partials` writes the unsummed form to
`<prefix>_unmerged_partials.mtz` for a program that would rather sum them itself (rotation data only).

**Systematic absences.** Lattice-**centring** absences are not written; **screw and glide** absences
are. Prediction runs in a primitive setting so that the space-group search can test the centring,
but the interstitial reflections that leaves make a reading program take the lattice for primitive
and demote the group. Screw and glide absences are kept because they are the evidence the space
group was chosen on — deleting them would turn a reading program's test into an assumption. XDS and
DIALS draw the line in the same place.

**Scan axis.** The batch headers carry the goniometer axis **negated** relative to the one in the
input file. This is not a correction to the file: Rugnux brings an observation made at angle φ back
to zero by rotating it by +φ, so the crystal itself turns by −φ, and an MTZ batch header records the
axis a batch's own increasing `PHI` turns the crystal about. With the sign as exported, POINTLESS's
independently determined orientation matrix agrees with Rugnux's.

## Taking the data onward

The reflection files are inputs to other suites, and the handover has a few conventions worth one
line each. These are the minimum commands that get each program running on Rugnux output.

**phenix.** The merged files carry both the mean intensity and the Bijvoet pairs, and a phenix
program that has not said which it wants stops on the pair of them — from the MTZ and from the
mmCIF alike, each listing its own format's labels:

```
Sorry: Multiple equally suitable arrays of observed xray data found.

Possible choices:
  myrun.mtz:IMEAN,SIGIMEAN
  myrun.mtz:I(+),SIGI(+),I(-),SIGI(-)
```

This is not a fault in the file: a mean-intensity array and an anomalous one score equally
whenever the calling program states no preference (ctruncate's output ties the same way), and the
only file change that removes the tie is dropping the Bijvoet columns, which would take the
anomalous signal - and the whole [SHELX route](#experimental-phasing-with-shelx) - with it.

So the answer is a label. The parameter name differs by program, which is the part that catches
people out:

```
phenix.xtriage myrun.mtz xray_data.obs_labels=IMEAN
phenix.xtriage myrun.mtz "xray_data.obs_labels=I(+)"        # the Bijvoet array instead
phenix.refine  model.pdb myrun.mtz miller_array.labels.name=IMEAN
```

`IMEAN` on its own is enough — the match is on a substring — and `IMEAN,SIGIMEAN` and the
fully-qualified `scaling.input.xray_data.obs_labels=` work equally. Quote the anomalous one: the
parentheses are shell syntax otherwise. The same behaviour appears on the mmCIF in that format's own
vocabulary, and a label from one format does not work on the other (`Sorry: No matching array`):

```
phenix.xtriage myrun.cif xray_data.obs_labels=intensity_meas
phenix.xtriage myrun.cif xray_data.obs_labels=pdbx_I_plus
```

**A program that states a preference needs none of this.** `phenix.hyss`, `phenix.find_peaks_holes`,
`phenix.molprobity` and the data import behind `phenix.autosol` ask for anomalous data by preference,
which breaks the tie for them. `phenix.hyss myrun.mtz n_sites=6 scattering_type=S` opens the file
with no labels given, reports `Miller array info: myrun.mtz:I(+),SIGI(+),I(-),SIGI(-)`, and forms the
anomalous differences itself.

**The R-free convention.** `FreeR_flag` is **0 = free, 1 = work** — the CCP4 convention the
column's own name belongs to (5 % free by default). REFMAC5's default `FREE 0` reads it directly
and phenix.refine detects the numbering on its own, so neither needs a keyword:

```
refmac5 XYZIN model.pdb HKLIN myrun.mtz XYZOUT refined.pdb HKLOUT refined.mtz <<eof
LABIN FP=F SIGFP=SIGF FREE=FreeR_flag
NCYC 10
END
eof
```

**POINTLESS / AIMLESS.** `myrun_unmerged.mtz` opens in both directly — it is sorted the way AIMLESS
requires and its header carries the determined space group (see
[The unmerged export](#the-unmerged-export)). Running pointless first remains the safe route, and
its independent space-group opinion is what the file exists for:

```
pointless HKLIN myrun_unmerged.mtz HKLOUT sorted.mtz
aimless   HKLIN sorted.mtz         HKLOUT scaled.mtz
```

Several sweeps of one crystal form go in as separate `HKLIN`s to the same pointless run — that is
how sweeps Rugnux processed separately (`--sweeps separate`) are merged.

**careless** wants unmerged, unscaled intensities carrying only the deterministic per-reflection
corrections, with the partiality reported and not divided out - on a rotation merge that is
`--export-unmerged-partials` (`<prefix>_unmerged_partials.mtz`), as `<prefix>_unmerged.mtz` is scaled there. Against its published examples, two renames: `BG`/`SIGBG` are called `BGMEAN`/`BGVAR` here
**and `BGVAR` is a variance, not a sigma**. A `QE` column is present, as in DIALS output
(normalised to 1 at normal incidence where DIALS stores the absorbed fraction — a per-dataset
overall scale). `Hobs`/`Kobs`/`Lobs` are reconstructed from `M/ISYM` by reciprocalspaceship, and
`dHKL` careless computes from the cell, so the metadata string that names this file's columns is

```
careless mono --anomalous "BATCH,dHKL,Hobs,Kobs,Lobs,XDET,YDET,BGMEAN,BGVAR,LP,FRACTIONCALC" \
    myrun_unmerged.mtz out/myrun
```

**Molecular replacement and experimental phasing** each get a section of their own below —
[Phaser](#molecular-replacement-with-phaser) and [SHELXC/D/E](#experimental-phasing-with-shelx).
Rugnux does molecular replacement itself. Experimental phasing is where it stops. Both sections meet
the one thing the merged intensities could not decide: which of several space groups the data are in.

**`iotbx.merging_statistics myrun_unmerged.mtz`** needs no arguments or label choices at all.

**Stills.** A stills merge also writes `myrun_crystfel.hkl`, `myrun_crystfel.hkl1` and
`myrun_crystfel.hkl2` - the merge and its two frame-whole half-sets as CrystFEL reflection lists - which
CCP4's `import_serial` turns into statistics and an MTZ at any resolution cut in about a second; the
command is given with the [serial-stills mode](RUGNUX_CLI.md#running-each-mode).

## Molecular replacement with Phaser

Rugnux places a search model by molecular replacement in the run itself (`--model`, `--mr`; see
[Models and reference data](RUGNUX_MODEL_AND_REFERENCE.md)), in every space group the merge cannot
tell apart, and refines what it places. This section is for running Phaser on the files anyway, for
a second placement to compare with, for a search model or an ensemble prepared outside, or in a
workflow that already uses it. Both CCP4 and phenix ship it — `phaser` and `phenix.phaser`, Phaser
2.8.3 in both — and either takes the merged `myrun.mtz` as it is written.

**No `LABIN`, no label choices.** Phaser reads the cell, the space group and the resolution range
out of the file and picks the intensity columns itself. Where phenix stops on a merged file because
it cannot choose between two equally usable observation arrays (see above), Phaser simply announces
what it took:

```
   Data read from mtz file: myrun.mtz
   Space-Group Name (Hall Symbol): P 41 21 2 ( P 4abw 2nw)
   Unit Cell:   78.06   78.06   37.70   90.00   90.00   90.00
   Column Labels Selected: IMEAN SIGIMEAN
   Resolution on Mtz file:  0.99 39.03
```

So the whole run is the model and the cell contents:

```
phaser <<eof
MODE MR_AUTO
HKLIN myrun.mtz
ENSEMBLE model PDBFILE model.pdb IDENTITY 1.0
COMPOSITION PROTEIN MW 14300 NUMBER 1
SEARCH ENSEMBLE model NUMBER 1
ROOT myrun_mr
eof
```

Phaser reads the file without warnings.

**The space group is the interesting part.** `SPACE_GROUP_NAME` in the results report is a scalar
and reads like a determination, but it is one of the groups the absences allow, chosen by
convention — section 2 says which others it could not separate, as `SPACE_GROUP_ALTERNATIVES`,
and whether the hand is open, as `SPACE_GROUP_ENANTIOMORPH= UNDETERMINED`. Merged intensities never
name a hand: an enantiomorphic pair has the same absences and the same Laue class. A model
placement settles it, because a wrong hand simply fails to place the model. Rugnux's own placement
does this, and so does Phaser's.

It does this **without being asked**. `MODE MR_AUTO` defaults to `SGALTERNATIVE SELECT HAND`, so the
run above listed

```
   Space Group(s) to be tested:
     P 43 21 2
     P 41 21 2
```

and returned a single solution in `P 43 21 2` — the hand opposite the one in the MTZ header.
Nothing in the command asked for that. The space group of the solution is the answer, whichever hand
the file happened to carry, and it is on the `SOLU SPAC` line of the `.sol` file and in the `CRYST1`
of the placed model.

**When the alternative is not the hand**, name it. `SPACE_GROUP_ALTERNATIVES` also carries screw
variants that share a point group — `I 2 3` and `I 21 3` on a body-centred cubic lattice is the
common one — and `SGALTERNATIVE SELECT ALL` searches every group Phaser derives from the input one
by translation symmetry. On a `P 41 21 2` input that is all eight of `P 4 2 2` … `P 43 21 2`, at
little extra cost; on an `I 2 3` input it is `I 2 3`, `I 21 3` and an
origin-shifted `I 2 3`. To see the list a given file would produce without searching it,
`MODE CCA` prints it and stops:

```
phaser <<eof
MODE CCA
HKLIN myrun.mtz
COMPOSITION PROTEIN MW 14300 NUMBER 1
ROOT myrun_cca
eof
```

**What Phaser cannot repair from this file** is a wrong *point* group. `SGALTERNATIVE` moves within
one, so a run whose report carries a non-`NONE` `SPACE_GROUP_REFUSED_POINT_GROUP`, or a point group
you suspect is too high, has to be merged again rather than searched again — re-run Rugnux with `-S` set to the subgroup
(`-S 1` for P1), or merge `myrun_unmerged.mtz` through pointless.

**mmCIF is not a route into Phaser.** `HKLIN myrun.cif` stops at `FILE OPENING ERROR: myrun.cif`,
in both the CCP4 and the phenix build — 2.8.3 reads MTZ only. Convert rather than look for a
keyword:

```
gemmi cif2mtz myrun.cif fromcif.mtz
```

The converted file's amplitude columns come out as `FP`/`SIGFP` where Rugnux's own MTZ
writes `F`/`SIGF`, which matters only if you were naming columns by hand; the automatic choice is `IMEAN`/`SIGIMEAN` either way. Since Rugnux writes
the MTZ and the mmCIF in the same run, the conversion is only worth knowing about for a file that
arrived without its `.mtz`.

## Small-molecule structures with SHELXT and SHELXL

A small-molecule sweep (see [Small-molecule data](RUGNUX_TUTORIAL.md#small-molecule-data)) goes to
SHELX as **`xtal.hkl`**, the rotation run's scaled reflections unmerged, in HKLF 4, with the instruction
file **`xtal.ins`** beside it. `shelxt` and `shelxl` come with CCP4 as well as with the SHELX
distribution. The `.ins` is one file that both programs accept, and holds what the data determine:

```
TITL xtal in P 1 21/c 1
REM Rugnux ...: CELL, ZERR, LATT and SYMM from the data.
REM SFAC/UNIT are a placeholder, an organic formula at 18 A^3 per non-H atom:
REM replace them with the real formula before refining with SHELXL.
CELL 0.61993 11.46667 5.57668 12.66796 90.0000 111.7124 90.0000
ZERR 4 0.00250 0.00067 0.00224 0.0000 0.0107 0.0000
LATT 1
SYMM -X,Y+1/2,-Z+1/2
SFAC C H N O
UNIT 29 29 6 7
TEMP -173.1
HKLF 4
END
```

- `CELL` is at the wavelength of the run, and `ZERR` carries Z and the cell's standard uncertainties
  (see [Cell e.s.d.s](RUGNUX_REPORT.md#cell-esds)); Z assumes one formula unit per general position.
  Where the run did not measure the e.s.d.s (stills, `--mode scale`) they are written as 0 and a
  `REM` says so: SHELXL stops with `** ZERR MISSING **` without the line, and then puts no e.s.d.s on
  the cell of its CIF.
- `LATT` and `SYMM` are the space group the report names.
- `SFAC` and `UNIT` are a **placeholder** - an organic composition at 18 Å³ per non-hydrogen atom -
  since the cell contents are what only the user knows. For an organic compound SHELXT can work with
  it (it reports the formula it found, and assigns the elements itself), but anything with heavier
  or inorganic elements needs the real `SFAC` first: with the placeholder, SHELXT cannot place a
  metal it has no scattering factor for, and may run for a long time without solving a structure
  the right `SFAC` solves in a second.
- `TEMP` is the sample temperature the data file records, in °C (see [Input formats](RUGNUX_FORMATS.md));
  SHELXL takes its starting U values and the CIF's `_diffrn_ambient_temperature` from it. Where the
  file records none (CBF, the CCD formats) a `REM` line stands in its place, and SHELXL assumes 20 °C:
  add `TEMP` after `UNIT` by hand for a cooled crystal (`TEMP -173` for 100 K).
- No line is longer than the 80 characters SHELXL accepts.

Solving and refining, with the formula filled in (`SFAC C H O`, `UNIT 24 32 28` for four molecules
of C6H8O7):

```
cp xtal.hkl struct.hkl
cp xtal.ins struct.ins      # then set SFAC / UNIT to the formula
shelxt struct
```

SHELXT takes the Laue group and the lattice from `LATT`/`SYMM` and determines the space group itself,
so where the report's `SPACE_GROUP_CENTRE=` is `NOT_DETERMINED` its choice is a second opinion on the
centre of symmetry. SHELXT writes its best solution as `struct_a.res`, with `struct_a.hkl` beside it
in the setting it chose (and the cell, `ZERR` and `TEMP` carried across), and refinement continues from
those:

```
cp struct_a.res struct_a.ins    # add ANIS (and the H atoms) as usual
shelxl struct_a
```

At a synchrotron wavelength SHELXL also prints `** Warning: DISP instructions may be required for
this wavelength **`: it has f′ and f″ built in only for the laboratory wavelengths, so give one `DISP`
line per `SFAC` element (after `SFAC`, before `UNIT`) with the values for the run's wavelength, which
GUI front ends such as Olex2 or ShelXle fill in, or accept the warning for light atoms at short
wavelengths, where they are small.

What SHELXL makes of the file:

- **It merges the equivalents itself** (`MERG 2`, its default) and prints R(int) and R(sigma) from
  them, which a merged file would hide. In a group without a centre of symmetry it keeps the Friedel
  opposites apart, so the absolute structure (the Flack parameter) comes from the same file, with no
  `-A` at processing.
- **The scale is arbitrary**: the intensities were multiplied by one factor so the largest fits the
  `F8.2` field. SHELXL refines its own overall scale, so nothing has to be done about it.
- **There is no batch column**, which in HKLF 4 would select a `BASF` scale factor; the reflections are
  on one scale already.
- **What the merge rejected is not in the file**: the outliers, and the measurements left out for an
  overloaded pixel (`OBSERVATIONS_REJECTED_OVERLOAD=` in the report). A crystal whose strongest
  low-order reflections were overloaded is missing them, and SHELXL cannot say so; the report can.
- **The resolution stops at the run's cut**, as in every written file. Run with
  `--resolution-cutoff off` to hand SHELXL everything the detector recorded.

## Experimental phasing with SHELX

`shelxc`, `shelxd` and `shelxe` come with CCP4 (phenix does not ship them). The input is
**`myrun.hkl`**, and it is the only one of the three reflection files that works: SHELXC 2016/1
reads XDS and SHELX formats, not MTZ, and `SAD myrun.mtz` gets `** Cannot open file myrun.mtz **`
— after which SHELXC exits **0** and writes nothing, so a script has to check for the `_fa.hkl` it
should have produced rather than trust the exit status.

**Nothing has to be switched on to get the anomalous signal.** A default rotation merge keeps the
Bijvoet split, whether or not `-A` was given: `myrun.mtz` carries `I(+)`/`I(-)` and `F(+)`/`F(-)`
beside the means, and `myrun.hkl` holds every observation unmerged at the index it was measured at, so
SHELXC sees both hands (a joint merge of several sweeps writes its merged `I(+)`/`I(-)` there instead). On rotation data `-A` changes nothing in the files or the merge; it only
sets `FRIEDELS_LAW= FALSE` in the report. The one case with no anomalous signal at all is a **stills** run without `-A`, which
merges the hands; there `myrun.hkl` holds means only and there is nothing for SHELXC to work
with. `myrun_unmerged.mtz` is not part of this chain (it holds the observations, not merged intensities), so a run with
`--no-export-unmerged` is not missing a file SHELX needs.

**HKLF 4 carries no metadata**, so the cell and the space group have to be repeated on the SHELXC
command — take them from the `CELL` line of `myrun.ins`, or from `UNIT_CELL_CONSTANTS` and
`SPACE_GROUP_NAME` in section 2 of the report, with the spaces taken out of the group's name. The whole chain, for a sulfur substructure — the cell and
group here are tetragonal lysozyme's, so substitute your own report's:

```
shelxc sad <<eof
SAD myrun.hkl
CELL 79.0 79.0 38.0 90 90 90
SPAG P41212
FIND 10
SFAC S
MAXM 2
eof
shelxd sad_fa
```

SHELXC's own table is the first look at whether this is worth continuing: `<d"/σ>` is about 0.80
where there is no anomalous signal, and a sulfur-SAD sweep worth pursuing reads well above 1 in its
low-resolution shells.

**SHELXD will separate space groups the merged intensities could not.** Where the report names a
pair the absences cannot separate (a body-centred cubic `I 2 3` / `I 21 3`, for instance), run
SHELXC and SHELXD once per candidate — same reflections, same `FIND`, only `SPAG` different. The
substructure is where the screw axis shows itself, and the group with the clearly higher
`CC` / `CC(weak)` / `CFOM` is the right one. This is the same decision a model placement arrives at
from the other side, and it is worth doing whenever `SPACE_GROUP_ALTERNATIVES` is not `NONE` — SHELXD
takes seconds, and the pair of runs costs less than reprocessing anything.

**SHELXE decides the hand**, and says so. Run it twice, `-i` inverting the substructure. `-s` is the
solvent fraction, `-h` says the substructure atoms belong to the native structure, as sulfur does,
and `-a` turns on autotracing, which is what actually makes the two hands separate. The two runs
write `sad.pdb` and `sad_i.pdb`, so they can share a directory:

```
shelxe sad sad_fa -h -s0.62 -m20 -a15 -q
shelxe sad sad_fa -h -s0.62 -m20 -a15 -q -i
```

The hand that solves shows a clearly higher autotrace CC, pseudo-free CC and map contrast than the
other; two hands that read alike are neither a discrimination nor a solution, and usually mean the
sweep lacks the completeness and multiplicity sulfur phasing needs rather than that the file is at
fault. Where the group is one of the 22 that come in enantiomorphic pairs, SHELXE makes the group
change itself: the inverted run prints `** Space group converted to enantiomorph **` and writes the
changed group into the `CRYST1` of its traced model, so the answer is readable off the output file
the same way it is off Phaser's.

## Comparing the geometry with XDS

The report states the geometry the result was integrated at in **XDS's convention**, in its
`XDS GEOMETRY KEYWORDS` section (see [the results report](RUGNUX_REPORT.md)), so it can be read
straight across against the `IDXREF.LP` / `CORRECT.LP` of an XDS run on the same data, or pasted into
`XDS.INP`:

```
# XDS.INP> ORGX= 1091.00  ORGY= 1137.00
# XDS.INP> DETECTOR_DISTANCE= 75.000
# XDS.INP> INCIDENT_BEAM_DIRECTION= 0 0 1  X-RAY_WAVELENGTH= 1.000000
# XDS.INP> ROTATION_AXIS= 1.000000 0.000000 0.000000
```

The [XDS plugin](SOFTWARE_INTEGRATION.md) supplies image data only, so XDS refines its own geometry
from `XDS.INP` - which is what makes the comparison worth having. The
two laboratory frames coincide (x along increasing detector column, y along increasing row, z along
the beam), so the numbers are directly comparable, and a tilt appears as the two detector axis
vectors rather than as angles, which is how XDS reports it after refinement. Two things to keep in
mind: **`ORGX`/`ORGY` are 1-based**, because XDS counts pixels from 1 and Jungfraujoch from 0; and
they are the **PONI**, the same quantity Jungfraujoch's beam centre is — so no correction is needed —
but not the direct beam once the detector is tilted. **`ROTATION_AXIS` is rugnux's axis
negated**: rugnux turns the crystal by -phi about its axis, XDS by +phi, and with rugnux's own sign
`IDXREF` indexes only the chance floor of a mis-signed spindle. The detector axes appear only where the
detector is tilted.

