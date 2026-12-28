# The results report

```{contents} On this page
:local:
:depth: 2
```

`<prefix>_report.txt` records **what the run determined**, next to the reflection files. It is
written on every `--mode mx` and `--mode scale` run that has an output prefix — there is no option
to enable or disable it. Two cases follow from that:

- An **empty output prefix** (`-o ""`, the "compute the statistics, persist nothing" mode) writes
  nothing, the report included.
- **`--no-merge`** still writes a report. It determined an indexing and a geometry result, and those
  are recorded; the merging section then says `MERGE= NOT_PERFORMED` rather than being omitted, so
  the absence is a statement and not something a reader has to infer.

The report is never allowed to fail a run: if it cannot be written (unwritable path, full disk) the
failure is logged as a warning and the run finishes normally.

**Exit status.** Rugnux exits 0 when the run completed — everything it determined, declined to
determine (`CANNOT_DETERMINE`) or warned about is in the report — and non-zero when the run
stopped: unreadable input, an image selection (`-s`/`-e`/`-t`) that leaves no image, no usable
lattice, a `-S` group the indexed lattice cannot host, an indexer that could not run, a joint merge of
several sweeps too large for the machine's memory. A run interrupted with Ctrl+C (SIGINT) exits 130; its
report says that it was cancelled. The reason goes to the terminal, and the report may not exist in that
case — so a script branches on the exit status first and greps the report second.

## Format

The report is written as a processing log of the kind XDS's `CORRECT.LP` made familiar: prose and
tables a crystallographer reads top to bottom, with a structure a script can consume without
parsing prose. Every line is one of three kinds — a
`KEY= value` data line, a `#` comment, or blank — so `grep -v '^#'` leaves the data alone
(since `REPORT_VERSION= 8`; before that, comment lines had no prefix).

- **`KEY= value` assignment lines.** Every number worth extracting is one, so a consumer gets it with
  a single `grep '^ISA= '` and never has to read a sentence. Key names are stable.
- **`#` comment lines** — everything else: the prose, the section banners, and the fixed-width
  tables (stable header row; the resolution shells, the space-group candidates, the sweep-quality
  ranges).
- **`# WARNING:` lines**, one per finding, in plain English: `# WARNING: Frames 500-600 out of beam
  (10.1 deg, scale 0.12 and CC 0.30 of the run, 2% scaled)`. `grep '^# WARNING:'` finds every one.

The worked examples on this page are shown with the leading `#` stripped for readability; in the
file itself every such line starts with `#`.

**A quantity the run did not measure writes no key at all**, and the fixed-width tables print `-` in
its place. There is one rule and no placeholders — no `nan`, and no `0.0%` that reads as a measured
total failure — so a consumer must treat an absent key as *not measured* rather than assume every key
it knows about is present. A measured value always prints, including a negative one. The keys a
script meets this on first are `SIGANO=` and `CC_ANOM=`: a rotation merge measures them whether or
not `-A` was given, but where no Bijvoet pair could be split in both hands — a stills merge without
`-A`, or too few pairs — the quantity does not exist and the key is absent; `COMPLETENESS=`,
`MULTIPLICITY=`, `I_OVER_SIGMA=`, `R_MEAS=`, `CC_HALF=` and `WILSON_B=` follow the same rule.

**`R_MEAS=`** is the ordinary R_meas, every observation counted once, as XDS and AIMLESS count it - the
one to set beside theirs. **`R_MEAS_WEIGHTED=`** (and `REFRES_R_MEAS_WEIGHTED=`) weights each
observation as the merge weights it - by 1/sigma^2 under the error model - with each reflection's
weights normalised to their effective number, so where a reflection's observations share one sigma it
equals `R_MEAS=`. A stretch the crystal barely diffracted over is in the merge at the small weight its
scaled-up counting error gives it, and is in `R_MEAS_WEIGHTED=` at that weight too, rather than setting
the number with its noise; a large gap between the two says weak frames are kept at low weight.
`MULTIPLICITY=` stays a count of observations.

**`CC_HALF=`** is the standard CC1/2, as XDS, Aimless and DIALS report it and as the mmCIF item
`_reflns.pdbx_CC_half` defines it: the observations of each reflection are dealt into two half-sets,
each half is averaged with 1/sigma^2 weights, and CC1/2 is the plain Pearson correlation of the two
half-set means, every reflection counted alike. The same holds for `REFRES_CC_HALF=`, the CC1/2 and CC\*
columns of every shell table and the mmCIF. The automatic resolution cut is fitted to a different,
internal form of CC1/2, in which a reflection measured only on frames the crystal barely diffracted on
counts less (`FITTED_RESOLUTION_INTERNAL`); `FITTED_RESOLUTION` is read off the standard one. On a sweep
without a weak stretch the two agree.

**`R_MERGE=`** and **`R_PIM=`** are the other two merging R-factors over the same observations as
`R_MEAS=`: R_merge without the multiplicity correction, and the precision-indicating R_pim (Weiss,
2001), which falls as the multiplicity rises. **`CC_STAR=`** is CC\* = sqrt(2 CC1/2 / (1 + CC1/2))
(Karplus & Diederichs, 2012), the estimated correlation of the merged data with the true signal; it is
absent where CC1/2 is not positive. All three are also columns of the shell tables (`R_merge`,
`R_pim`, `CC*`) and are written per shell into the merged mmCIF.

**`R_SPLIT=`** and **`CC_HALF_SPLIT=`** (and their `REFRES_` forms) are written for stills only, with
a "Serial statistics" table beside the shell table. Every frame's observations go whole into one of two
half-sets - as CrystFEL's partialator deals out crystals - and R_split = (1/sqrt 2) sum|I_1 - I_2| /
(1/2 sum (I_1 + I_2)) (White et al., 2012) and CC1/2 are taken over the reflections both halves
measured, so both compare directly with CrystFEL's `compare_hkl`. `CC_HALF=` deals each reflection's
observations out evenly instead (balanced half-sets, Karplus & Diederichs (2012) Science 336, 1030-1033,
as in XDS; it agrees with cctbx's `iotbx.merging_statistics`), and is the one the processing decides on; the two
agree overall and can differ in a single shell.

**`R_MERGE=`, `R_MEAS=`, `R_PIM=` and `R_MEAS_WEIGHTED=` are rotation statistics** and a stills report
has none of them, nor their `REFRES_` forms or their columns in the shell tables (the mmCIF writes `?`
for them). On stills they would measure the scatter of partial observations scaled to full
equivalents - hundreds of percent - not the error of the merged intensity. `R_SPLIT=`, `CC_HALF=`,
`CC_STAR=`, `CC_ANOM=`, `MULTIPLICITY=` and `I_OVER_SIGMA=` are reported as on rotation.

**`OBSERVATIONS_REJECTED=`** counts the observations the merge's outlier tests removed, and
**`OBSERVATIONS_REJECTED_WILSON=`** the part of them the Wilson test took (each listed in the developer
report). On rotation the outlier tests also run once before the correction surfaces are fitted a second
time; the observations rejected there leave the data for good and are counted in
**`OBSERVATIONS_REJECTED_BEFORE_REFIT=`**, not in `OBSERVATIONS_REJECTED=` or `TOTAL_OBSERVATIONS=`.
**`OBSERVATIONS_REJECTED_OVERLOAD=`** is separate from both: the rotation measurements left
out because a pixel of the spot was overloaded on one of its frames, as XDS leaves out an overloaded
reflection. Outlier rejection takes observations out of `R_MEAS=` and `CC_HALF=` too, so a run that
rejects much scores better on both; read the counts beside them.

The first blocks of the report are the authorship, the acknowledgement and the citation: who wrote
rugnux, its licence (GPLv3 — free to use for academic institutions and commercial companies alike)
and where releases are published, then the credit to the X-ray research community whose methods
rugnux implements and the open-source projects it is built on — both credited in
`ACKNOWLEDGEMENT.md` beside `LICENSE` and `THIRD_PARTY_NOTICES.md` in the installed package, and
the paper to cite when rugnux was useful (see [Publications](PUBLICATIONS.md)). rugnux prints the
acknowledgement and the citation at startup as well.

`REPORT_VERSION=` is the format's own version. Key names, table columns and the reason vocabulary
below are an interface other software may depend on: they do not change without that number moving.
Adding a key does not move it — a consumer that greps for what it needs is unaffected by one more
line. It counts releases, not changes: it moves at most once per release, however many format
changes that release carries, because a reader only ever meets the format that was released.

The header block above section 1 records **how the result was produced**: `RUGNUX_VERSION=` and
`RUGNUX_DOWNLOAD=` (the release page of exactly that version), `DATE=`, `INPUT_FILE=` and
`OUTPUT_PREFIX=`, plus

- **`RUGNUX_GIT=`** — the commit the binary was built from, stamped at build time so it cannot go
  stale in a reconfigured tree; a `-dirty` suffix marks a build from uncommitted changes.
- **`BUILD_CXX_FLAGS=`** — the compiler flags of the build (`NONE` for a plain configure). The build
  is set up so that the CPU level it targets (`-march`) does not change the results, only the speed;
  where two reports of one commit still disagree, this is the first line to compare.
- **`COMMAND_LINE=`** — the invocation as one shell-ready line, arguments containing spaces quoted.
- **`WALL_TIME=`** — the whole invocation in seconds. It covers everything the process did, opening
  the file and setting up included, so it is a little larger than the `Processing time` written to
  `<prefix>_log.txt`, which starts once the analysis does.
- **`GPU_COUNT=`** and **`GPU=`** — how many GPUs were visible and what they are, e.g.
  `GPU= 4x NVIDIA A100-SXM4-80GB`; several models on one machine are listed as separate groups.
  `GPU_COUNT= 0` appears on its own, with no `GPU=` line, when nothing was visible — which is the
  first thing to check when a run took far longer than expected. Rugnux prints the GPU at startup
  (`Compute`), before the run, so a missing GPU can be caught while there is still time to stop.
  On macOS, where the Apple GPU (Metal) is used only for Bragg integration and parts of model validation and molecular replacement, the report has
  `GPU_COUNT= 0` and the startup line and the log name the Apple GPU instead.

Rates, per-image costs and progress remain on stdout only.

Sections, in order: the `SUMMARY` ([below](#the-summary-and-what-the-run-decided)), then
`1. DATA SET AND GEOMETRY`, on a joint merge of several sweeps `1b. SWEEPS`
([below](#several-sweeps-merged-as-one)), `2. CRYSTAL`, `3. MERGED DATA`, `4. DIAGNOSTICS` and, only where a model
was given (`--model`, `--mr`, or a model file among the inputs), `5. MODEL VALIDATION` - which also
holds the keys of [molecular replacement](#molecular-replacement) and of the
[refinement](#refinement-refine_) where they ran. A `--mode refine` report has one section,
`1. REFINEMENT`. The numbering is contiguous, and
the fifth section appearing renumbers nothing; a stage that did not run states that inside its
section — `MERGE= NOT_PERFORMED` — rather than the section disappearing.

**`SPOT_RESOLUTION_ESTIMATE=`** in section 1 is how far the merged data are expected to reach, read
off the found spots alone — no lattice, no integration, no merge — so it is there on a run that never
merges, and on a run that does it can be read against `INCLUDE_RESOLUTION_RANGE` in section 3. It is a
prediction, good to about 0.2 Å on rotation data; nothing is cut on it. It is **not** limited to what
the detector records: where it reads finer than the high-resolution end of `INCLUDE_RESOLUTION_RANGE`,
the crystal diffracts past the corner and the run was detector-limited.

**`SPOT_FALSE_PIXELS_LOOSENED=`** in section 1 is there only on a run that found no lattice at the spot
finder's operating point (`--spot-false-pixels`, noise pixels tolerated a frame) and was made again at ten
times it: the operating point the result was found at. On a weak sweep the default finds a handful of
spots a frame, too few to index; ten times the noise pixels still leaves the spots mostly the crystal's.

**`JFJOCH_DATASET_SETTINGS=`** in section 1 is the geometry the run integrated at — on a rotation run
the post-refined one — written as the object `jfjoch_broker` takes it in: the four required properties
of `dataset_settings` in `broker/jfjoch_api.yaml`, joined by the three `poni_rot*_rad` angles whenever
any of them is non-zero (a body without them states a flat detector), on one line of valid JSON, so a refined beam centre
and distance can go back to the instrument for the next collection without anyone retyping them.

```
JFJOCH_DATASET_SETTINGS= {"beam_x_pxl": 2078.24, "beam_y_pxl": 2233.92, "detector_distance_mm": 190.311, "incident_energy_keV": 12.4000}
```

```bash
grep '^JFJOCH_DATASET_SETTINGS=' out_report.txt | cut -d' ' -f2- > geometry.json
```

**The beam centre in the file.** Section 1 sets the file's centre beside the two the run measured:
**`FILE_DIRECT_BEAM=`** is where the input file puts the direct beam (its beam centre, under its own
detector tilt), **`BACKGROUND_DIRECT_BEAM=`** where the scattered background puts it, with the fit's
sigma (the pre-scan's beam-centre check), and **`BEAM_CENTRE_SHIFT=`** how far the centre the result was
integrated at (`DIRECT_BEAM=`, the refined one on a rotation run) lies from the file's, in pixels.
**`BEAM_CENTRE_TOLERANCE=`** is how far this crystal on this geometry lets the centre be wrong - the
displacement at which the accumulated reflections of the longest cell axis smear to 70% of their
height, the number the log's `Beam centre check` line states, here on the run's own cell. Where the
shift is more than three times that, a **`BEAM_CENTRE_OFF`** warning gives the file's, the refined and the background
centre, the difference in pixels and millimetres, and the value to correct the beamline (or the
header) to: the run itself integrated at the refined centre, but every other program given the same
file starts from the wrong one. A run that refined no centre - no post-refinement on a rotation run, no
geometry fit on the sample of a stills run - is warned on the background alone, where its fit resolves the
difference (three sigma) and the difference exceeds three times the tolerance, worded as a check. Between one and three times the tolerance the summary's `Beam centre`
line says so and recommends correcting the beamline value, without a warning - most headers are a few
pixels off.

```
FILE_DIRECT_BEAM= 1564.31 1702.91
BACKGROUND_DIRECT_BEAM= 1571.30 1699.85 0.62
BEAM_CENTRE_SHIFT= 7.15
BEAM_CENTRE_TOLERANCE= 3.49
```

**`XDS GEOMETRY KEYWORDS`**, the section after section 1, is the same geometry as the `XDS.INP`
keywords that carry it, ready to paste into an XDS run: `ORGX`/`ORGY` (the PONI, numbered from 1 as XDS
numbers pixels), `DETECTOR_DISTANCE`, the detector axes `DIRECTION_OF_DETECTOR_X-AXIS`/`Y-AXIS` where the
detector is tilted (they carry the tilt), `INCIDENT_BEAM_DIRECTION` with `X-RAY_WAVELENGTH`, and
`ROTATION_AXIS` - the axis the run integrated at, **negated**, because XDS turns the crystal the other way
about the axis it is given. Geometry only: XDS determines the cell and the
space group itself. The lines carry a fixed prefix, so

```bash
sed -n 's/^# XDS.INP> //p' myrun_report.txt
```

prints them as XDS reads them:

```
ORGX= 749.15  ORGY= 817.32
DETECTOR_DISTANCE= 175.668
DIRECTION_OF_DETECTOR_X-AXIS= 1.000000 0.000000 0.000444
DIRECTION_OF_DETECTOR_Y-AXIS= 0.000000 1.000000 -0.000976
INCIDENT_BEAM_DIRECTION= 0 0 1  X-RAY_WAVELENGTH= 0.918400
ROTATION_AXIS= 1.000000 0.000000 0.000000
```

The conventions are XDS's own (W. Kabsch, "XDS" (2010), Acta Cryst. D66, 125-132
[doi:10.1107/S0907444909047337](https://doi.org/10.1107/S0907444909047337)); this section is the one
place the run states them.

**Which pass.** A rotation run integrates twice — once at the geometry in the input file (the first
half of the sweep but at least 120°, `--prepass-fraction`), then the whole sweep again at the post-refined geometry — and can integrate a third time if a guard rejects the second pass.
There is **one** report, for the pass that became the canonical output, and `PASS=` /
`PASS_DECISION=` (`--developer`) in section 1 say which pass that is and on what evidence, so no number in the file
is ambiguous about which geometry produced it.

**Not in the report:** timing, frame rates, thread counts, per-image progress and library banners.
Those are process, not result, and stay on stdout.

## The headline keys

The keys most scripts read, by section; the rest of this page explains the ones that need it.

| key | meaning |
|---|---|
| `EXPERIMENT_TYPE` | `ROTATION` or `STILLS` (section 1) |
| `IMAGES_PROCESSED`, `WAVELENGTH` | Images the run read, and the wavelength (Å) |
| `IMAGES_MISSING`, `IMAGES_UNREADABLE` | Images of the range the run skipped: gaps, where the input has no frame (a missing frame file or data file), and frames that are there but cannot be read (a truncated file). Counted here and in one line at the end of the log, not warned about one by one |
| `INPUT_nn` | `--mode scale` of several `_process.h5` files: one row per file, in the order given - its images, the crystals indexed in it, those of them merged and those left out (off the run's cell form, a collapsed scale, `--min-image-cc`), and the file ([Several files](RUGNUX_ADVANCED.md#several-files)) |
| `DATASET_nn` | Several inputs read as one stills run: one row per input, in the order given - its images processed, those of them indexed, and the file (absolute path). `nn` is the `dataset` column of `<prefix>_plot.txt` (a joint merge of sweeps numbers them `SWEEP_k_` instead, with the same `k`) |
| `OSCILLATION_RANGE`, `STARTING_ANGLE`, `ROTATION_AXIS` | Rotation only: the per-image rotation the run integrated at (deg: the file's, scaled where the run adopted a goniometer rotation scale), the first image's angle and the axis the run merged at (the file's, reversed where the run found it turning the other way) |
| `DETECTOR_DISTANCE`, `BEAM_CENTRE`, `DETECTOR_TILT` | The geometry the run integrated at (mm; the point of normal incidence in pixels; the three PONI rotations in degrees) - on a rotation run the post-refined one, not the header's |
| `DIRECT_BEAM` | Where the direct beam meets the detector under that tilt (pixels) |
| `IMAGES_INDEXED`, `LATTICES_INDEXED`, `IMAGES_INTEGRATED` | Section 2: the images the per-image indexer indexed (the count behind `INDEXING_RATE`), the lattices it indexed on them - an image of two crystals counts two - and the images integrated. An image is integrated on its main lattice alone: an extra lattice is indexed and its spots assigned, but it is not integrated, so `IMAGES_INTEGRATED` is also the number of integrated lattices. As `INDEXING_RATE`, the first two are a stills measure and are written on rotation only with `--developer`; `--mode scale` writes `IMAGES_INDEXED` from the `imageIndexed` its input files record (absent where one of them does not), and `IMAGES_INTEGRATED` as the images with integrated reflections in them. `IMAGES_PROCESSED` ≥ `IMAGES_INDEXED`, `LATTICES_INDEXED` ≥ `IMAGES_INDEXED` |
| `LATTICE_FOUND`, `UNIT_CELL_CONSTANTS`, `CELL_ESD` | Section 2: whether a lattice was found, the cell (a b c α β γ, Å and degrees) and its e.s.d.s ([below](#cell-esds)) |
| `CELL_FORMS`, `OTHER_CELL_FORM_*` | Stills: whether the frames on the run's cell were one crystal form or two, and the other one, left out of the merge ([below](#two-crystal-forms-stills)) |
| `SPACE_GROUP_NAME`, `SPACE_GROUP_NUMBER` | The space group the files are written in ([below](#the-space-group-and-the-sohncke-answer-beside-it)) |
| `MOSAICITY_DEG` | Rotation only ([below](#mosaicity)) |
| `MERGE` | Section 3: `PERFORMED` or `NOT_PERFORMED` (`--no-merge`) |
| `IMAGES_MERGED` | Section 3: the images whose observations are in the merged data - on stills the crystals (patterns) that went into the merge, past the cell form, the scale and `--min-image-cc`; on rotation the frames not rejected (`FRAMES_MERGED` + `FRAMES_DOWNGRADED` where the sweep-quality diagnostic ran). The sum of the `merged` column of `<prefix>_plot.txt` and of `/entry/MX/imageMerged` in the `_process.h5`; written by `--mode scale` too |
| `INCLUDE_RESOLUTION_RANGE` | `dmax dmin` of the written reflections (Å), as XDS's keyword |
| `FITTED_RESOLUTION` | Where the fall-off of the standard CC1/2 (the `CC_HALF` of the shell table) crosses the `--resolution-cc-target` - the number to quote; absent where the curve is not a fall-off (a `RESOLUTION_FIT` warning says why) |
| `FITTED_RESOLUTION_INTERNAL` | Rotation only, internal: the crossing of the automatic cut's own fit, which weights each reflection by the scale of the frames it was measured on so that a weak stretch of the sweep does not drag it in. The written range (`INCLUDE_RESOLUTION_RANGE`) is cut from this one; on a sweep without a weak stretch it equals `FITTED_RESOLUTION` |
| `RESOLUTION_CUT_PLAIN` | Diagnostic, rotation only: the limit the cut would have written from the fit on the standard CC1/2. Nothing is cut at it |
| `UNIQUE_REFLECTIONS`, `TOTAL_OBSERVATIONS`, `COMPLETENESS`, `MULTIPLICITY` | Over the written range; completeness in percent |
| `I_OVER_SIGMA`, `R_MEAS`, `CC_HALF`, `WILSON_B` | The overall merging statistics; the shell table beside them is in the comment lines. `R_MEAS` (and `R_MERGE`, `R_PIM`) rotation only, `R_SPLIT` stills only |
| `SIGANO`, `CC_ANOM`, `CC_ANOM_PAIRS`, `ANOM_MEASURABILITY`, `FRIEDELS_LAW` | The anomalous signal: SigAno (the mean of \|F(+)-F(-)\|/sigma over the acentric reflections measured at least twice in each hand, as XDS's CORRECT.LP reports it; 0.80 without signal, lower where the data are weak), the half-set anomalous correlation over the written range with the number of Bijvoet pairs behind it (on rotation data it keeps Friedel partners - h and -h of one sweep - together in one half, because they share an error, so it can differ from AIMLESS, which splits single observations; where no pair has two such partner groups, as in a single P1 sweep, it splits single observations too), phenix.xtriage's measurability, and whether `-A` was given (`FALSE` with it). On rotation data the merge is the same either way, Friedel mates merged, and the `ANOM_*` keys count it per hand on every run; on stills `FALSE` means the hands were merged apart. On a joint merge of several sweeps SigAno, CCanom and the measurability are formed from the anomalous differences as written, each allowing every sweep its own mean intensity (see [CPU data analysis](CPU_DATA_ANALYSIS_INTEGRATION.md)) |
| `CC_ANOM_FRAME_HALVES` | `--developer`: CCanom with each frame dealt whole to one half, by a hash of its index. A rotation merge's `CC_ANOM` deals Friedel-partner groups to the halves and a stills merge deals whole frames, so the two are not the same measurement; this key is the frame-whole one on both (on a stills merge it equals `CC_ANOM`), so a stills and a rotation merge of the same frames can be set side by side |
| `SCALING_ITERATIONS` | `--developer`, rotation only: the rounds the per-frame scaling of the final merge took (partials, fulls), with `(NOT settled)` where its loop stopped with the scales still moving - the condition `SCALING_NOT_CONVERGED` flags. The space-group search reads its own, earlier merge; an unsettled loop there is reported in the log only |
| `ERROR_MODEL_A`, `ERROR_MODEL_B`, `ISA` | The error model in XDS's convention and ISa = 1/sqrt(a·b); `ISA= undetermined` where b is zero within its error, so 1/b would be noise. Rotation only for `ISA` |
| `ISA_LOW`, `ISA_HIGH` | Rotation data: the 95% interval of `ISA` from a bootstrap over the reflections (100 replicates, fixed draws). With `ISA= undetermined`, `ISA_LOW` alone is a lower bound: b reaches zero inside its interval, so only ISa ≥ `ISA_LOW` is measured. Both absent where there is no fit to resample (b out of reach of the data, or a on its bound) and on stills, which write no `ISA`. `ISA_ASYMPTOTIC` (`--developer`) is the ISa of the strong-reflection tier alone |
| `ERROR_MODEL_C` | Stills only: the partiality term of the stills error model, σ² = a(σ₀² + b·I² + c·((1−p)/p)²·I²) in the same convention. A stills report writes no `ISA` ([below](#the-stills-error-model)), and `ERROR_MODEL_B= undetermined` where b is zero within its error |
| `R_WORK`, `R_FREE` | Section 5: the model as placed against these data ([below](#model-validation)); the refined model's are `REFINE_R_WORK`/`REFINE_R_FREE` |
| `R_FREE_FLAGS` | Section 5: the free set both are read on - `DRAWN` by this run, inherited from the `-z` `REFERENCE`, or from the `--free-flags` `FILE` |

### The stills error model

A stills merge reports its error model as its terms, `ERROR_MODEL_A`, `ERROR_MODEL_B` and
`ERROR_MODEL_C`, with σ² = a(σ₀² + b·I² + c·((1−p)/p)²·I²), p being the partiality of the observation:
b is the systematic error of a fully recorded still and c the error a partial one adds. It writes no
`ISA`. On stills 1/sqrt(a·b) is the I/σ ceiling of a single still observation under the stills model -
the same frames processed as a rotation sweep read several times higher - so it describes the
processing model more than the instrument and the crystal, and read on `CORRECT.LP`'s scale it would
call good serial data useless. The serial figures of merit are `R_SPLIT=`, `CC_HALF=` and `CC_STAR=`.
The mmCIF follows: `_reflns.jfjoch_error_model_c` instead of `_reflns.jfjoch_diffrn_ISa`.

## The summary, and what the run decided

The file opens with a **`SUMMARY`** section, above everything it summarises, so that a run that
produced garbage and a run that produced a textbook data set do not read alike for their first three
hundred lines.

- **`VERDICT=`** is a closed vocabulary — `OK`, `WARNINGS`, `UNUSABLE`, `FAILED`. `FAILED` means no
  lattice was determined or the run was cancelled (a sample with no crystal in the beam ends here, with
  `NO_LATTICE`, and the run exits with status 1); `UNUSABLE` means the data merged but carry no
  usable signal; `WARNINGS` means something else needs attention; `OK` means nothing did. It is
  decided from the warnings the rest of the report produced, so it introduces no new analysis and
  cannot disagree with the sections below it.
- **`VERDICT_TEXT=`** is one to three sentences of free text saying the same thing in English.
- **`PATHOLOGY_FLAGS=`** is the *type* of each condition that fired, from a closed vocabulary, so a
  consumer switches on a code rather than parsing a sentence: `NO_LATTICE`, `INDEXING_AMBIGUITY`,
  `SYMMETRY_AMBIGUITY`, `CENTERING_UNTESTED`, `UNUSABLE_MERGE`, `LOW_COMPLETENESS`, `SWEEP_GAPS`,
  `GONIO_SCALE`, `SPINDLE_CAP`, `ANISOTROPY`, `TWINNING`, `PSEUDO_TRANSLATION`,
  `LATTICE_TRANSLATION`, `MODEL_HAND`, `MODEL_NOT_VALIDATED`, `MODEL_SPACE_GROUP`, `REFERENCE_MISMATCH`, `CANCELLED`, `RESOLUTION_FIT`,
  `FLIGHT_PATH`, `GEOMETRY_NOT_CONVERGED`, `SCALING_NOT_CONVERGED`, `HARMONIC_CONTAMINATION`,
  `SUPERCELL_POSSIBLE`, `MULTIPLE_LATTICES`, `LATTICE_EXPLAINS_FEW_SPOTS`, `CELL_FORMS`, `ICE_RINGS`, `ICE_BANDS_REJECTED`, `POWDER_RINGS`, `BEAM_CENTRE_OFF`, `OVERLOADS`, `OVERLAPS`, `SWEEP_LEFT_OUT`, `CELL_NOT_AS_GIVEN` (rotation: the cell refined from the data is more than 1% in a length or 1° in an angle from the cell given with `-C`, on the closest axes; the results carry the refined cell, and the warning quotes both), `HEADER_WAVELENGTH` (a `--model`'s cell is this lattice's scaled uniformly by a percent or more - a wavelength suspicion: a wrong header wavelength scales the cell exactly this way and nothing on the diffraction can see it; the warning quotes the wavelength the model's cell implies). `NONE` when nothing fired. A code appears if and only if its
  warning fired, so the flags and the `WARNING:` lines are two renderings of one list. Thresholds are
  deliberately low: a warning is a prompt to check something, not a verdict, and some of them fire on
  data that turn out fine — the closed
  type for machinery, the open sentence for a person.
- Below them, one line each, the facts a reader needs before reading further: the images (`Images`:
  processed, indexed with the lattices on them - stills only -, integrated and merged, the counts of the
  keys above), space group, cell,
  mosaicity, the beam centre, the powder and ice rings, overloads, overlapping spots, multiple lattices, resolution, completeness, signal, anomalous
  signal, anisotropy, pseudo-symmetry, twinning, the indexing ambiguity of serial stills (`Indexing ambiguity`:
  how the data resolved it, in the terms of the `AMBIGUITY_*` keys below, or `UNRESOLVED` where the hands are
  mixed in the merge; the crystals left mis-indexed read in the merge as a twinned crystal population would, so
  a `Twinning` indication on stills points here), supercell, radiation damage and the sweep. The
  `Anomalous` line is decided by the sigma-weighted model-phased anomalous difference map where a model was placed
  (its mean over the model's anomalous scatterers, `ANOMALOUS_SCATTERER_MEAN_SIGMA`, and its strongest
  site or unexplained peak - section 5), and otherwise by the lowest shell's `CC_ANOM`: at 0.15 or above
  (the usual mark of a significant anomalous correlation), and at 2/sqrt(pairs) or above where the shell has
  few Bijvoet pairs, it reads "signal present", below it "not
  detected from the data alone" - never "no usable signal", because a single heavy atom can stand out in
  a model-phased map while the correlation stays near zero. Where no shell has two pairs to correlate it
  reads "not determined, too few Bijvoet pairs". SigAno decides nothing. On electron data the line reads
  "not applicable" whatever the numbers: electrons scatter with no anomalous term, and dynamical scattering
  breaks Friedel's law the way an anomalous scatterer would; the anomalous map's hand warning
  (`MODEL_HAND`) is not raised there either. A line
  states a finding that is not a condition too - weak powder rings, a possible supercell no stronger than
  correct cells show, an arbitrary indexing choice (`Indexing choice`, a rotation sweep whose cell
  admits alternative indexing: one sweep is indexed consistently, so it matters only against other data;
  the operators are **`INDEXING_AMBIGUITY_OPERATORS=`** in section 2). On serial stills the same ambiguity
  mixes the hands in the merge. Where the space group was given (`-S`), the crystals are made
  consistent from their intensities against each other and their own cells, weighed together - and
  section 2 says so: **`INDEXING_AMBIGUITY_RESOLVED= data`**,
  **`AMBIGUITY_CRYSTALS=`** (the crystals that took part), **`AMBIGUITY_REINDEXED=`** (of them, the ones
  moved), **`AMBIGUITY_SEPARATION_SIGMA=`** (per crystal, how far its chosen indexing beats the best other
  one in correlation with all the other crystals, in sigma; the median) and
  **`AMBIGUITY_DECIDED_FRACTION=`** (the share of crystals decided at over 3 sigma). With a reference
  MTZ (`-z`) the reference fixes the indexing the merge is written in
  (`INDEXING_AMBIGUITY_RESOLVED= reference`);
  `AMBIGUITY_CRYSTALS=`, `AMBIGUITY_SEPARATION_SIGMA=` and `AMBIGUITY_DECIDED_FRACTION=` are given as
  above, and **`AMBIGUITY_DATA_DISAGREES=`** takes the place of `AMBIGUITY_REINDEXED=`: the crystals the
  data and their cells put into another indexing than the reference alone would. `AMBIGUITY_TIME_S=`
  (with `--developer`) is the time the resolution took. `--mode scale` resolves it the same way and writes
  the same keys. Where the space group was determined by the run instead, the mixed merge is an
  `INDEXING_AMBIGUITY` warning. `INDEXING_RATE=` - the share of
  frames the per-image indexer took - is a stills measure: a rotation run indexes the sweep as a whole, so
  there it is written only with `--developer`, and `NO_LATTICE` rests on whether the sweep was indexed.
- **`WARNING_COUNT=`** and the **`WARNING:`** lines follow, in the same section.

Then the numbered sections: **1. DATA SET AND GEOMETRY**, **2. CRYSTAL**,
**3. MERGED DATA**, **4. DIAGNOSTICS**, and **5. MODEL VALIDATION** only where a model was given.

## Advice on the next collection

A warning says what is wrong with this data set; an advice says what to change at the next
collection, and by how much. **`ADVICE=`** in the SUMMARY lists the advice given, as codes
(`NONE` when there is none), and each has an `Advice` line among the summary's facts - the same
lines the CLI prints at the end of a run and the broker's live status carries. Advice is given only
where the evidence is firm and the gain worth a collection, so most runs carry none. Single rotation
sweeps only: a joint merge of several sweeps gets none.

- **`EXTEND_ROTATION`** - collect more degrees about the same spindle. Section 4 gives
  **`SWEEP_COVERAGE=`**, the percentage of the unique reflections to the signal limit (the
  completeness range of section 3) that the sweep as processed brought into reflecting position, in
  this crystal's indexed orientation and point group, and **`SWEEP_COVERAGE_FULL_TURN=`**, the same
  for a full turn about this spindle. Both are geometry, exact up to the sampling of reciprocal space (well under 1 %); the
  merge's completeness falls short of them by what the detector, the integration and the rejections
  lost. Advised when a full turn would add 5 % of the unique reflections or more;
  **`ADVICE_EXTEND_ROTATION_DEG=`** is the extension, continuing from the end of the sweep, that
  comes within 1 % of a full turn.
- **`REORIENT_CRYSTAL`** - collect a second sweep with the crystal tilted against the spindle. Advised
  when `SPINDLE_LOST_UNIQUE_FRACTION=` (below) is 0.05 or more - the blind cone no length of sweep
  measures. **`ADVICE_REORIENT_TILT_DEG=`** is the least tilt of the second sweep's spindle against
  the first that leaves under 1 % of the reciprocal space to the signal limit blind to both sweeps. It
  counts no symmetry, so it is enough for any point group, and it is the same in every direction of
  tilt (kappa, chi, or a re-mount).

## Several sweeps merged as one

A run of several sweeps merged as one (`--sweeps joint`, the default with several rotation inputs, see
[Command-line options](RUGNUX_CLI.md)) describes the joint merge everywhere, and adds section
**1b. SWEEPS**; a run of one input has no such section and no such keys.

- **`SWEEP_COUNT=`** the sweeps given, **`SWEEP_REFERENCE=`** the one (1-based) the others were put on
  the axes of - among the sweeps that merged and whose error model resolved an ISa, the one on whose axes the
  most other sweeps can be put, then the one reaching the finest resolution (within 1%, ties broken by the
  higher ISa); pieces of one continuous sweep take the earliest piece - and **`SWEEP_DECAY_MODEL=`** how the decay over the
  sweeps was modelled: `dose-linear` (a B rising along the dose order), `per-sweep B` (one B a sweep) or
  `none`, whichever predicted held-out frames better, followed by ` + resolution scale per sweep` where a scale per
  sweep and resolution shell against the other sweeps was applied on top of it, or ` + resolution scale per sweep in
  <n> blocks of frames` where it was one per block of a sweep's frames and shell (the scale per sweep unless it
  predicted the intensities or anomalous differences of held-out reflections from the other sweeps' worse, the blocks
  where they predicted the intensities better and the anomalous differences no worse).
- Per sweep `k` (every input given, joined or not, in the order given - the `dataset` column of `<prefix>_plot.txt`): **`SWEEP_k_INPUT=`**, **`SWEEP_k_IMAGES=`**, **`SWEEP_k_INCLUDED=`**; what the sweep
  gave processed on its own - **`SWEEP_k_SPACE_GROUP_ALONE=`**, **`SWEEP_k_CELL=`**,
  **`SWEEP_k_CC_HALF_ALONE=`**, **`SWEEP_k_CC_ANOM_ALONE=`**, **`SWEEP_k_COMPLETENESS_ALONE=`**, **`SWEEP_k_RESOLUTION_ALONE=`**;
  **`SWEEP_k_ISOMORPHISM_RATIO=`** / **`SWEEP_k_ISOMORPHISM_RATIO_SE=`**, whether it measures the reference
  sweep's intensities: their correlation over what it would be for one set of intensities given each sweep's
  own CC1/2 (CC_AB / (CC*_A CC*_B), Karplus & Diederichs 2012), on the reflections both have in the coarser
  half of their common range, with a bootstrap error - 0.997-1.001 for sweeps of one crystal or isomorphous
  crystals, 0.95-0.96 for non-isomorphous ones. **`SWEEP_k_DECISION=`** says what became of the sweep:
  `reference` (the sweep chosen as above, whose axes and cell the joint merge takes),
  `isomorphous` (ratio - 2 se >= 0.99: joined), `not isomorphous` (ratio + 2 se < 0.97, and below the median
  ratio of the other placed sweeps by two of the combined error, since the sweeps of one crystal all read
  somewhat below 1 against the reference: left out),
  `doubtful: kept` / `doubtful: left out` (in between, or too few common reflections for a ratio: decided
  on the merge), `no axes` (it could not be put on the reference's axes) or `no merge`; under `--sweeps all`, a
  sweep left out on its intensities reads `not isomorphous (kept: --sweeps all)` or
  `doubtful: left out (kept: --sweeps all)` and is joined. For a doubtful sweep,
  **`SWEEP_k_HELD_OUT_CHANGE=`** / **`SWEEP_k_HELD_OUT_CHANGE_SE=`**: the median relative change of the held-out
  residual of the merge of all the placed sweeps - each half of their observations predicted from the other
  half, without and with this sweep's added, over the reflections it has, after a scale and B factor onto
  the reference - with its bootstrap error, and **`SWEEP_k_HELD_OUT_ADDED=`**, the unique reflections it adds to
  that merge; the sweep joins unless the change is above 1% two standard errors down and above the median
  change of the doubtful sweeps by two of the combined error (every sweep of one crystal raises the residual
  a little; only one that raises it more than the others is left out); **`SWEEP_k_DISTANCE=`**, the detector
  distance its run ended at, and **`SWEEP_k_REPROCESSED_FROM=`** where the sweep was processed a second time
  (see [RUGNUX_CLI](RUGNUX_CLI.md)): the distance its first run ended at; and,
  for a sweep in the joint merge, **`SWEEP_k_REINDEX_OP=`** (onto the reference's axes) with
  **`SWEEP_k_REINDEX_CC=`** (the merged-intensity correlation under it), **`SWEEP_k_BATCH_FIRST=`** /
  **`SWEEP_k_BATCH_LAST=`** (its batches in the unmerged MTZ: sweep `s` of the merge is
  `s * base + frame + 1`, `frame` the index among the sweep's processed frames - counted from its `-s`, not
  the image number - and `base` the power of ten past the longest sweep), **`SWEEP_k_SCALE=`** (the
  median scale of its frames in the joint merge), **`SWEEP_k_RELATIVE_B=`** (its B against the joint
  merge, the least damaged sweep at 0), **`SWEEP_k_ISA=`** (the ISa of its own error model in the joint merge: each sweep's observations are weighted under an error model fitted on their own scatter about the joint means, as XSCALE does per data set) and **`SWEEP_k_DOSE_RANK=`** (its place, from 1, in the dose
  order those B factors decide - not the order the sweeps were given in, nor their header times).
- A sweep given but not merged - it gave no merge, could not be put on the reference's axes, is not
  isomorphous, or was doubtful and hurt the merge - is named by a `SWEEP_LEFT_OUT` warning.

## The reference-range table

`--report-resolution <dmin>[,<dmax>]` adds a second block of merging statistics to section 3, the
`REFRES_*` keys and a second shell table, over the resolution range it is given rather than the range
the run chose. It exists for comparison: another program's table is at that program's range, and
running rugnux *at* that range (`--scaling-high-resolution`) is not the same run — the cut moves, and
with it the symmetry decision and everything downstream of it. The reference table is instead the
same merged reflections binned again, so nothing is processed differently whether or not it is
asked for; the merged files and every decision are byte-for-byte the run's own.

- **`REFRES_RANGE=`** is the requested range (`dmax dmin`, as `INCLUDE_RESOLUTION_RANGE`; `INF` when
  the run has no low-resolution limit and none was given). **`REFRES_MEASURED_RANGE=`** is the
  coarsest and finest merged reflection that actually landed in it.
- **`REFRES_COMPLETENESS=`**, **`REFRES_MULTIPLICITY=`**, **`REFRES_I_OVER_SIGMA=`**,
  **`REFRES_R_MEAS=`**, **`REFRES_CC_HALF=`**, **`REFRES_SIGANO=`**, **`REFRES_CC_ANOM=`**,
  **`REFRES_UNIQUE_REFLECTIONS=`** and **`REFRES_TOTAL_OBSERVATIONS=`** are the overall numbers over
  that range, under the same absent-when-unmeasured rule as their section-3 namesakes.
  **`REFRES_ISA=`** is the error model refitted on the reflections of this table alone, in XDS's
  convention, so it reads against an `ISa` produced at that range; the table itself is merged under
  the run's own model.
- **The table holds only what the run kept.** Where the reference range is finer than the run's own
  limit, the shells past that limit are empty by the run's decision — it judged them to carry no
  signal and did not merge them — and are printed as `past the run's own limit of X A: not merged
  (N possible)` rather than as zeros; the shell the limit falls inside is marked. **`REFRES_SHELLS_PAST_LIMIT=`**
  counts those shells (0 when the range lies within the run's own), so a consumer can tell *not
  merged* from a measured zero. `REFRES_COMPLETENESS` counts their reflections as missing; every
  other overall number is over the shells the run reached.

The shells are equal steps in 1/d² between the two bounds, as XDS's are, so at XDS's
`INCLUDE_RESOLUTION_RANGE` the two tables read row for row.

## The developer report

`--developer` renders the same report in full. The default report carries what a person deciding
*keep or recollect* acts on; `--developer` adds the pipeline's own internals — the anisotropy
detection gate's parameters, the space-group operator and candidate tables, the model-fit null, the
sweep-quality internals, the twinning statistics measured before the search, and the long
explanatory passages — plus advisories about the cut's own behaviour that no user can act on.

Nothing is computed differently and nothing is lost by leaving the flag off: the report is built
once, in full, and the flag selects how much of it is written. Every key the default report writes,
`--developer` writes too.

## The space group, and the Sohncke answer beside it

The space group lives in section 2: `SPACE_GROUP_NAME=` / `SPACE_GROUP_NUMBER=`, with
`SPACE_GROUP_ALTERNATIVES=` naming the candidates the data could not separate — an enantiomorphic
partner among them — and, on a group that has such a partner, `SPACE_GROUP_ENANTIOMORPH=` saying
whether the hand is open (`UNDETERMINED`), asserted by the user (`GIVEN`), or taken from an accepted
model (`ASSUMED_FROM_MODEL`).

Where the group written is a Sohncke group, `SPACE_GROUP_ACHIRAL_ALTERNATIVES=` names the groups
with a mirror or an inversion centre that predict exactly the same absences (`F 4 3 2` is written
for rock salt; the line reads `F -4 3 m | F m -3 m`, and `F m -3 m` is the group the structure is
refined in). They are not candidates the search weighed: a Sohncke group is written whenever nothing
extinguished demands more, because a protein crystal can have no other, and nothing measured on
intensities separates these from it. A sample that is not chiral - a salt, a small molecule - is
refined in one of them, usually the centrosymmetric one. `NONE` where the Sohncke group has no such
relative, or where a glide group was written.

`SPACE_GROUP_SCREW_UNDETERMINED=` names the **axes whose screw these data could not decide at all**,
as one or more of `a`, `b`, `c`; when every screw the data could show was judged it reads `NONE`
and, like the other keys whose answer is "nothing to report", is written only with `--developer`. It
fires when the axial row a screw lives on was never recorded — it lay in the spindle's blind cone,
or outside the resolution range — so nothing was measured that could confirm or refuse the screw; and
when the row was recorded but could not have shown the screw either way: were the reflections the screw
would extinguish truly extinct, they would still read their measurement noise, and on a short or weakly
measured row that noise alone falls short of the evidence a screw needs. A pseudo-translation along
the row counts the same way: it holds the class a screw would extinguish at a fraction of the rest of
the row whether or not the screw is there, and the noise is read against that fraction.
On such an axis `SPACE_GROUP_NAME=` is not an answer: the answer is that group **or** any of
`SPACE_GROUP_ALTERNATIVES`, and no measurement in the run chooses between them. What is written to
the `.mtz`/`.cif`/`.hkl` is unchanged — the member claiming no screw on that axis, because a reflection file must
carry one group — and the report prints the axis, why the row could not be judged, and what the
alternatives are. To settle it, record the missing row: a different crystal orientation, or a sweep
that reaches it. With `--developer` the space-group section names the same axes in prose beside the
per-zone screw table.

`SETTING_OPERATOR=` and `SETTING_SOURCE=` in section 2 say which axes the files are on: the
reindexing operator from the axes the space group was determined on (CCP4 style, `h,k,l` where
nothing moved) and what chose the setting - `STANDARD`, `CELL` (`-C`), `SPACE_GROUP` (a non-standard
`-S`), `MODEL` (a `--model` that fits) or `REFERENCE` (`-z`). `SPACE_GROUP_NAME`, the cell and every
file the run writes are in that setting (see
[The setting the files are written in](RUGNUX_ADVANCED.md#the-setting-the-files-are-written-in)).

`SOHNCKE_SPACE_GROUP=` in section 2 is written on every run whose space group was determined by the
search; a run given its group with `-S` has no Sohncke candidate to name and omits the key. Where the
search found a glide plane, `SPACE_GROUP_NAME=` names the group with it and this names the best group
without - a crystal of chiral molecules, which is any protein, cannot have a glide plane or an
inversion centre, so a reader who knows their sample is a protein reads this key and needs no second
run. Where no glide was found the two keys read the same, deliberately: greppability is the point, and
a key that appears only sometimes has to be tested for before it can be read.

`SPACE_GROUP_CENTRE=` says how the **centre of symmetry** of a glide group was settled; it is written
only where a non-Sohncke group was adopted. `IMPLIED_BY_ABSENCES` - the group is centrosymmetric and no
group without a centre predicts its absences (P2_1/c, Pbca, Ia-3d), so the screws and glides found
imply the centre. `ABSENT_BY_ABSENCES` - the reverse (I-42d, Fdd2): no centrosymmetric group predicts
these absences. `NOT_DETERMINED` - a group with exactly the same absences and the other answer exists
(C2/c and Cc, Pnma and Pna2_1), and it is in `SPACE_GROUP_ALTERNATIVES`. Friedel's law hides the centre
from the symmetry of merged intensities, so the centrosymmetric group is written by default: a missed
centre is the common error in small-molecule space-group assignment. `ABSENT_BY_STATISTICS` - the
same situation, but the intensity distribution read acentric and the lattice ruled twinning out, so the
group without a centre was written; `CENTRE_TWINNING_EXCLUDED=` says, for these two, whether the
lattice ruled twinning out. Two non-centrosymmetric groups can also share absences (I-42d and
I4_1md); the lowest-numbered is written and the other listed as the alternative.

`CENTRE_STATISTICS_*` are the intensity statistics behind that, read on every searched run on the
general reflections - those no operator of the Laue class but the identity maps to themselves, which
are centric exactly when the crystal is centrosymmetric; `CENTRE_STATISTICS_REFLECTIONS=` is how many
there were. `CENTRE_STATISTICS_L=` is <|L|> (Padilla & Yeates; 0.5 acentric, 2/pi centric),
`CENTRE_STATISTICS_E2_MINUS_1=` <|E^2-1|> (0.736 / 0.968) and `CENTRE_STATISTICS_NZ01=` N(0.1), the
fraction with E^2 < 0.1 (0.095 / 0.248). Each has an `_F` beside it (`CENTRE_STATISTICS_L_F=`,
`_E2_MINUS_1_F=`, `_NZ01_F=`) that places the statistic between the values the same reflections read
when simulated acentric (0) and centric (1) with their own shell means and sigmas;
`CENTRE_STATISTICS_CONTROL_F=` does the same for the reflections centric in every candidate, which
must read centric. The statistics are written only where L-test pairs and control reflections were
found. `CENTRE_STATISTICS_VERDICT=` is `ACENTRIC` when <|L|> reads `_F` <= 0.3 and the other two
<= 0.5, `NOT_APPLICABLE` when any of the three falls outside -0.3..1.3 (a structure with a few heavy
atoms on special positions reads beyond centric) or the control reads below 0.5, and `INCONCLUSIVE`
otherwise. A twinned crystal reads acentric whether
or not it has a centre, which is why the verdict decides only with twinning excluded by the lattice.

`SPACE_GROUP_ENANTIOMORPH=` in section 2 reads **`ASSUMED_FROM_MODEL`** when the hand written in the
files is the model's. Assumed, not determined: merged intensities cannot see the hand at all — |F| is
invariant under the change of hand — so an accepted model asserts it out of prior chemical knowledge.
It is only ever written where `MODEL_FIT= ACCEPTED`, and the anomalous difference map vetoes it
outright where the map says the model and the data are in opposite hands. (Before `REPORT_VERSION= 6`
this value was spelled `DETERMINED_FROM_MODEL` and was emitted whenever a model file merely parsed.)

## Sweep quality, the disposition, and their vocabularies

Section 4 lists the stretches of the sweep over which the crystal delivered much less than the rest
of the run — the feedback a beamline control system needs to tell an operator that a crystal should
be recentred or recollected — says what became of each of them, measures what keeping each one
costs the merged intensities, and drops the stretches that cost too much.

```
SWEEP_QUALITY_STATUS= COMPUTED
SWEEP_QUALITY_COUNT= 2
SWEEP_QUALITY_REASONS= no_diffraction crystal_out_of_beam weak_diffraction loss_of_centring radiation_damage inconsistent_with_merge
SWEEP_DISPOSITIONS= merged downgraded rejected
FRAMES_MERGED= 1663
FRAMES_DOWNGRADED= 101
FRAMES_REJECTED= 36
FRAMES_REJECTED_PCT= 2.00
ROTATION_REJECTED_DEG= 3.6
FRAMES_BLANK_START= 0
FRAMES_BLANK_END= 0
SWEEP_ROTATION= 180.0
FLUX_PEAK_TO_TROUGH= 1.03
SCALE_MODULATION_PEAK_TO_TROUGH= 1.00

  FIRST_IMAGE   LAST_IMAGE   N_IMAGES  ROTATION  REASON                   SEVERITY   SCALE      CC   INDEXED  DISPOSITION  DELTA_CC_HALF  DELTA_CC_HALF_SE
  -----------  -----------  ---------  --------  -----------------------  --------  ------  ------  --------  -----------  -------------  ----------------
          500          600        101      10.1  crystal_out_of_beam          0.83    0.12    0.30      0.02  downgraded         +0.0004            0.0031
          612          630         19       1.9  no_diffraction               0.98    0.02    0.00      0.00  rejected           -0.0481            0.0110
  -----------  -----------  ---------  --------  -----------------------  --------  ------  ------  --------  -----------  -------------  ----------------
```

Of those keys, `SWEEP_QUALITY_COUNT` and the five disposition keys (`FRAMES_MERGED`,
`FRAMES_DOWNGRADED`, `FRAMES_REJECTED`, `FRAMES_REJECTED_PCT`, `ROTATION_REJECTED_DEG`) and the two
blank-end counts (`FRAMES_BLANK_START`, `FRAMES_BLANK_END`) are in the default report; `SWEEP_QUALITY_STATUS`, `SWEEP_QUALITY_REASONS`, `SWEEP_DISPOSITIONS`,
`SWEEP_ROTATION`, `FLUX_PEAK_TO_TROUGH` and `SCALE_MODULATION_PEAK_TO_TROUGH` appear with
`--developer` (the default report states in prose whether the diagnostic ran).

The three frame counts **partition the sweep** — every processed image is exactly one of them and
they add up to the frame count — so `FRAMES_REJECTED_PCT` is the answer to "how much of this
experiment was useless". It is reported beside `ROTATION_REJECTED_DEG` on purpose: a percentage of
*frames* moves when the same experiment is re-sliced, and a percentage of the *rotation* does not.
The prose headline above the table states both.

Frames at either **end** of a rotation sweep that recorded no diffraction at all - a shutter that
opened late or closed early, or a beam that went off - are left out before scaling and are not a
degraded range: they raise no `SWEEP_GAPS` warning. `FRAMES_BLANK_START` and `FRAMES_BLANK_END` count
them (they are also among `FRAMES_REJECTED`), and a prose line names them. A frame is blank when its
reflections show no diffraction - as many stand more than 3 sigma above zero as below it, and that
count is clearly below the run's typical frame - and its background says the beam was off (nearer to
none than to the run's typical frame). A partly exposed frame recorded something and stays in; a
crystal that has left the beam still scatters the beam into the background, so its frames stay too
and are reported in the table above.

A `SWEEP_GAPS` warning is given, one per range, where the degraded ranges together cover at least 1 %
of the sweep's rotation; below that - a frame or two - they are in the table and the summary's `Sweep`
line, and the warning lines in `--developer`.

`SWEEP_QUALITY_STATUS` distinguishes **`COMPUTED`** (the diagnostic ran; a count of 0 means the sweep
was clean throughout) from **`NOT_COMPUTED`** (it did not run — no scaling and merging, or stills
data). A consumer must not read a missing table or a zero count as "clean" without checking it.
`SWEEP_QUALITY_REASONS` lists the whole vocabulary this version can emit, so an unknown code is
distinguishable from a missing one.

| Reason code | Meaning |
|-------------|---------|
| `no_diffraction` | The range recorded essentially no diffraction from the indexed lattice. |
| `crystal_out_of_beam` | Frames were lost: over the range a per-image scale could be fitted far less often than over the run. |
| `weak_diffraction` | The frames all still index, but with much less intensity — the cause was not determined. |
| `loss_of_centring` | One cycle of modulation per revolution: the crystal is off the rotation axis. |
| `radiation_damage` | The range runs to the end of a sweep whose quality was already decaying. |
| `inconsistent_with_merge` | The frames diffract as the run does, but their intensities do not agree with it — the only evidence is `DELTA_CC_HALF`, so the cause is not named. |

The vocabulary is **closed and stable**: a code is never renamed, and never reused for a different
meaning. New codes are only ever added, and adding one moves `REPORT_VERSION` at the next release.

The columns are: `FIRST_IMAGE`/`LAST_IMAGE` — inclusive, in processed-image ordinals (the numbering
of the `ordinal` column of `<prefix>_plot.txt` and of every other per-image array `rugnux` writes; with `-s`/`--stride` the
source image is `start + ordinal * stride`); `ROTATION` — the width of the range in degrees;
`SEVERITY` — the fraction of the run's typical diffracting power missing over the range, 0 (as good
as the run) to 1 (nothing at all); `SCALE` and `CC` — the range's mean per-image scale and
CC-to-merge relative to the run median; `INDEXED` — the fraction of the range's frames that were
scaled at all; `DISPOSITION` — what became of it; `DELTA_CC_HALF` and `DELTA_CC_HALF_SE` — what
keeping it costs the merged intensities, and how precisely that is known. Every range also appears as
a `WARNING:` sentence in the SUMMARY, with the same cost in words. A range is split where its
disposition changes, so each row is wholly kept or wholly rejected.

### The disposition column

| Disposition | Meaning |
|-------------|---------|
| `merged` | The frame's observations are in the merged data at their own weight. |
| `downgraded` | They are in the merged data, but over a stretch the run itself flagged, carried at the reduced weight the frame's own scale and sigmas give it. Nothing extra is subtracted: for weak-but-consistent data that reduced weight *is* the honest weight, and a second, invented per-frame weight would double-count with the σ's. |
| `rejected` | Nothing of the frame reached the merge — because ΔCC1/2 convicted it, because an earlier guard dropped a frame whose scale had collapsed to an unusable number, or because the frame recorded nothing to drop in the first place. To a user asking how much of the experiment was useless these are the same answer, and the `REASON` column separates them. |

`DELTA_CC_HALF` is **ΔCC1/2**: the overall CC1/2 of the merged data **with** the range minus the
CC1/2 **without** it, evaluated over the reflections the range touches. Negative means keeping the
range makes the merged intensities worse. It is computed in the σ-τ form — no random half-dataset
split, so the same input gives the same answer every run — with each reflection's error variance taken
from the observed scatter of its own observations, not from the error model's σ's (a bad stretch claims
the same σ's as a good one, so an error-model estimate would read a stretch that adds noise as one that
adds precision). It is a CC1/2 over **the range's own reflections**, not over the whole dataset — a
range that touches a few hundred reflections can carry a large ΔCC1/2 without the dataset's headline
CC1/2 moving by anything like as much. `DELTA_CC_HALF_SE` is the standard error of a CC1/2 on that
many reflections, in the same units, and a ΔCC1/2 smaller than it says nothing.

A range is rejected only where ΔCC1/2 is **both well below the rest of this run's own batches and
several standard errors below zero**, and only where **every frame in it is one the per-image channels
call worse than the run's typical frame** — the scale and the CC to the merge, frame by frame and never
as an average over the stretch, because an average cannot tell a uniformly bad stretch from a healthy
arc lying beside a dead one. All three are needed: a healthy crystal merges at
CC1/2 ≈ 0.999, where a harm of 0.001 in CC is already many standard errors, so significance alone
convicts frames on clean data whose removal moves nothing; and ΔCC1/2 is itself measured against
the merge, so removing whichever frames disagree with it most improves every agreement statistic
whether or not anything was wrong with them — the decision has to be triggered by a channel that owes
nothing to the merge, and only then confirmed by what the merge does. The test runs last, after the per-frame scale, the
decay slope and the per-batch relative-*B* have been fitted, so it judges corrected data. The decision
is taken over 10° batches — the same batches as the radiation-damage curve — and over those batches
doubled, and doubled again, up to a quarter of the sweep: a defect much longer than a batch is
invisible one batch at a time, because each batch inside it is judged against a merge that still
contains the rest of the defect. Where the harm lies is then settled finely: each edge of the
convicted stretch is slid frame by frame with the *whole* stretch re-measured at every position, so
the range is reported where it actually lies rather than at the batch grid, and the reflection count
the verdict rests on never shrinks with the edge. Each edge is then pulled back off any frame the
per-image channels call normal, and what is left has to carry the verdict again on its own: a stretch
that cannot be taken without healthy frames holds more than one thing and is not removed at all. A rejected
stretch is never narrower than one rocking event, because the partials of one event are combined into
the same intensities and inside it no frame can be judged apart from its neighbours. Never more than
a quarter of the sweep is removed this way.

A stretch the per-image channels flagged — a range of this table, with neighbours closer than one
rocking event joined — is then judged once more, **taken whole**, and here neither the quarter-sweep
limit nor the run's own batches apply: when the crystal dies half-way, or a second crystal or a slipped
orientation takes over the second half of the sweep, the defect *is* most of the run, and the run's own
batches are no reference. The stretch is removed when keeping it lowers the **plain** CC1/2 (every
reflection at weight 1, as the CC1/2 the report prints) by several standard errors, by at least 0.01,
and by more than the spread of the batches neither channel flags (the same robust floor as above,
measured on those batches alone; with fewer than three of them nothing is removed). The worst stretch
goes first and the rest are measured again against what is left. Weak stretches that agree with the
rest of the run — a crystal that leaves the beam and comes back — cost nothing on this measure and stay.

A stretch removed whole is then out of the data, not only out of this one merge: the per-frame scales,
the correction surfaces and the error model it was judged on were all fitted with it in. So the first
merge that may be written and removes one takes its frames' reflections out — they are in no later merge
and in no file written from the integrated reflections — and makes itself again from the start without
them; the run's own batches are then judged again on what is left, which can remove more. The stretch
stays in this table at the scale, CC and ΔCC1/2 it was removed on. Its warning names it as the frames to process
on their own (`-s <first> -e <last + 1>`, file images): it may be another crystal, radiation-damaged or
dead data.

A flagged stretch that merge keeps is not left at that: kept, it was judged by ΔCC1/2 inside the merge it is
part of — its decay slope, its scales and the outlier test all fitted with it in — and on a weak sweep that
reading changes sign from one merge of the same data to the next; nor is it read at all where the per-frame
scale comes from the fulls alone. So once, on that same first merge, the sweep is also scaled again from the
start without the flagged stretches, and the two merges are compared on the observations **outside** them, which
both hold: each such observation is predicted by the inverse-variance mean of the other observations of its
reflection (the stretch's among them where the merge has them), and the merge whose predictions are closer
(R_meas of those observations about them, two standard errors clear, from a bootstrap over the reflections)
is kept. Both merges are read on the same observations: those both hold and neither rejects as an outlier. The
stretches' own observations are read too, each against the mean of the observations outside them: where they
disagree with the rest by more than the rest disagrees with itself (R_meas, two standard errors clear), they are
bad data and are taken out even where keeping them changes the other observations' predictions little. Taken out, the stretches are in the table as removed with no ΔCC1/2 (`-`); kept, the merge is made
again with them. A decay that is real is still there without them; an abrupt loss of diffraction that a
continuous decay slope would otherwise absorb is not.

**What ΔCC1/2 cannot do**, because the report must not imply otherwise:

- it says nothing about the **cause**: a shutter fault and a crystal that slipped have the identical
  signature, both integrating background, so the cause comes from the `REASON` column and never from
  the ΔCC1/2 itself;
- a **second lattice entering** is invisible to it: those spots were never integrated, so they are not
  in the merged intensities it measures;
- a **centring drift that is pure attenuation** reads ≈ 0. That is the right answer, not a blind spot:
  the data are weak but consistent, the σ's already say so, and their ΔCC1/2 is the evidence that
  discarding them would cost completeness for nothing;
- it is attributed to the frame carrying a rocking event's **peak** partial, so it cannot resolve a
  single frame: a stretch narrower than one rocking event is never rejected, and the edges of a
  rejected stretch are soft to within half an event;
- `loss_of_centring` needs ≥ 350° of sweep to be named at all. On a 90° sweep the same drift is still
  *detected*, only as `crystal_out_of_beam` or `weak_diffraction` — "cause not determined" here means
  this sweep cannot determine it, not that it is undeterminable.

The same finding is written **per image** into the `_process.h5` as `/entry/MX/sweepQuality` and
`/entry/MX/frameDisposition`, when one is written — see
[HDF5](HDF5.md#41-entrymx--spot-finding-and-indexing-cxi-style).

`SPINDLE_SYMMETRY_AXIS_ANGLE_DEG=` and `SPINDLE_SYMMETRY_AXIS_ORDER=` (`--developer`) in section 4 say how the crystal
sat on the goniometer: the angle between the spindle and the nearest symmetry axis, and that axis's
order. They are descriptive: neither convicts nor clears the mounting on its own, because an aligned
axis of any order maps the sweep's blind cone onto itself while an axis near perpendicular does the
same only when it is a lone 2-fold, and only the nearest axis is reported.

`SPINDLE_LOST_UNIQUE_FRACTION=` in section 4 is the exact verdict the angle cannot give: the fraction
(0-1, so 0.0300 means 3%) of unique reflections, to this run's resolution limit, that the mounting
made unmeasurable - the part of the sweep's blind double cone that no operator of the measured point
group maps onto measured territory, computed in the crystal's actual indexed orientation. 0.0000
means the mounting cost nothing; the run warns when the group recovers less than half of the cone's
content and the loss is at least 0.05% of the unique reflections (a cone that holds nothing, as at an
electron's wavelength, has nothing to lose). The same number is written to the master file as `/entry/MX/spindleLostUniqueFraction`, so a
pipeline can read it from either output without parsing prose. Written on every rotation run that
determined a space group and merged reflections.

## Powder contamination

A crystalline phase other than the crystal, diffracting as rings among its reflections — hexagonal
ice, a shower of microcrystals, a salt out of the cryoprotectant. It is measured on **every** run, in
the pre-scan, from the spots found there, and reported whether or not anything acted on it: a user
whose crystal sat in a powder is told so even where the run indexed perfectly well. Only hexagonal ice
has rings that can be named in advance, so `POWDER_RINGS_A` is what *this* sample showed.

```
POWDER_RINGS_DETECTED= TRUE
POWDER_RING_COUNT= 24
POWDER_SPOT_FRACTION= 0.412
POWDER_RINGS_SEPARABLE_TO= 2.31
POWDER_RINGS_A= 3.897 3.671 3.447 ...
POWDER_EXCLUDED_FROM_INDEXING= TRUE
POWDER_INDEXING_D_MIN= 4.91
```

`POWDER_RINGS_DETECTED` is written on every merging run and is `FALSE` on nearly all of them; the
rest of the keys appear only where rings were found. A run with no pre-scan of the images - `--mode scale`, the
live stills merge - writes `NOT_MEASURED`. `POWDER_SPOT_FRACTION` is the share of the
pre-scan's spots the rings hold *over* the smooth fall-off around them — what the contaminant
contributes, not what happens to lie in a ring band. `POWDER_RINGS_SEPARABLE_TO` is the resolution
past which the rings crowd together too tightly to be told apart, and so the finest an indexing pass
can be asked to trust on such a pattern; it is absent where they stay separable over the whole range,
which is the ordinary case. `POWDER_EXCLUDED_FROM_INDEXING` says whether the run needed them
left out to index at all (with `POWDER_INDEXING_D_MIN` the resolution the retried first pass used).
Rings are detected far more often than they are excluded: exclusion happens only where a first pass
found no usable lattice. `POWDER_RINGS_ON_OWN_LATTICE` counts the rings lying (within 1% of d) at
d-spacings the indexed lattice itself diffracts at, and `POWDER_RINGS_LATTICE_COVERAGE` the share of
the rings' d range those d-spacings cover at that tolerance - what a match is worth. An ordinary
small-molecule cell diffracts at nearly every d (coverage near 1: every ring matches, and the match
says nothing); a tiny high-symmetry cell puts all of its own reflections, and those of every other
grain and of any powder of the same phase, on a few d-spacings (coverage ~0.3), so where nearly
every ring matches and the coverage is under 0.5 the `POWDER_RINGS` warning names the crystal's
own phase (more crystals, not a different one) rather than a contaminant.
The rings are split between those on a hexagonal-ice position
(**`POWDER_ICE_RING_COUNT=`**, **`POWDER_ICE_SPOT_FRACTION=`**) and the rest - a salt, microcrystals, another
phase (**`POWDER_NON_ICE_SPOT_FRACTION=`**); the two fractions add up to `POWDER_SPOT_FRACTION=`. The
summary's `Powder` line gives both. A warning under `POWDER_RINGS` is given where the other rings hold at
least 5 % of the spots. The ice split is information only: one ring within tolerance of one of the ice
lines is not ice (a crystal's own rings fall on them too), so the `ICE_RINGS` flag follows the ice
decision below (`ICE_RINGS_DETECTED=`, or the merged intensities), never the pre-scan alone.

Hexagonal ice is also measured by the merge itself, which leaves reflections on the ice rings out of
scaling where it finds ice and, on rotation data, decides ring by ring what the merge does with them:

```
ICE_RINGS_DETECTED= TRUE
ICE_RING_SCORE= 2.69
ICE_SPOT_RATIO= 1.08
ICE_REFLECTIONS_ON_RINGS_PCT= 25.7
ICE_RING_BAND_01= 3.895 LOW_FLANK MERGE 42 -1.1 0.81
ICE_RING_BAND_02= 3.895 CORE MERGE 52 +1.0 2.59
ICE_RING_BAND_03= 3.895 HIGH_FLANK MERGE 43 -2.0 0.94
ICE_RING_BAND_04= 2.249 CORE REJECT 135 -5.4 7.83
ICE_RING_REJECTED_UNIQUE= 135
ICE_RING_COMPLETENESS_LOST_PCT= 0.6
```

**`ICE_RING_SCORE=`** is the strongest ice ring over the smooth radial background (fine-grained ice
that makes a smooth ring), **`ICE_SPOT_RATIO=`** the pile-up of found spots on the ring positions
against the ice-free flanks beside them (ice in large crystallites); 1 is no ice on either.
**`ICE_RINGS_DETECTED=`** is `TRUE` where either passes its gate (1.5 and 2.0), and
**`ICE_REFLECTIONS_ON_RINGS_PCT=`** is then the share of the integrated reflections set aside from
scaling. **`ICE_RING_BAND_nn=`** (rotation only) is one line per band of a ring - its core, within
0.01 Å$^{-1}$ in $q$ of the ring, and on each side an inner flank out to 0.02 and an outer one out to the
flag width (a ring's shoulder reaches into the inner flank, so it is judged apart from the outer): the ring's
$d$ (Å), the band (`CORE`, `LOW_FLANK`, `LOW_OUTER_FLANK`, ...), what the merge did with its reflections (`MERGE`, `DOWN_WEIGHT`, `REJECT`), how
many merged reflections it holds, their bias against the off-ring reflections around the ring in
standard errors, and the ratio of their variance to those reflections' (both on intensities
normalised by a local Wilson fit). A band is rejected where it is biased beyond 3 standard errors,
down-weighted where it is only noisier beyond 3, and merged otherwise. Both signs of bias are ice: a ring
under-subtracted beneath a reflection on its core reads high, and the ring in the background of a
reflection on its flank, subtracted from it, reads low. A rejected band loses every merged reflection in it:
**`ICE_RING_REJECTED_UNIQUE=`** (rotation only) is the unique reflections the rejected bands within the
written resolution held, none of them in the merged file, and **`ICE_RING_COMPLETENESS_LOST_PCT=`** the
same count as a percentage of the unique reflections possible to that resolution - what `COMPLETENESS` would
have been without the rejection, less what it is. Where it is not zero, the `ICE_BANDS_REJECTED` warning
says so, and the summary's `Ice` line gives both numbers.

A joint merge of sweeps (`--sweeps joint`) has no images of its own to look for ice on: each sweep's own run
measures it on its images, and the joint merge pools what they measured - the frames' scores, and the spots
on the bands and in their flanks - into one `ICE_RING_SCORE=` and one `ICE_SPOT_RATIO=` for the crystal, as
one run of all their frames would, and decides on those.

Ice is also looked for in the merged intensities themselves, on every written merge and whether or
not the images showed a ring - a ring too weak or too diffuse for the radial profile still leaves the
reflections on it too strong:

```
ICE_INTENSITY_Z= +8.4
ICE_INTENSITY_BIAS_Z= +8.2
ICE_INTENSITY_RINGS= 6
ICE_INTENSITY_RING_01= 3.895 182 1.03 +1.2 1.02
ICE_INTENSITY_RING_05= 2.249 551 1.31 +5.8 0.90
```

**`ICE_INTENSITY_RING_nn=`** is one line per hexagonal-ice ring the merge reaches: the ring's $d$ (Å),
the merged reflections in its core (within 0.015 Å$^{-1}$ in $q$), their mean intensity over a Wilson
line fitted to the off-ring reflections within 0.15 Å$^{-1}$ of the ring, that excess in standard
errors of the core's own scatter, and the same mean over the ring's flanks (0.015-0.03 Å$^{-1}$). The
comparison is local in resolution, so anisotropy and the curvature of the Wilson plot cancel, and a small
cell with few reflections per band is not read as ice. **`ICE_INTENSITY_Z=`** fits the cores against
their flanks over all rings as one hexagonal-ice ring system, in proportion to the known line strengths,
in sigma: a ring is narrower than the flank offset, while a feature of the Wilson plot broader than one
moves core and flanks alike and cancels, so a strong shell that happens to sit on one ring position does
not pass as ice. Its sign says which way the integration bent the ring - positive where the ring under
the spots lifted the cores, negative where the ring in the background annulus beside them depressed
the cores and lifted the flanks. **`ICE_INTENSITY_BIAS_Z=`** fits the cores against the line instead,
the size of the bias. The summary has an `Ice` line carrying both readings, and an `ICE_RINGS` warning
prompts a look at the ice-ring shells where the merge found ice on the images, or where the intensities
show the ring system at 5 sigma or more (either sign) over at least two rings although the images did
not (one warning line, whichever measurement raised it). The measurement is described in
[CPU/GPU data analysis ▸ Resolution and ice-ring handling](CPU_DATA_ANALYSIS_IMAGE.md#33-resolution-and-ice-ring-handling).

## Overloads and overlapping spots

Two ways the measurement, rather than the crystal, cost reflections - each with what to change at the
next collection. Both are in section 4, both have a summary line, and both warn at a low threshold.

```
OVERLOADED_REFLECTIONS= 1740
OVERLOADED_REFLECTIONS_PCT= 0.017
OVERLOADED_REFLECTIONS_LOW_RES_PCT= 0.418
OVERLAPPED_REFLECTIONS_PCT= 11.10
OVERLAPPED_REFLECTIONS_MAJOR_PCT= 0.44
```

(a strongly diffracting lysozyme sweep: an `OVERLOADS` warning, no `OVERLAPS` one)

On rotation data **`OVERLOADED_REFLECTIONS=`** counts the integrated reflections - every frame's partial,
before the merge - with a saturated pixel in the signal disk (or one the detector could not count on that
frame), and **`OVERLOADED_REFLECTIONS_PCT=`** their share of the reflections the merge was given. They are
not measurements: the merge leaves them out (it drops the whole rocking event,
`OBSERVATIONS_REJECTED_OVERLOAD=` in section 3), and they are the strongest reflections the crystal gave,
so they concentrate at low resolution; **`OVERLOADED_REFLECTIONS_LOW_RES_PCT=`** is their share among the
reflections coarser than 4 Å. An **`OVERLOADS`** warning fires from 0.05% of all integrated reflections or
0.25% of those coarser than 4 Å, and recommends attenuating the beam or shortening the exposure (or a
second, attenuated low-resolution sweep).

Stills are different: a still has no rocking event, and its overloaded observations are the fully
recorded ones of the strongest reflections, so they are kept in the merge as a lower bound - the box sum
with every saturated pixel at the saturation limit. A stills report writes none of the three keys above;
**`OVERLOADED_REFLECTIONS_KEPT=`** counts the kept reflections and **`OVERLOADED_REFLECTIONS_KEPT_PCT=`**
gives their share of the predicted reflections - the integrator's own count, the denominator
`OVERLAPPED_REFLECTIONS_PCT=` has too, so that the count and its share are of one set of reflections.
The `OVERLOADS` warning fires from 0.05%. (A still whose signal disk holds a pixel the detector could not
count on that frame, with nothing at the saturation limit, is left out of the merge; the log counts those.)

**`OVERLAPPED_REFLECTIONS_PCT=`** is the share of the predicted reflections whose signal disk a nearer
neighbour's prediction takes pixels from, as the integrator's overlap treatment (`--overlap`, default
`exclude`) assigns them, and **`OVERLAPPED_REFLECTIONS_MAJOR_PCT=`** the share left with less than
`--overlap-minpk` (default 75%) of the disk its own - the ones XDS's MINPK would reject. Under
`exclude` the shared pixels are left out of the profile fit, which keeps the reflection at a cost in
precision. An **`OVERLAPS`** warning fires from 1% in the second number and recommends a longer
detector distance, finer rotation slicing or a smaller beam. Neither key is written with
`--overlap off`, which assigns no pixel to anyone.

## Index-2 superstructure

On rotation data, section 4 reports whether the lattice the run adopted has intensity at half-integer
positions it does not index. On 60 frames spread over the sweep, after each frame's own integration, the
lattice is predicted doubled along all three primitive axes and integrated to 3 Å; the reflections split
into eight parity classes of h, k and l, of which `0 0 0` is the lattice itself and each of the other
seven is one index-2 superstructure. The class read there is also followed out to the run's own limit,
counting only half-integer reflections that no lattice reflection on the same frame lies within the
background radius of, each resolution shell against the median of the six other classes - which a single
doubling leaves empty, so they measure what sits at a half-integer node without being a reflection. The
log prints that table (`Supercell probe to the limit`).

**`SUPERCELL_CLASS=`** is the parity class with the most intensity over 20–3 Å.
**`SUPERCELL_OCCUPANCY_PCT=`** is its mean intensity against the lattice's own reflections on the same
frames, and **`SUPERCELL_ROCK_PCT=`** (± **`SUPERCELL_ROCK_SE_PCT=`**) the part of it that follows the
partiality the way a Bragg reflection does, from a fit I = a + b p over the class, on the same scale.
**`SUPERCELL_I_OVER_SIGMA=`** is its mean I/σ. A class near zero on both is empty. One that is occupied
and rocks holds reflections of a superstructure this cell does not index; **`SUPERCELL_DOUBLED_CELL=`**
is the Niggli-reduced cell the lattice doubles to. One that is occupied but hardly rocks is diffuse or
disordered intensity rather than Bragg reflections.

**`SUPERCELL_POSSIBLE=`** is `TRUE` where part of the class rocks like Bragg reflections
(`SUPERCELL_ROCK_PCT=` at least 2 %, three standard errors clear of zero), or where a class stands clear
of the six empty ones out to the limit (the test that has both cells merged, below). Its mean I/σ is not
asked: on a weak sweep a class far below one per reflection can still be measured clearly. It says the doubled cell is there in the data, not that it is the cell to refine
in: a crystal whose two halves are nearly alike (a pseudo-translation) is described by either cell, and
spots of further lattice domains can land on the half-integer positions too. A `TRUE` is also a warning
under the `SUPERCELL_POSSIBLE` flag, and the summary's `Supercell` line carries the same advice.
A rotation run that did not probe - `--mode scale`, which reads no images - writes `SUPERCELL_POSSIBLE= NOT_MEASURED`
and nothing else of the block.

**The doubled-cell hypothesis.** Where the class is Bragg intensity of the crystal, the run reads it as a
doubled-cell hypothesis. The answer stays the half cell - the lattice of the crystal's
Bragg intensity, which describes an average of the doubled cell's two halves and leaves the class out -
unless the class's mean reads as a superstructure too (below); depositors keep that average as often as
not, the same class of a few percent to a third of the lattice being found deposited both ways. Three
tests make the class the crystal's, none of them a bound on its size: it stands
clear of the six empty classes out to the limit (in at least three shells where the lattice's own
reflections rock at three standard errors, most of the class is resolved from them, and the class is
above its noise at more than twice the strongest empty class in standard errors); it **rocks** like a
Bragg reflection (its rocking part over 20-3 A three standard errors above zero, and in at least half the
shells that can tell - the class above its noise, the lattice rocking, the rocking part measured to a third
of the mean - at least half its mean rocking; the tails of the
neighbouring nodes and diffuse scatter, which put a few percent of the lattice's intensity on the
half-integer nodes of a long axis, do not rock); and it **grows** with resolution by three standard errors,
read on the shells where it is Bragg intensity (at least half its mean rocking, within three standard
errors) and the lattice rocks, from the coarsest such shell to the finest where the class is above its
noise and mostly resolved from the lattice - the two halves alike at low resolution and different at high.
The coarsest shell is read whatever share of the class it resolves: along a long axis most of the added
reflections lie within the background radius of the lattice's at low resolution, and the few clear of it
are a sample of the class. A class that rocks but is the same
fraction at every resolution is a second domain on the half-integer nodes, and one whose mean grows while
its rocking part stays near zero is the nodes' tails; both keep the half cell. Where all three hold and
nothing more - the class's mean short of a quarter of the lattice's, and not part of the lattice (below) -
no reading of a doubled merge could adopt the doubled cell, so it is not merged: the half cell is the
answer, and `DOUBLED_CELL_DECISION=` and the warning report the doubled cell. Where the class's mean or a
lattice class argues for the doubled cell too, the run integrates and merges it as well, on the same
orientation and geometry, and writes it beside the half cell. The doubled merge's
space-group search is not offered a centring that extinguishes the class (one whose primitive cell is the
half cell's): its centring test takes an absent class of up to half the present one for absent, so it
would read any such class as the half cell again. Nor, where the half cell's group is chiral, is it
offered a glide: a superstructure is not more symmetric than its average, and the class's own zones read
as a glide's absences when the class is weak. Where the half cell's lattice is centred, the class
can be that centring's absent class, which the integration predicts anyway; where the half cell's own
space-group search already took it as present (its primitive cell is the doubled one), the answer is in
the doubled cell already and nothing is merged again. The reading that adopts the doubled cell is the class's mean: on some crystals deposited in the
doubled cell the rocking part stays well below it. The mean is read over the shells where a single lattice
reflection reads I/sigma 1, and where it grows significantly to a quarter of the lattice's intensity the
doubled cell is merged and adopted where, in the doubled merge, one pseudo-translation - half a cell
plus a small offset, fitted over the class - modulates at least half of it in every resolution shell (the
two halves of the cell one content displaced), or where the doubled cell is one an indexing scheme of the
run found as a lattice of its own; a doubled merge more symmetric than the half cell's, which a
superstructure of it cannot be, refuses it. Where the class has not also been read as Bragg intensity,
the doubled merge's search is offered every centring, and one that extinguishes the class refuses the
doubled cell too.
It is also the answer where the class is not a superstructure of the half cell but part of its lattice:
a quarter of the lattice's intensity or more in every shell where it is measured, the coarsest included,
so the half cell misses it at every resolution (the probe arm only; the doubled merge must again not be
more symmetric, and its search is bounded as above). This is how the larger of two integer-related cells is adopted: the first pass keeps the
smaller of such a pair, and the class the larger adds is read here. The log also names every class that
stands clear of its null; the classes a superstructure occupies form a group with `0 0 0`, so where two
do, their sum must as well - two that do not close mean the second is not the crystal's, three that do
describe an index-4 cell, which is reported and not merged.
On a sweep too weak for the probe's 60 frames to measure the lattice's own reflections in any shell, the
probe cannot read the rise; there the class only has to stand clear of the six empty ones, its z pooled
over the shells from the coarsest down (at least two, a combined z of 5 and twice the strongest empty
class's pooled the same way), the doubled cell is merged, and the rise is read on the doubled merge instead - the added class against
the lattice's own mean intensity, shell by shell, growing by three standard errors to a quarter of the
lattice's intensity (the merge has no rocking part, and the tails of the lattice's nodes alone reach a
sixth of it at high resolution there) - before the same symmetry test and a translation test decide: one
translation, half a cell plus a small offset fitted over the class, has to modulate most of it. Such a sweep has too few added reflections to read the translation shell by
shell, so the share it modulates is read over all shells at once and taken at its lower bound: it has to
be at least half two standard errors down. **`DOUBLED_CELL_RISE_READ_ON=`** says which (`PROBE` or `MERGE`).

A class that rocks like a Bragg reflection is read whether or not its rise is significant (a
superstructure of two different molecules alternating has a class that need not grow); the rise, where
read, describes it. Wherever the doubled cell is merged, the doubled merge itself decides: its added class is set against the
lattice reflections beside it. Along a long axis on a fine-sliced sweep the tails and rocking curves of the
two lattice nodes either side of a half-integer node reach it, and what they put there rocks with the node's
own partiality and grows with resolution as the overlap does, so it passes the probe's tests - but it is
proportional to those neighbours' intensity, where a superstructure's class is a set of structure factors
of its own. Shell by shell the class is regressed on the mean intensity of its nearest lattice neighbours
along the doubled direction (in a centred doubled cell, the nearest its centring allows: a C-centred cell
doubled along a and b has its neighbours at h ± 1, k ± 1); the intercept is the class where its neighbours are weak. The doubled cell is
adopted only where that intercept stands three standard errors above zero in at least half of the shells whose
lattice is measured (merged <I/sigma> of 2), two at least, and reaches a twentieth of the lattice's intensity at
the finest of them (the residue the tails leave as an intercept is below a hundredth) - and where, between the coarsest and the finest
of those shells, the class at least doubles its share of the lattice (by three standard errors): a
superstructure's two halves are alike at low resolution and not at high, while a lattice beside the
crystal's whose nodes fall on the half-integer positions, or a pseudo-centring, holds its share at every
resolution, independent of the neighbours as any lattice's reflections are. The log prints the table (intercept and slope per shell, in units of the
lattice's mean), and `DOUBLED_CELL_DECISION=` quotes the reading either way.
**`DOUBLED_CELL_ADOPTED=`** says which was written as the answer and **`DOUBLED_CELL_DECISION=`** why;
where the doubled cell was merged, **`DOUBLED_CELL_OTHER_FILE=`** names the other hypothesis's merged file (`<prefix>_doubled.mtz`, or
`<prefix>_halfcell.mtz` where the doubled cell was adopted, with the rest of its files under the same
prefix), and **`DOUBLED_CELL_OTHER_CELL=`**, **`DOUBLED_CELL_OTHER_SPACE_GROUP=`**,
**`DOUBLED_CELL_OTHER_D_MIN=`**, **`DOUBLED_CELL_OTHER_CC_HALF=`** and, with `--model`,
**`DOUBLED_CELL_OTHER_R_FREE=`** describe it. Compare the two in refinement.

## Further lattices

On rotation data, once the first pass has its lattice, section 4 reports what the spots that lattice
leaves over index to. Every spot of the spread and validation frames the main lattice takes is set
aside; the rest, ice left out, go to a fresh rotation indexer. A lattice it finds is kept when the
leftover validation spots sit on it far more often than they do with each frame's spots displaced to
a wrong spindle angle (a seventh of a turn and its multiples) - the null the first pass judges its own lattice against - by at least
five standard deviations (**`EXTRA_LATTICE_<n>_Z=`**). Its spots are set aside in turn and the search
goes on, up to three lattices. A lattice of the same cell within three times the crystal's mosaic
spread (`MOSAICITY_DEG=`, measured by the merge) of the main one is one of the crystal's own blocks or
spots its tolerance missed, and is not listed; one further away is a domain, even under 1°. Nothing is decided on any of this: only
the main lattice is integrated, whatever is found.

**`MAIN_LATTICE_SPOTS_PCT=`** and **`MAIN_LATTICE_INTENSITY_PCT=`** are the main lattice's share of the
non-ice spots of those frames and of their summed intensity; **`EXTRA_LATTICE_COUNT=`** is the number of
lattices listed. For each, numbered from 1 in the order found:

- **`EXTRA_LATTICE_<n>_KIND=`** — `DOMAIN`: the same cell, misoriented, over the whole sweep (a split
  crystal; more than 10° from the main lattice, the report calls it a second crystal); `TWIN_DOMAIN`: the same, turned by 180° (within 3°) — a non-merohedral twin domain;
  `SEGMENTED`: the same cell, with at least 60 % of its spots in 2 of 8 equal blocks of the sweep — the
  crystal in the beam changes along the rotation; `RELATED_CELL`: a cell whose volume is 1 to 8 times,
  or a 1/2 to 1/8 of, the main one's — a question about the main cell (see the supercell keys above and
  the harmonic) rather than a second crystal; `FOREIGN`: an unrelated cell — a second crystal, or a
  main lattice that is not the crystal's.
- **`EXTRA_LATTICE_<n>_LATTICE=`** and **`EXTRA_LATTICE_<n>_CELL=`** — its crystal system, centring and
  conventional cell.
- **`EXTRA_LATTICE_<n>_VOLUME_RATIO=`** — its reduced cell volume over the main one's.
- **`EXTRA_LATTICE_<n>_MISORIENTATION_DEG=`** — for the same cell only: the smallest rotation taking the
  main lattice onto it, over every basis whose metric matches, so a symmetry of the lattice is not read
  as a misorientation.
- **`EXTRA_LATTICE_<n>_SPOTS_PCT=`**, **`EXTRA_LATTICE_<n>_INTENSITY_PCT=`** — its share of the non-ice
  spots and of their intensity.
- **`EXTRA_LATTICE_<n>_SWEEP_CONCENTRATION=`** — the share of its spots in the 2 densest of 8 blocks of the
  sweep; 0.25 is uniform.

**`EXTRA_LATTICE_INTENSITY_PCT=`** sums the intensity share of the domains (`DOMAIN`, `TWIN_DOMAIN`, `SEGMENTED`);
a `RELATED_CELL` or `FOREIGN` lattice is listed but not counted, since it is as often a wrong main lattice or tNCS
as a second crystal,
and **`MULTIPLE_LATTICES=`** is `TRUE`, with a warning under the `MULTIPLE_LATTICES` flag, where that
sum is at least 10 % - the domains together, not the strongest alone. It is information, not a failure: the domains' reflections are only a problem
where they overlap the main lattice's. Look at the crystal, and at the result. The summary at the top of
the report has a `Multiple lattices` line, `none found` where nothing was listed. A rotation run without the
census - `--mode scale`, which reads no images - writes `MULTIPLE_LATTICES= NOT_MEASURED`.

A warning under the **`LATTICE_EXPLAINS_FEW_SPOTS`** flag fires where `MAIN_LATTICE_SPOTS_PCT=` is under 50 and a
listed lattice other than a domain (`RELATED_CELL` or `FOREIGN`) shares two of the main cell's axes to 2 %. That is
what the census of a cell with one axis wrong looks like - its spots along the missed row split into several
leftover lattices with the same two axes and a different third - so check the cell. It also fires on correct cells
whose leftover spots happen to line up along two of the axes.

## Two crystal forms (stills)

A serial sample can hold two crystal forms of one protein whose cells are close enough to index on one
cell. Merging both mixes two structures, so the merge keeps one form and leaves the other's frames out
([how the forms are told apart](CPU_DATA_ANALYSIS_INDEXING.md)): without `-C` the major form, with `-C`
the given cell's. Section 2 then reports, on every stills run:

- **`CELL_FORMS=`** — `1` or `2`.
- **`OTHER_CELL_FORM_FRAMES=`**, **`OTHER_CELL_FORM_FRACTION=`** — where there are two: the frames of the
  other form left out, and their share of the indexed frames on the run's cell.
- **`OTHER_CELL_FORM_CELL=`** — their mean cell, on the axes of the merged form's cell.

A warning under the **`CELL_FORMS`** flag, the summary's `Crystal forms` line and `VERDICT_TEXT` say so,
with the `-C` to process the other form. `UNIT_CELL_CONSTANTS=` is the merged form's own cell.

## Cell e.s.d.s

**`CELL_ESD=`** (section 2, rotation only) is the standard uncertainty of each of the six numbers of
`UNIT_CELL_CONSTANTS=`, in the units of that line (Å, degrees) - the number to set beside XDS's
`E.S.D. OF CELL PARAMETERS` in `CORRECT.LP`, and the one written as `ZERR` in the `.ins` and as
`_cell.*_esd` in the mmCIF. A parameter the space group fixes (a right angle, γ = 120°) reads 0, and
one it ties to another (b = a) has that one's e.s.d.

It comes from the integrated observations the files are written from: every strong one (I > 3σ,
unclipped, unsaturated, off the ice rings) gives 1/d at its observed centroid, which depends on the
detector geometry but not on the crystal orientation, and q² = hᵀG\*h is linear in the reciprocal
metric G\*. The components of G\* the point group leaves free are fitted by least squares (one
e.s.d. on q for every observation, those more than 4σ off rejected), the covariance is scaled by the
goodness of fit and carried onto a, b, c, α, β, γ - **`CELL_ESD_LSQ=`**. Least-squares cell e.s.d.s
are known to be too small (F. H. Herbstein, "How precise are measurements of unit-cell dimensions
from single crystals?" (2000), Acta Cryst. B56, 547-557
[doi:10.1107/S010876810000269X](https://doi.org/10.1107/S010876810000269X)), as they see the scatter of the centroids and nothing that
changes over the sweep, so the same fit is made on eight blocks of consecutive frames and the
scatter of their cells, over √blocks, is **`CELL_ESD_BLOCKS=`** (where at least four blocks could be
fitted; **`CELL_ESD_BLOCK_COUNT=`** says how many). `CELL_ESD=` is, per parameter, the larger of the
two. **`CELL_ESD_REFLECTIONS=`** is the number of distinct reflections used and
**`CELL_ESD_THETA_RANGE_DEG=`** their θ range, written as `_cell_measurement.reflns_used`,
`theta_min` and `theta_max` in the mmCIF. With `--developer`, **`CELL_ESD_OBSERVATIONS=`** is the
number of observations behind them and **`CELL_DSPACING_FIT=`** the cell the d-spacing fit itself
returned.

The least-squares fit frees the detector distance alongside the metric (a cell scale moves every
spacing in proportion, a distance by cos²θ·cos 2θ of that, so the spacings measure the distance by how
their residuals curve with 2θ), and `CELL_ESD_LSQ=` is the metric's e.s.d. with the distance free: the
distance's uncertainty, as far as the spacings measure it, carried onto the cell through their
correlation - near 1 at low angle, where it can make this the larger of the two estimates. The block
fits hold the distance, which is common to every block. Neither includes the wavelength, which scales
the whole cell, nor a distance error the spacings cannot see, so the e.s.d. is a precision, not an
accuracy. Stills runs have no
cell e.s.d.: the crystals' cells differ from one another by more than any one of them is measured to.

## Mosaicity

**`MOSAICITY_DEG=`** (section 2, and a `Mosaicity` line in the summary) is the mosaic spread the merge
computed partiality from, on rotation data: Kabsch's σ_M, the standard deviation (not the FWHM) of a
reflection's rocking curve in degrees, in the same partiality model as XDS - so it is the number to set
beside XDS's `REFLECTING_RANGE_E.S.D.`: the value under *SUGGESTED VALUES FOR INPUT PARAMETERS* at the
end of `INTEGRATE.LP`, which `CORRECT.LP` repeats. It typically reads about 0.9× that value (measured with 1.0.0-rc.184). XDS's per-image `SIGMAR` column and the per-block *CRYSTAL MOSAICITY* in
`INTEGRATE.LP` are a different number - they run about 1.35× higher (1.0.0-rc.173) - and are not the comparison. It is fitted on every frame by maximum likelihood from the
rocking offsets of that frame's 250 strongest indexed spots, with the energy bandwidth taken out where
the beam has one (XDS keeps it in), and smoothed in frame order; the value is the median over the frames,
with **`MOSAICITY_DEG_P10=`** and **`MOSAICITY_DEG_P90=`** for its spread. The per-frame values are the
`sigma_M_deg` column of `_plot.txt`.

## Translational pseudo-symmetry

Two copies of the contents of the asymmetric unit related by a pure translation that is not a lattice
vector. It is the pathology that most reliably breaks molecular replacement, because the modulation it
puts on the intensities is not in the search model. Section 4 reports it beside twinning, because the
two interact. The algorithm is in
[CPU/GPU data analysis ▸ Twinning and translational pseudo-symmetry](CPU_DATA_ANALYSIS_DECISIONS.md#132-twinning-check-and-translational-pseudo-symmetry).

**`TNCS_DETECTED=`** is `TRUE`, `POSSIBLE`, `FALSE`, `INCONCLUSIVE` or `NOT_MEASURED`. The last two are
not `FALSE`: `NOT_MEASURED` means the merge has too few reflections in 20–5 Å to compute the statistic
at all (or the cell is too small for a translation between molecules), `INCONCLUSIVE` means the
Patterson was measured but too few acentric reflections remain to test whether the vector it names
modulates the intensities. Neither is a statement that the crystal has no pseudo-symmetry.

A warning under the `PSEUDO_TRANSLATION` flag is given wherever `TNCS_DETECTED= TRUE` or `POSSIBLE`
and no model was placed in the run. It quotes the Patterson peak (`TNCS_PATTERSON_PEAK_PCT=`) and the
modulation the detection stands on (`TNCS_MODULATION=`, or `TNCS_MODULATION_AVERAGED=`), and asks for the
vector to be declared to molecular replacement. Where the run placed a model (`MODEL_PLACEMENT= MR` or
`RIGID_BODY`) that has been done - the copies are in the placed model - so the finding is reported in
section 4 and on the summary's pseudo-symmetry line, and raises no flag, as a noticeable anisotropy does.

`TRUE` is a vector that **modulates** the intensities and a Patterson peak at it of at least **20 %**
of the origin, the height at which molecular-replacement programs correct for a pseudo-translation
(Phaser's default, and the one phenix.xtriage flags). Below that nothing in the data tells a weak
pseudo-translation from two rotated copies that look alike at 20–5 Å, and nothing downstream needs
it; such a vector is noted (`TNCS_MODULATES= TRUE`) and not flagged.

- **`TNCS_PATTERSON_PEAK_PCT=`** — the largest off-origin peak of the native Patterson over 20–5 Å, as
  a percentage of the origin peak, counting only peaks farther than 15 Å from any origin-equivalent
  lattice point. **`TNCS_PATTERSON_PEAK_Z=`** scores it against **`TNCS_PATTERSON_NULL_PCT=`**, the
  same map recomputed with the intensities permuted within resolution shells. The null is per dataset
  and not a table: the noise floor of this statistic runs from about 1 % on a large merge to about 18 %
  on a small one, so no fixed percentage separates the two populations.
- **`TNCS_VECTOR=`** (fractional; **`TNCS_VECTOR_LENGTH=`** in Å) is the peak vector refined against
  the intensities, and **`TNCS_MODULATION_DEPTH_PCT=`** the depth of the modulation along it as a
  Patterson height - the amplitude *a* of ⟨E²⟩ = 1 + *a* cos 2π**h**·**u** fitted over every acentric
  reflection of the modulation population, times ⟨cos² 2π**h**·**u**⟩, which is what the Patterson of
  an untwinned crystal reads at **u** (*a* at a half-integer vector, *a*/2 at a general one); under a
  twin it is the height the crystal has rather than the diluted one the twinned Patterson shows. With
  `TNCS_CLASSES= LATTICE_AVERAGED` the fit is over the class averaged over the images R**u**, and where
  the crystal's own symmetry carries **u** to vectors other than ±**u** the copy pairs at those images
  count towards it too: it then reads above the Patterson peak at **u** itself, by up to the number of
  such images (about 3x for a pseudo-translation off the axes of a trigonal crystal). It is a size for
  the detection, not a Patterson height to quote, and the warning quotes the Patterson peak. On a small cell, or one whose low-resolution reflections were lost to overloads, the band is
  thin and this is the better measure of how much of the scattering the translation relates. `TRUE`
  needs either of the two to reach 20 %.
- **`TNCS_MODULATES=`** — whether the vector modulates the intensities: **`TNCS_CORRELATION=`**, the
  correlation between E² and cos 2π**h**·**u** over the acentric reflections beyond 4 Å (or the 2000
  lowest-resolution ones where fewer lie there), must stand five spreads above
  **`TNCS_CORRELATION_NULL=`**, the same search run on the intensities shuffled within their
  resolution shells (median and spread over 20 draws). E² is normalised, and shuffled, within each
  shell split by the reciprocal axis **h** lies closest to, so that anisotropy is not read as a
  modulation along a vector near a lattice point. **`TNCS_MODULATION=`** is the profile's depth, the
  ratio of the strongest to the weakest phase-class mean of ⟨E²⟩, and **`TNCS_MODULATION_NULL=`** what
  the shuffled searches reach; descriptive, not the decision.
- **`TNCS_CORRELATION_AVERAGED=`** / **`TNCS_MODULATION_AVERAGED=`** (and their `_NULL`) — written
  only where the Patterson peak is significant but the vector's own modulation is not: the same test
  with each reflection's class the mean of cos 2π**h**·R**u** over the lattice's rotations R (its
  symmetry and every twin law the metric admits), against the same permutation null. A symmetry
  operator or twin law that carries **u** to a vector other than ±**u** averages the vector's own
  classes - a perfect twin does so by construction - and this is the test that still sees the
  modulation then. **`TNCS_CLASSES=`** (`VECTOR` or `LATTICE_AVERAGED`) says which of the two a
  detection stands on; the L-test partner steps then keep the class of every image R**u**.

`POSSIBLE` is a peak of 20 % or more that these data cannot establish: too few reflections in the band
for the permutation floor to lie far below it (a 30 Å cell has about 150 there) and no significant
modulation. The hypothesis is reported with what it rests on rather than dropped.

The vector is refined on the whole data, in order of **h**, and is good to about 0.01 fractional.

**`TNCS_PSEUDO_CENTRED=`** and **`TNCS_SUBLATTICE=`** are separate claims and are deliberately not
merged. A vector that is a rational translation `1/q` of the cell means the crystal is pseudo-centred;
the cell itself is not in question, because the suppressed class is weak rather than absent and a
smaller cell would contradict it. Only `TNCS_SUBLATTICE= NEAR_EXTINCT_CLASS` — the suppressed class
almost gone — says the reported cell may be a supercell.

**`UNDECLARED_LATTICE_TRANSLATION=`** is a different finding, and is reported instead of a
pseudo-symmetry rather than as one: a translation at which the Patterson reaches at least 75 % of the
origin, **`UNDECLARED_LATTICE_TRANSLATION_PCT=`**, and the class of reflections it puts out of phase is
empty — its summed intensity over all the merged data within five of its own standard errors of zero. A
translation the data are invariant under is a lattice vector by definition — so the centring or the
cell is wrong, not the packing; an undeclared centring reads 83-102 %. The class is read on the crystal
because the band's Patterson height cannot tell: a superstructure in its own cell, whose class carries a
few per cent of the lattice over 20-5 Å and grows with resolution, reads 75-99 % too, and is a
pseudo-translation (`TNCS_DETECTED= TRUE`), not a lattice vector. Every one is a warning under the
`LATTICE_TRANSLATION` flag, asking to check the centring and the cell; below 90 % the warning also names
the other reading, a very strong pseudo-translation that molecular replacement needs declared, which
refinement in the cell tells apart. It is what a centred lattice merged in P1 looks like, which
`--mode scale` on a file with no space group produces by design. The pseudo-symmetry search continues
underneath it, so a real pseudo-translation sitting under an undeclared centring is still found.

**`L_TEST_VS_TNCS=`** says how the twinning L-test beside it coped. A pseudo-translation **u** biases
⟨|L|⟩ upwards unless the partner reflection at **h** + **s** shares its class, which happens exactly
when **s**·**u** is an integer; a half-integer **u** — a pseudo-centering — is preserved by the
ordinary axis step of 2 and reads `UNAFFECTED`. Where it is not, the steps are restricted to those
that do preserve the class (`REPAIRED`), and where no step does, `UNREADABLE` says the statistic was
dropped from the twin verdict **in both directions**: it can no longer indicate a twin, and it can no
longer be read as proof that there is none. The second moment then decides alone.

**`TWINNING_VERDICT=`** is `NO_INDICATION`, `INDICATED` (⟨|L|⟩ below 0.44, the expectation of the Padilla–Yeates statistic at a twin fraction of 0.1,
or the second moment low, where the lattice admits a twin law for the group), `SYMMETRY_SUSPECT`
(⟨|L|⟩ below 0.42 where the lattice admits no twin law - a false adopted operator gives the same
distribution), `NO_TWIN_LAW` (⟨|L|⟩ between 0.42 and 0.44 where the lattice admits no twin law: not a
twin in this group, so the group may be too high, or something other than twinning narrowed the
distribution) or `NOT_READABLE`. Whether a twin law is possible is read off the cell - a rotation of
the lattice's metric, within 3° obliquity, that the group lacks - not off the Laue class, so a
pseudo-merohedral monoclinic or orthorhombic lattice admits one and a general one does not. ⟨|L|⟩ has a physical range: 0.5 untwinned, 0.375 a perfect twin,
whatever the law. Where it reads below 0.375, or above 0.55 (on this merge or on the one before the
space-group search), no twin fraction explains it - the statistic is distorted, by tNCS, anisotropy,
overlapping reflections of a very long cell, or too few reflections - and the verdict is
`NOT_READABLE`, with no warning: it says nothing about twinning, nor about the space group. The
same verdict, and no warning, where the statistics rest on fewer than 50 L-test pairs and fewer
than 50 reflections for the second moment (a few dozen unique reflections, as a tiny cubic cell
gives): ⟨|L|⟩ over N pairs is known to 0.29/√N, so below 50 neither reading separates the
untwinned 0.5 from a perfect twin's 0.375.

Both statistics are read on the resolution shells whose intensities are measured - at least 85% of a
shell's reflections at I/σ above 3, the numbers of phenix.xtriage's documented twin-test defaults - because noise
moves ⟨|L|⟩ the way a twin does: a pair of noisy intensities kept at I > 0 reads below 0.5, and shells
admitted on a mean I/σ of 1 pulled untwinned crystals into the twin band.

**`TWIN_LAW_n=`** lists every twin law the lattice admits for the group (an hkl operator in the data's
basis, the one a twin refinement takes), each with the number of reflection pairs it relates, their
median disagreement H = |I₁−I₂|/(I₁+I₂), the twin fraction 0.5 − H that implies if only twinning makes
the pairs agree (the pairs are the stronger reflections, and untwinned crystals read up to about 0.25
on it), their intensity-weighted R and the correlation of their normalised intensities. Where the
space-group search refused a higher group on its twin-immune zone, **`TWIN_LAW=`** headlines the law
of that list whose pairs agree best, at its own fraction, and the mmCIF carries it as
`_pdbx_reflns_twin`.

### The twin hypothesis (`TWIN_SUBGROUP_*`)

Where the adopted space group may have absorbed a twin law - a twin gate of the space-group search
refused it and was overruled, or a group above P1 was adopted on data that read twin-like before the
search (`L_TEST_MEAN_ABS_L_BEFORE_SEARCH`) - the run also writes the same observations merged in a
subgroup, as `<prefix>_twin_<SG>.mtz` and `.cif` in the subgroup's standard setting, to the same
resolution and with the same free set as `<prefix>.mtz`, the twin law in the mmCIF's
`_pdbx_reflns_twin`. A near-perfect twin of the subgroup predicts the same intensities as the higher
group, and a refinement program can only twin-refine data merged in the lower group, so the file is
there to refine against with the law where a model prefers it. The answer's files and keys do not
depend on it. At most one is written.

| key | meaning |
|---|---|
| `TWIN_SUBGROUP_FILE` | The file written, `<prefix>_twin_<SG>.mtz` (and `.cif` beside it); `<SG>` is the group's short name without the `/` of a glide plane (`_twin_P21c`) |
| `TWIN_SUBGROUP_SPACE_GROUP` | The subgroup, as written |
| `TWIN_SUBGROUP_LAW` | The twin law on that file's axes, as an hkl triplet |
| `TWIN_SUBGROUP_FRACTION` | The law's fraction from the disagreement of the pairs it relates (1/2 − median H, Yeates' H test): a lower bound |
| `TWIN_SUBGROUP_ALTERNATIVES` | Other confirmed subgroups that qualified; `-S` merges in one |

## Diffraction anisotropy

Section 4 also reports how much the fall-off with resolution depends on **direction**, and whether that is
established above the data set's own systematic error. It runs automatically on every merging run —
there is no flag — and it is a **description only**: no intensity is corrected, no reflection is
removed on a directional criterion, and the merged data and the written reflection files do not
depend on direction at all. The algorithm is in
[CPU/GPU data analysis ▸ Diffraction anisotropy](CPU_DATA_ANALYSIS_DECISIONS.md#135-diffraction-anisotropy).

Two different quantities are reported and they are not interchangeable. `ANISOTROPY_DELTA_B` is a
*rate* — the range of the principal components of the anisotropy tensor, on the ordinary
crystallographic *B* scale, so it is directly comparable with phenix.xtriage's `B_cart`, ctruncate's
anisotropic *B* and AIMLESS's anisotropic Δ*B*. `ANISOTROPY_D_MIN_PRINCIPAL` is where the signal
actually *runs out* along each principal direction. A crystal can have a large Δ*B* and almost no
spread in directional limit, or the reverse.

| key | meaning |
|---|---|
| `ANISOTROPY_VERDICT` | `DETECTED` \| `NOT_DETECTED` \| `CANNOT_DETERMINE` |
| `ANISOTROPY_FREE_DIRECTIONS` | Deviatoric directions the Laue class allows — 5 triclinic, 3 monoclinic, 2 orthorhombic, 1 tetragonal/trigonal/hexagonal, **0 cubic** |
| `ANISOTROPY_DELTA_B` | The anisotropic Δ*B* (Å²), fitted on intensities with nothing dropped |
| `ANISOTROPY_DELTA_B_LINEAR` | The part of it that follows exp(−½ **s**ᵀ*B***s**). **This is the number the verdict is gated on**, and the report says which of the two it is quoting |
| `ANISOTROPY_PRINCIPAL_B` | The three principal components, relative to the weakest |
| `ANISOTROPY_D_MIN_PRINCIPAL` | Diffraction limit (Å) along each principal direction — where ⟨I/σ(I)⟩ in a 20° cone about it falls through 2 |
| `ANISOTROPY_D_MIN_CENSORED` | One flag per direction. `1` means ⟨I/σ(I)⟩ never fell through 2, so the limit is the **edge of the measured data**, a bound and not a measurement. The prose marks it with a `<` |
| `ANISOTROPY_D_MIN_SPREAD` | Range of the three limits — itself a lower bound if any is censored |
| `ANISOTROPY_D_MIN_RATIO` | The weakest limit over the best. The grade is read on it — small below 1.125, noticeable below 1.25, **STRONG** from 1.25 (the `WARNING:` line) — a ratio rather than a spread in Å, so that it means the same at every resolution |
| `ANISOTROPY_SHAPE` | `LINEAR` (a real Debye–Waller *B*) \| `FLAT` (the deficit does not follow a *B* at all, so Δ*B* may be an **under**-estimate) \| `CONVEX` (grows faster than a *B* can) \| `UNDETERMINED` (the verdict moved on rebinning) |
| `ANISOTROPY_FLOOR`, `ANISOTROPY_SIGNIFICANCE` | The data set's own systematic-error floor (Å²) and Δ*B*<sub>linear</sub> over it. Banded: below 2 not established, 2–3.5 marginal, above 3.5 established, above 5 strong |
| `ANISOTROPY_DETECTION_LIMIT` | The smallest Δ*B* that could have been established on these data. It is set by systematic error, not by counting, so it does **not** improve with more reflections or a longer exposure |
| `ANISOTROPY_N_OBSERVATIONS`, `ANISOTROPY_FORBIDDEN_Z`, `ANISOTROPY_SIGMA_SYSTEMATIC` | The unmerged observations the floor was measured on, that measurement against its own counting noise, and the floor before the counting part is added back |

The default report carries `ANISOTROPY_VERDICT`, `ANISOTROPY_DELTA_B`, `ANISOTROPY_D_MIN_PRINCIPAL`,
`ANISOTROPY_D_MIN_SPREAD` and `ANISOTROPY_D_MIN_RATIO`; the rest of this table — the detection gate's own parameters — is
written with `--developer`.

**`CANNOT_DETERMINE` is a real answer, not an evasion.** The verdict is not measured against counting
statistics — real data carry systematic error far larger than that, and gating on counting error
reports anisotropy on data sets that have none. Instead the data set measures its own systematic
error in the tensor directions its Laue class *forbids*, where the true value is exactly zero
whatever the crystal is. Where that measurement cannot be made, the run says so and gives the
reason: a **triclinic** Laue class (no forbidden direction exists), an observed rotation under about
90°, merged data at the noise floor, a scale model carrying no dose term
(`--no-scaling-corrections`), or no unmerged observations. A **cubic** Laue class is different again
— symmetry forces Δ*B* to be exactly zero, and the run says that rather than reporting a measurement.

Where anisotropy is detected and the weakest directional limit is at least 1.25 times the best
(`ANISOTROPY_D_MIN_RATIO`), a `WARNING:` line says so, since refinement and map interpretation
should allow for it.

**Comparing Δ*B* with other programs.** Expect phenix.xtriage (and any amplitude-based tool) to
report a smaller anisotropic *B*: it converts to amplitudes and drops the non-positive intensities,
and fits one Wilson curve over the whole range, which flattens the fall-off exactly where a direction
is weak. Over the battery (1.0.0-rc.186), rugnux's Δ*B* follows the model-free fall-off of ⟨I⟩ in cones
about the principal directions, while xtriage's eigenvalue range sits a quarter lower on a typical
crystal and several times lower on one whose weakest direction stops diffracting inside the measured
range. The directional limits are the comparison to make.


## Model validation

Section 5 appears only where a model was given (`--model`, `--mr`, or a model file among the
inputs). It reports the supplied model against the merged data —
R-factors, maps, anomalous sites — and, separately, whether the data accepted the model at all.

The two are not the same question, and the report keeps them apart. **The R-factors, the maps and the
rigid-body placement describe the model**: they are computed and reported whatever the answer, because
a model that does not belong to this crystal still has an R against it, and that is the negative
result. **`MODEL_FIT=` is the answer**, and it is what governs whether the model was allowed to change
anything about the written reflections.

There is no threshold on R behind it. What a model that explains nothing reaches against a given data
set depends on its atom count and B-factors as much as on the data, so the same model is refitted —
and re-placed as a rigid body, exactly as the real one is — from `MODEL_FIT_NULL_REPLICATES` random
orientations about its own centroid, and `MODEL_FIT_SIGMA` is how far the real fit sits above that
distribution. The statistic is R-work, not R-free - not because nothing is refined against the working
set (the placement's six parameters are), but because every null replicate is placed the same way, so
what they buy is bought on both sides and cancels; and it is decided on an order of magnitude more
reflections than R-free.

That null is built for **every** model the rigid body is tried on, whether or not it claims anything
about the written reflections, because its answer is also whether the model was placed at all
(`MODEL_PLACEMENT=`): a model the rigid body does not place against its null - in the answer's merge or
in the twin hypothesis' one - is searched for by [molecular replacement](#molecular-replacement)
instead. `MODEL_FIT` is the rigid body's verdict and only ever that; it is absent where no rigid body was
tried (a prediction, `--mr`) or its null could not be built.

| key | meaning |
|---|---|
| `MODEL_VALIDATION` | `PERFORMED` \| `NOT_PERFORMED` \| `CELL_MISMATCH` (both with `MODEL_VALIDATION_REASON`, and no R-factors). `CELL_MISMATCH`: no change of basis (an axis permutation, a sign flip, I- against C-centred) carries the model's cell onto the data's within 5% in each length and 3 deg in each angle, and the two primitive cells differ in volume by more than that allows, so the model is of another lattice - a cell of another volume, an axis of another length - and is not put into the data's cell to be scored (a centred description of the same primitive cell is not caught here); the reason names both cells. It is reported here only, not as a warning: it is about the model given, and the data's `VERDICT`, `PATHOLOGY_FLAGS` and `WARNING_COUNT` do not depend on it. Molecular replacement is still tried, as for any model that is not placed as given |
| `MODEL_PLACEMENT` | `RIGID_BODY` (the model fits against its null in the answer's merge or the twin hypothesis' one) \| `MR` (placed by molecular replacement) \| `NOT_PLACED` (placed nowhere: the R-factors below, where the rigid body was tried, are its rejected placement's, kept as the negative result, and no `<prefix>_model.cif`/`.pdb`, `_maps.mtz` or refined files are written) |
| `MODEL_FIT` | `ACCEPTED` \| `REJECTED` — the rigid body's verdict: whether the model may decide anything. Absent where no rigid body was tried |
| `MODEL_FIT_NOT_TESTED` | Present only in place of `MODEL_FIT`: why the fit was not tested. The data were merged in a group that is not a subgroup of the model's, on another cell of the same lattice, so the model cannot be put on the data's axes with its own symmetry; the R-factors below are of the model carried over as it is and say nothing about it |
| `MODEL_FIT_STATISTIC` | What the verdict was taken on; `R_WORK` |
| `MODEL_FIT_VALUE`, `MODEL_FIT_NULL_MEAN`, `MODEL_FIT_NULL_SD`, `MODEL_FIT_NULL_REPLICATES` | The real fit, and the null of the same model in random orientations. Absent with `MODEL_FIT` |
| `MODEL_FIT_SIGMA` | The real fit above that null, in its sample standard deviations. Signed. `ACCEPTED` from +4.51: 3 σ of the null, allowing for its mean and spread being estimated from nine draws (Student's t). Absent with `MODEL_FIT` |
| `MODEL_DECISIONS_TAKEN` | `NONE` \| `ENANTIOMORPH` \| `INDEXING` \| `ENANTIOMORPH+INDEXING` (the rigid body) \| `MR_ENANTIOMORPH` (molecular replacement, which never reindexes) |
| `MODEL_ENANTIOMORPH_ADOPTED`, `MODEL_INDEXING_OPERATOR` | The two decisions individually; `x,y,z` is no reindexing |
| `MODEL_CHANGE_OF_BASIS`, `MODEL_SETTING_AS_READ` | Present only where the model was written in another description of the lattice (other axes, other centring, or another point group) and was put into the data's to be scored. Where such a model fits, the data are then written in the model's setting instead (`SETTING_SOURCE=MODEL`) and these keys are absent, since the model no longer moves. An alternative indexing of the same point group is settled here only where a reference MTZ (`-z`) has already fixed the data's indexing; otherwise the data are reindexed into the model's, and that is `MODEL_INDEXING_OPERATOR`. `MODEL_SETTING_AS_READ` alone: the data were merged in a lower group than the model's, on axes the model's group has no setting on (P1 on a primitive cell of the model's centred lattice), so the model was expanded into the data's group there, its missing symmetry images as atoms; `MODEL_SPACE_GROUP_NUMBER` is then the group it was expanded into, and the files stay on the data's axes whether it fits or not |
| `MODEL_INDEXING_MARGIN`, `MODEL_INDEXING_MARGIN_NULL`, `MODEL_INDEXING_MARGIN_SIGMA` | Present only where a merohedral ambiguity was probed. The winner's lead over the runner-up in R-free, against the lead a random placement of the same model produces |

Where a twin hypothesis was written (above), the model is scored against that merge too - as merged,
and as twinned by its law at a fraction scanned on the working set - and **the maps and the placed model
come from whichever merge the model fits better on R-free**. `MAPS_FROM=` says which (`MERGE` or
`TWIN_SUBGROUP_MERGE`), beside `TWIN_SUBGROUP_R_WORK`, `TWIN_SUBGROUP_R_FREE`, and, as twinned,
`TWIN_SUBGROUP_R_WORK_TWINNED`, `TWIN_SUBGROUP_R_FREE_TWINNED` and `TWIN_SUBGROUP_MODEL_TWIN_FRACTION`.
`R_WORK`/`R_FREE` above stay the answer's merge's. The model chooses the maps only: it never changes
the space group or `<prefix>.mtz`. Where it also fits there against its null, it has chosen the subgroup,
and that merge is written once more as `<prefix>_mr.mtz`/`.cif` with the model as placed there
(`MODEL_CHOICE_FILE_PREFIX=` and `MODEL_CHOICE_SPACE_GROUP=`, by either route). With a model, the
twin hypothesis' merge is also made where a metric re-ask promoted the indexed lattice's group, or where
the model's group has fewer rotations than the adopted one; made for that reason alone, it is written and
reported only where the model chooses it.

**Symmetry hypotheses of a refused promotion.** Where the search refused a higher point group, the
adopted group is one of several hypotheses the merged intensities cannot separate: the adopted group
untwinned or twinned by a law of the refused group outside it, and each *other* index-2 subgroup of the
refused group perfectly twinned by a law of its coset - each of them merges into the refused group alike.
The report lists them, on every run, as `SYMMETRY_HYPOTHESES=` (their number) and
`SYMMETRY_HYPOTHESIS_<n>= <group> | <law or NONE> | ADOPTED / ADOPTED_TWINNED / SIBLING_TWINNED |
TESTED_BY_MODEL / UNTESTED` (`TESTED_BY_MODEL` only where the model was placed, `MODEL_PLACEMENT=` `RIGID_BODY` or `MR`: a rejected model leaves these lines as a run without one writes them); a sibling's group is named by its rotations alone (symmorphic), its screws
left to the model. They cost nothing without a model. With `--model`, where the model's own group is a
sibling's (it has the sibling's rotations on the data's axes), that sibling's merge is the twin hypothesis
the model is scored on, exactly as a subgroup's above, and the model is refined in its own group there.
With a model that has no group of its own (a prediction, or `--mr` with coordinates without a cell), every
sibling's merge is searched by molecular replacement beside the answer's.

The placed model is refined as the merge's group holds it: in the model's own group where that has the
merge's rotations (so the screws the merge's label leaves open are the model's), and expanded into the
merge's group where the model's group has more rotations (each symmetry image the merge's group lacks
becomes an independent copy). Where the model fits both the answer's merge and the twin hypothesis' within
0.03 in R-free before refinement, and each merge's group holds the model whole that way, **both are
refined**, each with its own twin decision (below), and the refined R-free decides
which the model chooses: the rival replaces the validation's choice only where it refines better by 0.01,
what two refinements of one model differ by from their paths alone. `MODEL_CHOICE_DECIDED_BY=` is
`VALIDATION` or `REFINEMENT`; the rival's `RIVAL_REFINE_SPACE_GROUP`, `RIVAL_REFINE_MERGE`,
`RIVAL_REFINE_R_WORK`, `RIVAL_REFINE_R_FREE`, `RIVAL_REFINE_TWIN` (with `RIVAL_REFINE_TWIN_LAW`) and
`RIVAL_REFINE_REPLACED` stand beside the `REFINE_` keys of the one kept. `MODEL_CHOICE_TWIN_LAW=` is the law
the model's choice file carries (`NONE` without one). The model's choice is refined against its own files
by either route, molecular replacement's included.

The null's own numbers — `MODEL_FIT_STATISTIC`, `MODEL_FIT_VALUE`, the `MODEL_FIT_NULL_*` keys and
the `MODEL_INDEXING_MARGIN*` keys — are written with `--developer`; the default report carries the
verdict (`MODEL_FIT`, `MODEL_FIT_SIGMA`, `MODEL_DECISIONS_TAKEN` and the two decisions).

### The anomalous difference map

Where the merge kept the Bijvoet pairs, section 5 reads the anomalous difference map (F(+) - F(-) on the
model's phases, `ANOM`/`PHANOM` in `<prefix>_maps.mtz`) twice: at the model's own atoms, which names what
carries the signal, and at its own peaks, which finds what the model leaves out - an ion or a heavy atom
that is not in the model, or one the model names as a lighter element (a water at a metal's site).
The map is sigma-weighted: each difference counts by how well it is measured among those of its
resolution shell, which shows the same sites about a quarter higher above the noise than the plain
F(+) - F(-) map does. Before 1.0.3 the map was unweighted (`ANOM` held F(+) - F(-) as it
is) and the same data read about a quarter lower, so `ANOMALOUS_SCATTERER_MEAN_SIGMA`, the site and peak heights and the `ANOM` column of 1.0.3 are
not comparable with those of 1.0.2 or older. The heights also move
with the sigmas of the merge, so two merges with different error models are not compared on them.

| key | meaning |
|---|---|
| `ANOMALOUS_BIJVOET_PAIRS` | The Bijvoet pairs the map is made from |
| `ANOMALOUS_SCATTERERS`, `ANOMALOUS_SCATTERER_MEAN_SIGMA` | The model's atoms from phosphorus up (S, metals, Cl, I, ...) and the map's mean height at them, in its rms: one number for how much anomalous signal the data carry. |
| `ANOMALOUS_SITE_01`...`_10` | The ten model atoms the map is highest at, with the height. A dataset with no anomalous signal still lists ten; their height, a few σ at most, says so |
| `ANOMALOUS_UNEXPLAINED_PEAKS` | How many peaks of the map, each symmetry copy once, reach 5 σ with no atom of the model from phosphorus up within 1.5 Å |
| `ANOMALOUS_UNEXPLAINED_PEAK_01`... | Each of them, highest first, at most ten: its height, its position (Å, Cartesian, the copy nearest the model) and the model's nearest atom with its distance |

### Comparing two runs: `R_MODEL_SHELL_SCALED`

`R_WORK` and `R_FREE` describe *this* dataset against *this* model, and that is all they describe.
They are **not comparable with another run's**. The model is scaled to the data by an overall factor
and a symmetry-constrained anisotropic *B* — a shape that can only bend one way with resolution, kept
that way on purpose so that a batch of maps stays on one scale (see
[CPU_DATA_ANALYSIS_DECISIONS](CPU_DATA_ANALYSIS_DECISIONS.md)). Whatever the amplitudes' own radial
profile does that this shape cannot follow is then reported as R. Two reductions of one crystal whose
merged amplitudes have different radial profiles therefore differ in `R_FREE` for a reason that has
nothing to do with either fitting the model better, and by more than a real change in the data moves it.

`R_MODEL_SHELL_SCALED` is the same sum with that taken out: one free scale per resolution shell — the
merge table's own shells — fitted on the shell's reflections, so only the agreement *inside* each
shell is left. `R_MODEL` is the same sum without the per-shell scale, so the gap between the two is
what the radial profile cost, and `MODEL_RADIAL_MISFIT` is the size of the rescale that closed it
(the RMS of ln *k*<sub>shell</sub> about its mean). When the misfit moves between two runs, `R_FREE`
between those two runs cannot be read; `R_MODEL_SHELL_SCALED` can.

Both R values are over **all** the reflections, not the free 5%. Nothing here is refined — the
coordinates, the B-factors and the occupancies are the model's own, and only the scale and the
placement are fitted (the refinement that follows is reported apart, under
[`REFINE_*`](#refinement-refine_)) — so work and free estimate the same quantity, and the split buys no
cross-validation while costing a factor of √20 in precision.

None of this touches the maps: the map coefficients and `R_WORK` / `R_FREE` are
computed from the scale described above and are unchanged by these keys.

| key | meaning |
|---|---|
| `R_MODEL`, `R_MODEL_REFLECTIONS` | R over every reflection, on the scale the maps use |
| `R_MODEL_SHELL_SCALED` | The same, with one free scale per resolution shell — **the number to compare between runs** |
| `MODEL_RADIAL_MISFIT` | How large that per-shell rescale had to be: RMS of its logarithm. Near zero means the maps' own scale already described the radial profile, and then the two R values agree |

### CC(model, data)

Beside the R-factors, section 5 carries the **correlation of the merged intensities with the placed,
scaled model**, |*F*<sub>model</sub>|², by resolution shell. The shells are the merge table's own, so
a row here can be read straight across from that shell's CC1/2 and R<sub>meas</sub> in
section 3. It is a correlation of *intensities*, like CC1/2 and CCref beside it, and the
observed value is the merged intensity itself rather than the French–Wilson |*F*|² the R-factors use —
that amplitude is a posterior mean under a Wilson prior, which pulls a weak reflection towards its
shell mean and would show up as correlation in exactly the outer shells this number is read in.

The model is placed and scaled with eleven parameters, so there is no work/free distinction to draw:
the correlation is formed on **all** the reflections of a shell, not only the few hundred free ones.
Both sides are divided by the reflection's symmetry enhancement ε, which they share whatever the model.

| key | meaning |
|---|---|
| `CC_MODEL_OVERALL`, `CC_MODEL_REFLECTIONS` | The correlation over every reflection in the table, and how many — the `N` column sums to it. Like any overall correlation it is shell-weighted and can take any value between the best shell and the worst; the table is what to read |
| `CC_MODEL_CONFIRMED_TO_D_MIN` | The finest shell that, together with the shell coarser than it, reaches 3 σ, or `NONE`. A **lower bound** on the useful resolution |
| the `D_MIN / CC_MODEL / N / CC_NULL / SIGMA / I/I_MODEL / R_FREE` table | Per shell: the correlation, the reflections it was formed on, its null, how far above the null it sits, the mean intensity over the scaled model's, and the shell's part of `R_FREE` - the same placed, scaled model over the free reflections in the shell (`-` where the shell has none) |

**The null.** A correlation above zero is not evidence on its own. The data and a scaled model share
everything that is smooth in reciprocal space — the falloff across a shell, the anisotropic B (fitted
to these very data) and the bulk solvent — whatever the model is, so the deposited model of an
unrelated protein correlates with the data at 10–15 σ by Fisher's transform in most shells. `CC_NULL`
is the correlation of the data at *h* with the model at *h* + *d*, averaged over the 26 nearest lattice
offsets *d*: it keeps what is smooth and loses what the model knows of *h* itself. `SIGMA` is
(atanh `CC_MODEL` − mean atanh) / sd over those 26, the sd never narrower than Fisher's 1/√(N−3). A
shell confirms only beside a coarser shell that does as well: one shell alone clears 3 σ by chance
among a dozen, while signal runs on over neighbouring shells.

**Read it in one direction only.** A shell whose correlation is significantly above its null carries
signal the model accounts for reflection by reflection, so `CC_MODEL_CONFIRMED_TO_D_MIN` is evidence
for keeping *more* data. A shell whose correlation is near
zero says nothing about the data: the model may be incomplete, in the wrong hand, or simply wrong for
this crystal, and cutting on it would be cutting because the model is poor. Nothing in the pipeline
acts on these numbers; they are reported and no more. This is the same asymmetry cryo-EM works under,
where the half-map FSC sets the resolution and the model–map FSC only validates it.

A *significantly negative* correlation in a shell is worth chasing rather than ignoring: it cannot be
signal, so it points at a systematic error — an indexing the model disagrees with, or an outer shell
the scaling has mistreated.

`MODEL_DECISIONS_TAKEN= NONE` means the reflection
files are **byte for byte** what a run with no model would have written — same space group, same indexing, same `.mtz`, `.cif`, `.hkl` and
`_unmerged.mtz`. A rejected model is therefore safe to try: it costs the null's compute and changes
nothing else.

## Molecular replacement

A `--model` is placed by molecular replacement where it has no placement of its own - a prediction - or
where the rigid body did not place it (`MODEL_PLACEMENT=` above), and `--mr <file>` takes a model there
straight away, without trying the rigid body first. It runs in a full `--mode mx` run, rotation and
serial stills alike; `--mode scale` places a model by the rigid body only. The search's keys (`MR_*`) and its table are in
`5. MODEL VALIDATION`. Where it places the model, the R-factors, the maps and CC(model, data) of that
section are of its placement, validated against the merge it was chosen on with nothing left to decide
(the maps `<prefix>_mr_*` where that merge is `<prefix>_mr`); `MODEL_FIT` stays the rigid body's. Where
it does not, they stay the rigid body's. Not placing a model is a result, never a warning. What kind of
model it is is read
from the file (`MR_MODEL_KIND=`): a prediction - ModelCIF's `_ma_qa_metric`, or no cell and one B value
per residue from 0 to 100 (an AlphaFold PDB or mmCIF) - has its residues below pLDDT 70 removed and its
B-factors made from the pLDDT; anything else is an experimental structure, taken as its polymer only (no
waters, ligands, hydrogens or alternative conformers) with its own B-factors, and a coordinate error of
0.67 A (a prediction's at pLDDT 90) for sigma_A. A model whose expected log-likelihood gain - the sum of
sigma_A^4 / 2 over the search's reflections, one copy being the part of the scattering the most probable
copy number by Matthews makes it - is below 10 is not searched for (`NOT_PLACED`). Then a rotation function over the point group (6 deg sampling, 4-12 A, each of the 50 best
peaks refined off the sampling), a translation function for those orientations in every space group the
merge cannot tell apart, and the best three placements per group that pack through the rigid body, bulk
solvent and R-free (to `SCORE_D_MIN`, 3 A or the data's limit). Further copies follow one at a time, up
to the largest copy number with a Matthews probability of 1% (`COPIES_LIKELY`: the most probable): the
translation function again with the copies already placed as a known partial structure, its peaks
ranked by the likelihood gain of the new copy beside them (peaks that lower the likelihood dropped),
each new copy refined beside the others held fixed, and kept where it stands out (below), it packs and
R-free drops by 0.01 (`COPIES`, and `MR_COPIES=` for the group chosen). The groups are searched
side by side; with tNCS, every group that placed fewer copies than the best one is searched once more
with the best one's copies' orientations tried first, and the better search kept.

The likelihood is the log-likelihood gain of the Rice/Woolfson distributions of E_obs given E_calc, with
sigma_A falling off with the coordinate error the pLDDTs predict and its scale refined against the data,
summed to 2.5 A (or the data's limit, or the 20000 lowest-resolution reflections in a large cell). A copy
stands out where its translation-function Z-score reaches 8, or - only where the copies placed are as
many as the cell most probably holds - where its likelihood after the rigid body reaches a Z-score of 8
over the same copy in the same orientation at random positions (`LLG_Z`; taken only where `TF_Z` is
below 8). That second way in is what places a single copy in a small cell, whose few reflections keep
the translation function's own Z-score low. In P1 the first copy sits at the origin, which no function
of its position can single out; it stands out where its rotation-function Z-score (`RF_Z`) reaches 8.

Where the AlphaFold DB's predicted-aligned-error file sits beside the model under its own name
(`AF-<id>-F1-model_v<n>.cif` and `AF-<id>-F1-predicted_aligned_error_v<n>.json`), the prediction is cut
into rigid domains by average linkage on the PAE (domains a mean 10 A apart, of 40 residues or more;
`MR_PAE_DOMAINS=`; a prediction only). Where the whole model is placed nowhere, each domain is searched by itself, side by
side; the domains placed have to agree, and a domain alone can only confirm the answer's group
(`AGREES`), never change it (`UNDECIDED` otherwise).

A model of several chains is searched for as a whole and, beside it, one chain of each molecule in it
by itself (the most complete of the chains with the same residue at every number they share), since the
crystal may hold the molecules in another arrangement than the model has them in - another crystal form,
or a tNCS the model's crystal did not have. The chain's search places its own copies (`COPIES`) by the
same rules. The whole model's choice stands unless a chain's search chose a placement better by 0.03 in
R-free, or the whole model chose none; the chains that chose have to agree on the space group.
`MR_SEARCH_MODEL=` names what the decision was made with: `the whole model`, a chain (`chain A`, or
`chain A, one of 2 alike`) or a PAE domain; the table is that search's.

The table has one row per group and merge. A row is `PLACED` where one of its copies stands out, at most 5% of the C-alpha atoms clash with another
copy or a symmetry mate (`CLASH`), and one copy fits the cell (`MATTHEWS`: Vm below 1.5 A^3/Da). The
null - the same model refitted from random orientations, each placed by the translation function as the
search placed the real one (each copy turned about its own centroid where there are several, so that the
copies keep their arrangement) -
is built for the candidate the choice falls on; its R-work has to beat the null's by 4.51 sd
(`NULL_SIGMA`: 3 sd allowing for the null being nine draws, as `MODEL_FIT_SIGMA`), and one that does not
is marked `NULL` and the choice falls on the next. A placement clashing over twice the limit is not
refined. Translational NCS is looked for in the native Patterson (a peak off the lattice of a fifth of
the origin's): with it, a group whose screw axes the tNCS translation turns into the chosen group's (or
the chosen group's enantiomorph) and whose search placed fewer copies leaves the choice `UNDECIDED`,
since one copy beside a translated twin of itself fits the data no better than at random - unless the
chosen copies, carried into that group as they are and refined there, fit worse by 0.03 in R-free:
where the translation does make up the difference between the groups, the copies build the same crystal
in both. The group the merge was made in, searched to fewer copies than the chosen one, leaves the choice
`UNDECIDED` too, whether it packs or not (its enantiomorph excepted, which the hand check decides). Where
the tNCS vector v is half a lattice vector, the reflections with h.v half-integral are weak, and a
placement moved by (v + o) / 2 (o an origin shift of the group) fits the strong ones exactly as well:
the candidate the choice falls on is compared with every such move of itself, refined and packing, by
R-work and R-free together over the weak reflections alone: the best there is taken where its
|F_obs - F_calc| on those reflections is lower than every other's by 3 standard errors of the paired
per-reflection difference, and the choice is `UNDECIDED` only where it is not. The rotation and translation functions, the rigid
body and the structure factors the R-factors are taken on run on the
GPU where there is one (`MR_SEARCH_DEVICE=`). `MR_DECISION=` is then:

- `AGREES` - the placed group with the lowest R-free is the answer's, ahead of every other group of
  the merge that packs by 0.03 in R-free (with tNCS, see above). A group within 0.03 that placed as
  many copies has as many parameters, so it is compared on every reflection, work and free: it is
  ruled out where the chosen placement's |F_obs - F_calc| is lower by 3 standard errors of the paired
  difference;
- `ENANTIOMORPH` - it is the answer's enantiomorph, and the answer's files take that label (a label
  only, as with `--model`; no reflection moves). It is taken only by the rule a `--model`'s
  enantiomorph is taken by: the model has to fit against its null (the choice already required that)
  and model validation's anomalous difference map, read at the placed model's atoms, must not be
  inverted (`MR_HAND_CHECK=`,
  `MR_HAND_FIT_SIGMA=`, `MR_ANOMALOUS_INVERTED=`). Where it is not, the decision reads
  `ENANTIOMORPH_VETOED` and the label stays;
- `SPACE_GROUP` - another group with the answer's rotations; written as `<prefix>_mr.mtz`/`.cif` from
  the answer's merge, the reflections that group extinguishes left out;
- `TWIN_SUBGROUP` - the twin hypothesis' subgroup: either no group of the answer's merge can hold the
  model at all (`MATTHEWS`/`CLASH` in every row) and a group of the subgroup can, or the twin comparison
  chose it. The comparison runs where the answer's merge chose a group and the twin hypothesis' merge
  is there: on that merge, against its data as twinned by its law (the fraction refined on the working
  set), the chosen placement with all its symmetry images - the group's crystal read in the subgroup -
  is scored against the model searched for afresh in the subgroup; the subgroup is taken where its own
  placement leads by 0.03 in R-free and passes the subgroup's own choice (its null, its lead over the
  subgroup's other groups). Written as `<prefix>_mr.mtz`/`.cif` from the twin hypothesis' merge, with
  its law and fraction. With a model, the twin hypothesis' merge is made wherever a metric re-ask
  promoted the indexed lattice's group, so that the comparison can run - and, where that is the only
  reason it was made, written and reported only where the model chooses it;
- `UNDECIDED` or `NOT_PLACED` - nothing is written.

With `SPACE_GROUP` and `TWIN_SUBGROUP` the placed model is written as `<prefix>_mr_model.pdb`/`.cif`.
Apart from the enantiomorph label, the answer's own files are never changed by the model.


## Refinement (`REFINE_*`)

Where a model was placed and refined ([Refinement](RUGNUX_MODEL_AND_REFERENCE.md#refinement); the algorithms in
[§15](CPU_DATA_ANALYSIS_REFINEMENT.md)), section `5. MODEL VALIDATION` ends with the refinement's keys. In
`--mode refine` they make up the report's only section, `1. REFINEMENT`, after `MODEL_FILE=`, `SPACE_GROUP=`,
`WAVELENGTH=` and what had to be made of the input. **No key outside `REFINE_` reads the refinement**:
`R_WORK=` and `R_FREE=` above stay the model as placed, and so does every decision of the run. Keys marked
*dev* are written with `--developer` only.

| key | meaning |
|---|---|
| `REFINE` | `PERFORMED` \| `NOT_PERFORMED` (with `REFINE_REASON`) |
| `REFINE_DEVICE`, `REFINE_SECONDS` | *dev*. `GPU` or `CPU`, and the time the refinement took |
| `REFINE_D_MIN` | The finest reflection refined against, Å |
| `REFINE_ADP_INPUT` | How the model's displacements were read ([§15.1](CPU_DATA_ANALYSIS_REFINEMENT.md#151-what-is-refined-and-in-what-order)): `isotropic`, `ANISOU` (its atoms' own U), or `TLS, B total` / `TLS, B residual` (U from its TLS groups, its B column the total or the residual) |
| `REFINE_R_WORK_START`, `REFINE_R_FREE_START` | The model as given, scored as the refinement scores (riding hydrogens, its U as read, the fine solvent mask, the robust scale): REFMAC's 0-cycle R-factors to about 0.002 on the same model and data. Not `R_WORK`/`R_FREE`, which are the validation's own scoring of the placed model |
| `REFINE_RIGID_BODIES` | The chains moved as rigid bodies, where that step was kept (0: not kept) |
| `REFINE_R_WORK_PLACEMENT`, `REFINE_R_FREE_PLACEMENT` | After the placement stage (rigid bodies, then one B per residue, each kept only where it lowers the -ln L of the working reflections; the free set decides nothing here, [§15.13](CPU_DATA_ANALYSIS_REFINEMENT.md#1513-where-the-free-set-is-used)) |
| `REFINE_R_WORK`, `REFINE_R_FREE` | After the restrained stage: the refined model, the one written as `<prefix>_refined_model.cif` |
| `REFINE_AS_GIVEN` | `TRUE` where the free set prefers the model as given to the refinement (its free -ln L lower and its R-free not higher beyond the paired standard error) and the refinement is not better on both R-work and R-free; the model written is then the one given, scaled to the data. Only where the set is free to the model as given ([§15.7](CPU_DATA_ANALYSIS_REFINEMENT.md#157-the-weights-decided-by-trial), 7.) |
| `REFINE_RMSD_BONDS`, `REFINE_RMSD_ANGLES` | The refined model's rmsd from the dictionary's bonds (Å) and angles (°); the weight is chosen within 0.02 Å and 2° |
| `REFINE_RMSD_METAL_BONDS` | The rmsd of the metal-donor bonds made from the model's LINK records (those within the metal's inner sphere), apart from the covalent bonds. Present where there are any |
| `REFINE_RMSD_BONDS_START`, `REFINE_RMSD_ANGLES_START` | *dev*. The same for the model as given |
| `REFINE_CLASHES` | Pairs of atoms in the refined model more than 0.4 Å closer than their contact distance (symmetry mates included) |
| `REFINE_SIDE_CHAINS_TURNED` | Side chains turned to another rotamer before the refinement because an atom of theirs stood more than 2 Å inside its contact distance to another residue (within about 1.3 Å of one of its atoms) (a copy's or a symmetry mate's), as molecular replacement leaves a predicted model's; the log names them |
| `REFINE_SIDE_CHAIN_FIELD_MOVED` | Side chains the side-chain field (§15.7) put in another rotamer, where the free reflections kept the step from the field (0 where they did not); the log names them with their chi angles before and after |
| `REFINE_SIDE_CHAIN_FIELD_PRUNED` | Side chains the field pruned to CB (their atoms left at occupancy 0), under the same condition |
| `REFINE_XRAY_WEIGHT` | *dev*. The X-ray weight of the positions that was kept |
| `REFINE_NCS_GROUPS` | Molecules present more than once in the model (copies found by sequence alignment, §15.5 of the refinement reference). Present only where there are any, as are the other `REFINE_NCS_` keys |
| `REFINE_NCS_COPIES` | The chains of those molecules |
| `REFINE_NCS_CHAINS` | The copies by chain name, `=` between copies of one molecule, e.g. `A=B=C D=E` |
| `REFINE_NCS_RESTRAINTS` | *dev*. The local distance restraints between pairs of copies |
| `REFINE_NCS_SIGMA` | The NCS restraints' sigma (Å) the weight trials kept; 0: they were not kept, and the copies were refined independently |
| `REFINE_NCS_RMSD_START` | The copies' C-alpha (P) rmsd after superposition (Å), averaged over the pairs restrained, before the restrained stage |
| `REFINE_NCS_RMSD` | The same, refined |
| `REFINE_NCS_RELEASED` | Residues of the refined model in which the copies differ: more than half of their restraints beyond the release distance (0.5 Å) |
| `REFINE_ADP_MODEL` | The displacement model the free set chose ([§15.7](CPU_DATA_ANALYSIS_REFINEMENT.md#157-the-weights-decided-by-trial)): `isotropic`, `the model's U held`, `TLS, <n> groups (...)` or `anisotropic` |
| `REFINE_ANISO_ATOMS`, `REFINE_TLS_GROUPS` | The atoms of the refined model with an anisotropic U (ANISOU), and its TLS groups |
| `REFINE_ATOMS`, `REFINE_ATOMS_REFINED` | The model's atoms (hydrogens not counted) and those refined: the atoms of the residues the dictionary describes, with an occupancy above zero |
| `REFINE_RESIDUES_FIXED`, `REFINE_RESIDUES_FIXED_NAMES` | The residues neither the built-in dictionary nor a `--restraints` file describes, held fixed but kept in the structure factors, the solvent mask and the clash terms, and their names |
| `REFINE_BULK_SOLVENT_K_SOL`, `REFINE_BULK_SOLVENT_B_SOL` | *dev*. The flat bulk solvent of the refined model |
| `REFINE_TWIN` | The twin hypothesis ([§15.12](CPU_DATA_ANALYSIS_REFINEMENT.md#1512-twinned-data)): `NO_TWIN_LAW` (the lattice admits none for the group), `FREE_SET_SPLIT` (the free set splits the law's twin pairs; not tested), `ZERO_FRACTION`, `UNTWINNED` (tested, not better), `TWINNED` (the refined model and every other `REFINE_` key are of the refinement against the twinned data), `NOT_TESTED` |
| `REFINE_TWIN_LAW`, `REFINE_TWIN_FRACTION` | The twin law tested (an hkl operator in the data's basis) and the fraction it refined to |
| `REFINE_TWIN_SPLIT_PAIRS` | Where `FREE_SET_SPLIT`: the twin pairs with one member in the working and one in the free set |
| `REFINE_TWIN_R_WORK`, `REFINE_TWIN_R_FREE`, `REFINE_UNTWINNED_R_WORK`, `REFINE_UNTWINNED_R_FREE` | The twinned and the untwinned refinement, each where it ended (its solvent built) |
| `REFINE_TWIN_R_FREE_NULL` | The twinned model's R-free at its fraction with every mate replaced by an unrelated reflection of the same resolution and set: what averaging alone buys, and the like-for-like comparison for `REFINE_TWIN_R_FREE`. `REFINE_TWIN_FRACTION_NULL` (*dev*) is the fraction those unrelated mates ask for, about 0 |
| `REFINE_TWIN_NULL_Z` | The law's lead over that null on the free reflections, paired reflection by reflection (a free twin pair as one term), in standard errors; `TWINNED` needs 3, or 2 where the data read twinned (`REFINE_TWIN_RULE`) |
| `REFINE_TWIN_RULE` | Where `UNTWINNED` or `TWINNED`, the rule that decided ([§15.12](CPU_DATA_ANALYSIS_REFINEMENT.md#1512-twinned-data)): `NULL` (the null alone, at 3 standard errors) or `NULL+LTEST` (taken at 2-3 standard errors because the merge's L-test reads twinned as well: `TWINNING_VERDICT` `INDICATED` with `ESTIMATED_TWIN_FRACTION_FROM` `L_TEST`). In `--mode refine` there are no merge statistics, and it is always `NULL` |
| `REFINE_TWIN_FREE_CLOSED` | Where any moved: the reflections that changed between the working and the free set when the free set was closed under the lattice's twin domains before both refinements ([§15.12](CPU_DATA_ANALYSIS_REFINEMENT.md#1512-twinned-data)) |
| `REFINE_TWIN_MULTI` | Where the single law was taken and the lattice has more domains: `MULTI_TWINNED` (every domain refined at once is the result: `REFINE_TWIN_LAW` then lists every law, `;`-separated, and `REFINE_TWIN_FRACTION` is their sum) or `MULTI_UNTWINNED` (the single law stands) |
| `REFINE_TWIN_MULTI_DOMAINS` | The domains of that refinement and their fractions, `law=fraction`, `;`-separated, the adopted law first; where `MULTI_UNTWINNED` because every added domain fell below 0.05, as they refined before being dropped |
| `REFINE_TWIN_MULTI_R_WORK`, `REFINE_TWIN_MULTI_R_FREE`, `REFINE_TWIN_MULTI_R_FREE_NULL`, `REFINE_TWIN_MULTI_NULL_Z` | Where the domains kept were refined: that refinement's R factors, its null (the added domains' mates unrelated, the adopted law's kept) and the added domains' lead over it in standard errors; `MULTI_TWINNED` needs 3 |
| `REFINE_BLOBS` | The blobs of the refined mFo-DFc map (above 3 σ, peaking above 4 σ) |
| `REFINE_BLOBS_LIGAND`, `REFINE_BLOBS_WATER`, `REFINE_BLOBS_ION`, `REFINE_BLOBS_MODEL_ERROR` | How many of them are read as each ([§15.9](CPU_DATA_ANALYSIS_REFINEMENT.md#159-unexplained-density-blobs)); the rest are unassigned |
| `REFINE_SOLVENT` | `PERFORMED` \| `NOT_PERFORMED`: the solvent build and audit of the refined model, off unless `--refine-solvent` is given; the other `REFINE_SOLVENT_` keys and `<prefix>_solvent.json` only where `PERFORMED` |
| `REFINE_SOLVENT_SITES` | The waters and single-atom ions of the refined model the solvent audit scored ([§15.10](CPU_DATA_ANALYSIS_REFINEMENT.md#1510-the-solvent-audit)) |
| `REFINE_SOLVENT_LABELS`, `REFINE_SOLVENT_BEST` | How many of them carry each label (`HOH 265 MG 42`), and how many each species is the best-supported one for |
| `REFINE_SOLVENT_DISAGREE`, `REFINE_SOLVENT_AMBIGUOUS` | The sites whose best-supported species is not their label (water, Mg, Na, K, Ca or Cl), not ambiguously; the sites where the runner-up is within 2 of the best |
| `REFINE_SOLVENT_IONS`, `REFINE_SOLVENT_IONS_DISAGREE` | The same for the sites not labelled water |
| `REFINE_SOLVENT_ADDED` | Waters the water build added and still in the refined model, in a chain of their own (`W`, `HOH` residues; CPU_DATA_ANALYSIS_REFINEMENT §15.10). Present where the build ran: `--refine-solvent`, a restrained refinement to 2.8 A, not `--refine-score-only` |
| `REFINE_SOLVENT_REMOVED` | Waters of the model as given that the build took out (mFo-DFc at -3 sigma or lower at the water) |
| `REFINE_SOLVENT_RELABELLED` | Waters and single-atom ions the build relabelled as another species (water, Mg, Na, K, Ca or Cl) where their surroundings and density support it, not ambiguously; each, with the scores, in the report's prose and in `<prefix>_solvent.json`. Not with `--no-refine-solvent` |
| `REFINE_SOLVENT_NOT_SOLVENT` | Difference-map peaks of the final model that cannot be a single solvent atom (bonded to the model, beside a displaced atom, a truncated side chain, a cluster or elongated density, denser than S and P): reported, not filled; each with its reason in `<prefix>_solvent.json` |
| `REFINE_SOLVENT_BUILD_ROUNDS` | The build's rounds kept (at most two, within the weight search), each kept where it lowered the work-set target at the weights the trajectory ended at ([§15.10](CPU_DATA_ANALYSIS_REFINEMENT.md#1510-the-solvent-audit)); the free set does not see the build |
| `REFINE_SOLVENT_BUILD_SECONDS` | The build's time: its maps, audits and refinements of the solvent (REFINE_SECONDS includes it too) |

A prose paragraph after the blob keys lists the five strongest blobs with their reading, peak, volume, position,
nearest atom and, where the SUMMARY's Anomalous row says "signal present", the anomalous difference map's peak height
at the blob (`anomalous peak ... sigma`: its highest point within 1 Å of the blob's peak, in its rms - a heavier atom
that scatters anomalously, a metal or a halide, stands out there, a water does not; without anomalous signal the
reading is noise and is left out); all of them are in `<prefix>_blobs.json`, strongest first, one object per blob: `kind`,
`centroid` (Å, Cartesian, the copy nearest the model), `peak_sigma`, `volume_A3`, `score_sigma_A3` (the
density above the cutoff integrated), `nearest_atom`, `nearest_atom_distance_A`, `polar_contacts`,
`metal_contacts` and `anomalous_sigma` (that peak height, written whatever the signal; `null` where the merge kept no
Bijvoet pairs).

A second paragraph, after the solvent keys, lists the ions, label → best-supported species, their N and O in the bands
1.9-2.3/2.3-2.6/2.6-3.2 Å and their neighbours closer than 3.4 Å. Every site is in `<prefix>_solvent.json`,
in model order, one object per site: `label`, `chain`, `seqid`, `altloc`, `xyz`, `occupancy`, `b_iso`,
`sigma_xyz_A` (the coordinate error assumed), `bands` (N and O by distance), `donors`, `acceptors`,
`donor_acceptors` (closer than 3.4 Å), `min_ligand_distance_A`, `nearest_positive_A`, `nearest_negative_A`,
`positive_within_3.5`, `negative_within_3.2`, `nearest_ion_A`, `ions_within_4.2`, `ions_within_6`, `bvs` and
`nvecsum` (per cation: `MG`, `NA`, `K`, `CA`), `map_sigma`, `difference_sigma`, `anomalous_sigma` (null where
there is no such map), `score` (per species), `best`, `ambiguous`, `agrees` and `neighbours`. Where the water
build ran, a `build` object follows: `rounds`, `added`, `removed`, `not_solvent`, `stop` (why it stopped),
`seconds`, and `edits`, one per water added or removed in the rounds kept and per not-solvent peak of the final
model: `kind` (`ADDED`, `REMOVED`, `NOT_SOLVENT`), `round`, `site` (the water's name, empty for a peak),
`xyz`, `difference_sigma`, `map_sigma`, `b_iso`, `elongation` and `reason`.

**The score of the refined model** follows - the model written out, so `REFINE_SCORE_R_WORK` and `REFINE_SCORE_R_FREE` are `REFINE_R_WORK` and `REFINE_R_FREE` (where the model was only scored, the model as given; `REFINE_R_WORK_START` and `REFINE_RMSD_BONDS_START` are where a refinement began) - every term under `REFINE_SCORE_`: `REFINE_SCORE_R_WORK`,
`REFINE_SCORE_R_FREE`, `REFINE_SCORE_N_WORK` and `REFINE_SCORE_N_FREE` by default, and with `--developer` the
overall scale (`REFINE_SCORE_K_OVERALL`), its isotropic and anisotropic B (`REFINE_SCORE_B_ISO`,
`REFINE_SCORE_B_ANISO`: B11 B22 B33 B12 B13 B23 less the isotropic part, Cartesian), the bulk solvent
(`REFINE_SCORE_K_SOL`, `REFINE_SCORE_B_SOL`) and the spacing of its mask grid (`REFINE_SCORE_MASK_SPACING`), the
riding hydrogens (`REFINE_SCORE_HYDROGENS`), the likelihood over the working and the free reflections
(`REFINE_SCORE_NLL_WORK`, `REFINE_SCORE_NLL_FREE`) and its mean figure of merit over the working reflections
(`REFINE_SCORE_FOM`), the geometry's rmsd and rmsZ (`REFINE_SCORE_RMSD_BONDS`, `REFINE_SCORE_RMSZ_BONDS`,
`REFINE_SCORE_RMSD_ANGLES`, `REFINE_SCORE_RMSZ_ANGLES`, `REFINE_SCORE_RMSD_METAL_BONDS`,
`REFINE_SCORE_RMSD_BONDS_ALL` for covalent and metal bonds together) and a table of R-work and R-free in 20
resolution shells. `rugnux --mode refine --refine-score-only` writes this score, of the model as given, and nothing else.

In `--mode refine` the input's keys come first: `REFINE_REFLECTIONS` and `REFINE_FREE_REFLECTIONS` (those read,
after any `--refine-d-min`), `REFINE_FRENCH_WILSON` (`TRUE` where the file had intensities only and the amplitudes
were made by French-Wilson), `REFINE_FREE_FLAGS` (`FILE`, or `GENERATED` where the file had no free set and
rugnux drew its own), `REFINE_FREE_SET_SOURCE` and `REFINE_FREE_SET_CLASS` (where a structure-factor mmCIF's
flags are classes: the class taken as the test set, and whether the file's own mark (`STATUS`), the model file's
test-set count with the worst fit (`REMARK3_COUNT`) or the worst fit alone (`WORST_FIT`) chose it) and
`REFINE_D_MIN_LIMIT` (the `--refine-d-min` given).
