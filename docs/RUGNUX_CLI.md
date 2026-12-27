# Command-line options

`rugnux` run with no arguments prints a short usage: how to run each mode and the options most runs
need. This page is the full reference behind it - every option the program accepts, with what it
does. The program's own usage message is the authority on behaviour; this page is kept consistent
with it.

The same pages ship with the release archive, as `share/doc/jfjoch_rugnux/html/` beside `bin/`, so
they can be read without a network; this one is `share/doc/jfjoch_rugnux/html/RUGNUX_CLI.html`.

```
rugnux [options] <input> [<input> ...]
```

```{contents} On this page
:local:
:depth: 2
```

## Running each mode

What a run does is chosen with `--mode` (default `mx`). Within `mx`, rotation and stills are not
chosen by an option: a dataset whose goniometer axis turns is processed as a rotation sweep, one
without a goniometer axis - or with an axis that stands still - as serial stills.

### Rotation data (`--mode mx`, the default)

```
rugnux -o myrun dataset_master.h5              # NXmx / EIGER / Jungfraujoch master file
rugnux -o myrun sweep_00001.cbf                # CBF, marCCD or SMV sweep: name one frame
rugnux -o myrun dataset_master.h5 model.cif    # with a model (or --model model.cif)
rugnux -o myrun a_master.h5 b_master.h5        # several sweeps of one crystal, merged as one
```

Chosen when the file's goniometer axis turns. A file that records no rotation (an electron microscope's, say) is
processed as a rotation sweep with its step and axis given: `rugnux -o myrun --oscillation 0.1 --rotation-axis -1,0,0
dataset_master.h5` (Geometry overrides, below). Several sweeps can be given (below, Inputs). A model is placed (rigid body, or
molecular replacement), refined and validated after merging; it does not change the processing
decisions ([Models and reference data](RUGNUX_MODEL_AND_REFERENCE.md)).

### Serial stills (`--mode mx`)

```
rugnux -o serial *_master.h5                                # several NXmx masters of one setup
rugnux -o serial -C 79,79,38,90,90,90 -S P43212 run*.h5    # SACLA (Cheetah HDF5)
rugnux -o serial -C 79,79,38,90,90,90 -S P43212 *.cxi      # Cheetah CXI
rugnux -o serial -C 79,79,38,90,90,90 -S P43212 *.xtc      # LCLS-I XTC streams
rugnux -o tr -C 79,79,38,90,90,90 -S P43212 experiment.json  # time points / dark and light: a split description
```

Chosen when there is no goniometer axis or it does not turn; `--force-still` processes rotation
sweeps as stills, several of them as one run. Giving the known cell (`-C`) and space group (`-S`) is recommended for stills. Several inputs are one dataset, read in the order given. Without `-C` the stills
are indexed de novo; a model is given as for rotation data
([Still / serial data](RUGNUX_TUTORIAL.md#still-serial-data)).

A split description (a `.json` file, [Split runs](RUGNUX_SPLIT.md)) names the input files and puts their
images into groups - dark and light, the time points of a pump-probe series. The run is processed and scaled
as one, and each group is also merged on its own into `<prefix>_<group>.mtz`/`.cif`, with the error model of
the whole run and a resolution cut of its own. It is then the only image input, and its files are one stills
run: a rotation dataset given this way is merged as one run, with a warning, unless `--force-still` makes it
stills; `-s`/`-e`/`-t` choose the images processed (`--mode scale` refuses them) and leave the rules' image numbers those of the files.

Beside the `.mtz`, `.cif` and SHELX `.hkl`, a stills merge writes `<prefix>_crystfel.hkl`,
`<prefix>_crystfel.hkl1` and `<prefix>_crystfel.hkl2`: the merge and the merges of its two half-sets, the
frames dealt whole into one half or the other, as CrystFEL reflection lists in the layout partialator
writes. CCP4's `import_serial` reads them and reports the statistics and writes an MTZ at whatever
resolution cut it is given, in about a second, so trying cuts needs no new merge:

```
import_serial --hklin serial_crystfel.hkl --half-dataset serial_crystfel.hkl1 serial_crystfel.hkl2 \
    --spacegroup P43212 --cell 79 79 38 90 90 90 --wavelength 1.24 --dmin 1.6
```

The lists end where the merge's own cut does; `--resolution-cutoff off` writes every resolution the merge
reached, without changing the merge.

### Refinement (`--mode refine`)

```
rugnux --mode refine -o refined data.mtz model.cif
```

Refines a model against merged data that already exist - an MTZ or a structure-factor mmCIF - and
reads no images. The model is required, given among the inputs or with `--model`. Without `--mode`,
rugnux takes `--mode refine` when the inputs hold reflections and no images and a model is given -
among the inputs or with `--model` (`rugnux -o refined data.mtz model.cif`,
`rugnux -o refined --model model.cif data.mtz`); the reflections are an input then, not `-z`, which `--mode refine`
does not use (a reflection file given only with `-z` does not select it). A restraint dictionary for a ligand can be given among the
inputs as well (`--restraints`)
([Refining a model against structure factors](RUGNUX_MODEL_AND_REFERENCE.md#refining-a-model-against-structure-factors-rugnux---mode-refine)).

### Detector calibration (`--mode calibration`)

```
rugnux --mode calibration --calibrant lab6 -o det LaB6_master.h5
```

The detector geometry from a powder standard's rings, written as `det.poni` (pyFAI) and `det.json`
([Detector calibration](RUGNUX_CALIBRATION.md)).

### Azimuthal integration (`--mode azint`)

```
rugnux --mode azint -o profiles dataset_master.h5
```

Azimuthal integration only - no spot finding, indexing or merging; writes `profiles_process.h5`.
The binning is set by the [azimuthal-integration options](#azimuthal-integration).

### Re-merging (`--mode scale`)

```
rugnux -o myrun --write-process-h5 dataset_master.h5   # integrate and merge once
rugnux --mode scale -o remerged -A myrun_process.h5    # re-merge (on stills, -A keeps the Bijvoet hands apart)
rugnux --mode scale -o combined run1_process.h5 run2_process.h5 run3_process.h5   # stills of several runs, as one
rugnux --mode scale -o resplit resplit.json            # the groups of a split description naming _process.h5 files
```

Re-scales and merges the reflections already integrated into a `_process.h5`, without re-running
spot finding or integration ([Re-scaling and re-merging](RUGNUX_ADVANCED.md#re-scaling-and-re-merging-rugnux---mode-scale)).
Several `_process.h5` files of stills are merged as one run, their crystals scaled together and the indexing
ambiguity resolved over all of them ([Several files](RUGNUX_ADVANCED.md#several-files)); rotation files are
taken one at a time. A rotation sweep goes on from its integrated frames exactly as `--mode mx` went on from them:
the merge, the space-group search with its symmetry hypotheses, the rocking width, the analyses, the files and
the report, and with `--model` or `--mr` the model step, are `--mode mx`'s own; `-S` fixes the group as it does
there. On stills it merges in the space group the file records (`-S` / `-C` override it), and after the merge does
what `--mode mx` does after its own: the same analyses, files and report, and with `--model` or `--mr` the same
model step - the rigid body, molecular replacement where it does not place the model, the frame the model settles,
the refinement and, in a split run, the groups' maps.

### Very large stills runs and failed runs

A stills run of any size is processed. Before the images are integrated (in `--mode scale`, before the
reflections are read), the log's `Memory plan` line compares what the observations and their scaling need
with the host memory (`--host-memory`). Where they do not fit, they are kept in files beside the output (`-o`)
and read back as needed; the disk this takes is checked first, and a run without the room stops there with the
amount it needs. What is kept of each frame - about 1.5 KB - stays in memory, and no run is refused for its size. Such a run is
bound by that disk: put the output on a fast one (measured with 1.0.2, on a hard disk with 16 GB of memory: a million frames
with 7e8 observations processed in 64 minutes, 14 of them merging, with 5 GB of process memory and 66 GB of files). A stills
run writes `_unmerged.mtz` only with `--export-unmerged`, a part at a time, and not at all past the 2,147,483,647 rows an MTZ
file can count (the log says so, with the count); keep the observations with `--write-process-h5`.

Every line of `<prefix>_log.txt` is written as it is logged. A run that stops on an error ends its log with
the reason; a crash adds a line saying so to the log and the terminal; an error in a worker thread is named
before the run stops. A log that ends with none of these, mid-step, means the process was stopped from
outside - most often by the kernel's out-of-memory killer, which `dmesg` (or the batch system's job report)
then names.

## Inputs

Inputs are files, never a directory, read in the order given (a shell glob gives them sorted by
name). Several inputs are one stills dataset in `--mode mx`, or several rotation sweeps (below): all the files of
one dataset - `rugnux run*.h5` (SACLA), `*.cxi`, `*.xtc` (LCLS) - or several Jungfraujoch/NXmx
masters of stills - or, under `--force-still`, rotation masters or sweeps of CBF/marCCD/SMV/SFRM frames
(one frame names its sweep, as below) - read as one run: their images one after another, merged together,
with the indexing rate reported per input as well. Under `--force-still` the angles in the frame headers
place nothing: a sweep's frames are read in name order, also where the angle goes back (wedges of one
crystal written under one name). Inputs at different geometries - detector distance, beam centre, wavelength - are
not refused under `--force-still`: the inputs of each geometry are processed as a stills run of their own, with
their own geometry, into `<prefix>_g<k>_process.h5`, and the frames of all of them are scaled and merged together
into `<prefix>`, as `--mode scale` merges several runs. Otherwise several inputs must share the detector,
wavelength, distance and beam centre. A grid scan an input holds (a fixed-target chip) is not carried into the run: several chips are
not one grid, so the run has no grid map. Several inputs must be one format; `--mode scale` takes several `_process.h5` files of
stills (above), and any other `--mode` takes one. A split description (`.json`, [Split runs](RUGNUX_SPLIT.md))
is the only image input when given: the files it names (one by one, or by `*`, `?` and `[...]` wildcards
in any part of a path) are the run's, always one stills run at one geometry, never
grouped by geometry as above. An input that is empty (0 bytes),
one in no format rugnux reads, and a run whose `-s`/`-e`/`-t` leave no image to process each stop the run
with a message saying so and a non-zero exit status; a run that processed nothing is not a success.

Several rotation sweeps are told apart from the files: one sweep per CBF/marCCD/SMV/SFRM file-name
template (the name with its frame number taken out - any frame of a sweep names the whole sweep, so
`rugnux a_*.cbf` is the one sweep `a`), one per rotation master - or one per scan of a master that holds
several (two omega scans at two chi in one file, say, also when it is the only input: as if each scan's
frames had been given with `-s`/`-e`; `-s`/`-e` with one value keep the part of each scan within them, and a
list, which gives each sweep's frames itself, keeps the master one sweep). Only the inputs given are processed;
other sweeps beside them are named in the log. A mix of rotation and stills masters is refused, and
so are sweeps at different wavelengths. `-s`/`-e` with one value select the same images of every sweep; with a
comma-separated list, one value per sweep in the order the sweeps are named in the log (`Sweep k:`), each sweep's own -
an empty entry keeps that sweep's default and every comma separates two entries, so `-s ,` is two defaults (`-s 0,100,0 -e 900,,` takes images 0-899 of the first sweep, from 100 to the
end of the second and all of the third). Under `--force-still` several sweeps are one stills run (above), and a list is refused, as in `--mode scale`.
By default (`--sweeps joint`) the sweeps are one dataset, merged in two levels as XSCALE merges the
data sets XDS made of each sweep: each sweep is processed on its own first - indexed, integrated, its
partials combined and scaled, its space group determined - writing only its log `<prefix>_s<k>_log.txt`.
The sweeps' own runs are independent of one another, so several run side by side, which changes nothing they
give: as many as the CPUs (one for every eight) and the GPU memory take - after the first sweep that merges, run
alone, has shown what one run holds of each card at its most, the sweeps together keep within 80% of every
card - each with a share of the cards' image workers and of the host memory budget. On several cards each run
side by side has a home card, taken in turn, which its main merge goes on and its other merges are placed from,
so that the merges are spread over the cards. What each shows on the terminal and
logs is written out as one block once it ends, in the order of the sweeps. Then
the sweeps are put on the axes of the best of them - the reference: of the sweeps that merged something
and whose error model resolved an ISa, the one on whose axes the most other such sweeps can be put, then the finest
resolution of its own merge, ties (within 1%) broken by the higher ISa; where the sweeps are pieces of one
continuous sweep (one series of frame files, each piece starting at the frame after the one before ended), the
earliest piece of the chain the reference is reached from is taken instead, so that the early pieces are not
judged against a damaged late one. Where no sweep merged, the run stops. Each sweep is put on the reference's axes by the change
of basis, an axis permutation or a twin law of the lattice, under which their merged intensities correlate
best (a correlation that could not be measured places nothing; a sweep the reference cannot place is asked again against the merge of the sweeps placed so far, and
one still on no axes then against a joint merge of the placed sweeps, made in the space group it determines
and expanded by it - a wedge of a degree, merged on its own in P1, shares almost no reflection with any one
sweep; the sweeps are then compared in that group); where the lattice allows more than one indexing, which one each sweep takes is settled over all pairs
of sweeps at once - and each is judged by its isomorphism ratio with it (see [RUGNUX_REPORT](RUGNUX_REPORT.md)): clearly
about 1 it joins; clearly below it (another crystal) it is left out, but only where it is also clearly below the
ratios the other sweeps read against the reference (two combined standard errors under their median: a weak
sweep's own systematic error pulls the ratio of every sweep of the crystal below 1 alike; where fewer than three of
them have a ratio, 1 is assumed in its place, and the log says so); and in between the merge decides - it
is judged against the merge of all the other placed sweeps, and joins unless it is shown to hurt: adding it raises the held-out residual of that merge by more than 1%,
two standard errors down, and by more than the other doubtful sweeps' additions do (two combined standard errors over their
median change) - a sweep left out is named in the log. `--sweeps all` overrides these two verdicts on the
intensities: a sweep left out as `not isomorphous` or `doubtful: left out` joins the merge all the same (the
report's `SWEEP_k_DECISION=` says so); a sweep that cannot be put on the reference's axes still cannot join.
Sweeps whose files give one detector geometry - distance, beam centre, wavelength and detector orientation, so that
a detector swung to another 2theta is another setting - are one detector setting: a beam centre and a distance are
fitted on all their frames together (one beam, distance and cell, an orientation per frame, at the detector tilt the
sweeps' own runs refined) and replace the files' where the fitted beam alone, or the distance fitted beside it,
predicts held-out frames' spots better than the files' geometry or the beam alone by more than two standard errors;
the tilt is fitted with them where that does better again. Where the fit is taken, every sweep of the setting is
processed again with its distance, beam centre and tilt held; where not, the sweeps that ended elsewhere are processed
again at the files' distance. Either is kept where it leaves their cells less spread than their own distances do, by
more than the spreads' errors from the cells' e.s.d.s; where the cells cannot tell the two apart, the one under which
the sweeps' merges measured more signal (reflections at I/sigma >= 2 less those at <= -2, beyond twice its counting
error) is kept, and the setting's where that cannot tell them apart either. A sweep's own run leaves its
distance check (the walk to the distance at which its data ask for no move) to this point: where the setting's
fitted geometry is taken, it answers for every sweep of the setting; where not, a sweep whose check was left is
processed again with it. A sweep that found no lattice of the crystal on its own (it merged nothing, or correlates on no axes)
is processed again given the cell of the joined sweep reaching the finest resolution - in the same run that holds
it at the setting's distance, where that distance is taken. The crystal has one cell:
any sweep with a merge - joined or not, the ones just rescued too - whose own cell is more than 0.3% off that
sweep's (where the cell is measured rather than the distance), but not a whole multiple of it in volume, is
processed a second time, from the distance that would make the two cells agree. That run replaces the first only
where it has no fewer fulls and, for a sweep on the reference's axes, its intensities agree better with the
joined sweeps' (a lower held-out residual by more than twice its error) or, where the residuals cannot tell the two
runs apart, its merge measured more signal (as above, beyond twice its counting error); a sweep on none is then
judged on its intensities like every other. Their fulls are
scaled and merged together: a per-frame scale within each sweep, the sweeps' dose order read from
their relative B factors (not from the input order or the header times), a decay along that order or
one B per sweep, whichever predicts held-out frames better, then a scale per sweep - or per block of a sweep's
frames - and resolution shell against the other sweeps for what the B leaves (the scale per sweep unless
it predicts the intensities or the anomalous differences of held-out reflections from the other sweeps' worse,
the blocks only where they predict the intensities better and the anomalous differences no worse), then the
space-group search, the
resolution cut and everything after it on the joint data, into `<prefix>.*`. The rocking width is decided
on the joint merge, where there is multiplicity to decide on, as a single sweep decides its own: each sweep
hands over its fulls under the single width and under the width fitted beside it (one growing with *d*, the
mosaic-block term), the joint merge is made under both, and the one whose merge agrees better with itself is
kept (the log says which). The detector-dependent
corrections (absorption and detector surfaces) are each sweep's own. Every sweep's fulls stay in host memory
until the joint merge; where they and the merge would exceed the host memory budget (`--host-memory`; by default 75 % of the machine's RAM, or of the job's memory limit where a batch system or container sets a lower one),
the run stops, saying how much the data set needs - it is never merged under a reduced model so that the
result would depend on the machine. The need is predicted as soon as the first sweep has merged, from its fulls
taken over the rotation of all the sweeps (each over its `-s` / `-e`), so a data set too large for the machine
stops before the other sweeps are integrated; it is checked again on the fulls themselves as each sweep comes
in and before the merge. The unmerged MTZ holds the joint
merge's scaled observations in the batches of their own sweeps (sweep `s` of the merge: batches
`s * base + frame + 1`, `base` the power of ten past the longest sweep), under the batch headers that
sweep's own run wrote; the report names each sweep in section `1b. SWEEPS`. `--sweeps separate` processes each sweep alone instead, as if it were the only
input, into `<prefix>_s<k>_*` (k = 1, 2, ... in the order given).

What each format needs is in [Input formats](RUGNUX_FORMATS.md); serial XFEL stills are read
without a geometry file where their own metadata places the detector
([Serial XFEL inputs](RUGNUX_FORMATS.md#serial-xfel-inputs)).

An atomic model and a reference reflection file can be given among the inputs, in any order,
instead of `--model` and `-z`. Each file is told by its contents, not its name: an MTZ (the MTZ
magic) or an mmCIF with a `_refln` or `_diffrn_refln` loop is reflections (`-z`; the input itself in
`--mode refine`), a PDB file or an mmCIF with an `_atom_site` loop is a model (`--model`), an mmCIF
with a `_chem_comp_atom`, `_chem_link` or `_chem_mod` loop (and neither) is a restraint dictionary
(`--restraints`; several allowed), anything else is images. An mmCIF holding both coordinates and reflections has to be given with `--model` or
`-z`. At most one of each, also counting `--model`/`--mr` and `-z`; gzipped or not.

## All options


### General

| Option | Description |
| --- | --- |
| `-o, --output-prefix <txt>` | Output file prefix (default: `output`) |
| `-N, --threads <num>` | Number of worker threads (default, and for any value ≤ 0: every CPU the run may use - its affinity and cgroup quota). Some stages take fewer, because past a point more workers make them slower: the per-image loop of `--mode mx` uses at most 16 per GPU unless `-N` was given a positive value, and first-pass spot finding and the beam-stop pre-scan have ceilings of their own that `-N` does not lift. On a small card the two ceilings and the per-image loop's worker count - whatever `-N` says - come down to as many workers as keep their buffers (about 24 bytes per detector pixel each) within half of the card's total memory. Scaling, merging and the space-group search use the full count |
| `--host-memory <GB>` | The host memory the run plans against (default: 75% of the machine's memory, or of the job's where a batch system or container limits it). A stills run whose observations do not fit it keeps them in files beside the output and reads them back as the scaling needs them - slower, and in memory then only about 1.5 KB a frame; the log's `Memory plan` line says which, and the disk needed is checked before the images are processed. No run is refused for its size. Where a model is refined, as many weight trials run at once as fit in half of it (a quarter for each where the twinned refinement runs beside the untwinned one), and on a CUDA GPU no more than the card holds; the result does not depend on it. Set it lower on a machine shared with other jobs |
| `-s, --start-image <num>[,<num>...]` | First image to process (default: 0). With several rotation sweeps, one value for every sweep or a comma-separated list with one per sweep (see Inputs) |
| `-e, --end-image <num>[,<num>...]` | End image number, exclusive: `-s 0 -e 100` processes images 0-99 (default: all). A list as for `-s` |
| `-t, --stride <num>` | Process every *n*-th image (default: 1) |
| `-v, --verbose` | Show the whole log on the terminal in place of the steps; `<prefix>_log.txt` is written either way |
| `--simulate-live <ms>` | Read a stored input as the collection it was while being written: image *i* becomes readable (*i*+1)·`ms` ms after the start (0: all at once). For testing the live workflow without a broker. `--mode mx` only |
| `--fast-live` | With `--simulate-live`: run as the broker's rugnux live mode does — every decision stands where it was first taken, nothing is re-checked or run again once the sweep is in (the integration radius from the spot width stays where the pre-pass frames put it), and SIGINT cuts the run to what it has established. A difficult crystal can come out worse |
| `--sweeps joint\|all\|separate` | Several rotation sweeps (see Inputs): `joint` (the default) merges them as one dataset into `<prefix>.*`; `all` does the same with every sweep that can be put on the reference's axes joined, also one its intensities would leave out; `separate` processes each alone into `<prefix>_s<k>_*`. With one sweep there is nothing to join or split: `all` and `separate` are noted in the log and the sweep runs as usual |
| `--no-gpu` | Run on the CPU only, as on a machine without a GPU, even where one is present: CUDA is not touched (nor, on macOS, the Apple GPU that Bragg integration, the model density and the molecular-replacement rotation function otherwise run on) and every GPU step takes its CPU path (`-X FFT` indexes with FFTW and `-X FFBIDX` with its CPU implementation; `-X cuFFT` is refused) |

### Mode

`--mode <name>` (default `mx`):

| Value | Description |
| --- | --- |
| `mx` | Full analysis — spot finding, indexing, integration and merging |
| `azint` | Only azimuthal integration (no spot finding/indexing); writes `<prefix>_process.h5` |
| `scale` | Only re-scale/merge the already-integrated reflections in the input `_process.h5` (no re-integration) |
| `calibration` | Determine the detector geometry from powder rings; writes `<prefix>.poni` and `<prefix>.json` |
| `refine` | Refine the `--model` against merged structure factors (an MTZ or a structure-factor mmCIF) and process nothing; see [Refining a model against structure factors](RUGNUX_MODEL_AND_REFERENCE.md#refining-a-model-against-structure-factors-rugnux---mode-refine) (`--refine-score-only`, `--refine-d-min`) |

### Refinement (`--mode refine`)

The columns are found, not named - amplitudes with their sigmas (F/SIGF,
FP/SIGFP, ...) where the file has them, else intensities (IMEAN/SIGIMEAN, I/SIGI, ...) made into amplitudes by
French-Wilson, else the mean of the anomalous pairs; the free set from a FreeR_flag-like column (0 the test set,
or the minority value where 0 is the majority, as phenix writes it), drawn by rugnux where the file has none.
The model is taken as placed in the data's cell, and refined in the data's space group (in its own where that is a
subgroup of the data's, against the data expanded to it).

| Option | Description |
| --- | --- |
| `--refine-score-only` | Score the model as given and refine nothing: R-work/R-free, the scale, the bulk solvent, the likelihood and the geometry, each term under `REFINE_SCORE_` (`--developer` prints them all); the twin test is the refinement's (`REFINE_TWIN`) |
| `--refine-d-min <num>` | Leave out reflections finer than this (Å) Accepted 0.1-100. |

### Calibration (`--mode calibration`)

| Option | Description |
| --- | --- |
| `--calibrant <name>` | Powder standard: `lab6` \| `agbh` \| `ceo2` \| `si` \| `ice` (default `lab6`, case-insensitive). A cell given with `-C` overrides it: that cell is the standard, its rings enumerated from the cell, with the absences of `-S` where given |
| `--calibration <txt>` | How the rings are measured: `rings` \| `spots` (default `rings`; see [Detector calibration](RUGNUX_CALIBRATION.md)). `rings` defaults `--azim-phi-bins` to 32 |
| `--no-refine-tilt` | Do not refine the detector tilt: hold rot1/rot2 at the header value and fit only the beam centre and the distance, for a calibration handed to a program that cannot express a tilted detector (XDS). On stills it holds the tilt in the geometry refinement too |

### Detector mask

| Option | Description |
| --- | --- |
| `--detect-beam-stop[=N\|off]` | Find the beam stop and its holder in a projection of N images and add them to the pixel mask as bit 9, so nothing shadowed by them is integrated. **On by default** (60 images); `=off` adds no shadow to the mask - the images are projected all the same, since the beam-centre check, the polarization plane and `<prefix>_detector.jpg` are read off the same projection. A reflection whose signal disk reaches into the shadow is not integrated: the rest of such a disk lies in the stop's half-shadow and reads low. Pixels the finder reports that hold the detector's no-data mark (a PILATUS gap) are masked as dead instead. With `--mask` no shadow is added either: that mask is the whole mask |
| `--mask-add <file.tiff>` | Mask more pixels than the input does: every non-zero pixel of the TIFF is added to the input's mask as a user-masked pixel (bit 8). The TIFF is one 8-, 16- or 32-bit integer channel in the layout the frames are stored in (the size of a frame), as the viewer's *Mask* menu saves it and as `<prefix>_detector.tiff` is written. The beam stop is still looked for and its shadow added on top, unless `--detect-beam-stop=off` or `--mask` is given |
| `--mask <file.tiff>` | Give the whole mask: it overrides **both** the mask stored with the input **and** the beam-stop shadow rugnux would find. The non-zero pixels of the TIFF (as for `--mask-add`) are masked and **every other pixel is used** - also one the input masks, and also one in the shadow of the beam stop, which is not looked for (as with `--detect-beam-stop=off`, whatever that option says; the beam-centre check, the polarization plane and `<prefix>_detector.jpg` are kept). So the beam stop has to be in the TIFF. It is in the two files meant for this: the `<prefix>_detector.tiff` of an earlier run, which holds the whole mask that run used with the shadow it found, and the mask saved from the viewer (*Mask* menu), which holds the user mask and the beam stop found there. Edit either and give it back. A pixel the input masks as well keeps its meaning there (a gap stays a gap); any other is a user-masked pixel (bit 8), the shadow included, and bit 9 stays empty. With `--mask-add` too, `--mask` is applied first and the other added to it. To keep the input's mask and the automatic shadow and only mask more, use `--mask-add` alone |

### Beam centre

| Option | Description |
| --- | --- |
| `--beam-center-check[=off]` | Measure the beam centre from the isotropy of the scattered background on **every** run, report how far the file's value is from it (against how right this geometry needs it to be), and on rotation data index a **second first pass** at the measured centre. The fit reads the projection the beam-stop search builds (also with `--detect-beam-stop=off`), so it costs no extra frames. **On by default**; `=off` disables it, and with it the measured centre's part in the post-refinement bound. The measured centre is adopted where the file's centre indexes nothing and the measured one indexes a majority; where the two return cells related by an integer volume factor (2 to 4) and the pre-scan's point-symmetry capture (where its margin is at least 1.5 %) lies nearer the measured centre - without an informative capture, where the measured centre's cell, larger or smaller, carries materially more of the pooled validation spots against its own chance level, and otherwise the two centres are judged on the merge; where the two return cells not related by such a factor, the two are judged on the merge; and, on a two-pass run, where the first pass is run at both centres and the measured one merges better — done where the two give the same cell in different metric symmetries, where they agree only once less of each frame is read, and where they agree but lie further apart than the geometry absorbs and the file's centre merges inconsistently in the lowest-resolution shell. A file's centre that carried the measured one forward and then fails before it merges loses to a measured centre that merges. Otherwise the file's centre is kept. On stills, where there is no first pass, the file's centre, the measured one and the point-symmetry capture's are each indexed on a sample of frames and the one putting materially more spots on the lattice is taken; with `-C`, or after the geometry refinement has fitted a cell de novo, the detector distance is searched too (30-3000 mm, the file's value one hypothesis). On rotation data that keeps the file's centre, the resolution rings and the radial background correction use the measured centre where the background fits it better ([§9.2](CPU_DATA_ANALYSIS_INTEGRATION.md)); the crystal geometry does not change. Still runs when `--beam-x`/`--beam-y` are given. See [§1.4](CPU_DATA_ANALYSIS_IMAGE.md) |

### Spot finding

| Option | Description |
| --- | --- |
| `--spot-sigma <num>` | Noise sigma level for spot finding (default: 4.0) |
| `--spot-threshold <num>` | Photon-count threshold for spot finding (default: 10) |
| `--adaptive-spots` | Self-calibrating detection (**default**, stills and rotation alike): the strong-pixel threshold comes from each image's own per-resolution-ring noise instead of the fixed `--spot-threshold`, so one setting adapts across datasets (no per-dataset `--spot-threshold`/`--spot-sigma` tuning) |
| `--no-adaptive-spots` | Turn adaptive detection off and use the fixed `--spot-threshold` / `--spot-sigma` finder |
| `--spot-false-pixels <num>` | Adaptive-detection operating point: expected noise pixels tolerated per frame (default: 100; implies `--adaptive-spots`). A run that finds no lattice at it is made again once at ten times it (`SPOT_FALSE_PIXELS_LOOSENED` in the report) |
| `--spot-high-resolution <num>` | High-resolution limit for spot finding, Å. Omitted (or 0): no resolution clipping — spot finding extends as far as the detector reaches, for rotation data as well as stills |
| `--spot-low-resolution <num>` | Low-resolution limit for spot finding, Å (default: 50; lower it, e.g. 24, to exclude the direct-beam halo on weak serial data; 0 removes the limit) |
| `--min-pix-per-spot <num>` | Minimum connected strong pixels per spot. **If omitted, min-pix is chosen per image** (stills indexing): the frame is scored at min-pix 2/3/1 (one lattice search per frame, refined on each list) and the one maximising indexed-spot count × indexed fraction is kept. Give an explicit value to force a fixed min-pix instead. On rotation data the default is a fixed 2. |
| `--max-spots <num>` | Maximum spots kept per image (the strongest ones) and handed to indexing. **If omitted, the budget is measured** on rotation data: the first pass reads how deep into an image's spot list its spots still lie on the lattice it found, and the run keeps that many (never more than 1000). Give a value to pin it. Stills always use the fixed 1000. |
| `--detect-ice-rings[=on\|off]` | Flag ice-ring spots (de-prioritised in indexing) and exclude ice-ring reflections from scaling; on rotation data the merge then decides ring by ring whether to merge, down-weight or reject them. Default: the master file's `detect_ice_rings`, or — where the file carries no such key — **on for rotation and off for stills** |

### Azimuthal integration

The radial profile behind the per-image ice-ring score, and what `--mode azint` writes. Every *q* here is
*q* = 2π/*d*, in Å⁻¹:

| Option | Description |
| --- | --- |
| `-q, --azim-q-spacing <num>` | Q bin spacing, 1/Å, for linear binning (default: 0.01; finer resolves the narrow ice rings). Not together with `--azim-q-bins` |
| `--azim-q-bins <num>` | Number of Q bins between minimum and maximum Q, instead of a spacing. Required for `--azim-q-binning log10` |
| `--azim-q-binning <txt>` | How the Q bins are laid out: `linear` (equal steps in Q, the default) \| `log10` (equal steps in log10 Q: fine bins at low Q, coarse at high Q). `--mode calibration` needs `linear` |
| `--azim-min-q <num>` | Minimum Q, 1/Å |
| `--azim-max-q <num>` | Maximum Q, 1/Å. Omitted: integration extends to the highest Q the detector reaches. The adaptive spot finder shares these Q bins, so this also sets how far self-calibrating detection can see |
| `--azim-phi-bins <num>` | Number of azimuthal (phi) bins (default: 1) |
| `--polarization-correction <on\|off>` | Enable/disable the azimuthal polarization correction |
| `--solid-angle-correction <on\|off>` | Enable/disable the azimuthal solid-angle correction |

### Indexing

A dataset with a **rotation goniometer axis** is processed as rotation data (two-pass rotation
indexing) by default; a dataset without one is processed as independent stills. `--force-still`
overrides the former; the `-R` / `--force-rotation-lattice` flags request rotation explicitly and
set the first pass's image count or skip it with a given lattice.

**Cell size.** Nothing has to be set for a large cell. The FFT search looks for cell axes between
10 Å (`--fft-min-unit-cell`) and a default **longest axis of 500 Å**, which has no flag of its own;
a reference cell (`-C`) moves both bounds to cover the cell it names. On rotation data both ends are
extended automatically. A lattice row shorter than the floor, down to 3 Å, is found under the
multiple of it the search reports there, so a small-molecule cell below the 10 Å floor is indexed on
its true axes rather than as a supercell of them. Wherever the detector separates the lattice rows of
an axis longer than 500 Å (distance × wavelength / (pixel × spot width)), a second, coarse search to
that length, up to 1200 Å, offers its lattices as a further hypothesis, kept only where it puts more
of the pooled validation spots on itself beyond chance. The longest axis the search can return is
1200 Å. If the cell comes out at a half or a third of the axis you expect, the true axis was not
resolved: check that neighbouring spots along it are separated on the detector, and give the cell
with `-C`. How long axes are found is described in the
[analysis reference](CPU_DATA_ANALYSIS_INDEXING.md#5-fft-indexing-unknown-unit-cell) on FFT indexing.

| Option | Description |
| --- | --- |
| `--force-still` | Treat a rotation (goniometer) dataset as independent stills instead of rotation; several masters or frame sweeps are then read as one stills run. The frames of a wedge (an unbroken run of spindle angles one step apart) are analysed together, and a frame that does not index alone is indexed again from its nearest indexed neighbour's lattice turned through the spindle angle between them, then refined and tested as any other ([§4.4](CPU_DATA_ANALYSIS_INDEXING.md#44-stills-from-rotation-wedges-a-frame-started-from-its-neighbour)); stills that never turned have no wedges |
| `-X, --indexing-algorithm <txt>` | `Auto` (default) \| `FFT` \| `cuFFT` \| `FFTW` \| `FFBIDX` \| `None`, case-insensitive. `FFT` is the de-novo FFT search, on the GPU where there is one and `--no-gpu` is not given, otherwise on the CPU (FFTW); `cuFFT` and `FFTW` name one implementation each, the GPU's and the CPU's (both keep their old names: neither library is used any more); `cuFFT` needs a GPU and is refused without one. `FFBIDX` (known cell, `-C`) runs on the GPU where there is one and otherwise on the CPU. `Auto` takes `FFBIDX` on stills with a known cell, and `FFT` otherwise. `FFBIDX` without a cell (`-C`, or one from `-z`) resolves to `None` and indexes nothing, with no error. On rotation data `-X` is not consulted: the FFT search runs on the GPU where there is one and on the CPU otherwise, so `Auto`, `FFT`, `cuFFT` (with a GPU) and `FFTW` (without one, or under `--no-gpu`) are accepted and any other value stops the run at indexing; `FFBIDX` and `None` are for stills |
| `-F` | Short for `-X FFT`, kept for old command lines |
| `-C, --unit-cell <cell>` | Reference unit cell `"a,b,c,alpha,beta,gamma"` (required by `ffbidx`). On rotation data it also widens the FFT search to cover the cell given, at both ends: the longest axis looked for is raised to reach it, and `--fft-min-unit-cell` is lowered to admit it. A candidate that is an integer supercell of the cell given (a twin's coincidence lattice, a row taken at a multiple of its length) is stepped down to it. On rotation data the cell is refined from the data, and the run warns (`CELL_NOT_AS_GIVEN`, with both cells) where the refined cell ends more than 1 % in a length or 1° in an angle from the cell given. On stills the run always uses it: the geometry refinement takes it as a prior (1 % on the lengths, 1° on the angles the crystal system leaves free), and the log warns - with both numbers - where the frames refine its shape more than 3 % / 3° away, or where a sample of frames indexed de novo puts materially more spots on the lattice than the cell given ([§7.7](CPU_DATA_ANALYSIS_INDEXING.md#77-stills-a-given-cell-and-the-detector-modules)). Without `-S` the cell fixes the crystal system, read from the angles as typed: an angle is 90° or 120° only where it is typed so (`90` or `90.00`, not `90.03`). Three 90s: orthorhombic, or tetragonal / cubic where the lengths are equal within tolerance; two 90s and a 120: hexagonal (or rhombohedral in hexagonal axes); two 90s: monoclinic; three equal angles: rhombohedral; anything else: triclinic, and the run behaves as with this cell and `-S P1`. The lattice is indexed in that system, never above or below it, on the axes of the cell as typed (an F- or R-centred one in its conventional setting), and only the space group within it is searched |
| `--fft-min-unit-cell <num>` | Shortest cell axis the FFT search accepts, Å (default: 10; accepted 5-40). A candidate with a shorter axis is discarded — but on rotation data a row shorter than the floor, down to 3 Å, is recognised under the multiple of it the search reports past the floor, so a small-molecule cell is indexed without this flag. `-C` lowers the floor on its own to cover the cell given. On stills a crystal below the floor cannot be indexed unless this is lowered |
| `--min-indexed-spots <num>` | Spots a frame must have on the lattice before it counts as indexed (default: 6, minimum 4). It sets the reported indexing rate and the count the rotation first pass ranks candidate lattices by; whether the run has a lattice at all is decided on the pooled spots instead ([§4.1](CPU_DATA_ANALYSIS_INDEXING.md#41-indexed-spot-decision-inlier-test)), and integration is not gated by it |
| `-S, --space-group <num\|symbol>` | Space group number (`96`) or Hermann-Mauguin symbol (`P43212`) — for indexing and scaling. On serial stills whose group admits two indexings, it also lets the crystals be put on one from the data ([the indexing ambiguity](RUGNUX_ADVANCED.md#the-indexing-ambiguity)). Without `-C` the group fixes only the symmetry, not the cell: the lattice is found and reduced as in a run without `-S` (a supercell the indexer returns is still stepped down to the crystal's cell, a long axis is still looked for), indexing puts the crystal in the group's own Bravais class, nothing promotes or demotes it past that class, and the group is applied to the cell found, in its conventional setting. With `-C` as well, the lattice and its setting are the ones given and nothing reduces or doubles the cell. A primitive group on a lattice with no primitive cell of its system (P2 on a C-centred monoclinic crystal, P3 on a rhombohedral one) is merged on the centred cell, and the positions the centring extinguishes are kept (they read about zero). With `-C`, the cell is written on the given cell's axes. With `-C` the cell must also fit the group's crystal system, in the setting the group is given in, or the run stops before it starts and names the parameter at fault: monoclinic wants the two angles beside the unique axis at 90° (`P 1 21 1`, as `P21` and `4` name it, leaves beta free; `P 1 1 21` gamma), orthorhombic all angles at 90°, tetragonal also a = b, trigonal and hexagonal a = b and angles 90°, 90°, 120° (`R3` and `146` are on hexagonal axes; `R 3:R` wants a = b = c and three equal angles), cubic a = b = c and all angles at 90°. Each holds to 5 % in a length and 5° in an angle, the tolerance a lattice is matched to the cell given at, so a cell typed a little off passes. A space group (and a cell) stored in the input file is ignored, with a line in the log saying so: only `-S` (and `-C`) fix them, or `--cell-from-file` (`--mode scale` on stills takes the group a `_process.h5` was written in) |
| `--cell-from-file` | Take the unit cell and space group stored in the input file (`/entry/sample/unit_cell` and `/entry/sample/space_group` of an NXmx master file) as if they had been given with `-C` and `-S`, with everything those options do. A `-C` or `-S` on the command line wins over the file's value. The log names the values taken; a file storing no cell or no space group is said so in the log, and the run goes on as without this option for the missing one. The cell and group taken together, from the file or the command line, must fit as for `-S` with `-C`, or the run stops once the file is read |
| `-r, --geom-refine <txt>` | Geometry refinement: `none` \| `orientation` \| `beam_and_lattice` (default; on rotation data restrained toward the sweep's geometry, [§7.4](CPU_DATA_ANALYSIS_INDEXING.md#74-multi-stage-tightening-of-inlier-tolerance)) \| `flex` (try all three per image, keep whichever indexes the most spots; alias `multi`) |
| `-R, --two-pass-rotation[=num]` | Two-pass offline rotation indexing (default for goniometer data; optional first-pass image count, default 100) |
| `--force-rotation-lattice <vec>` | Force rotation lattice (9 floats, Å), skipping the first pass |
| `--rotation-no-postrefine` | Rotation: disable the default-on two-pass geometry post-refine (see [Rotation data](RUGNUX_TUTORIAL.md#rotation-data)) |
| `--prepass-fraction <f>` | Rotation: the two-pass geometry pre-pass integrates the first fraction `f` of the sweep, but at least 120° of it (0.05-1, default **0.5**; `1` integrates the whole sweep twice). The second pass always integrates every frame. The pre-scan and the first-pass indexing sample the same part of the sweep |
| `--refine-geometry[=N\|off]` | Stills: extra first pass that bundle-adjusts the shared beam/distance/cell from N strongly-indexed frames (default 200) then re-indexes; default ON for stills, a stationary goniometer axis counting as stills, `=off` disables. The cell's lengths and the angles its crystal system leaves free are refined with the distance; the bundle anchors them on the reference cell (`-C` / `-z`) by a prior of 1 % / 1°; without one, on the cell most of the sampled frames index to de novo, which is used for the geometry steps only (the run is still indexed de novo) |
| `--index-ice-rings[=on\|off]` | Index on the spots flagged as sitting on an ice ring too, instead of setting them aside (default: **off**; no effect without `--detect-ice-rings`, which does the flagging) |

Indexer choice in brief: `ffbidx` (GPU or CPU) refines toward a **known cell** and is best for sparse
serial stills; `fft` (GPU) / `fftw` (CPU) index **de novo** and suit strong rotation data. See the
[CPU/GPU data-analysis reference](CPU_DATA_ANALYSIS_INDEXING.md) for the algorithms.

### Scaling and merging

On rotation data the decay, absorption and detector-modulation corrections are fitted on every run
and need no option; the flags below switch parts of the scaling off or add to it.

| Option | Description |
| --- | --- |
| `--no-merge` | Skip scaling and merging, which are on by default; the per-image `_process.h5` is then written instead of the merged files (`_unmerged.mtz` and the results report are still written) |
| `-A, --anomalous` | Serial stills: merge each Bijvoet hand as its own unique reflection, so the files carry `I(+)`/`I(-)` and multiplicity, completeness and ⟨I/σ⟩ are counted anomalously; without it a stills merge keeps no split. On rotation data it changes nothing: the merge always keeps the Bijvoet split, every decision is taken with Friedel mates merged, the files and the statistics are the same with and without it, and the report's `ANOM_*` table counts the same merge per hand on every run; `-A` then only sets `FRIEDELS_LAW= FALSE` in the report (see [Reflection-file conventions](RUGNUX_INTEGRATION.md#reflection-file-conventions)) |
| `--scale-fulls` / `--no-scale-fulls` | Rotation: refit a per-frame scale on the combined fulls (XDS order, Unity model); on by default for rotation data, off for stills |
| `--smooth-g[=deg]` | Rotation: smooth the per-frame scale *G* over a degree range before the 3D combine (comparable to XDS's DELPHI; default 5° for rotation, 0 = off) |
| `--no-scaling-corrections` | Rotation: disable the default-on decay + absorption + modulation correction surfaces fitted on the fulls after scale-fulls |
| `--relative-b[=deg]` | Rotation: fit a per-batch relative-*B* beyond the single decay slope over deg-degree batches, cross-validated (default 10° when bare; off otherwise) |
| `--simple-stills` | Stills: treat every reflection as a full (*p* = 1, single-pass scale/merge) — disables the default-on physical partiality post-refinement |
| `--live-checkpoints <f1>[,<f2>...]` | `--mode scale`, stills (for developers): replay the stored frames in image order as the broker's live merge of a serial collection merges them - a merge at each fraction of the images (the broker uses `0.5`), each crystal after the first checkpoint scaled, post-refined and placed in its indexing against the latest checkpoint's merge as it comes, and after the last frame one merge of all of them without a scaling or post-refinement over the whole run. The log gives each checkpoint's statistics and time, and the time of the merge after the last frame; the merge written is that last one. With several `_process.h5` files the frames are replayed file after file, in the order given, as one collection. Without it `--mode scale` merges cold, as the broker does when no checkpoint is reached Each fraction 0.01-0.99. |
| `--live-final-full` | With `--live-checkpoints`: the merge after the last frame scales and post-refines every crystal over the whole run, as a cold merge does, instead of merging the crystals as they were prepared against the checkpoints - what the broker's live merge would do with a full scaling pass at the end; its time is in the log beside the incremental one's. |
| `--no-expected-variance-merge` | Stills: disable the default expected-variance merge weighting (which rebuilds each weak observation's signal variance at the reflection mean to de-bias the inverse-variance merge); restores observed-sigma weighting |
| `--capture-uncertainty <num>` | Systematic sigma num·(1−captured fraction)·⟨I⟩: on rotation fulls the share of the rocking curve not captured, on stills the share of each partial its partiality does not see (default: 1.0 for rotation, 0 otherwise) |
| `--min-captured-fraction <num>` | Rotation: drop a combined full whose rocking curve was captured below this fraction — edge-of-sweep truncated fulls (default: 0.7 for rotation, 0 otherwise; 0 = off) |
| `--scaling-high-resolution <num>` | High-resolution limit of the scaling and the merge, Å: the written reflections (`.mtz`, `.cif`, `.hkl`) and the reported statistics end at it. It replaces the automatic cutoff below (default: the automatic cutoff) Accepted 0.1-1000. |
| `--scaling-low-resolution <num>` | Low-resolution limit of the scale fit, Å (default: 50, which is also XDS's own default; 0 removes the limit). Reflections coarser than it are merged and written but kept out of every fit of the scale model: measured on a background the beam stop depresses, a few of them can bend the model enough to move the merged low-resolution intensities by tens of percent. Which of them are measured at all is the beam-stop mask's decision - a reflection whose signal disk reaches the shadow is not integrated (`--detect-beam-stop`) |
| `--resolution-cutoff <txt>` | Automatic high-resolution cutoff for the written reflections and reported shells: `cc-logistic` \| `off` (default: `cc-logistic`; ignored when `--scaling-high-resolution` is set) |
| `--resolution-cc-target <num>` | CC1/2 target defining the `cc-logistic` fall-off (default: 0.30) |
| `--resolution-shells <num>` | Number of resolution shells in the reported statistics table (default: 9). The bins are equal steps in 1/d² between the lowest- and highest-resolution reflection merged, which is XDS's rule, and 9 is XDS's count — so at the same resolution limits the two tables have the same shells and can be read row for row |
| `--report-resolution <dmin>[,<dmax>]` | Also report the merging statistics over this resolution range, Å (either order; `dmax` defaults to the run's own low-resolution limit), as a second table beside the run's own — the `REFRES_*` keys of the [results report](RUGNUX_REPORT.md#the-reference-range-table) — binned from the same merged reflections, so a run can be read against another program's table at that program's range. Report-only: the cut, the scaling, the error model and every decision stay the run's own, and shells finer than the run's own limit are reported as not merged rather than filled from data the run did not keep Each limit 0.1-100000 Å; two equal values are refused. |
| `--min-partiality <num>` | Minimum partiality to accept a reflection (default: 0.02 for rotation, 0.5 for stills) |
| `--ice-min-score <num>` | Ice-presence gate: the measured per-run ice score (1 = no ice) a dataset must reach before **any** ice handling is applied — the flagging, the exclusion from scaling and the per-ring merge decision (default: 1.5; 0 = no gate). The fixed hexagonal bands cover 16–26 % of the unique reflections whether or not the crystal has ice, so handling ice on a clean crystal only costs completeness |
| `--ice-min-spot-ratio <num>` | The second ice-presence channel: found **spots** on the hexagonal rings over the same q width of ice-free flanks beside them (1 = spots spread evenly). Ice in large crystallites diffracts as discrete spots and leaves the radial profile flat, so `--ice-min-score` alone is blind to it (default: 2.0; 0 disables this channel) |
| `--reject-outliers <num>` | Per-observation outlier rejection, N σ from the per-reflection median (default: 6 for rotation, 10 for stills; 0 = off) |
| `--min-image-cc <num>` | Per-image CC limit, percent (default: no limit) |
| `--search-min-zeta <num>` | De-novo space-group search only: also search a merge of just the observations whose Lorentz geometry \|ζ\| reaches this, and report both answers (default: 0.85 for rotation, 0 = single search). Reflections crossing the Ewald sphere near-tangentially are measured worst and can make a real symmetry operator look like a twin law. Where the two searches disagree, the merge of all the observations decides, as it does for the systematic absences |
| `--mosaicity <num>` | Diagnostic: fix the scaling mosaicity (°) instead of using the per-image seed |
| `--scaling-iterations <num>` | Cap on the per-frame scaling iterations; the loop stops earlier once the scales settle, and a final merge whose scales were still moving when its loop stopped is flagged `SCALING_NOT_CONVERGED` (default: 100) |
| `-z, --reference <file>` | Reference data of the same crystal form — an MTZ or a PDB structure-factor mmCIF (`-sf.cif`), gzipped or not, recognised by content; `--reference-mtz` is the same option: fixes the space group, its setting and the cell, resolves the [indexing ambiguity](RUGNUX_ADVANCED.md#the-indexing-ambiguity), hands over the R-free set and reports CC<sub>ref</sub>. Not a scale anchor |
| `--free-flags <file>` | Take only the R-free test set of this MTZ or structure-factor mmCIF - e.g. the deposited reflections of the `--model` - for the validation, the refinement and the merged files; nothing else of the file is used, so unlike `-z` it fixes no space group, cell or frame. Taken on the model's axes where the rigid body placed the model and the merge matches the file's intensities (`R_FREE_FLAGS=`, see [Free set and model bias](RUGNUX_MODEL_AND_REFERENCE.md#free-set-and-model-bias)) |
| `--reference-column <label>` | Reference column to use, by MTZ label — an mmCIF under the labels `gemmi cif2mtz` gives it (default: auto — F-model, else IMEAN/I/…, else FP/FOBS/F) |
| `--model <file>` | Validate the merged intensities against this atomic model (PDB or mmCIF, gzipped or not; the format is taken from the file's content) — R-work / R-free and maps (see [Validating against a model](RUGNUX_ADVANCED.md#validating-against-a-model-rugnux---model)). An experimental model is placed as a rigid body, and by molecular replacement where the rigid body does not place it; a prediction (AlphaFold or ModelCIF) goes to molecular replacement straight away (`MODEL_PLACEMENT=`). It also settles the frame the reflections are written in: the enantiomorph, and the [indexing ambiguity](RUGNUX_ADVANCED.md#the-indexing-ambiguity) where no `-z` did; another space group or the twin hypothesis' subgroup it chooses is written beside the answer as `<prefix>_mr.mtz`/`.cif`. It does not change the processing: the merge is the same with and without it. A model whose cell is this lattice's scaled uniformly by a percent or more (every length by the same factor, the angles alike) raises the `HEADER_WAVELENGTH` warning rather than being read as another cell: a wrong header wavelength scales the cell exactly this way and nothing on the diffraction can see it, so the warning quotes the wavelength the model's cell implies (reported only). A placed model is then [refined](RUGNUX_MODEL_AND_REFERENCE.md#refinement) against the merge it was placed on (`<prefix>_refined_model.cif`, `<prefix>_refined_maps.mtz`, `<prefix>_blobs.json`, `REFINE_` keys) - seconds on a GPU, typically 2-15 minutes on the CPU - which decides nothing about the processing. In a split run each group gets its maps and refined model too, and every other group its difference map against the reference group ([Split runs](RUGNUX_SPLIT.md#with-a-model)) |
| `--mr <file>` | As `--model`, but placed by molecular replacement straight away, without trying the rigid body first: as many copies as the cell holds, in every space group the merge cannot tell apart and in the twin hypothesis' subgroup. A prediction is trimmed to the residues of pLDDT 70 and above, and where the AlphaFold DB's predicted-aligned-error JSON sits beside it under its own name it is cut into rigid domains; any other PDB or mmCIF is taken as an experimental structure, its polymer only (no waters, ligands, hydrogens or alternative conformers). A model of several chains is searched for as a whole and, beside it, one chain of each molecule in it by itself, and the better placement kept (`MR_SEARCH_MODEL=`). It may relabel the enantiomorph of the answer, and a different space group it chooses is written beside the answer as `<prefix>_mr.mtz`/`.cif` with the placed model `<prefix>_mr_model.pdb`. `--mode mx` and `--mode scale`; not with `--model` |
| `--no-refine` | Do not refine the placed model (for debugging): by default a model that `--model` or `--mr` places is refined, in `--mode mx` and `--mode scale` alike |
| `--refine-solvent` | Also build the solvent of the refined model: waters added at difference-map peaks and removed where the maps no longer hold them, waters and ions relabelled, and each site audited (the `REFINE_SOLVENT_` keys and `<prefix>_solvent.json`). Off by default: the model is refined with its solvent as given, and the report says `REFINE_SOLVENT=NOT_PERFORMED`. Also with `--mode refine` |
| `--no-refine-solvent` | The default: no solvent build or audit (turns off an earlier `--refine-solvent`) |
| `--restraints <file>` | A restraint dictionary for the refinement, over the built-in one: a monomer-library, AceDRG, grade or eLBOW restraint mmCIF (its monomers, links and modifications), or a PDB Chemical Component Dictionary entry, restrained to its ideal coordinates' bonds, angles and planes (no torsions or chiral volumes). An entry replaces the built-in one of the same code; repeatable, the later file winning; gzipped or not. Also given among the inputs, recognised by content. Also with `--mode refine` (see [Refinement](RUGNUX_MODEL_AND_REFERENCE.md#refinement)) |
| `--write-process-h5` | Also write the (large) `_process.h5` when merging (default: only `.mtz`/`.cif`). Refused with several sweeps merged jointly, which have no frames of their own to write. A `_process.h5` whose write fails (a full disk, a lost share) is dropped - nothing truncated is left behind - with an error in the log, and the run goes on to scale and merge the reflections it holds in memory |
| `--developer` | Write the full `<prefix>_report.txt`: the pipeline-internal keys and the long explanations the default report leaves out. Nothing is computed differently — the same report, rendered in full (see [The results report](RUGNUX_REPORT.md#the-developer-report)) |
| `--finalist-ledger` | Report the full-resolution evidence for each space group the search considered, not only the one it adopted, and the twin-immune zone evidence of the adopted group's 2-folds (report-only; the decision is unchanged). Both are read on a merge of the observations in P1 that only this option makes, so it costs one extra merge; rotation only, and not with a fixed centred `-S` |
| `--export-unmerged` | Write `<prefix>_unmerged.mtz`, an unmerged MTZ (POINTLESS column layout), for aimless / pointless. **On by default** for rotation data whenever there is an output prefix. Rotation partials are summed into one full per reflection, and on a rotation merge `I`/`SIGI` are the merge's own scaled fulls, those it rejected left out. Otherwise intensities carry the deterministic per-reflection corrections and nothing else — Lorentz and polarization in `LP`, sensor efficiency in `QE`, flight path in `FLIGHT` — while the partiality is not divided out and the per-image scale is not applied. Written in `--mode mx` and `--mode scale`, and with `--no-merge`. **Stills: off by default**, written only when this option is given - their one correction product in `CORR`, without `XDET`/`YDET`, one batch per image, the crystals on the run's cell. A stills file past the 2,147,483,647 rows an MTZ file can count is not written (the log gives the count; the observations are in the `_process.h5`, `--write-process-h5`). See [The unmerged export](RUGNUX_INTEGRATION.md#the-unmerged-export) |
| `--no-export-unmerged` | Do not write `<prefix>_unmerged.mtz` (rotation; a stills run writes none without `--export-unmerged`). It is the largest file a run produces, so a run whose observations are not going to another scaling program can skip it |
| `--export-unmerged-partials` | Write `<prefix>_unmerged_partials.mtz`, the integrated observations unscaled, each partial as its own row (one batch per image), for a reading program that sums and scales them itself (careless). Rotation data only. Off by default, and independent of `--export-unmerged`. Refused with several sweeps merged jointly |
| `--export-observations` | Stills diagnostic: write `<prefix>_obs.mtz`, every integrated observation of the written merge as one row - its signed excitation error, partiality, the run's rocking width, raw I/σ and background variance, the combined correction, scale, the σ the merge weighted it with, the frame's cell and orientation, and a bit for each merge test it fails (observations the merge drops included); the positions, the background and the corrections apart are in the `_process.h5`, not here. Written as it is made, never held in memory; a run of more than 2^31 − 1 observations (the most rows an MTZ counts) writes none and says so. Processing is unchanged |
| `--dump-observations <file>` | Diagnostic: write the unmerged fulls of every rotation 3D combine to `<file>` as text, for a comparison with XDS |

### Integration

| Option | Description |
| --- | --- |
| `--integrator <txt>` | Spot integrator: `gaussian` (profile-fit, default) \| `empirical` \| `boxsum` (classical fallback) |
| `--integration-radius <r>` | Signal-box radius `r1`, or `r1,r2,r3` (px). One value ⇒ `r2=r1+2`, `r3=r1+4`. Default: `4,6,13` on rotation data, `6,8,14` on stills (whose spots land wider), before `--adaptive-integration-radius` adjusts `r1` |
| `--adaptive-integration-radius[=on\|off]` | Set the signal radius `r1` from how wide this crystal's spots actually are (default: **on**). On stills it measures instead how far the background ring should reach: on empty apertures of the pre-scan frames, the `r3` (up to 14) whose ring best predicts the background under the signal disk. `r1` is not the integration domain — that is the profile-fit grid — but it *is* the aperture the profile **width** is learned over, and a second moment over a disk of radius `a` saturates at `a²/4`, so at the default `r1 = 4` the learned σ can never exceed 2 px and a broader spot is fitted with a profile the model cannot represent. The pre-scan reads `r80`, the radius holding 80 % of a spot's flux, off isolated strong spots over a fixed 14 px aperture that owes nothing to `r1`, fits it against `1/d` and evaluates it at 5 Å; then `r1 = clamp(round(2·r80), 4, 6)`, `r2 = r1 + 2`, and `r3` is taken so the `r2..r3` background ring keeps the area it has at the default `4,6,13`. The ceiling of 6 is pattern density: `r2` also drives the neighbour-ownership radius and the ring's inner edge, and past it a dense pattern starts losing reflections whose ring falls below six clean pixels. Ignored when `--integration-radius` is given. The widened radius applies to the **final** integration pass only — the two-pass geometry pre-pass keeps the radius the run started with, because the post-refinement fits the detector distance and beam to the observed reflection positions and those move with the signal disk. And where the widened radius leaves more than 1.1 % of the predicted reflections without a background ring — a pattern too dense for it — the final pass is re-integrated at the fixed 4 px radius, and the log says so. On compact spots it changes nothing; where the spots are wider it improves ⟨I/σ⟩ and R_meas |
| `--integration-stencil <k>` | Push the `r2..r3` background ring out by `k` times the beam's radial streak `bandwidth·R_px`, per reflection (default `0` = the fixed circular ring). A fixed ring otherwise ends up on a streaked reflection's own tails at high resolution and measures them as background. Only the ring moves, and only radially — the `r1` signal box stays a circle — and the growth is capped at `2·r3`. The neighbour exclusion grows with it, so on a crowded pattern a few reflections can be left with too little background and dropped. On a monochromatic beam the streak is zero and this does nothing |
| `--background-clip <n>` | High-side clip of the background ring at `mean + n·√mean` (default 4, whatever the bandwidth; 0 = off). The default background estimator — it rejects neighbour cores and zingers without the symmetric trim's Poisson skew bias. Ignored by `--integrator boxsum` |
| `--background-trim <f>` | Use a symmetric trimmed mean for the background ring instead of the clip, 0≤f<0.5. Switches `--background-clip` off. A symmetric trim is biased low on Poisson data and adds a few counts to every partial, so this is for comparison with older results only; `0` = plain ring mean. Rings holding more than 512 pixels use the plain mean, which the default radii never reach but wide ones do |
| `--background-radial[=on\|off\|auto]` | Correct the background ring for the **curvature** of the radial background (default **auto**). Disk and ring are concentric, so a background linear in position cancels between them and only curvature survives — which on a smooth ice ring can reach tens of counts on a single reflection. `auto` decides per run in the pre-scan, on empty apertures of the pre-scan frames: on stills it is applied to every image where it makes the ring predict the background of empty apertures better at all; on rotation data to every image where it takes at least 10 % of that error away, and otherwise only to images whose ice score shows a *smooth* powder ring (ice made of discrete crystallite spots leaves no such ring, and the correction makes the bias worse). Ignored by `--integrator boxsum` (no clip pass to take the curve from) |
| `--integration-high-resolution <num>` | High-resolution limit for prediction and integration. Omitted (or 0) means integration extends as far as the detector reaches — which is what the predictor can place on the detector anyway, since it rejects reflections that miss it. Set a value to integrate less than the detector offers |
| `--max-hkl <n>` | Predict reflections with \|h\|,\|k\|,\|l\| ≤ `n` (max 511). By default this is derived per crystal from the refined cell as `ceil(max(a,b,c)/d_min) + 1`, which is the exact bound: the predictor keeps only \|q\| ≤ 1/d_min and `h = a·q`, so no reflection can lie outside it and no candidate inside it is wasted on a shorter axis. Set it only to override that |
| `--bandwidth <num>` | Relative X-ray bandwidth FWHM (e.g. `0.01` for a 1% DMM). Default: the file's value; where the file states none, the one the pre-scan measures from how much longer strong spots are along their radius than across it, used where it is significant; otherwise 0 (monochromatic). `--bandwidth 0` forces a monochromatic beam |
| `--overlap <txt>` | What to do where two predicted reflections share signal pixels: `off` \| `reject` \| `exclude` (default `exclude`). A shared pixel belongs to the nearer centre; without this a crowded reflection reads high on a dense pattern. `exclude` drops the shared pixels from the profile fit, which renormalises itself, and keeps the reflection; `reject` instead drops the whole reflection when too little of its profile is cleanly its own. `--integrator boxsum` has no profile to renormalise, so only `reject` acts there |
| `--overlap-minpk <f>` | Least fraction of a reflection's expected profile that must be usable for it to be kept (default 0.75, XDS `MINPK`). Governs both the fraction that must be **readable** — not masked, untrusted, in a gap or overloaded — in every profile mode, and, under `--overlap reject`, the fraction that must be cleanly its own. Under `--integrator boxsum` any unreadable pixel discards the disk outright and the reject fraction goes by disk *area*, which cuts harder |
| `--flight-path <txt>` | What the diffracted beam crosses between the sample and the detector: `air` (default) \| `helium` \| `vacuum`. A reflection arriving at angle α to the detector normal flies `D/cos α` instead of `D`, so it crosses more of the medium and reads low; the factor is `exp(D/L·(1/cos α − 1))`, with `L` the attenuation length of the medium from the NIST tabulation and `D` and λ as stated by the file — nothing in it is fitted. **Nothing in NXmx, and no field of any master file Rugnux reads, describes the medium**, so it cannot be auto-detected and is assumed; the report states which medium was assumed and what it was worth (`FLIGHT_PATH`, `FLIGHT_PATH_WILSON_B`). Nor can it be inferred from the implied transmission, which does not separate helium stations from air stations. In air the term is +1.5 % at α = 55° for 18 keV over 160 mm and several-fold below 5 keV, where stations use helium precisely because air is unusable; helium attenuates ~1/600 of air, and vacuum leaves intensities untouched `he` is accepted for `helium`. |
| `--stills-window-sigmas <k>` | Stills: half-width of the prediction window in units of the run's measured rocking width - every frame predicts the reflections within `k` rocking widths of the Ewald sphere (default 2) |
| `--stills-width-from <file\|c,a,b[,r]>` | `--mode scale`, stills: merge with another run's rocking width instead of this run's own - read from that run's `_process.h5`, or given as the constant (1/Å), angular (°) and bandwidth (FWHM) terms the log prints, and optionally the radial scale of the curve's centre less one. The stored reflections outside that width's prediction window (`--stills-window-sigmas` times it) are left out, as if the frames had been predicted through it, and the partiality is computed with it. For comparing two runs - a dark and a light one - merged with one width model, and for a run whose own width measurement failed |
| `--prediction-mosaicity <num>` | Diagnostic: fix the rocking width (deg) the **prediction** window opens to, leaving partiality on the per-image σ_M. The two are one number by default, so a σ_M that moves takes the integrated reflection population with it |

### Geometry overrides

Defaults are taken from the input file; override them to reprocess with a corrected geometry.

| Option | Description |
| --- | --- |
| `--beam-x <num>` | Beam centre X (pixel). `--beam-center-check` still runs and can adopt its measured centre ([§1.4](CPU_DATA_ANALYSIS_IMAGE.md)) |
| `--beam-y <num>` | Beam centre Y (pixel). `--beam-center-check` still runs and can adopt its measured centre ([§1.4](CPU_DATA_ANALYSIS_IMAGE.md)) |
| `--detector-distance <num>` | Detector distance (mm). On stills it is then held: neither searched nor refined. Without it, stills search the distance and refine it with the cell - the reference cell (`-C`), or the one the frames index to de novo |
| `--wavelength <num>` | Wavelength (Å); for electron data, the electrons' ([Input formats](RUGNUX_FORMATS.md)) |
| `--oscillation <deg>` | The angle the sample turns per image, in place of the file's. Negative where it turns the other way, which is the same as a positive step about the opposite axis. The rotation-scale check starts from it as from a file's step, and warns with both numbers where the frames turn by another step. The axis stays the file's, or where the file leaves it open (several turning axes, a microscope stage that states no axis) the one the first pass chooses, as without the option. A file without a goniometer becomes a rotation sweep only with `--rotation-axis` as well, starting at 0°; a file whose goniometer does not turn needs only this one (it keeps the file's axis and angle). With several sweeps it applies to each of them. Refused with `--force-still` and for the serial stills formats (SACLA, CXI, XTC); not used by `--mode scale` |
| `--rotation-axis <x,y,z>` | The rotation axis, in place of the file's, as an NXmx master states it (`/entry/sample/transformations/omega` `vector`; z along the beam), the opposite of XDS's `ROTATION_AXIS` as the report's XDS keywords give it: the usual horizontal spindle of a DECTRIS master is `-1,0,0`. The report's `ROTATION_AXIS` is in the same frame. Kept as given: the rotation-axis sign check reports where the frames index better about the opposite sign but does not turn it round, the first pass does not search for the axis where the file leaves it open (several turning axes, a microscope stage that states no axis), and a warning names both axes where the frames refine it more than 1° away from it. A file without a goniometer becomes a rotation sweep only with `--oscillation` as well. With several sweeps it applies to each of them. Refused as `--oscillation` is |
| `--pixel-size <num>` | Pixel size (µm), for a file that does not state it (an XTC stream of an unknown camera) |
| `--gain <num>` | Detector units per photon, for input in detector units (SACLA, CXI, XTC, SMV, marCCD, SFRM, a CCD imgCIF and `--crystfel-geometry` input). Where the background resolves single photons (SACLA, CXI and `--crystfel-geometry` input) the frames are counted in whole photons as they are read; otherwise they are analysed in their own units and the gain enters where a photon count is assumed. The integrated intensities come out in photons either way. Default: measured on the background of a few frames ([Serial XFEL inputs](RUGNUX_FORMATS.md#serial-xfel-inputs)) |
| `--saturation <num>` | Pixel value from which a pixel is overloaded, in the units the frames are read in. Replaces the file's limit and the one stills read off the frames |
| `--crystfel-geometry <file>` | Place the panels of an HDF5/CXI input by a CrystFEL geometry file instead of the file's own metadata: module geometry, camera length, mask arrays and bad regions (optional; [Serial XFEL inputs](RUGNUX_FORMATS.md#serial-xfel-inputs)). Photon energy, camera length and - where the geometry names no mask array - the masks otherwise come from the data files (Cheetah CXI, SACLA) or the command line; gain and saturation are measured. Tilted panels, `dimN` layouts, per-panel data and detector shifts are refused |
| `--module-geometry <file>` | Where the detector's modules are: an NXmx file with one NXdetector_module per module (what a run writes as `<prefix>_modules.h5`) or a CrystFEL geometry file whose panels are laid on the image. Overrides the input's own |
| `--module-placement <file.json>` | Place the modules as a module placement file says (`<prefix>_module_placement.json` of an earlier run, the `module_placement` fragment of the broker's dataset settings; [Module placement file](RUGNUX_FORMATS.md#module-placement-file-prefix_module_placementjson)). Entries name modules by their readout pixel 0 and readout axes in the image as stored, after `mirror_y` (`x0`, `y0`, `fast_axis`, `slow_axis`: the words of the broker's `custom_geometry`, which is before `mirror_y`); one that matches no module, one named twice, or a module left out, is an error |
| `--panel-refine[=off\|diagnose]` | Stills on a detector of several modules: by default the geometry bundle adjustment places each module as a rigid block where that predicts held-out spots better - the whole placement must beat the given one, and each module keeps its move only where its own held-out spots are predicted better, the others staying where they were given. `--panel-refine` keeps every move the spots support, without these tests; `=off` keeps the modules as given (a CrystFEL `.geom` included). A placement used is written to `<prefix>_modules.h5`; on stills `<prefix>_module_placement.json` is written unless `=off`, also where every module was held. `=diagnose` also runs a set of tests on the placement and writes them to the log |
| `--mask-good [<file>:]<dataset>[@<bits>]` / `--mask-bad [<file>:]<dataset>[@<bits>]` | HDF5/CXI stills: a mask array in the frames' stored layout, in `<file>` or in each data file; usable only where non-zero (or with all `<bits>`) / unusable where non-zero (or with any `<bits>`). Repeatable ([Serial XFEL inputs](RUGNUX_FORMATS.md#serial-xfel-inputs)) |
| `--rot1 <num>` | PONI detector rotation 1 (rad). On stills, `--rot1` or `--rot2` holds the tilt (not refined); without them stills refine the tilt where held-out frames agree |
| `--rot2 <num>` | PONI detector rotation 2 (rad) |
| `--rot3 <num>` | PONI detector rotation 3, about the beam (rad) — the one `rugnux --mode calibration` writes into its `.poni`, so a refined third rotation can be given straight back |
| `--detector-mirror-y` | The stored image is mirrored in Y relative to the frame the PONI angles are stated in |
| `--detector-quarter-turns <0-3>` | The stored image is turned by this many multiples of 90° about the beam relative to that same frame |
| `--polarization <num>` | Degree of polarization *p* (XDS `FRACTION_OF_POLARIZATION` = (1+*p*)/2), signed: positive for a horizontally polarized source, negative for a vertically polarized one; where the beam-stop pre-scan finds the background clearly suppressed in the other plane, the degree is applied in that plane instead. Default: what a miniCBF `# Polarization` line or a d*TREK `SOURCE_POLARZ` states (a fraction *f*, read as *p* = 2*f* − 1, so a laboratory tube's 0.5 is unpolarized), and otherwise 0.99, an undulator value; bending-magnet and wiggler sources are typically lower (0.8–0.95), and neither ADSC SMV, marCCD nor NXmx files state it, so pass the beamline's known value here |
| `--rotation-scale <k>` | Goniometer rotation scale: the stage turned `k` times the angle stored in the file (the commanded one), or given with `--oscillation`. Applied to both passes, and overrides the scale Rugnux fits for itself. Accepted 0.9-1.1. |
